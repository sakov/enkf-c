/******************************************************************************
 *
 * File:        ensobs.c        
 *
 * Created:     11/2013
 *
 * Author:      Pavel Sakov
 *              Bureau of Meteorology
 *
 * Description: This file contains code for calculating forecast and analysis
 *              ensemble observations HE. The forecast ensemble observations are
 *              calculated using observation functions H from model2obs.c.
 *              They are then used for calculating ensemble transforms.
 *              The analysis ensemble observations are calculated by applying
 *              the ensemble transforms to the forecast HE. Both forecast and
 *              analysis ensemble observations are used for calculating
 *              observation statistics in obsstats.c.
 *
 *              For the EnOI the ensemble observations are calculated as
 *              H(E) = H(x) 1' + H(A).
 *
 * Revisions:
 *
 *****************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <assert.h>
#include <stdint.h>
#include <limits.h>
#include <math.h>
#include "distribute.h"
#include "lapack.h"
#include "global.h"
#include "utils.h"
#include "grid.h"
#include "model2obs.h"
#include "allhs.h"
#include "dasystem.h"

#define HEUPDATE_ONFIRSTSMCOMM 1
#define EPSF 1.0e-6f

/**
 */
void das_getHE(dasystem* das)
{
    observations* obs = das->obs;
    size_t nobs = obs->nobs;
    size_t nmem = das->nmem;
    size_t nmem_alloc = nmem;
    size_t i, e;

#if defined(MPI)
    int ierror;
#endif

#if defined(USE_SHMEM)
    float* SS = NULL;
    float* SSt = NULL;
    MPI_Aint size;
#endif

    das->s_mode = S_MODE_HE_f;
    if (nobs == 0)
        return;

    /*
     * ensemble observation array to be filled 
     */
    assert(das->S == NULL);
#if !defined(USE_SHMEM)
    enkf_printf("    allocating %zu bytes for HE array:\n", nmem_alloc * nobs * sizeof(float));
    das->S = alloc2d(nmem_alloc, nobs, sizeof(float));
    /*
     * HE (das->S) is filled independently for different observation types and
     * asynchronous time intervals. To make sure that there are no gaps left
     * initialise it with NANs.
     */
    for (i = 0; i < nmem_alloc * nobs; ++i)
        das->S[0][i] = NAN;
#else
    size = nmem_alloc * nobs * sizeof(float);

    /*
     * Allocate das->S in shared memory on each compute node. Allocate the
     * whole block on CPU with sm_comm_rank = 0.
     */
    enkf_printf("    allocating %zu bytes for HE array (in SHMEM):\n", size);

    ierror = MPI_Win_allocate_shared((sm_comm_rank == 0) ? size : 0, sizeof(float), MPI_INFO_NULL, sm_comm, &SS, &das->sm_comm_win_S);
    assert(ierror == MPI_SUCCESS);
    if (sm_comm_rank != 0) {
        int disp_unit;
        MPI_Aint my_size;

        ierror = MPI_Win_shared_query(das->sm_comm_win_S, 0, &my_size, &disp_unit, &SS);
        assert(ierror == MPI_SUCCESS);
        assert(my_size == size);
        assert(disp_unit == sizeof(float));
    }
    if (sm_comm_rank == 0) {
        /*
         * HE (das->S) is filled independently for different observation types
         * and asynchronous time intervals. To make sure that there are no gaps
         * left initialise it with NANs.
         */
        for (i = 0; i < nmem_alloc * nobs; ++i)
            SS[i] = NAN;
    }
    MPI_Win_fence(0, das->sm_comm_win_S);

    /*
     * set addresses of column vectors of the 2D array das->S
     */
    das->S = calloc(nmem, sizeof(void*));
    for (i = 0; i < nmem; ++i)
        das->S[i] = &SS[i * nobs];

    /*
     * Allocate das->St in shared memory on each compute node. Allocate the
     * whole block on CPU with sm_comm_rank = 0.
     */
    if (!enkf_fstatsonly) {
        size = nmem * nobs * sizeof(float);
        enkf_printf("    allocating %zu bytes for HE^T array (in SHMEM):\n", size);

        ierror = MPI_Win_allocate_shared((sm_comm_rank == 0) ? size : 0, sizeof(float), MPI_INFO_NULL, sm_comm, &SSt, &das->sm_comm_win_St);
        assert(ierror == MPI_SUCCESS);
        if (sm_comm_rank == 0)
            memset(SSt, 0, size);
        else {
            int disp_unit;
            MPI_Aint my_size;

            ierror = MPI_Win_shared_query(das->sm_comm_win_St, 0, &my_size, &disp_unit, &SSt);
            assert(ierror == MPI_SUCCESS);
            assert(my_size == size);
            assert(disp_unit == sizeof(float));
        }
        MPI_Win_fence(0, das->sm_comm_win_St);

        /*
         * set addresses of column vectors of the 2D array das->St
         */
        das->St = calloc(nobs, sizeof(void*));
        for (i = 0; i < nobs; ++i)
            das->St[i] = &SSt[i * nmem];
    }

    if (print_mem) {
        print_memory_usage();
        print_memory_avail();
    }
#endif

    distribute_iterations(0, nmem - 1, nprocesses, "    ");

    /*
     * Pre-build nodetreeXYZ collectively across ranks for any grid used by
     * observations with finite footprint (required for
     * MPI_Win_allocate_shared).
     */
    {
        int ngrid = model_getngrid(das->m);
        int* built = calloc(ngrid, sizeof(int));
        int nbuilt = 0;

        for (i = 0; i < obs->nobs && nbuilt < ngrid; ++i) {
            if (obs->data[i].footprint > 0.0) {
                int gid = obs->obstypes[obs->data[i].type].gridid;

                if (!built[gid]) {
                    void* g = model_getgridbyid(das->m, gid);

                    (void) grid_gettreeXYZ(g, 1);
                    built[gid] = 1;
                    nbuilt++;
                }
            }
        }
        free(built);
    }

    /*
     * The main cycle: fill HE (das->S).
     *
     * Note that in the case (das->mode == MODE_ENOI && enkf_fstatonly) to make
     * CALC faster only the forecast observations for the background are
     * calculated; as a consequence, the ensemble spread is not calculated in
     * this case.
     */
    for (i = 0; i < obs->nobstypes; ++i) {
        obstype* ot = &obs->obstypes[i];
        H_fn H = NULL;

        enkf_printf("    %s ", ot->name);
        fflush(stdout);

        /*
         * set H
         */
        H = getH(ot->issurface, ot->hfunction);

        if (ot->isasync) {
            int t1 = get_tshift(ot->time_min, ot->async_tstep, ot->async_centred);
            int t2 = get_tshift(ot->time_max, ot->async_tstep, ot->async_centred);
            int t;

            for (t = t1; t <= t2; ++t) {
                int nobs_tomap = -1;
                int* obsids = NULL;
                char fname[MAXSTRLEN] = "";

                enkf_printf("|");
                obs_find_bytypeandtime(obs, i, t, &nobs_tomap, &obsids);
                if (nobs_tomap == 0)
                    continue;

                for (e = my_first_iteration; e <= my_last_iteration; ++e) {
                    int r;
                    int success = das_getmemberfname_async(das, ot, e + 1, t, fname, &r);

                    H(das, nobs_tomap, obsids, fname, r, e + 1, t, das->S[e]);
                    enkf_printf((success) ? "a" : "s");
                    fflush(stdout);
                }

                free(obsids);
            }
        } else {
            int nobs_tomap = -1;
            int* obsids = NULL;
            char fname[MAXSTRLEN] = "";

            obs_find_bytype(obs, i, &nobs_tomap, &obsids);
            if (nobs_tomap == 0)
                goto next;

            for (e = my_first_iteration; e <= my_last_iteration; ++e) {
                das_getmemberfname(das, ot->alias, e + 1, fname);
                H(das, nobs_tomap, obsids, fname, -1, e + 1, INT_MAX, das->S[e]);
                enkf_printf(".");
                fflush(stdout);
            }

            free(obsids);
        }

      next:

        enkf_printf("\n");
    }                           /* for i (over obstypes) */
#if defined(USE_SHMEM)
    MPI_Win_fence(0, das->sm_comm_win_S);
#endif

    /*
     * all ensemble forecast observations have been calculated; now consolidate
     * them to be available on each compute node (with USE_SHMEM) or on each
     * CPU (without USE_SHMEM)
     */
#if defined(MPI)
    {
        /*
         * communicate HE via MPI (this is also necessary in the case
         * (das->mode == MODE_ENOI && enkf_fstatsonly) because the background
         * observations are calculated by one CPU only)
         */
        int* recvcounts = calloc(nprocesses, sizeof(int));
        int* displs = calloc(nprocesses, sizeof(int));
        MPI_Datatype mpitype_vec_nobs;

#if defined(USE_SHMEM)
        int ii;
#endif
        enkf_printf("  gathering:\n");
        enkf_printtime("  ");
        enkf_flush();

        ierror = MPI_Type_contiguous(nobs, MPI_FLOAT, &mpitype_vec_nobs);
        assert(ierror == MPI_SUCCESS);
        ierror = MPI_Type_commit(&mpitype_vec_nobs);
        assert(ierror == MPI_SUCCESS);

#if !defined(USE_SHMEM)
        /*
         * gather HE on each CPU
         */
        for (i = 0; i < nprocesses; ++i) {
            recvcounts[i] = number_of_iterations[i];
            displs[i] = first_iteration[i];
        }
        ierror = MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL, das->S[0], recvcounts, displs, mpitype_vec_nobs, MPI_COMM_WORLD);
        assert(ierror == MPI_SUCCESS);
#else
        /*
         * gather HE between CPUs with sm_comm_rank = 0; via shared memory it
         * will be available for all CPUs
         */
        if (node_comm_rank >= 0 && node_comm_size > 1) {
            for (i = 0, ii = -1; i < nprocesses; ++i) {
                if (node_comm_ranks[i] >= 0) {
                    ii = node_comm_ranks[i];
                    displs[ii] = first_iteration[i];
                }
                assert(ii >= 0);
                recvcounts[ii] += number_of_iterations[i];
            }
            ierror = MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL, das->S[0], recvcounts, displs, mpitype_vec_nobs, node_comm);
            assert(ierror == MPI_SUCCESS);
        }
        MPI_Win_fence(0, das->sm_comm_win_S);
#endif
        ierror = MPI_Type_free(&mpitype_vec_nobs);
        assert(ierror == MPI_SUCCESS);
        free(recvcounts);
        free(displs);
    }
#endif

    /*
     * Set status of bad forecast obs to STATUS_BADFC. (CALC must be run with
     * "--skip-bad-forecast-obs" to get to this point.) When using shared memory
     * this also consolidates bad obs found by different CPUs by setting their
     * status in common object das->obs.
     */
    if (skip_bad_fc_obs) {
#if defined(USE_SHMEM)
        if (sm_comm_rank == 0) {
#endif
            if (!enkf_fstatsonly) {
                for (e = 0; e < nmem; ++e) {
                    float* Se = das->S[e];

                    for (i = 0; i < nobs; ++i)
                        if (isnan(Se[i]))
                            obs->data[i].status = STATUS_BADFC;
                }
            }
#if defined(USE_SHMEM)
        }
        MPI_Win_fence(0, das->sm_comm_win_S);
#endif
        obs_calcstats(obs);
        if (rank == 0 && obs->nbadfc > 0)
            enkf_printf("    %d observations skipped because of bad forecast values\n", obs->nbadfc);
    }
#if defined(USE_SHMEM)
    if (sm_comm_rank == 0) {
#endif
        if (das->nstatic > 0) {
            double* ensmean_d = calloc(nobs, sizeof(double));
            double* ensmean_s = calloc(nobs, sizeof(double));
            int nmem_d = das->nmem_dynamic;
            double k_d = (nmem_d > 1) ? sqrt((double) (nmem - das->nstatic - 1) / (double) (nmem_d - 1)) : 0.0;
            int s;

            enkf_printf("  scaling:\n");
            enkf_printtime("  ");
            /*
             * calculate dynamic ensemble mean
             */
            if (nmem_d > 1) {
                for (e = 0; e < nmem_d; ++e) {
                    float* Se = das->S[e];

                    for (i = 0; i < nobs; ++i)
                        ensmean_d[i] += Se[i];
                }
                for (i = 0; i < nobs; ++i)
                    ensmean_d[i] /= (double) nmem_d;
                /*
                 * scale dynamic ensemble anomalies
                 */
                if (enkf_obstype == OBSTYPE_VALUE) {
                    for (e = 0; e < nmem_d; ++e) {
                        float* Se = das->S[e];

                        for (i = 0; i < nobs; ++i)
                            Se[i] = (Se[i] - ensmean_d[i]) * k_d + ensmean_d[i];
                    }
                } else if (enkf_obstype == OBSTYPE_INNOVATION) {
                    for (e = 0; e < nmem_d; ++e) {
                        float* Se = das->S[e];

                        for (i = 0; i < nobs; ++i)
                            Se[i] = (Se[i] - ensmean_d[i]) * k_d;
                    }
                } else
                    enkf_quit("programming error");
            } else {
                if (enkf_obstype == OBSTYPE_VALUE) {
                    float* S0 = das->S[0];

                    for (i = 0; i < nobs; ++i)
                        ensmean_d[i] = S0[i];
                } else if (enkf_obstype == OBSTYPE_INNOVATION)
                    memset(das->S[0], 0, nobs * sizeof(float));
                else
                    enkf_quit("programming error");
            }

            /*
             * in innovation mode the dynamic anomalies were centred above, so
             * the static ones must be centred too
             */
            if (enkf_obstype == OBSTYPE_INNOVATION)
                memset(ensmean_d, 0, nobs * sizeof(double));

            for (s = 0, e = nmem_d; s < das->nstatic; ++s) {
                int nmem_s = das->nmem_static[s];
                double k_s = sqrt(das->gamma[s] * (double) (nmem - das->nstatic - 1) / (double) (nmem_s - 1));
                int ee;

                /*
                 * calculate static ensemble mean
                 */
                memset(ensmean_s, 0, nobs * sizeof(double));
                for (ee = 0; ee < das->nmem_static[s]; ++ee, ++e) {
                    float* Se = das->S[e];

                    for (i = 0; i < nobs; ++i)
                        ensmean_s[i] += Se[i];
                }
                for (i = 0; i < nobs; ++i)
                    ensmean_s[i] /= (double) nmem_s;
                /*
                 * scale static ensemble anomalies and add dynamic ensemble mean
                 */
                e -= das->nmem_static[s];
                for (ee = 0; ee < das->nmem_static[s]; ++ee, ++e) {
                    float* Se = das->S[e];

                    for (i = 0; i < nobs; ++i)
                        Se[i] = (Se[i] - ensmean_s[i]) * k_s + ensmean_d[i];
                }
            }
            free(ensmean_d);
            free(ensmean_s);
        } else if (enkf_obstype == OBSTYPE_INNOVATION) {
            double* ensmean = calloc(nobs, sizeof(double));

            for (e = 0; e < nmem; ++e) {
                float* Se = das->S[e];

                for (i = 0; i < nobs; ++i)
                    ensmean[i] += Se[i];
            }
            for (i = 0; i < nobs; ++i)
                ensmean[i] /= (double) nmem;
            for (e = 0; e < nmem; ++e) {
                float* Se = das->S[e];

                for (i = 0; i < nobs; ++i)
                    Se[i] -= (float) ensmean[i];
            }
            free(ensmean);
        }
#if defined(USE_SHMEM)
    }
    MPI_Win_fence(0, das->sm_comm_win_S);
#endif

    /*
     * kd-trees grid.nodetreeXYZ are used for calculating forecast obs with
     * finite footprint; they are no longer needed and can be destroyed
     */
    for (i = 0; i < model_getngrid(das->m); ++i) {
        void* g = model_getgridbyid(das->m, i);
        kdtree* tree = grid_gettreeXYZ(g, 0);

        if (tree == NULL)
            continue;

        kd_printinfo(tree, "    ");
        enkf_printf("      (now destroying)\n");
        grid_destroytreeXYZ(g);
    }
}

/**
 */
void das_writeHE(dasystem* das)
{
    int ncid;
    int dimids[2];
    int varid;

    if (rank != 0)
        return;

    enkf_printf("  writing HE to \"%s\":", FNAME_HE);
    enkf_flush();
    ncw_create(FNAME_HE, NC_CLOBBER | NC_NOFILL | das->ncformat, &ncid);
    ncw_def_dim(ncid, "nmem", das->nmem, &dimids[0]);
    ncw_def_dim(ncid, "nobs", das->obs->nobs, &dimids[1]);
    ncw_def_var(ncid, "HE", NC_FLOAT, 2, dimids, &varid);
    if (das->nstatic > 0)
        ncw_put_att_int(ncid, NC_GLOBAL, "nmem_dynamic", 1, &das->nmem_dynamic);
    if (das->nccompression > 0)
        ncw_def_deflate(ncid, 0, 1, das->nccompression);
    ncw_enddef(ncid);

    ncw_put_var_float(ncid, varid, das->S[0]);
    ncw_close(ncid);
    enkf_printf("\n");
    enkf_flush();
}

/**
 */
void das_calcinnandspread(dasystem* das)
{
    observations* obs = das->obs;
    int nobs = obs->nobs;
    int nmem = das->nmem;
    int nmem_m1 = nmem - das->nstatic - 1;
    int e, o;

    if (nobs == 0)
        goto finish;

#if defined(USE_SHMEM)
    MPI_Barrier(MPI_COMM_WORLD);
#endif

    if (das->s_mode == S_MODE_HE_f) {
        if (das->s_f == NULL) {
            das->s_f = calloc(nobs, sizeof(double));
            assert(das->std_f == NULL);
            das->std_f = calloc(nobs, sizeof(double));
        } else {
            memset(das->s_f, 0, nobs * sizeof(double));
            memset(das->std_f, 0, nobs * sizeof(double));
        }

        /*
         * calculate ensemble mean observations 
         */
        for (e = 0; e < nmem; ++e) {
            float* Se = das->S[e];

            for (o = 0; o < nobs; ++o)
                das->s_f[o] += (double) Se[o];
        }
        for (o = 0; o < nobs; ++o)
            das->s_f[o] /= (double) nmem;

        /*
         * calculate ensemble spread and innovation 
         */
#if defined(USE_SHMEM)
        MPI_Barrier(sm_comm);   /* do not remove */
        if (sm_comm_rank == 0) {
#endif
            for (e = 0; e < nmem; ++e) {
                float* Se = das->S[e];

                for (o = 0; o < nobs; ++o)
                    Se[o] -= (float) das->s_f[o];
            }
#if defined(USE_SHMEM)
        }
        MPI_Win_fence(0, das->sm_comm_win_S);
#endif
        for (e = 0; e < nmem; ++e) {
            float* Se = das->S[e];

            for (o = 0; o < nobs; ++o)
                das->std_f[o] += (double) (Se[o] * Se[o]);
        }

        for (o = 0; o < nobs; ++o) {
            observation* m = &obs->data[o];

            if (m->status != STATUS_OK)
                continue;
            das->std_f[o] = sqrt(das->std_f[o] / (double) nmem_m1);
            das->s_f[o] = m->value - das->s_f[o];
            if (!isfinite(das->s_f[o]) || fabs(das->s_f[o]) > MAXOBSVAL) {
                enkf_flush();
                enkf_verbose = -1;      /* force printing regardless of rank */
                enkf_printf("\n  obs # %d: ", o);
                obs_printob(obs, o);
                enkf_quit("obs # %d: y - Hx_f = %.3g, no point to continue. There are either issues with MPI3 implementation or a programming error. With small and medium-size systems - try compiling without -DUSE_SHMEM flag", o, das->s_f[o]);
            }
        }

        das->s_mode = S_MODE_HA_f;
    } else if (das->s_mode == S_MODE_HE_a) {
        if (das->s_a == NULL) {
            das->s_a = calloc(nobs, sizeof(double));
            assert(das->std_a == NULL);
            das->std_a = calloc(nobs, sizeof(double));
        } else {
            memset(das->s_a, 0, nobs * sizeof(double));
            memset(das->std_a, 0, nobs * sizeof(double));
        }

        /*
         * calculate ensemble mean observations 
         */
        for (e = 0; e < nmem; ++e) {
            float* Se = das->S[e];

            for (o = 0; o < nobs; ++o)
                das->s_a[o] += (double) Se[o];
        }
        for (o = 0; o < nobs; ++o)
            das->s_a[o] /= (double) nmem;

        /*
         * calculate ensemble spread and innovation 
         */
#if defined(USE_SHMEM)
        MPI_Barrier(sm_comm);   /* do not remove */
        if (sm_comm_rank == 0) {
#endif
            for (e = 0; e < nmem; ++e) {
                float* Se = das->S[e];

                for (o = 0; o < nobs; ++o)
                    Se[o] -= (float) das->s_a[o];
            }
#if defined(USE_SHMEM)
        }
        MPI_Win_fence(0, das->sm_comm_win_S);
#endif
        for (e = 0; e < nmem; ++e) {
            float* Se = das->S[e];

            for (o = 0; o < nobs; ++o)
                das->std_a[o] += (double) (Se[o] * Se[o]);
        }

        for (o = 0; o < nobs; ++o) {
            observation* m = &obs->data[o];

            if (m->status != STATUS_OK)
                continue;
            das->std_a[o] = sqrt(das->std_a[o] / (double) nmem_m1);
            das->s_a[o] = m->value - das->s_a[o];
            if ((!isfinite(das->s_a[o]) || fabs(das->s_a[o]) > MAXOBSVAL)) {
                enkf_flush();
                enkf_verbose = -1;      /* force printing regardless of rank */
                enkf_printf("\n  obs # %d: ", o);
                obs_printob(obs, o);
                enkf_quit("obs # %d: y - Hx_a = %.3g, no point to continue. There are either issues with MPI3 implementation or a programming error. With small and medium-size systems - try compiling without -DUSE_SHMEM flag", o, das->s_a[o]);
            }
        }

        das->s_mode = S_MODE_HA_a;
    } else
        enkf_quit("programming error");

  finish:
    if (das->s_mode == S_MODE_HE_f)
        das->s_mode = S_MODE_HA_f;
    else if (das->s_mode == S_MODE_HE_a)
        das->s_mode = S_MODE_HA_a;
}

/** Write forecast observations and forecast ensemble spread to the observation
 ** file.
 */
void das_writeforecastobs(dasystem* das, char fname[])
{
    int ncid;
    int dimid_nobs[1];
    size_t nobs;
    int varid_Hx, varid_spread;
    double* Hx;
    int o;

    if (das->obs->nobs == 0)
        return;
    if (rank != 0)
        return;

    assert(das->s_mode == S_MODE_HA_f);

    ncw_open(fname, NC_WRITE, &ncid);
    if (ncw_var_exists(ncid, "Hx_f")) {
        enkf_printf("    Hx_f already added to \"%s\" (skipping)\n", fname);
        goto finish;
    }

    ncw_inq_dimid(ncid, "nobs", dimid_nobs);
    ncw_inq_dimlen(ncid, dimid_nobs[0], &nobs);
    assert(nobs == das->obs->nobs);
    ncw_redef(ncid);
    ncw_def_var(ncid, "Hx_f", NC_FLOAT, 1, dimid_nobs, &varid_Hx);
    ncw_put_att_text(ncid, varid_Hx, "long_name", "forecast observation (forecast observation ensemble mean)");
    if (!(das->mode == MODE_ENOI && enkf_fstatsonly)) {
        ncw_def_var(ncid, "std_f", NC_FLOAT, 1, dimid_nobs, &varid_spread);
        ncw_put_att_text(ncid, varid_spread, "long_name", "standard deviation of the forecast observation ensemble");
    }
    ncw_enddef(ncid);

    Hx = calloc(nobs, sizeof(double));
    for (o = 0; o < (int) nobs; ++o)
        Hx[o] = das->obs->data[o].value - das->s_f[o];

    ncw_put_var_double(ncid, varid_Hx, Hx);
    if (!(das->mode == MODE_ENOI && enkf_fstatsonly))
        ncw_put_var_double(ncid, varid_spread, das->std_f);

    free(Hx);

  finish:
    ncw_close(ncid);
}

/** Modifies observation error so that the increment for this observation would
 ** not exceed KFACTOR * <ensemble spread> (all in observation space) after
 ** assimilating this observation only. This can be viewed as an adaptive QC.
 ** More details in Sakov and Sandery (2017) 
 ** https://www.tandfonline.com/doi/abs/10.1080/16000870.2017.1318031.
 */
void das_moderateobs(dasystem* das)
{
    observations* obs = das->obs;
    double kfactor = das->kfactor;
    double* estd_new;
    int i;

    if (obs->nobs == 0)
        return;
    if (!isfinite(kfactor))
        return;

    assert(das->s_mode == S_MODE_HA_f);

    estd_new = malloc(obs->nobs * sizeof(double));

    for (i = 0; i < obs->nobs; ++i) {
        observation* o = &obs->data[i];
        double svar = das->std_f[i] * das->std_f[i];
        double ovar = o->estd * o->estd;
        double inn = das->s_f[i];

        if (o->status != STATUS_OK) {
            estd_new[i] = o->estd;
            continue;
        }

        estd_new[i] = sqrt(sqrt((svar + ovar) * (svar + ovar) + svar * inn * inn / kfactor / kfactor) - svar);
        if (svar > 0.0 && estd_new[i] * estd_new[i] / ovar > 2.0) {
            obs->nmodified++;
            obs->obstypes[o->type].nmodified++;
        }
    }

#if defined(USE_SHMEM)
    if (sm_comm_rank == 0) {
#endif
        for (i = 0; i < obs->nobs; ++i)
            obs->data[i].estd = estd_new[i];
#if defined(USE_SHMEM)
    }
    MPI_Win_sync(das->obs->sm_comm_win_data);
    MPI_Barrier(sm_comm);
    MPI_Win_sync(das->obs->sm_comm_win_data);
#endif

    enkf_printf("    observations substantially modified:\n");
    for (i = 0; i < obs->nobstypes; ++i)
        enkf_printf("      %s    %7d (%.1f%%)\n", obs->obstypes[i].name, obs->obstypes[i].nmodified, (obs->obstypes[i].nobs > 0) ? 100.0 * (double) obs->obstypes[i].nmodified / (double) obs->obstypes[i].nobs : 0.0);
    enkf_printf("      total  %7d (%.1f%%)\n", obs->nmodified, 100.0 * (double) obs->nmodified / (double) obs->nobs);

    free(estd_new);
}

/** Replaces observation errors in the observation file with the modified
 * values. The original values are stored as "estd_orig".
 */
void das_writemoderatedobs(dasystem* das, char fname[])
{
    int ncid;
    int dimid_nobs[1];
    size_t nobs;
    int varid_estd, varid_estdorig;
    double* estd;
    int i;
    double da_time = NAN;

    if (rank != 0)
        return;

    ncw_open(fname, NC_WRITE, &ncid);
    ncw_inq_dimid(ncid, "nobs", dimid_nobs);
    ncw_inq_dimlen(ncid, dimid_nobs[0], &nobs);
    if (!ncw_var_exists(ncid, "estd_orig")) {
        ncw_get_att_double(ncid, NC_GLOBAL, "DA_DAY", &da_time);
        if (!enkf_noobsdatecheck && (isnan(da_time) || fabs(das->obs->da_time - da_time) > 1e-6))
            enkf_quit("\"observations.nc\" from a different cycle");

        ncw_redef(ncid);
        ncw_rename_var(ncid, "estd", "estd_orig");
        ncw_inq_varid(ncid, "estd_orig", &varid_estdorig);
        ncw_del_att(ncid, varid_estdorig, "long_name");
        ncw_put_att_text(ncid, varid_estdorig, "long_name", "standard deviation of observation error after superobing (before applying KF-QC)");
        ncw_def_var(ncid, "estd", NC_FLOAT, 1, dimid_nobs, &varid_estd);
        ncw_put_att_text(ncid, varid_estd, "long_name", "standard deviation of observation error used in DA");
        ncw_enddef(ncid);
    } else
        ncw_inq_varid(ncid, "estd", &varid_estd);

    estd = malloc(nobs * sizeof(double));
    for (i = 0; i < (int) nobs; ++i)
        estd[i] = das->obs->data[i].estd;
    ncw_put_var_double(ncid, varid_estd, estd);
    free(estd);

    ncw_close(ncid);
}

/** "Standardises" HA and (y - Hx) arrays according to Eqs. (5) and (6)
 ** of Sakov et al (2010)
 ** https://www.tandfonline.com/doi/pdf/10.1111/j.1600-0870.2009.00417.x.
 */
void das_standardise(dasystem* das)
{
    observations* obs = das->obs;
    double mult;
    int e, i;

    if (das->s_mode == S_MODE_S_f || das->s_mode == S_MODE_S_a)
        return;

    if (obs->nobs == 0)
        goto finish;

    mult = sqrt((double) (das->nmem - das->nstatic - 1));

#if defined(USE_SHMEM)
    if (sm_comm_rank == 0)
#endif
        for (i = 0; i < obs->nobs; ++i) {
            observation* o = &obs->data[i];
            float k = (float) (1.0 / (o->estd * sqrt(obs->obstypes[o->type].rfactor) * mult));

            for (e = 0; e < das->nmem; ++e)
                das->S[e][i] *= k;
        }
#if defined(USE_SHMEM)
    MPI_Win_fence(0, das->sm_comm_win_S);
    if (das->St != NULL) {
        if (sm_comm_rank == 0)
            for (e = 0; e < das->nmem; ++e) {
                float* Se = das->S[e];

                for (i = 0; i < obs->nobs; ++i)
                    das->St[i][e] = Se[i];
            }
        MPI_Win_fence(0, das->sm_comm_win_St);
    }
#endif
    if (das->s_f != NULL) {
        for (i = 0; i < obs->nobs; ++i) {
            observation* o = &obs->data[i];

            das->s_f[i] /= o->estd * sqrt(obs->obstypes[o->type].rfactor) * mult;
        }
    }
    if (das->s_a != NULL) {
        for (i = 0; i < obs->nobs; ++i) {
            observation* o = &obs->data[i];

            das->s_a[i] /= o->estd * sqrt(obs->obstypes[o->type].rfactor) * mult;
        }
    }

  finish:
    if (das->s_mode == S_MODE_HA_f)
        das->s_mode = S_MODE_S_f;
    else if (das->s_mode == S_MODE_HA_a)
        das->s_mode = S_MODE_S_a;
    else
        enkf_quit("programming error");
}

/**
 */
void das_destandardise(dasystem* das)
{
    observations* obs = das->obs;
    double mult;
    int e, i;

    if (das->s_mode == S_MODE_HA_f || das->s_mode == S_MODE_HA_a)
        return;

    if (obs->nobs == 0)
        goto finish;

    mult = sqrt((double) (das->nmem - das->nstatic - 1));

#if defined(USE_SHMEM)
    if (sm_comm_rank == 0)
#endif
        for (e = 0; e < das->nmem; ++e) {
            float* Se = das->S[e];

            for (i = 0; i < obs->nobs; ++i) {
                observation* o = &obs->data[i];

                Se[i] *= o->estd * sqrt(obs->obstypes[o->type].rfactor) * mult;
            }
        }
#if defined(USE_SHMEM)
    MPI_Win_fence(0, das->sm_comm_win_S);
#endif
    if (das->s_f != NULL) {
        for (i = 0; i < obs->nobs; ++i) {
            observation* o = &obs->data[i];

            das->s_f[i] *= o->estd * sqrt(obs->obstypes[o->type].rfactor) * mult;
        }
    }
    if (das->s_a != NULL) {
        for (i = 0; i < obs->nobs; ++i) {
            observation* o = &obs->data[i];

            das->s_a[i] *= o->estd * sqrt(obs->obstypes[o->type].rfactor) * mult;
        }
    }

  finish:
    if (das->s_mode == S_MODE_S_f)
        das->s_mode = S_MODE_HA_f;
    else if (das->s_mode == S_MODE_S_a)
        das->s_mode = S_MODE_HA_a;
    else
        enkf_quit("programming error");

}

/** Computes a monotonic integer sort key for observation `o` matching
 ** cmp_obs_byij(): ordered by (gridid, j, i) on structured grids and
 ** (gridid, vertex_id) on unstructured grids.
 */
static size_t obs_ijkey(const observation* o, dasystem* das, const size_t grid_offsets[], const int grid_ni[], const int grid_nj[])
{
    int gid = das->obs->obstypes[o->type].gridid;
    size_t idx;

    if (grid_nj[gid] > 0) {
        int j = (int) floor(o->fij[1] + 0.5);
        int i = (int) floor(o->fij[0] + 0.5);

        if (j < 0)
            j = 0;
        else if (j > grid_nj[gid])
            j = grid_nj[gid];
        if (i < 0)
            i = 0;
        else if (i > grid_ni[gid])
            i = grid_ni[gid];
        idx = (size_t) (grid_ni[gid] + 1) * j + i;
    } else {
        double ii0, ii1, ii2;
        double ff0 = modf(o->fij[0], &ii0);
        double ff1 = modf(o->fij[1], &ii1);
        double ff2 = modf(o->fij[2], &ii2);
        int v;

        if (ff0 > ff1)
            v = (ff0 > ff2) ? (int) ii0 : (int) ii2;
        else
            v = (ff1 > ff2) ? (int) ii1 : (int) ii2;
        if (v < 0)
            v = 0;
        else if (v > grid_ni[gid])
            v = grid_ni[gid];
        idx = (size_t) v;
    }

    return grid_offsets[gid] + idx;
}

/** Sorts obs->data in O(N) time using counting sort on (gridid, j, i).
 */
static void sort_obsdata_countingsort(dasystem* das)
{
    observations* obs = das->obs;
    size_t nobs = obs->nobs;
    int ngrid = model_getngrid(das->m);
    size_t* grid_offsets = malloc((ngrid + 1) * sizeof(size_t));
    int* grid_ni = malloc(ngrid * sizeof(int));
    int* grid_nj = malloc(ngrid * sizeof(int));
    size_t nkeys = 0;
    int gid;

    for (gid = 0; gid < ngrid; ++gid) {
        void* g = model_getgridbyid(das->m, gid);
        int ni, nj;

        grid_getsize(g, &ni, &nj, NULL);
        grid_offsets[gid] = nkeys;
        if (grid_isstructured(g)) {
            grid_ni[gid] = ni;
            grid_nj[gid] = nj;
            nkeys += (size_t) (nj + 1) * (size_t) (ni + 1);
        } else {
            grid_ni[gid] = ni;
            grid_nj[gid] = 0;
            nkeys += (size_t) (ni + 1);
        }
    }
    grid_offsets[ngrid] = nkeys;

    {
        uint32_t* counts = calloc(nkeys, sizeof(uint32_t));
        uint32_t* keys = malloc(nobs * sizeof(uint32_t));
        observation* sorted = malloc(nobs * sizeof(observation));
        size_t o, total;

        if (counts == NULL || keys == NULL || sorted == NULL)
            enkf_quit("sort_obsdata_countingsort(): could not allocate memory");

        /*
         * Pass 1: compute keys and count bucket frequencies
         */
        for (o = 0; o < nobs; ++o) {
            uint32_t k = (uint32_t) obs_ijkey(&obs->data[o], das, grid_offsets, grid_ni, grid_nj);

            keys[o] = k;
            counts[k]++;
        }

        /*
         * Pass 2: prefix sum to turn counts into starting offsets 
         */
        total = 0;
        for (o = 0; o < nkeys; ++o) {
            uint32_t c = counts[o];

            counts[o] = (uint32_t) total;
            total += c;
        }
        assert(total == nobs);

        /*
         * Pass 3: stable scatter into sorted buffer
         */
        for (o = 0; o < nobs; ++o) {
            uint32_t dst = counts[keys[o]]++;

            sorted[dst] = obs->data[o];
        }

        memcpy(obs->data, sorted, nobs * sizeof(observation));

        free(sorted);
        free(keys);
        free(counts);
    }

    free(grid_nj);
    free(grid_ni);
    free(grid_offsets);
}

/** Sorts all observations by j,i so that they can be processed in a single
 * cycle over horizontal grid cells.
 */
static void das_sortobs_byij(dasystem* das)
{
    observations* obs = das->obs;
    int o, e;

    if (das->sort_mode == OBS_SORTMODE_IJ)
        return;
    if (obs->nobs == 0)
        return;

    enkf_printf("    sorting obs by ij:\n");
#if defined(USE_SHMEM)
    if (sm_comm_rank == 0)
#endif
        sort_obsdata_countingsort(das);
#if defined(USE_SHMEM)
    if (das->obs->sm_comm_win_data != MPI_WIN_NULL)
        MPI_Win_fence(0, das->obs->sm_comm_win_data);
#endif

    if (das->s_f != NULL) {
        double* s = calloc(obs->nobs, sizeof(double));

        for (o = 0; o < obs->nobs; ++o)
            s[o] = das->s_f[obs->data[o].id];
        memcpy(das->s_f, s, obs->nobs * sizeof(double));

        for (o = 0; o < obs->nobs; ++o)
            s[o] = das->std_f[obs->data[o].id];
        memcpy(das->std_f, s, obs->nobs * sizeof(double));

        free(s);
    }

    if (das->s_a != NULL) {
        double* s = calloc(obs->nobs, sizeof(double));

        for (o = 0; o < obs->nobs; ++o)
            s[o] = das->s_a[obs->data[o].id];
        memcpy(das->s_a, s, obs->nobs * sizeof(double));

        for (o = 0; o < obs->nobs; ++o)
            s[o] = das->std_a[obs->data[o].id];
        memcpy(das->std_a, s, obs->nobs * sizeof(double));

        free(s);
    }
#if defined(USE_SHMEM)
    if (sm_comm_rank == 0)
#endif
    {
        float* S = calloc(obs->nobs, sizeof(float));

        for (e = 0; e < das->nmem; ++e) {
            float* Se = das->S[e];

            for (o = 0; o < obs->nobs; ++o)
                S[o] = Se[obs->data[o].id];
            memcpy(Se, S, obs->nobs * sizeof(float));
        }
        free(S);
    }
#if defined(USE_SHMEM)
    MPI_Win_fence(0, das->sm_comm_win_S);
#endif

    das->sort_mode = OBS_SORTMODE_IJ;
}

/**
 */
static void das_changeSmode(dasystem* das, int mode_from, int mode_to)
{
    assert(das->s_mode == mode_from);

    if (das->obs->nobs == 0)
        goto finish;

    if (mode_from == S_MODE_HA_f && mode_to == S_MODE_HE_f) {
        observations* obs = das->obs;
        int e, o;

#if defined(USE_SHMEM)
        if (sm_comm_rank == 0)
#endif
            for (e = 0; e < das->nmem; ++e) {
                float* Se = das->S[e];

                for (o = 0; o < obs->nobs; ++o)
                    /*
                     * das->s_f is innovation = obs - forecast; hence
                     * forecast = obs - innovation 
                     */
                    Se[o] += obs->data[o].value - das->s_f[o];
            }
#if defined(USE_SHMEM)
        MPI_Win_fence(0, das->sm_comm_win_S);
#endif
    } else
        enkf_quit("das_changesmode(): transition from mode %d to mode %d is not handled yet\n", mode_from, mode_to);

  finish:
    das->s_mode = mode_to;
}

/** Rolls back sorting of ensemble observations S by i,j, so that S is again
 * consistent with other variables.
 */
static void das_sortobs_byid(dasystem* das)
{
    observations* obs = das->obs;
    int o, e;

    if (das->sort_mode == OBS_SORTMODE_ID)
        return;

    if (das->s_f != NULL) {
        double* s = calloc(obs->nobs, sizeof(double));

        for (o = 0; o < obs->nobs; ++o)
            s[obs->data[o].id] = das->s_f[o];
        memcpy(das->s_f, s, obs->nobs * sizeof(double));

        for (o = 0; o < obs->nobs; ++o)
            s[obs->data[o].id] = das->std_f[o];
        memcpy(das->std_f, s, obs->nobs * sizeof(double));

        free(s);
    }

    if (das->s_a != NULL) {
        double* s = calloc(obs->nobs, sizeof(double));

        for (o = 0; o < obs->nobs; ++o)
            s[obs->data[o].id] = das->s_a[o];
        memcpy(das->s_a, s, obs->nobs * sizeof(double));

        for (o = 0; o < obs->nobs; ++o)
            s[obs->data[o].id] = das->std_a[o];
        memcpy(das->std_a, s, obs->nobs * sizeof(double));

        free(s);
    }
#if defined(USE_SHMEM)
    if (sm_comm_rank == 0)
#endif
    {
        float* S = calloc(obs->nobs, sizeof(float));

        for (e = 0; e < das->nmem; ++e) {
            float* Se = das->S[e];

            for (o = 0; o < obs->nobs; ++o)
                S[obs->data[o].id] = Se[o];
            memcpy(Se, S, obs->nobs * sizeof(float));
        }
        free(S);
    }
#if defined(USE_SHMEM)
    MPI_Win_fence(0, das->sm_comm_win_S);
#endif

    /*
     * order obs back by id
     */
#if defined(USE_SHMEM)
    if (sm_comm_rank == 0)
#endif
        obs_inorder(obs);
#if defined(USE_SHMEM)
    if (das->obs->sm_comm_win_data != MPI_WIN_NULL)
        MPI_Win_fence(0, das->obs->sm_comm_win_data);
#endif

    das->sort_mode = OBS_SORTMODE_ID;
}

#if defined(USE_SHMEM) && ! HEUPDATE_ONFIRSTSMCOMM
/**
 */
static void gather_St(dasystem* das)
{
    int nmem = das->nmem;
    MPI_Datatype mpitype_vec_nmem;
    int ierror;
    int* recvcounts = calloc(nprocesses, sizeof(int));
    int* displs = calloc(nprocesses, sizeof(int));
    int i, ii;

    ierror = MPI_Type_contiguous(nmem, MPI_FLOAT, &mpitype_vec_nmem);
    assert(ierror == MPI_SUCCESS);
    ierror = MPI_Type_commit(&mpitype_vec_nmem);
    assert(ierror == MPI_SUCCESS);

    MPI_Barrier(MPI_COMM_WORLD);
    if (node_comm_rank >= 0 && node_comm_size > 1) {
        for (i = 0, ii = -1; i < nprocesses; ++i) {
            if (node_comm_ranks[i] >= 0) {
                ii = node_comm_ranks[i];
                displs[ii] = first_iteration[i];
            }
            assert(ii >= 0);
            recvcounts[ii] += number_of_iterations[i];
        }
        ierror = MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL, das->St[0], recvcounts, displs, mpitype_vec_nmem, node_comm);
        assert(ierror == MPI_SUCCESS);
    }
    ierror = MPI_Type_free(&mpitype_vec_nmem);
    assert(ierror == MPI_SUCCESS);
    MPI_Barrier(MPI_COMM_WORLD);

    free(displs);
    free(recvcounts);
}
#endif

/** Gets the (rounded) grid row of an observation.
 */
static int getobsrow(observation* o, int mnj)
{
    int j = (int) (o->fij[1] + 0.5);

    return (j < mnj) ? j : mnj - 1;
}

/**
 */
static void update_HE_structured(dasystem* das, int gid, int* oid)
{
    void* g = model_getgridbyid(das->m, gid);
    int periodic_i = grid_isperiodic_i(g);
    int stride = grid_getstride(g);

    int nmem = das->nmem;
    int nmem_dynamic = das->nmem_dynamic;
    observations* obs = das->obs;

    char fname[MAXSTRLEN];
    int ncid;
    int varid_T, varid_w;
    size_t dimlens[4];
    size_t start[4], count[4];
    float*** Tj = NULL;
    float*** Tjj = NULL;
    float*** Tjj1 = NULL;
    float*** Tjj2 = NULL;
    float** wj = NULL;
    float** wjj = NULL;
    float** wjj1 = NULL;
    float** wjj2 = NULL;

    float* HEo_f;
    float* HEo_a;

    int ni, nj, mni, mnj;
    int ii, jj, i, j;
    int stepj, stepi;
    int e;

    if (gid != obs->obstypes[obs->data[*oid].type].gridid)
        return;
    if (!grid_isstructured(g))
        enkf_quit("programming error");

#if !defined(USE_SHMEM)
    HEo_f = malloc(nmem * sizeof(float));
#endif
    HEo_a = malloc(nmem * sizeof(float));

    das_getfname_transforms(das, gid, fname);
    ncw_open(fname, NC_NOWRITE, &ncid);
    ncw_inq_varid(ncid, "w", &varid_w);
    if (nmem_dynamic > 1) {
        ncw_inq_varid(ncid, "T", &varid_T);
        ncw_inq_vardims(ncid, varid_T, 4, NULL, dimlens);
        assert(dimlens[2] == nmem_dynamic);
        assert(dimlens[3] == nmem);
    } else
        ncw_inq_vardims(ncid, varid_w, 3, NULL, dimlens);
    nj = dimlens[0];
    ni = dimlens[1];

    grid_getsize(g, &mni, &mnj, NULL);

    start[0] = 0;
    start[1] = 0;
    start[2] = 0;
    start[3] = 0;
    count[0] = 1;
    count[1] = ni;
    count[2] = nmem_dynamic;
    count[3] = nmem;
    if (nmem_dynamic > 1)
        Tj = alloc3d(mni, nmem_dynamic, nmem, sizeof(float));
    wj = alloc2d(mni, nmem, sizeof(float));
    if (stride > 1) {
        if (nmem_dynamic > 1) {
            Tjj = alloc3d(ni, nmem_dynamic, nmem, sizeof(float));
            Tjj1 = alloc3d(ni, nmem_dynamic, nmem, sizeof(float));
            Tjj2 = alloc3d(ni, nmem_dynamic, nmem, sizeof(float));
            ncw_get_vara_float(ncid, varid_T, start, count, Tjj2[0][0]);
        }
        wjj = alloc2d(ni, nmem, sizeof(float));
        wjj1 = alloc2d(ni, nmem, sizeof(float));
        wjj2 = alloc2d(ni, nmem, sizeof(float));
        count[2] = nmem;
        ncw_get_vara_float(ncid, varid_w, start, count, wjj2[0]);
    }

    /*
     * To update ensemble observations we use the transform for the grid node
     * closest to it. That transform is calculated by linear interpolation of
     * the transforms on the strided grid. We cycle by i and j, get the
     * transforms by linear interpolation, and update observations
     * associated with the current node.
     */
    /*
     * jj, ii are the indices of the subsampled grid; i, j are the indices
     * of the model grid 
     */
    for (jj = 0, j = 0; jj < nj; ++jj) {
        for (stepj = 0; stepj < stride && j < mnj; ++stepj, ++j) {

            /*
             * stop if there are no more observations for this CPU and grid
             */
            if (*oid > my_last_iteration || obs->obstypes[obs->data[*oid].type].gridid != gid)
                goto finish;

            if (getobsrow(&obs->data[*oid], mnj) / stride > jj + 1)
                continue;

            if (stride == 1) {
                /*
                 * no interpolation necessary; simply read the ETMs for the
                 * j-th row from disk 
                 */
                start[0] = j;
                if (nmem_dynamic > 1) {
                    count[2] = nmem_dynamic;
                    ncw_get_vara_float(ncid, varid_T, start, count, Tj[0][0]);
                }
                count[2] = nmem;
                ncw_get_vara_float(ncid, varid_w, start, count, wj[0]);
            } else {
                /*
                 * the following code interpolates the ETM back to the
                 * original grid, first by j, and then by i 
                 */
                if (stepj == 0) {
                    if (nmem_dynamic > 1) {
                        memcpy(Tjj[0][0], Tjj2[0][0], ni * nmem_dynamic * nmem * sizeof(float));
                        memcpy(Tjj1[0][0], Tjj2[0][0], ni * nmem_dynamic * nmem * sizeof(float));
                    }
                    memcpy(wjj[0], wjj2[0], ni * nmem * sizeof(float));
                    memcpy(wjj1[0], wjj2[0], ni * nmem * sizeof(float));
                    if (jj < nj - 1) {
                        start[0] = (jj + 1) % nj;
                        if (nmem_dynamic > 1) {
                            count[2] = nmem_dynamic;
                            ncw_get_vara_float(ncid, varid_T, start, count, Tjj2[0][0]);
                        }
                        count[2] = nmem;
                        ncw_get_vara_float(ncid, varid_w, start, count, wjj2[0]);
                    }
                } else {
                    float weight2 = (float) stepj / stride;
                    float weight1 = (float) 1.0 - weight2;

                    for (ii = 0; ii < ni; ++ii) {
                        float* wjjii = wjj[ii];
                        float* wjj1ii = wjj1[ii];
                        float* wjj2ii = wjj2[ii];

                        for (e = 0; e < nmem; ++e)
                            wjjii[e] = wjj1ii[e] * weight1 + wjj2ii[e] * weight2;

                        if (nmem_dynamic > 1) {
                            float* Tjjii = Tjj[ii][0];
                            float* Tjj1ii = Tjj1[ii][0];
                            float* Tjj2ii = Tjj2[ii][0];

                            for (e = 0; e < nmem_dynamic * nmem; ++e)
                                Tjjii[e] = Tjj1ii[e] * weight1 + Tjj2ii[e] * weight2;
                        }
                    }
                }

                for (ii = 0, i = 0; ii < ni; ++ii) {
                    for (stepi = 0; stepi < stride && i < mni; ++stepi, ++i) {
                        if (stepi == 0) {
                            if (nmem_dynamic > 1)
                                memcpy(Tj[i][0], Tjj[ii][0], nmem_dynamic * nmem * sizeof(float));
                            memcpy(wj[i], wjj[ii], nmem * sizeof(float));
                        } else {
                            /*
                             * (with periodic grid the last segment wraps
                             * around and can be shorter than stride)
                             */
                            int seglen = (ii < ni - 1 || !periodic_i) ? stride : mni - ii * stride;
                            float weight2 = (float) stepi / (float) seglen;
                            float weight1 = (float) 1.0 - weight2;
                            float* wjjii1 = wjj[ii];
                            float* wji = wj[i];
                            float* wjjii2;

                            if (ii < ni - 1)
                                wjjii2 = wjj[ii + 1];
                            else
                                wjjii2 = wjj[(periodic_i) ? (ii + 1) % ni : ii];

                            for (e = 0; e < nmem; ++e)
                                wji[e] = wjjii1[e] * weight1 + wjjii2[e] * weight2;

                            if (nmem_dynamic > 1) {
                                float* Tjjii1 = Tjj[ii][0];
                                float* Tji = Tj[i][0];
                                float* Tjjii2;

                                if (ii < ni - 1)
                                    Tjjii2 = Tjj[ii + 1][0];
                                else
                                    Tjjii2 = Tjj[(periodic_i) ? (ii + 1) % ni : ii][0];
                                for (e = 0; e < nmem_dynamic * nmem; ++e)
                                    Tji[e] = Tjjii1[e] * weight1 + Tjjii2[e] * weight2;
                            }
                        }
                    }
                }
            }                   /* stride != 1 */

            /*
             * (at this stage Tj should contain the array of mni T matrices
             * for the j-th row of the grid, and wj should contain the
             * array of mni vectors for the j-th row of the grid)
             */

            if (*oid > my_last_iteration)
                break;

            for (; *oid <= my_last_iteration && obs->obstypes[obs->data[*oid].type].gridid == gid && getobsrow(&obs->data[*oid], mnj) == j; ++(*oid)) {
                float inflation0 = NAN;
                double inf_ratio = NAN;
                float inflation = NAN;
                double v1_f, v1_a;

                if (obs->data[*oid].status != STATUS_OK)
                    continue;

                if (nmem_dynamic > 1)
                    model_getvarinflation(das->m, obs->obstypes[obs->data[*oid].type].vid, &inflation0, &inf_ratio);

                i = (int) (obs->data[*oid].fij[0] + 0.5);
                if (i == mni)
                    i--;
#if defined(USE_SHMEM)
                HEo_f = das->St[*oid];
#else
                for (e = 0; e < nmem; ++e)
                    HEo_f[e] = das->S[e][*oid];
#endif

                /*
                 * HE^a(o, :) = HE^f(o, :) * X5
                 *            = Hx^f(o) * 1^T + HA^f(o, :) * (w * 1^T + T)
                 */

                /*
                 * Hx^f
                 */
                for (e = 0, v1_f = 0.0; e < nmem_dynamic; ++e)
                    v1_f += HEo_f[e];
                v1_f /= (double) nmem_dynamic;

                /*
                 * HA^f = HE^f - Hx^f * 1^T
                 */
                for (e = 0; e < nmem; ++e)
                    HEo_f[e] -= v1_f;
                /*
                 * HA^a = HA^f * T
                 */
                if (nmem_dynamic > 1) {
                    char do_T = 'T';
                    float alpha = 1.0f;
                    float beta = 0.0f;
                    int inc = 1;

                    sgemv_(&do_T, &nmem, &nmem_dynamic, &alpha, Tj[i][0], &nmem, HEo_f, &inc, &beta, HEo_a, &inc);
                } else
                    memset(HEo_a, 0, nmem * sizeof(float));
                /*
                 * dHx = dHx^a - dHx^f
                 */
                for (e = 0, v1_a = 0.0; e < nmem; ++e)
                    v1_a += HEo_f[e] * wj[i][e];
                /*
                 * Hx^a = Hx^f + dHx
                 */
                v1_a += v1_f;
                /*
                 * HE^a = HA^a + x^a * 1^T
                 */
                for (e = 0; e < nmem_dynamic; ++e)
                    HEo_a[e] += v1_a;

                /*
                 * HE^f = HA^f + Hx^f * 1^T
                 */
                for (e = 0; e < nmem; ++e)
                    HEo_f[e] += v1_f;

                /*
                 * inflating
                 */
                if (nmem_dynamic > 1) {
                    if (!isnan(inf_ratio)) {
                        double v2_f = 0.0;
                        double v2_a = 0.0;
                        double var_a, var_f;

                        for (e = 0; e < nmem_dynamic; ++e) {
                            double ve = (double) HEo_f[e];

                            v2_f += ve * ve;
                        }
                        var_f = v2_f / (double) nmem_dynamic - v1_f * v1_f;

                        for (e = 0; e < nmem_dynamic; ++e) {
                            double ve = (double) HEo_a[e];

                            v2_a += ve * ve;
                        }
                        var_a = v2_a / (double) nmem_dynamic - v1_a * v1_a;

                        if (var_a > 0.0) {
                            /*
                             * (Normal case.) Limit inflation by inf_ratio of
                             * the magnitude of spread reduction.
                             */
                            inflation = (float) (sqrt(var_f / var_a) * inf_ratio + 1.0 - inf_ratio);
                            if (inflation >= inflation0)
                                inflation = inflation0;
                        }
                    } else
                        inflation = inflation0;

                    if (fabsf(inflation - 1.0f) > EPSF)
                        for (e = 0; e < nmem_dynamic; ++e)
                            HEo_a[e] = (HEo_a[e] - (float) v1_a) * inflation + v1_a;
                }
#if defined(USE_SHMEM)
                for (e = 0; e < nmem_dynamic; ++e)
                    das->St[*oid][e] = HEo_a[e];
                for (e = nmem_dynamic; e < nmem; ++e)
                    das->St[*oid][e] += v1_a - v1_f;
#else
                for (e = 0; e < nmem_dynamic; ++e)
                    das->S[e][*oid] = HEo_a[e];
                for (e = nmem_dynamic; e < nmem; ++e)
                    das->S[e][*oid] += v1_a - v1_f;
#endif
            }
        }                       /* for stepj */
    }                           /* for jj */

  finish:
    ncw_close(ncid);

    free(wj);
    if (stride > 1) {
        free(wjj);
        free(wjj1);
        free(wjj2);
    }
    if (nmem_dynamic > 1) {
        free(Tj);
        if (stride > 1) {
            free(Tjj);
            free(Tjj1);
            free(Tjj2);
        }
    }
    free(HEo_a);
#if !defined(USE_SHMEM)
    free(HEo_f);
#endif
}

/**
 */
static void update_HE_unstructured(dasystem* das, int gid, int* oid)
{
    observations* obs = das->obs;
    int nmem = das->nmem;
    int nmem_dynamic = das->nmem_dynamic;
    char fname[MAXSTRLEN];
    int ncid;
    int varid_T, varid_w;
    float** T = NULL;
    float* w = NULL;
    float* HEo_f = NULL;
    float* HEo_a = NULL;
    int j_prev;

    if (gid != obs->obstypes[obs->data[*oid].type].gridid)
        return;

#if !defined(USE_SHMEM)
    HEo_f = malloc(nmem * sizeof(float));
#endif
    HEo_a = malloc(nmem * sizeof(float));

    das_getfname_transforms(das, gid, fname);
    ncw_open(fname, NC_NOWRITE, &ncid);
    if (nmem_dynamic > 1)
        ncw_inq_varid(ncid, "T", &varid_T);
    ncw_inq_varid(ncid, "w", &varid_w);

    if (nmem_dynamic > 1)
        T = alloc2d(nmem_dynamic, nmem, sizeof(float));
    w = malloc(nmem * sizeof(float));

    for (j_prev = -1; *oid <= my_last_iteration; ++(*oid)) {
        observation* o = &obs->data[*oid];
        int j;
        int e;

        float inflation0 = NAN;
        double inf_ratio = NAN;
        float inflation = NAN;
        double v1_f, v1_a;

        if (gid != obs->obstypes[o->type].gridid)
            goto finish;
        if (obs->data[*oid].status != STATUS_OK)
            continue;
        /*
         * At the moment we use the transform for the node with the largest
         * barycentric coordinate. Alternatively, we might linearly interpolate
         * the transforms from all three vertices.
         */
        {
            double ii0, ii1, ii2;
            double ff0, ff1, ff2;

            ff0 = modf(o->fij[0], &ii0);
            ff1 = modf(o->fij[1], &ii1);
            ff2 = modf(o->fij[2], &ii2);
            if (ff0 > ff1)
                j = (ff0 > ff2) ? (int) ii0 : (int) ii2;
            else
                j = (ff1 > ff2) ? (int) ii1 : (int) ii2;
        }
        if (j != j_prev) {
            size_t count[4] = { 1, 1, nmem_dynamic, nmem };
            size_t start[4] = { j, 0, 0, 0 };

            if (nmem_dynamic > 1)
                ncw_get_vara_float(ncid, varid_T, start, count, T[0]);
            count[2] = nmem;
            ncw_get_vara_float(ncid, varid_w, start, count, w);
            j_prev = j;
        }

        if (nmem_dynamic > 1)
            model_getvarinflation(das->m, obs->obstypes[obs->data[*oid].type].vid, &inflation0, &inf_ratio);
#if defined(USE_SHMEM)
        HEo_f = das->St[*oid];
#else
        for (e = 0; e < nmem; ++e)
            HEo_f[e] = das->S[e][*oid];
#endif

        /*
         * Hx^f
         */
        for (e = 0, v1_f = 0.0; e < nmem_dynamic; ++e)
            v1_f += HEo_f[e];
        v1_f /= (double) nmem_dynamic;

        /*
         * HA^f = HE^f - Hx^f * 1^T
         */
        for (e = 0; e < nmem; ++e)
            HEo_f[e] -= v1_f;
        /*
         * HA^a = HA^f * T
         */
        if (nmem_dynamic > 1) {
            char do_T = 'T';
            float alpha = 1.0f;
            float beta = 0.0f;
            int inc = 1;

            sgemv_(&do_T, &nmem, &nmem_dynamic, &alpha, T[0], &nmem, HEo_f, &inc, &beta, HEo_a, &inc);
        } else
            memset(HEo_a, 0, nmem * sizeof(float));
        /*
         * dHx = dHx^a - dHx^f
         */
        for (e = 0, v1_a = 0.0; e < nmem; ++e)
            v1_a += HEo_f[e] * w[e];
        /*
         * Hx^a = Hx^f + dHx
         */
        v1_a += v1_f;
        /*
         * HE^a = HA^a + x^a * 1^T
         */
        for (e = 0; e < nmem_dynamic; ++e)
            HEo_a[e] += v1_a;

        /*
         * HE^f = HA^f + Hx^f
         */
        for (e = 0; e < nmem; ++e)
            HEo_f[e] += v1_f;

        /*
         * inflating
         */
        if (nmem_dynamic > 1) {
            if (!isnan(inf_ratio)) {
                double v2_f = 0.0;
                double v2_a = 0.0;
                double var_a, var_f;

                for (e = 0; e < nmem_dynamic; ++e) {
                    double ve = (double) HEo_f[e];

                    v2_f += ve * ve;
                }
                var_f = v2_f / (double) nmem_dynamic - v1_f * v1_f;

                for (e = 0; e < nmem_dynamic; ++e) {
                    double ve = (double) HEo_a[e];

                    v2_a += ve * ve;
                }
                var_a = v2_a / (double) nmem_dynamic - v1_a * v1_a;

                if (var_a > 0.0) {
                    /*
                     * (Normal case.) Limit inflation by inf_ratio of
                     * the magnitude of spread reduction.
                     */
                    inflation = (float) (sqrt(var_f / var_a) * inf_ratio + 1.0 - inf_ratio);
                    if (inflation >= inflation0)
                        inflation = inflation0;
                }
            } else
                inflation = inflation0;

            if (fabsf(inflation - 1.0f) > EPSF)
                for (e = 0; e < nmem_dynamic; ++e)
                    HEo_a[e] = (HEo_a[e] - (float) v1_a) * inflation + v1_a;
        }
#if defined(USE_SHMEM)
        for (e = 0; e < nmem_dynamic; ++e)
            das->St[*oid][e] = HEo_a[e];
        for (e = nmem_dynamic; e < nmem; ++e)
            das->St[*oid][e] += v1_a - v1_f;
#else
        for (e = 0; e < nmem_dynamic; ++e)
            das->S[e][*oid] = HEo_a[e];
        for (e = nmem_dynamic; e < nmem; ++e)
            das->S[e][*oid] += v1_a - v1_f;
#endif
    }

  finish:
    ncw_close(ncid);
    free(w);
    if (nmem_dynamic > 1)
        free(T);
    free(HEo_a);
#if !defined(USE_SHMEM)
    free(HEo_f);
#endif
}

/** Updates ensemble observations by applying X5.
 *
 * Both update_HE() and update_Hx() use transforms calculated for (int) fj,
 * (int) fi node of the grid. This might be improved in future to yield
 * probably a bit more precise (and better) analysis stats.
 */
static void update_HE(dasystem* das)
{
    int ngrid = model_getngrid(das->m);
    int nmem = das->nmem;
    int nobs = das->obs->nobs;
    int gid, e, o;

    enkf_printf("    updating HE:\n");
    assert(das->s_mode == S_MODE_HE_f);

    if (nobs == 0)
        goto finish;

#if defined(USE_SHMEM)
    {
#if HEUPDATE_ONFIRSTSMCOMM
        int rank0;

        /*
         * distribute between CPUs of the node hosting rank 0 by their local
         * ranks
         */
        MPI_Allreduce(&rank, &rank0, 1, MPI_INT, MPI_MIN, sm_comm);
        distribute_iterations(0, nobs - 1, sm_comm_size, "    ");
        if (rank0 == 0) {
            my_first_iteration = first_iteration[sm_comm_rank];
            my_last_iteration = last_iteration[sm_comm_rank];
            my_number_of_iterations = number_of_iterations[sm_comm_rank];
        } else {
            my_first_iteration = 0;
            my_last_iteration = -1;
            my_number_of_iterations = 0;
        }
#else
        distribute_iterations(0, nobs - 1, nprocesses, "    ");
#endif
        for (e = 0; e < nmem; ++e)
            for (o = my_first_iteration; o <= my_last_iteration; ++o)
                das->St[o][e] = das->S[e][o];
    }
#else
    my_first_iteration = 0;
    my_last_iteration = nobs - 1;
#endif

    for (gid = 0, o = my_first_iteration; gid < ngrid && o <= my_last_iteration; ++gid) {
        if (grid_isstructured(model_getgridbyid(das->m, gid)))
            update_HE_structured(das, gid, &o);
        else
            update_HE_unstructured(das, gid, &o);
    }
#if defined(USE_SHMEM)
    MPI_Win_fence(0, das->sm_comm_win_St);
#if ! HEUPDATE_ONFIRSTSMCOMM
    gather_St(das);
#endif

    if (rank == 0)
        for (e = 0; e < nmem; ++e)
            for (o = 0; o < nobs; ++o)
                das->S[e][o] = das->St[o][e];
#endif
    if (rank == 0)
        for (o = 0; o < nobs; ++o)
            if (das->obs->data[o].status != STATUS_OK)
                for (e = 0; e < nmem; ++e)
                    das->S[e][o] = NAN;

  finish:
    das->s_mode = S_MODE_HE_a;
}

/**
 */
void das_updateHE(dasystem* das)
{
    das_destandardise(das);
    das_sortobs_byij(das);
    das_changeSmode(das, S_MODE_HA_f, S_MODE_HE_f);
    enkf_printtime("    ");
    update_HE(das);
    enkf_printtime("    ");
    das_calcinnandspread(das);
    das_sortobs_byid(das);
}

/** Write analysed observation estimates and ensemble spread to the observation
 ** file.
 */
void das_writeanalysisobs(dasystem* das, char fname[])
{
    int ncid;
    int dimid_nobs[1];
    size_t nobs;
    int varid_Hx, varid_spread;
    observation* data = das->obs->data;
    double* s;
    int i;

    if (rank != 0)
        return;

    assert(das->s_mode == S_MODE_HA_a);

    ncw_open(fname, NC_WRITE, &ncid);
    ncw_inq_dimid(ncid, "nobs", dimid_nobs);
    ncw_inq_dimlen(ncid, dimid_nobs[0], &nobs);
    assert(nobs == das->obs->nobs);

    if (ncw_var_exists(ncid, "Hx_a")) {
        enkf_printf("  Hx_a already added to \"%s\", overwriting\n", fname);
        ncw_inq_varid(ncid, "Hx_a", &varid_Hx);
        ncw_inq_varid(ncid, "std_a", &varid_spread);
    } else {
        ncw_redef(ncid);
        ncw_def_var(ncid, "Hx_a", NC_FLOAT, 1, dimid_nobs, &varid_Hx);
        ncw_put_att_text(ncid, varid_Hx, "long_name", "analysis observation (analysis observation ensemble mean)");
        ncw_def_var(ncid, "std_a", NC_FLOAT, 1, dimid_nobs, &varid_spread);
        ncw_put_att_text(ncid, varid_spread, "long_name", "standard deviation of the analysis observation ensemble");
        ncw_enddef(ncid);
    }

    ncw_put_var_double(ncid, varid_spread, das->std_a);
    s = malloc(nobs * sizeof(double));
    /*
     * (obs->data is in the sorted order of CALC; s_a is in file order)
     */
    for (i = 0; i < (int) nobs; ++i)
        s[data[i].id] = data[i].value;
    for (i = 0; i < (int) nobs; ++i)
        s[i] -= das->s_a[i];
    ncw_put_var_double(ncid, varid_Hx, s);
    free(s);

    ncw_close(ncid);
}
