/******************************************************************************
 *
 * File:        dasystem.c
 *
 * Created:     12/2012
 *
 * Author:      Pavel Sakov
 *              Bureau of Meteorology
 *
 * Description: code for the `das' (Data Assimilation System) structure. Some
 *              relevant chunks of code have been moved to
 *                ensobs.c
 *                obsstats.c
 *                transforms.c
 *                update.c
 *              , just to reduce the size of dasystem.c.
 *
 * Revisions:   06032020 PS: moved code for setting MPI communicators etc.
 *                from das_create() to enkf_init()
 *
 *****************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <assert.h>
#include <math.h>
#include <unistd.h>
#include <limits.h>
#include "ncw.h"
#include "hash.h"
#include "global.h"
#include "utils.h"
#include "ncutils.h"
#include "distribute.h"
#include "enkfprm.h"
#include "observations.h"
#include "dasystem.h"
#include "pointlog.h"

#define NFIELD_INC 200
#define TEPS 1.0e-3

/** Determines ensemble size based on existence of forecast files for each
 ** variable. If das->nmem <= 0 then sets the ensemble size to the maximum
 ** available; otherwhile checks if the declared ensemble size is actually
 ** available.
 */
static void das_setnmem(dasystem* das)
{
    model* m = das->m;
    int nvar = model_getnvar(m);
    char fname[MAXSTRLEN];

    assert(das->mode != MODE_NONE);

    das->nmem = INT_MAX;
    /*
     * get/check size of the dynamic ensemble
     */
    {
        int nmem_dynamic_save = das->nmem_dynamic;
        int nmem_dynamic = 0;

        das->nmem_dynamic = INT_MAX;
        while (1) {
            int i;

            for (i = 0; i < nvar; ++i) {
                das_getmemberfname(das, model_getvarname(m, i), nmem_dynamic + 1, fname);
                if (!file_exists(fname))
                    break;
            }
            if (i == nvar)
                nmem_dynamic++;
            else
                break;
        }
        if (nmem_dynamic == 0)
            enkf_quit("das_setnmem(): could not find \"%s\"", fname);
        if (nmem_dynamic_save > 0) {
            if (nmem_dynamic < nmem_dynamic_save)
                enkf_quit("%s: specified (%d) size of the dynamic ensemble exceeds the actual size (%d)", das->ensdir_dynamic, nmem_dynamic_save, nmem_dynamic);
            else
                das->nmem_dynamic = nmem_dynamic_save;
        } else
            das->nmem_dynamic = nmem_dynamic;
    }

    /*
     * get/check size of the static ensemble
     */
    if ((das->mode == MODE_ENOI && !enkf_fstatsonly) || das->mode == MODE_HYBRID) {
        int s, nmem_total;

        nmem_total = das->nmem_dynamic;
        for (s = 0; s < das->nstatic; ++s) {
            int nmem_static_save = das->nmem_static[s];
            int nmem_static = 0;

            das->nmem_static[s] = INT_MAX;
            while (1) {
                int i;

                for (i = 0; i < nvar; ++i) {
                    das_getmemberfname(das, model_getvarname(m, i), nmem_total + 1, fname);
                    if (!file_exists(fname))
                        break;
                }
                if (i == nvar) {
                    nmem_static++;
                    nmem_total++;
                } else
                    break;
            }

            if (nmem_static == 0)
                enkf_quit("das_setnmem(): could not find \"%s\"", fname);
            if (nmem_static_save > 0) {
                if (nmem_static < nmem_static_save)
                    enkf_quit("    %s: actual static ensemble size (%d) is smaller than the specified size (%d)", das->ensdir_static[s], nmem_static, nmem_static_save);
                enkf_printf("    available static ensemble size = %d\n", nmem_static);
                das->nmem_static[s] = nmem_static_save;
                /*
                 * members of the next static ensemble are counted from the
                 * specified rather than available size of this one
                 */
                nmem_total -= nmem_static - nmem_static_save;
            } else
                das->nmem_static[s] = nmem_static;
        }
    } else {
        int s;

        /*
         * (static ensembles are not used)
         */
        for (s = 0; s < das->nstatic; ++s)
            das->nmem_static[s] = 0;
    }

    {
        int s;

        das->nmem = das->nmem_dynamic;
        for (s = 0; s < das->nstatic; ++s)
            das->nmem += das->nmem_static[s];
    }
}

#if defined(ENKF_UPDATE)
/**
 */
static void get_gridstr(dasystem* das, int gid, char str[])
{
    if (model_getngrid(das->m) == 1)
        str[0] = 0;
    else
        sprintf(str, "-%d", gid);
}
#endif

/**
 */
#if defined(ENKF_UPDATE)
dasystem* das_create(enkfprm* prm, int updatespec)
#else
dasystem* das_create(enkfprm* prm)
#endif
{
    dasystem* das = calloc(1, sizeof(dasystem));

#if defined(ENKF_UPDATE)
    das->updatespec = updatespec;
#endif
    das->prmfname = strdup(prm->fname);
    das->mode = prm->mode;
    das->scheme = prm->scheme;
    das->alpha = prm->alpha;
    das->ensdir_dynamic = strdup(prm->ensdir_dynamic);
    das->nmem_dynamic = prm->enssize_dynamic;
    if (prm->nstatic > 0) {
        int s;

        das->ensdir_static = malloc(prm->nstatic * sizeof(char*));
        das->nmem_static = malloc(prm->nstatic * sizeof(int));
        das->gamma = malloc(prm->nstatic * sizeof(double));
        for (s = 0; s < prm->nstatic; ++s) {
            das->ensdir_static[s] = strdup(prm->ensdir_static[s]);
            das->nmem_static[s] = prm->enssize_static[s];
            das->gamma[s] = (isfinite(prm->gamma[s])) ? prm->gamma[s] : 1.0;
        }
        das->nstatic = prm->nstatic;
    }
#if defined(ENKF_CALC)
    das->obs = obs_create_fromprm(prm);
#endif

    das->m = model_create(prm);
#if defined(ENKF_CALC)
    obstypes_set(das->obs->nobstypes, das->obs->obstypes, das->m);

    das->S = NULL;
    das->s_f = NULL;
    das->std_f = NULL;
    das->s_a = NULL;
    das->std_a = NULL;
    das->s_mode = S_MODE_NONE;
#endif

    enkf_printf("  setting the ensemble size:\n");
    das_setnmem(das);
    if (das->mode == MODE_ENOI)
        enkf_printf("    1 background state\n");
    else {
        enkf_printf("    dynamic ensemble:\n");
        enkf_printf("      %d member%s\n", das->nmem_dynamic, das->nmem == 1 ? "" : "s");
    }
    if (das->mode == MODE_ENOI || das->mode == MODE_HYBRID) {
        if (das->nstatic == 1) {
            enkf_printf("    static ensemble:\n");
            enkf_printf("      %d members\n", das->nmem_static[0]);
        } else {
            int s;

            for (s = 0; s < das->nstatic; ++s) {
                enkf_printf("    static ensemble %d:\n", s);
                enkf_printf("      %d member%s\n", das->nmem_static[s], das->nmem_static[s] == 1 ? "" : "s");
            }
            for (s = 0; s < das->nstatic; ++s)
                if (das->nmem_static[s] < 2)
                    enkf_quit("static ensemble %d has %d member(s); at least 2 members are needed", s, das->nmem_static[s]);
        }
    }
#if defined(ENKF_CALC)
    if (das->nmem == 1 && !(das->mode == MODE_ENOI && enkf_fstatsonly))
        enkf_quit("CALC is not supposed to be run with 1-member ensemble");
    if (das->nmem_dynamic == 1 && isfinite(das->alpha))
        das->alpha = NAN;
    if (!enkf_fstatsonly) {
        das->kfactor = prm->kfactor;
    } else {
        das->kfactor = NAN;
    }
#if defined(USE_SHMEM)
    das->sm_comm_win_S = MPI_WIN_NULL;
    das->sm_comm_win_St = MPI_WIN_NULL;
    das->S = NULL;
    das->St = NULL;
#endif
#endif
#if defined(ENKF_UPDATE)
    das->fieldbufsize = prm->fieldbufsize;
    das->haveanalysis = 1;
#endif
    das->nfieldsplit = prm->nfieldsplit;

#if defined(ENKF_UPDATE)
    if (updatespec & UPDATE_DIRECTWRITE && das->nfieldsplit > 1)
        enkf_quit("can not specify FIELDSPLIT > 1 with direct write");
#endif

    /*
     * initialise regions
     */
#if defined(ENKF_CALC)
    das->nregions = prm->nregions;
    if (das->nregions > 0) {
        int i;

        das->regions = malloc(das->nregions * sizeof(region));
        for (i = 0; i < das->nregions; ++i) {
            region* dst = &das->regions[i];
            region* src = &prm->regions[i];

            dst->name = strdup(src->name);
            dst->x1 = src->x1;
            dst->x2 = src->x2;
            dst->y1 = src->y1;
            dst->y2 = src->y2;
        }
    } else
        das->regions = NULL;
#endif

    /*
     * initialise pointlogs
     */
#if defined(ENKF_CALC) || defined(ENKF_UPDATE)
    if (prm->nplog > 0 && !enkf_fstatsonly) {
        int ngrid, i;

        enkf_printf("  initialising pointlogs:\n");
        das->plogs = malloc(sizeof(pointlog) * prm->nplog);
        das->nplog = prm->nplog;
        ngrid = model_getngrid(das->m);
        for (i = 0; i < prm->nplog; ++i) {
            pointlog* src = &prm->plogs[i];
            pointlog* dst = &das->plogs[i];
            int gid;

            enkf_printf("    pointlog (%.3f, %.3f):\n", src->lon, src->lat);

            dst->lon = src->lon;
            dst->lat = src->lat;
            if (src->gridname != NULL) {
                dst->gridname = strdup(src->gridname);
                dst->gridid = grid_getid(model_getgridbyname(das->m, dst->gridname));
            } else {
                dst->gridname = NULL;
                dst->gridid = -1;
            }

            dst->fij = alloc2d(ngrid, 3, sizeof(double));
            for (gid = 0; gid < model_getngrid(das->m); ++gid) {
                grid* g = model_getgridbyid(das->m, gid);

                if (grid_isempty(g) || (dst->gridid >= 0 && dst->gridid != gid)) {
                    dst->fij[gid][0] = NAN;
                    dst->fij[gid][1] = NAN;
                    dst->fij[gid][2] = NAN;
                    continue;
                }
#if defined(ENKF_CALC)
                {
                    double fij[3] = { NAN, NAN, NAN };

                    if (grid_xy2fij(g, src->lon, src->lat, fij) != STATUS_OK && gid == dst->gridid)
                        enkf_printf("  WARNING: %s: POINTLOG %f %f: point outside the grid \"%s\"\n", das->prmfname, dst->lon, dst->lat, dst->gridname);
                    dst->fij[gid][0] = fij[0];
                    dst->fij[gid][1] = fij[1];
                    dst->fij[gid][2] = fij[2];
                }
#elif defined(ENKF_UPDATE)
                {
                    char fname[MAXSTRLEN];
                    int ncid, varid;
                    char gridstr[SHORTSTRLEN];
                    char varname[NC_MAX_NAME];

                    das_getfname_plog(das, dst, fname);
                    if (!file_exists(fname))
                        enkf_quit("file \"%s\" not found", fname);

                    ncw_open(fname, NC_NOWRITE, &ncid);
                    get_gridstr(das, gid, gridstr);
                    snprintf(varname, NC_MAX_NAME, "grid%s", gridstr);
                    ncw_inq_varid(ncid, varname, &varid);
                    if (ncw_att_exists(ncid, varid, "fi")) {
                        ncw_get_att_double(ncid, varid, "fi", &dst->fij[gid][0]);
                        ncw_get_att_double(ncid, varid, "fj", &dst->fij[gid][1]);
                    } else {
                        ncw_get_att_double(ncid, varid, "fi0", &dst->fij[gid][0]);
                        ncw_get_att_double(ncid, varid, "fi1", &dst->fij[gid][1]);
                        ncw_get_att_double(ncid, varid, "fi2", &dst->fij[gid][2]);
                    }
                    ncw_close(ncid);
                    if (isnan(dst->fij[gid][0] + dst->fij[gid][1]) && gid == dst->gridid)
                        enkf_printf("  WARNING: %s: POINTLOG %f %f: point outside the grid \"%s\"\n", das->prmfname, dst->lon, dst->lat, dst->gridname);
                }
#else
                enkf_quit("programming error");
#endif
                if (grid_isstructured(g))
                    enkf_printf("      %s: (i, j) = (%.3f, %.3f)\n", grid_getname(g), dst->fij[gid][0], dst->fij[gid][1]);
                else
                    enkf_printf("      %s: (i0, i1, i2) = (%.3f, %.3f, %.3f)\n", grid_getname(g), dst->fij[gid][0], dst->fij[gid][1], dst->fij[gid][2]);
            }
            for (gid = 0; gid < model_getngrid(das->m); ++gid)
                if (!isnan(dst->fij[gid][0] + dst->fij[gid][1]))
                    break;
            if (gid == model_getngrid(das->m))
                enkf_quit("%s: POINTLOG %f %f: point outside all grids\n", das->prmfname, dst->lon, dst->lat);
        }
    }
#endif

    /*
     * initialise badbatches
     */
#if defined(ENKF_CALC)
    das->nbadbatchspecs = prm->nbadbatchspecs;
    if (das->nbadbatchspecs > 0) {
        int i;

        das->badbatchspecs = malloc(das->nbadbatchspecs * sizeof(badbatchspec));
        for (i = 0; i < das->nbadbatchspecs; ++i) {
            badbatchspec* src = &prm->badbatchspecs[i];
            badbatchspec* dst = &das->badbatchspecs[i];

            dst->obstype = strdup(src->obstype);

            dst->maxbias = src->maxbias;
            dst->maxmad = src->maxmad;
            dst->minnobs = src->minnobs;
        }
    }
#endif

    das->ncformat = prm->ncformat;
    das->nccompression = prm->nccompression;

    return das;
}

/**
 */
void das_destroy(dasystem* das)
{
    int i;

    free(das->prmfname);
    free(das->ensdir_dynamic);
    for (i = 0; i < das->nstatic; ++i)
        free(das->ensdir_static[i]);
    if (das->nstatic > 0) {
        free(das->ensdir_static);
        free(das->nmem_static);
        free(das->gamma);
    }
    model_destroy(das->m);
#if defined(ENKF_CALC)
    obs_destroy(das->obs);
    free(das->S);
    free(das->s_f);
    free(das->std_f);
    free(das->s_a);
    free(das->std_a);
#endif
#if defined (USE_SHMEM)
    if (das->sm_comm_win_S != MPI_WIN_NULL) {
        MPI_Win_free(&das->sm_comm_win_S);
        assert(das->sm_comm_win_S == MPI_WIN_NULL);
    }
    if (das->sm_comm_win_St != MPI_WIN_NULL) {
        MPI_Win_free(&das->sm_comm_win_St);
        assert(das->sm_comm_win_St == MPI_WIN_NULL);
    }
    free(das->St);
#endif
#if defined(ENKF_CALC)
    if (das->nregions > 0) {
        for (i = 0; i < das->nregions; ++i)
            free(das->regions[i].name);
        free(das->regions);
    }
    if (das->nbadbatchspecs > 0) {
        for (i = 0; i < das->nbadbatchspecs; ++i)
            free(das->badbatchspecs[i].obstype);

        free(das->badbatchspecs);
    }
#endif
#if defined(ENKF_CALC) || defined(ENKF_UPDATE)
    plogs_destroy(das->nplog, das->plogs);
#endif

    free(das);
    distribute_free();
    if (rank == 0)
        dir_rmifexists(DIRNAME_TMP);
}

#if defined(ENKF_UPDATE) || defined(ENS_DIAG)
/** Looks for all horizontal fields of the model on a specified grid to be
 ** updated.
 * @param das - das structure
 * @param gridid - grid ID (< 0 = all grids)
 * @param nfields - (out) number of fields
 * @param fields - (out) ields
 */
void das_getfields(dasystem* das, int gridid, int* nfields, field** fields)
{
    model* m = das->m;
    int nvar = model_getnvar(m);
    int vid;

    assert(*nfields == 0);
    assert(*fields == NULL);

    if (gridid >= 0 && grid_getaliasid(model_getgridbyid(m, gridid)) >= 0)
        return;

    for (vid = 0; vid < nvar; ++vid) {
        int vargridid = model_getvargridid(m, vid);
        grid* g = model_getgridbyid(m, vargridid);
        int isstructured = grid_isstructured(g);
        int varaliasid = grid_getaliasid(g);
        char* varname = model_getvarname(m, vid);
        char fname[MAXSTRLEN];
        int ni, nj;
        int nk, nkgrid, k, splitid;

        if (gridid >= 0 && vargridid != gridid && varaliasid != gridid)
            continue;

        grid_getsize(g, &ni, &nj, &nkgrid);

        das_getmemberfname(das, varname, 1, fname);
        nk = ncu_getnlevels(fname, varname, isstructured);
        if (nk > 1 && nk != nkgrid)
            enkf_quit("%s: %s: variable nk = %d, grid nk = %d: the number of levels for a variable is supposed to be either that of the grid or 1", fname, grid_getname(g), nk, nkgrid);
        for (k = 0; k < nk; ++k) {
            for (splitid = 0; splitid < das->nfieldsplit; ++splitid) {
                field* f;

                if (*nfields % NFIELD_INC == 0)
                    *fields = realloc(*fields, (*nfields + NFIELD_INC) * sizeof(field));
                f = &(*fields)[*nfields];
                f->varid = vid;
                f->issurfacevar = (nk == 1);
                strcpy(f->varname, varname);
                f->level = k;
                f->isstructured = isstructured;
                if (das->nfieldsplit <= 1) {
                    f->j1 = 0;
                    f->j2 = (isstructured) ? nj - 1 : ni - 1;
                    f->splitid = -1;
                } else {
                    /*
                     * split segment [0, nj - 1] evenly in subsegments
                     * so that each subsegment contains integral number of
                     * elementary segments of length `stride' except, possibly,
                     * the last subsegment
                     */
                    int stride = grid_getstride(g);
                    int nstride, ave, rem, s1, s2;

                    f->splitid = splitid;

                    if (!isstructured)
                        nj = ni;

                    nstride = (nj + stride - 1) / stride;
                    if (nstride < das->nfieldsplit)
                        enkf_quit("can not split fields for variable \"%s\" along \"j\" index into %d tiles (entry FIELDSPLIT): either nj = %d is too small or stride = %d too large (need (nj + stride - 1) / stride >= ntile", f->varname, das->nfieldsplit, nj, stride);
                    ave = nstride / das->nfieldsplit;
                    rem = nstride % das->nfieldsplit;
                    s1 = ave * splitid + ((splitid < rem) ? splitid : rem);
                    s2 = s1 + ave - 1;
                    if (rem > splitid)
                        s2 += 1;
                    f->j1 = s1 * stride;
                    if (f->j1 >= nj)
                        /*
                         * this is possible with global analysis when stride
                         * can be set artificially large
                         */
                        continue;
                    f->j2 = (s2 + 1) * stride - 1;
                    if (f->j2 > nj - 1)
                        f->j2 = nj - 1;
                }
                (*nfields)++;
            }
        }
    }
}

/**
 */
void getfieldfname(char* dir, char* prefix, char* varname, int level, char* fname)
{
    snprintf(fname, MAXSTRLEN, "%s/%s_%s-%03d.nc", dir, prefix, varname, level);
}

/**
 */
void gettilefname(char* dir, char* prefix, field* f, char* fname)
{
    if (f->splitid >= 0)
        snprintf(fname, MAXSTRLEN, "%s/%s_%s-%03d-%d.nc", dir, prefix, f->varname, f->level, f->splitid);
    else
        snprintf(fname, MAXSTRLEN, "%s/%s_%s-%03d.nc", dir, prefix, f->varname, f->level);
}
#endif

/**
 */
void das_getfname_transforms(dasystem* das, int gridid, char fname[])
{
    if (model_getngrid(das->m) == 1)
        snprintf(fname, MAXSTRLEN, "%s.nc", FNAMEPREFIX_TRANSFORMS);
    else {
        int aliasid = grid_getaliasid(model_getgridbyid(das->m, gridid));

        snprintf(fname, MAXSTRLEN, "%s-%d.nc", FNAMEPREFIX_TRANSFORMS, (aliasid >= 0) ? aliasid : gridid);
    }
}

#if defined(ENKF_CALC) || defined(ENKF_UPDATE)
/**
 */
void das_getfname_plog(dasystem* das, pointlog* plog, char fname[])
{
    snprintf(fname, MAXSTRLEN, "%s_%.3f,%.3f.nc", FNAMEPREFIX_PLOG, plog->lon, plog->lat);
}
#endif

/** Calculates the mixed layer depth for consistent application of the SST bias
 ** correction.
 */
#if defined(ENKF_PREP) || defined(ENKF_CALC)
void das_calcmld(dasystem* das, obstype* ot, float*** src, float** dst)
{
    model* m = das->m;
    int mvid = model_getvarid(m, ot->varnames[0], 1);
    int** nlevels = model_getnumlevels(m, mvid);
    double threshold = ot->mld_threshold;
    int ni, nj, nk, ksurf;
    int i, j, k, kk;

    model_getvargridsize(m, mvid, &ni, &nj, &nk);
    ksurf = grid_getsurflayerid(model_getvargrid(m, mvid));

    for (j = 0; j < nj; ++j) {
        for (i = 0; i < ni; ++i) {
            double vsurf, vprev, vnow;
            int kprev;
            double fk = NAN, z;

            if (nlevels[j][i] == 0) {
                dst[j][i] = NAN;
                continue;
            }

            vsurf = src[ksurf][j][i];
            vprev = vsurf;
            kprev = ksurf;
            k = ksurf;
            for (kk = 1; kk < nlevels[j][i]; ++kk) {
                k = (ksurf == 0) ? kk : ksurf - kk;
                vnow = src[k][j][i];
                if (fabs(vnow - vsurf) >= threshold) {
                    fk = (ksurf == 0) ? (double) kprev + (threshold - fabs(vprev - vsurf)) / fabs(vnow - vprev) : (double) kprev - (threshold - fabs(vprev - vsurf)) / fabs(vnow - vprev);
                    break;
                }
                kprev = k;
                vprev = vnow;
            }
            if (kk == nlevels[j][i])
                fk = (double) k;
            {
                int ij[2] = { i, j };

                z = model_fk2z(m, mvid, ij, fk);
            }
            dst[j][i] = (float) z;
        }
    }
}
#endif

/**
 *  Note: memid starts from 1
 */
void das_getmemberfname(dasystem* das, char varname[], int memid, char fname[])
{
    if (memid > das->nmem)
        enkf_quit("requested ensemble member ID (%d) exceeds ensemble size (%d)", memid, das->nmem);
    if (memid <= das->nmem_dynamic) {
        if (das->mode == MODE_ENOI && memid == 1)
            snprintf(fname, MAXSTRLEN, "%s/bg_%s.nc", das->ensdir_dynamic, varname);
        else
            snprintf(fname, MAXSTRLEN, "%s/mem%03d_%s.nc", das->ensdir_dynamic, memid, varname);
    } else {
        int s;

        memid -= das->nmem_dynamic;
        for (s = 0; s < das->nstatic; ++s) {
            if (memid <= das->nmem_static[s])
                break;
            memid -= das->nmem_static[s];
        }
        snprintf(fname, MAXSTRLEN, "%s/mem%03d_%s.nc", das->ensdir_static[s], memid, varname);
    }
}

#if defined(ENKF_CALC)

/** Finds file/record for calculating forecast obs.
 */
int das_getmemberfname_async(dasystem* das, obstype* ot, int memid, int t, char fname[], int* r)
{
    char* alias = ot->alias;
    char* dir = das->ensdir_dynamic;
    int isstatic = (memid > das->nmem_dynamic);
    int nf = 0;
    char** fnames = NULL;
    char fname1[MAXSTRLEN];
    char fname2[MAXSTRLEN];
    int f;

    *r = -1;

    /*
     * static members are looked for in their own directory with their local
     * index (a static ensemble can have asynchronous dumps; if not, the
     * synchronous dump is used)
     */
    if (isstatic) {
        int s;

        memid -= das->nmem_dynamic;
        for (s = 0; s < das->nstatic; ++s) {
            if (memid <= das->nmem_static[s])
                break;
            memid -= das->nmem_static[s];
        }
        dir = das->ensdir_static[s];
    }

    if (das->mode == MODE_ENOI && memid == 1 && !isstatic)
        snprintf(fname1, MAXSTRLEN, "%s/bg_%s_%d.nc", dir, alias, t);
    else
        snprintf(fname1, MAXSTRLEN, "%s/mem%03d_%s_%d.nc", dir, memid, alias, t);

    if (file_exists(fname1)) {
        nf = 1;
        fnames = malloc(sizeof(void*));
        fnames[0] = strdup(fname1);
        fname1[0] = '\0';
        goto checktime;
    }

    if (das->mode == MODE_ENOI && memid == 1 && !isstatic)
        snprintf(fname2, MAXSTRLEN, "%s/bg_%s_#*.nc", dir, alias);
    else
        snprintf(fname2, MAXSTRLEN, "%s/mem%03d_%s_#*.nc", dir, memid, alias);

    if (!find_files(fname2, &nf, &fnames)) {
        if (isstatic) {
            char fname3[MAXSTRLEN];
            char fname4[MAXSTRLEN];

            snprintf(fname3, MAXSTRLEN, "%s/mem%03d_%s.nc", dir, memid, alias);
            if (file_exists(fname3)) {
                strncpy(fname, fname3, MAXSTRLEN);
                return 0;
            }
            snprintf(fname4, MAXSTRLEN, "%s/mem%03d_%s.nc", dir, memid, ot->varnames[0]);
            if (file_exists(fname4)) {
                strncpy(fname, fname4, MAXSTRLEN);
                return 0;
            }
            enkf_quit("could not find file \"%s\", \"%s\", \"%s\", or \"%s\" to match observations of type \"%s\"\n", fname3, fname4, fname1, fname2, ot->name);
        } else
            enkf_quit("could not find file \"%s\" or \"%s\" to match binned observations of type \"%s\"\n", fname1, fname2, ot->name);
    }

  checktime:
    for (f = 0; f < nf; ++f) {
        int ncid, vid;
        size_t vsize;
        double* time;
        char tunits[MAXSTRLEN];
        double tunits_multiple, tunits_offset;
        double correcttime;
        int i;

        ncw_open(fnames[f], NC_NOWRITE, &ncid);
        if (!ncw_var_exists(ncid, ot->async_tname))
            enkf_quit("%s: found no time variable \"%s\" specified for observation type \"%s\"", fnames[f], ot->async_tname, ot->name);
        ncw_inq_varid(ncid, ot->async_tname, &vid);
        ncw_check_varndims(ncid, vid, 1);
        ncw_inq_varsize(ncid, vid, &vsize);

        time = malloc(vsize * sizeof(double));
        ncw_get_var_double(ncid, vid, time);

        ncw_get_att_text_n(ncid, vid, "units", tunits, MAXSTRLEN);
        ncw_close(ncid);
        tunits_convert(tunits, &tunits_multiple, &tunits_offset);

        correcttime = das->obs->da_time + t * ot->async_tstep;
        if (!ot->async_centred)
            correcttime += 0.5 * ot->async_tstep;

        for (i = 0; i < vsize; ++i) {
            time[i] = time[i] * tunits_multiple + tunits_offset;
            if (fabs(time[i] - correcttime) < TEPS) {
                *r = i;
                break;
            }
        }
        free(time);
        if (i < vsize)
            break;
    }

    if (f >= nf)
        enkf_quit("%s: could not match time for time binning interval %d\n", (fname1[0] == '\0') ? fnames[0] : fname2, t);
    strcpy(fname, fnames[f]);
    for (f = 0; f < nf; ++f)
        free(fnames[f]);
    free(fnames);

    return 1;
}
#endif

/** Calculate dynamic ensemble mean; add it to static ensemble anomalies; scale
 ** static ensemble anomalies.
 *  Note that the allocated size of v should be v[das->nmem + 2][nij] to make it
 *  possible calculating ensemble mean with double precision.
 *  Static ensembles are centred (their mean is removed) in the same way as in
 *  ensobs.c.
 */
void das_sethybridensemble(dasystem* das, size_t nij, float** v)
{
    double* vmean = (double*) v[das->nmem];
    double* vmean_s = NULL;
    int nmem = das->nmem;
    int nmem_d = das->nmem_dynamic;
    double k_d;
    size_t i;
    int e, s;

    assert(das->nstatic > 0);

    /*
     * calculate dynamic ensemble mean
     */
    if (nmem_d > 1) {
        k_d = sqrt((double) (nmem - das->nstatic - 1) / (double) (nmem_d - 1));
        memset(vmean, 0, nij * sizeof(double));
        for (e = 0; e < nmem_d; ++e) {
            float* ve = v[e];

            for (i = 0; i < nij; ++i)
                vmean[i] += (double) ve[i];
        }
        for (i = 0; i < nij; ++i)
            vmean[i] /= (double) nmem_d;
        /*
         * set dynamic members
         */
        for (e = 0; e < nmem_d; ++e) {
            float* ve = v[e];

            for (i = 0; i < nij; ++i)
                ve[i] = (ve[i] - vmean[i]) * k_d + vmean[i];
        }
    } else {
        float* v0 = v[0];

        for (i = 0; i < nij; ++i)
            vmean[i] = (double) v0[i];
    }

    /*
     * set static members
     */
    vmean_s = malloc(nij * sizeof(double));
    for (s = 0, e = nmem_d; s < das->nstatic; ++s) {
        int nmem_s = das->nmem_static[s];
        double k_s = (nmem_s > 1) ? sqrt(das->gamma[s] * (double) (nmem - das->nstatic - 1) / (double) (nmem_s - 1)) : 0.0;
        int ee;

        /*
         * calculate static ensemble mean
         */
        memset(vmean_s, 0, nij * sizeof(double));
        for (ee = 0; ee < nmem_s; ++ee) {
            float* ve = v[e + ee];

            for (i = 0; i < nij; ++i)
                vmean_s[i] += (double) ve[i];
        }
        for (i = 0; i < nij; ++i)
            vmean_s[i] /= (double) nmem_s;
        /*
         * scale static ensemble anomalies and add dynamic ensemble mean
         */
        for (ee = 0; ee < nmem_s; ++ee, ++e) {
            float* ve = v[e];

            for (i = 0; i < nij; ++i)
                ve[i] = (ve[i] - vmean_s[i]) * k_s + vmean[i];
        }
    }
    free(vmean_s);
}

/** Return 1 if this member is static anomaly, 0 otherwise.
 * @param das - pointer to dasystem
 * @param mem - member number, 1 <= mem <= ensemble size, and mem = -1 is used
 *              for the background
 */
int das_isstatic(dasystem* das, int mem)
{
    return mem > das->nmem_dynamic;
}
