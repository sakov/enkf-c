/******************************************************************************
 *
 * File:        grid.c        
 *
 * Created:     12/2012
 *
 * Author:      Pavel Sakov
 *              Bureau of Meteorology
 *
 * Purpose:     Code for `grid' object (generic grid).
 *
 * Description:
 *
 * Revisions:   
 *
 *****************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <assert.h>
#include <math.h>
#include <float.h>
#include <string.h>
#include <stdint.h>
#include "ncw.h"
#include "ncutils.h"
#include "global.h"
#include "utils.h"
#include "grid.h"
#include "vgrid.h"
#include "hgrid.h"
#include "enkfprm.h"
#include "gridprm.h"

#define GRID_INC 10

struct grid {
    char* name;
    int id;
    int aliasid;

    vgrid* vgrid;
    hgrid* hgrid;

    /*
     * `numlevels' can hold either the number of levels ("z" or "numeric"
     * vertical grids) or the land mask ("sigma" vertical grids)
     */
    void* numlevels;            /* int** or int* */
    void* depth;                /* float** or float* */
#if defined(USE_SHMEM)
    MPI_Win sm_comm_win_numlevels;
    MPI_Win sm_comm_win_depth;
    int is2d;
#endif

    /*
     * `stride' for calculating ensemble transforms. "0" means to use the
     * common value defined in the top prm file. 
     */
    int stride;

    /*
     * Vertical intervals for observation statistics
     */
    int nzints;
    zint* zints;

    char* domainname;
};

/** Calculates the number of wet levels (counted from surface) at horizontal
 ** node `ij' with depth `depth'. A level is considered wet if its surface-side
 ** edge is above the bottom.
 */
static int depth2numlevels(grid* g, int ij, double depth)
{
    int nk = g->vgrid->nk;
    double fk = NAN;
    double nl;

    vgrid_z2fk_node(g->vgrid, ij, depth, &fk);

    if (isnan(fk))
        return nk;              /* below the bottom of the grid */
    if (g->vgrid->direction == GRIDVDIR_FROMSURF)
        nl = ceil(fk + 0.5);
    else
        nl = (double) nk - floor(fk + 0.5);
    if (!(nl > 0.0))
        return 0;
    if (nl > (double) nk)
        return nk;
    return (int) nl;
}

/** Makes the depth positive downwards regardless of the sign convention used
 ** in the file (the depth is compared with the vertical coordinate, which is
 ** positive downwards after vgrid_create()).
 */
static void depth_makepositive(size_t n, float v[], char gname[])
{
    double sum = 0.0;
    size_t i;

    for (i = 0; i < n; ++i)
        if (isfinite(v[i]))
            sum += v[i];
    if (sum < 0.0) {
        for (i = 0; i < n; ++i)
            v[i] = -v[i];
        enkf_printf("    %s: depth: sign changed to make it positive downwards\n", gname);
    }
}

#if defined(USE_SHMEM)
static void* shmem_alloc_data(size_t nbytes, MPI_Win * win)
{
    void* storage = NULL;
    int ierror;

    if (sm_comm_rank == 0) {
        ierror = MPI_Win_allocate_shared((MPI_Aint) nbytes, 1, MPI_INFO_NULL, sm_comm, &storage, win);
        assert(ierror == MPI_SUCCESS);
        memset(storage, 0, nbytes);
    } else {
        MPI_Aint my_size;
        int disp_unit;

        ierror = MPI_Win_allocate_shared(0, 1, MPI_INFO_NULL, sm_comm, &storage, win);
        assert(ierror == MPI_SUCCESS);
        ierror = MPI_Win_shared_query(*win, 0, &my_size, &disp_unit, &storage);
        assert(ierror == MPI_SUCCESS);
        assert((size_t) my_size == nbytes);
    }
    return storage;
}
#endif

/**
 */
grid* grid_create(void* p, int id, void** grids)
{
    gridprm* prm = (gridprm*) p;
    grid* g = calloc(1, sizeof(grid));

#if defined(USE_SHMEM)
    g->sm_comm_win_numlevels = MPI_WIN_NULL;
    g->sm_comm_win_depth = MPI_WIN_NULL;
#endif

    /*
     * print settings to log
     */
    gridprm_print(prm, "    ");

    g->name = strdup(prm->name);
    g->id = id;
    g->aliasid = -1;
    g->domainname = strdup(prm->domainname);    /* ("ALL" by default) */
    g->stride = prm->stride;
    g->nzints = prm->nzints;
    if (prm->nzints > 0) {
        g->zints = malloc(g->nzints * sizeof(zint));
        memcpy(g->zints, prm->zints, g->nzints * sizeof(zint));
    }

    /*
     * set horizontal grid
     */
    if (prm->aliasname == NULL) {
        g->hgrid = hgrid_create(prm, g);
    } else {
        int i;

        for (i = 0; i < id; ++i) {
            grid* othergrid = (grid*) grids[i];

            if (strcmp(othergrid->name, prm->aliasname) == 0) {
                g->aliasid = othergrid->id;
                g->hgrid = othergrid->hgrid;

                break;
            }
        }
        if (i == id)
            enkf_quit("%s: %s: no NetCDF file or grid \"%s\" found\n", prm->prmfname, prm->name, prm->aliasname);
    }

#if 0
    if (g->hgrid->type == GRIDHTYPE_UNSTRUCTURED && prm->stride != 1)
        enkf_quit("grid \"%s\": for unstructured grids STRIDE can be equal to 1 only", g->name);
#else
    if (g->hgrid->type == GRIDHTYPE_UNSTRUCTURED || g->hgrid->type == GRIDHTYPE_1D)
        g->stride = 1;
#endif

    /*
     * set vertical grid
     */
    g->vgrid = vgrid_create(prm, g);

#if defined(USE_SHMEM)
    g->is2d = (g->hgrid->type == GRIDHTYPE_RECTANGULAR || g->hgrid->type == GRIDHTYPE_CURVILINEAR || g->hgrid->type == GRIDHTYPE_CURVILINEAR2 || g->hgrid->type == GRIDHTYPE_2D);
#endif

    /*
     * set depth data
     */
    if (prm->depthvarname != NULL) {
        int htype = g->hgrid->type;

        if (htype == GRIDHTYPE_RECTANGULAR || htype == GRIDHTYPE_CURVILINEAR || htype == GRIDHTYPE_CURVILINEAR2 || htype == GRIDHTYPE_2D) {
            int ni, nj;
            float** depth;

            grid_getsize(g, &ni, &nj, NULL);
#if defined(USE_SHMEM)
            {
                float* data = shmem_alloc_data((size_t) ni * nj * sizeof(float), &g->sm_comm_win_depth);

                depth = wrap2d(data, nj, ni, sizeof(float));
                if (sm_comm_rank == 0) {
                    int ncid, varid;
                    size_t dimlen[2] = { nj, ni };

                    ncw_open(prm->gdatafname, NC_NOWRITE, &ncid);
                    ncw_inq_varid(ncid, prm->depthvarname, &varid);
                    ncw_check_vardims(ncid, varid, 2, dimlen);
                    ncu_readvarfloat(ncid, varid, (size_t) ni * nj, depth[0]);
                    ncw_close(ncid);
                    depth_makepositive((size_t) ni * nj, depth[0], g->name);
                }
                MPI_Win_fence(0, g->sm_comm_win_depth);
            }
#else
            {
                int ncid, varid;
                size_t dimlen[2] = { nj, ni };

                ncw_open(prm->gdatafname, NC_NOWRITE, &ncid);
                ncw_inq_varid(ncid, prm->depthvarname, &varid);
                ncw_check_vardims(ncid, varid, 2, dimlen);
                depth = alloc2d(nj, ni, sizeof(float));
                ncu_readvarfloat(ncid, varid, (size_t) ni * nj, depth[0]);
                ncw_close(ncid);
                depth_makepositive((size_t) ni * nj, depth[0], g->name);
            }
#endif
            g->depth = depth;
        } else if (htype == GRIDHTYPE_UNSTRUCTURED || htype == GRIDHTYPE_1D) {
            int ni;

            grid_getsize(g, &ni, NULL, NULL);
#if defined(USE_SHMEM)
            g->depth = shmem_alloc_data((size_t) ni * sizeof(float), &g->sm_comm_win_depth);
            if (sm_comm_rank == 0) {
                int ncid, varid;
                size_t dimlen = ni;

                ncw_open(prm->gdatafname, NC_NOWRITE, &ncid);
                ncw_inq_varid(ncid, prm->depthvarname, &varid);
                ncw_check_vardims(ncid, varid, 1, &dimlen);
                ncu_readvarfloat(ncid, varid, ni, g->depth);
                ncw_close(ncid);
                depth_makepositive(ni, g->depth, g->name);
            }
            MPI_Win_fence(0, g->sm_comm_win_depth);
#else
            {
                int ncid, varid;
                size_t dimlen = ni;

                ncw_open(prm->gdatafname, NC_NOWRITE, &ncid);
                ncw_inq_varid(ncid, prm->depthvarname, &varid);
                ncw_check_vardims(ncid, varid, 1, &dimlen);
                g->depth = calloc(ni, sizeof(float));
                ncu_readvarfloat(ncid, varid, ni, g->depth);
                ncw_close(ncid);
                depth_makepositive(ni, g->depth, g->name);
            }
#endif
        } else
            enkf_quit("programming error");
    }
    /*
     * set 3D mask
     */
    if (prm->levelvarname != NULL) {
        int htype = g->hgrid->type;
        int vtype = g->vgrid->type;

        if (htype == GRIDHTYPE_RECTANGULAR || htype == GRIDHTYPE_CURVILINEAR || htype == GRIDHTYPE_CURVILINEAR2 || htype == GRIDHTYPE_2D) {
            int ni, nj, nk;
            int** numlevels;

            grid_getsize(g, &ni, &nj, &nk);
#if defined(USE_SHMEM)
            {
                int* data = shmem_alloc_data((size_t) ni * nj * sizeof(int), &g->sm_comm_win_numlevels);

                numlevels = wrap2d(data, nj, ni, sizeof(int));
                if (sm_comm_rank == 0) {
                    int ncid, varid;
                    size_t dimlen[2] = { nj, ni };

                    ncw_open(prm->gdatafname, NC_NOWRITE, &ncid);
                    ncw_inq_varid(ncid, prm->levelvarname, &varid);
                    ncw_check_vardims(ncid, varid, 2, dimlen);
                    ncw_get_var_int(ncid, varid, numlevels[0]);
                    ncw_close(ncid);
                    if (vtype == GRIDVTYPE_SIGMA || vtype == GRIDVTYPE_HYBRID) {
                        int i;

                        for (i = 0; i < ni * nj; ++i)
                            if (numlevels[0][i] != 0)
                                numlevels[0][i] = nk;
                    }
                }
                MPI_Win_fence(0, g->sm_comm_win_numlevels);
            }
#else
            {
                int ncid, varid;
                size_t dimlen[2] = { nj, ni };

                ncw_open(prm->gdatafname, NC_NOWRITE, &ncid);
                ncw_inq_varid(ncid, prm->levelvarname, &varid);
                ncw_check_vardims(ncid, varid, 2, dimlen);
                numlevels = alloc2d(nj, ni, sizeof(int));
                ncw_get_var_int(ncid, varid, numlevels[0]);
                ncw_close(ncid);
                if (vtype == GRIDVTYPE_SIGMA || vtype == GRIDVTYPE_HYBRID) {
                    int i;

                    for (i = 0; i < ni * nj; ++i)
                        if (numlevels[0][i] != 0)
                            numlevels[0][i] = nk;
                }
            }
#endif
            g->numlevels = numlevels;
        } else if (htype == GRIDHTYPE_1D || htype == GRIDHTYPE_UNSTRUCTURED) {
            int ni, nk;
            int* numlevels;

            grid_getsize(g, &ni, NULL, &nk);
#if defined(USE_SHMEM)
            numlevels = shmem_alloc_data((size_t) ni * sizeof(int), &g->sm_comm_win_numlevels);
            if (sm_comm_rank == 0) {
                int ncid, varid;
                size_t dimlen = ni;

                ncw_open(prm->gdatafname, NC_NOWRITE, &ncid);
                ncw_inq_varid(ncid, prm->levelvarname, &varid);
                ncw_check_vardims(ncid, varid, 1, &dimlen);
                ncw_get_var_int(ncid, varid, numlevels);
                ncw_close(ncid);
                if (vtype == GRIDVTYPE_SIGMA || vtype == GRIDVTYPE_HYBRID) {
                    int i;

                    for (i = 0; i < ni; ++i)
                        if (numlevels[i] != 0)
                            numlevels[i] = nk;
                }
            }
            MPI_Win_fence(0, g->sm_comm_win_numlevels);
#else
            {
                int ncid, varid;
                size_t dimlen = ni;

                ncw_open(prm->gdatafname, NC_NOWRITE, &ncid);
                ncw_inq_varid(ncid, prm->levelvarname, &varid);
                ncw_check_vardims(ncid, varid, 1, &dimlen);
                numlevels = calloc(ni, sizeof(int));
                ncw_get_var_int(ncid, varid, numlevels);
                ncw_close(ncid);
                if (vtype == GRIDVTYPE_SIGMA || vtype == GRIDVTYPE_HYBRID) {
                    int i;

                    for (i = 0; i < ni; ++i)
                        if (numlevels[i] != 0)
                            numlevels[i] = nk;
                }
            }
#endif
            g->numlevels = numlevels;
        } else
            enkf_quit("programming error");
    }

    /*
     * set 3D mask if still necessary
     */
    if (g->numlevels == NULL) {
        int htype = g->hgrid->type;
        int vtype = g->vgrid->type;

        if (htype == GRIDHTYPE_RECTANGULAR || htype == GRIDHTYPE_CURVILINEAR || htype == GRIDHTYPE_CURVILINEAR2 || htype == GRIDHTYPE_2D) {
            int** numlevels;
            int ni, nj, nk;
            int i, j;

            grid_getsize(g, &ni, &nj, &nk);
#if defined(USE_SHMEM)
            numlevels = wrap2d(shmem_alloc_data((size_t) ni * nj * sizeof(int), &g->sm_comm_win_numlevels), nj, ni, sizeof(int));

            if (sm_comm_rank == 0)
#else
            numlevels = alloc2d(nj, ni, sizeof(int));
#endif
            {
                if (vtype == GRIDVTYPE_SIGMA || vtype == GRIDVTYPE_HYBRID) {
                    for (j = 0; j < nj; ++j)
                        for (i = 0; i < ni; ++i)
                            if (g->depth == NULL || ((float**) g->depth)[j][i] > 0.0)
                                numlevels[j][i] = nk;
                } else {
                    if (g->depth != NULL) {
                        for (j = 0; j < nj; ++j) {
                            for (i = 0; i < ni; ++i) {
                                double depth = ((float**) g->depth)[j][i];

                                if (depth > 0.0)
                                    numlevels[j][i] = depth2numlevels(g, j * ni + i, depth);
                            }
                        }
                    } else {
                        for (j = 0; j < nj; ++j)
                            for (i = 0; i < ni; ++i)
                                numlevels[j][i] = nk;
                    }
                }
            }
#if defined(USE_SHMEM)
            MPI_Win_fence(0, g->sm_comm_win_numlevels);
#endif
            g->numlevels = numlevels;
        } else if (htype == GRIDHTYPE_1D || htype == GRIDHTYPE_UNSTRUCTURED) {
            int* numlevels;
            int ni, nk;
            int i;

            grid_getsize(g, &ni, NULL, &nk);
#if defined(USE_SHMEM)
            numlevels = shmem_alloc_data((size_t) ni * sizeof(int), &g->sm_comm_win_numlevels);
            if (sm_comm_rank == 0)
#else
            numlevels = calloc(ni, sizeof(int));
#endif
            {
                if (vtype == GRIDVTYPE_SIGMA || vtype == GRIDVTYPE_HYBRID) {
                    for (i = 0; i < ni; ++i)
                        if (g->depth == NULL || ((float*) g->depth)[i] > 0.0)
                            numlevels[i] = nk;
                } else {
                    if (g->depth != NULL) {
                        for (i = 0; i < ni; ++i) {
                            double depth = ((float*) g->depth)[i];

                            if (depth > 0.0)
                                numlevels[i] = depth2numlevels(g, i, depth);
                        }
                    } else {
                        for (i = 0; i < ni; ++i)
                            numlevels[i] = nk;
                    }
                }
            }
#if defined(USE_SHMEM)
            MPI_Win_fence(0, g->sm_comm_win_numlevels);
#endif
            g->numlevels = numlevels;
        } else if (vtype != GRIDVTYPE_NONE)
            enkf_quit("programming error");
    }

    /*
     * print grid info to log
     */
    grid_print(g, "    ");

    return g;
}

/**
 */
void grid_destroy(grid* g)
{
    if (g == NULL)
        return;

    free(g->name);
    free(g->domainname);
    vgrid_destroy(g->vgrid);

    if (g->aliasid < 0)
        hgrid_destroy(g->hgrid);

#if defined(USE_SHMEM)
    if (g->sm_comm_win_numlevels != MPI_WIN_NULL) {
        if (g->is2d)
            free(g->numlevels);
        MPI_Win_free(&g->sm_comm_win_numlevels);
    } else
        free(g->numlevels);

    if (g->sm_comm_win_depth != MPI_WIN_NULL) {
        if (g->is2d)
            free(g->depth);
        MPI_Win_free(&g->sm_comm_win_depth);
    } else
        free(g->depth);
#else
    free(g->numlevels);
    free(g->depth);
#endif

    free(g->zints);
    free(g);
}

/**
 */
void* grid_getvgrid(grid* g)
{
    return g->vgrid;
}

/**
 */
int grid_gethtype(grid* g)
{
    return g->hgrid->type;
}

/**
 */
int grid_getvtype(grid* g)
{
    return g->vgrid->type;
}

/**
 */
int grid_isempty(grid* g)
{
    return g->vgrid->type == GRIDVTYPE_NONE && g->hgrid->type == GRIDHTYPE_NONE;
}

/**
 */
void* grid_getdepth(grid* g)
{
    return g->depth;
}

/**
 */
void grid_print(grid* g, char offset[])
{
    int ni, nj, nk;

    if (rank != 0)
        return;

    enkf_printf("%sgrid info:\n", offset);
    grid_getsize(g, &ni, &nj, &nk);
    enkf_printf("%s  size = %d x %d x %d\n", offset, ni, nj, nk);
    if (g->aliasid < 0)
        hgrid_describe(g->hgrid, offset);

    else
        enkf_printf("%s  horizontal grid -- aliased to grid #%d\n", offset, g->aliasid);
    vgrid_describe(g->vgrid, offset);

    if (g->stride != 1)
        enkf_printf("%s  STRIDE = %d\n", offset, g->stride);
#if defined(ENKF_CALC)
    if (g->hgrid->nodetreeXYZ != NULL)
        kd_printinfo(g->hgrid->nodetreeXYZ, "      ");
#endif
    enkf_flush();
}

/**
 */
void grid_describeprm(void)
{
    enkf_printf("\n");
    enkf_printf("  Grid parameter file format:\n");
    enkf_printf("\n");
    enkf_printf("    NAME             = <name> [ PREP | CALC ]\n");
    enkf_printf("  [ DOMAIN           = <domain name> ]\n");
    enkf_printf("    DATA             = <data file name>\n");
    enkf_printf("    (either)\n");
    enkf_printf("    [ HTYPE          = { rect | curv | curv2 | unstr | none } ]\n");
    enkf_printf("      XVARNAME       = <X variable name>\n");
    enkf_printf("      YVARNAME       = <Y variable name>\n");
    enkf_printf("      (if htype = unstr)\n");
    enkf_printf("      [ TRIVARNAME    = <triangle vertice IDS variable name> ]\n");
    enkf_printf("      [ TRINEIVARNAME = <triangle neighbour IDS variable name> ]\n");
    enkf_printf("      (end if)\n");
    enkf_printf("    (or)\n");
    enkf_printf("      HGRIDFROM      = <grid name>\n");
    enkf_printf("    (end either)\n");
    enkf_printf("    VTYPE            = { z | zt | sigma | hybrid | numeric | none }\n");
    enkf_printf("  [ VDIR             = { fromsurf* | tosurf } ]\n");
    enkf_printf("  [ GEOGRAPHIC       = { 0 | 1* | 2 } ]\n");
    enkf_printf("    (if vtype = z)\n");
    enkf_printf("      ZVARNAME       = <Z variable name>\n");
    enkf_printf("    [ ZCVARNAME      = <ZC variable name> ]\n");
    enkf_printf("    [ NUMLEVELSVARNAME = <# of levels variable name> ]\n");
    enkf_printf("    (else if vtype = zt)\n");
    enkf_printf("      ZVARNAME       = <Z variable name>\n");
    enkf_printf("    [ NUMLEVELSVARNAME = <# of levels variable name> ]\n");
    enkf_printf("    (else if vtype = sigma)\n");
    enkf_printf("      CVARNAME       = <Cs_rho variable name>\n");
    enkf_printf("    [ CCVARNAME      = <Cs_w variable name> ]\n");
    enkf_printf("    [ SVARNAME       = <s_rho variable name> ]            (uniform*)\n");
    enkf_printf("    [ SCVARNAME      = <s_w variable name> ]              (uniform*)\n");
    enkf_printf("    [ HCVARNAME      = <hc variable name> ]               (0.0*)\n");
    enkf_printf("    [ MASKVARNAME    = <land mask variable name> ]\n");
    enkf_printf("    (else if vtype = hybrid)\n");
    enkf_printf("      AVARNAME       = <A variable name>\n");
    enkf_printf("      BVARNAME       = <B variable name>\n");
    enkf_printf("    [ ACVARNAME      = <AC variable name> ]\n");
    enkf_printf("    [ BCVARNAME      = <BC variable name> ]\n");
    enkf_printf("      P1VARNAME      = <P1 variable name>\n");
    enkf_printf("      P2VARNAME      = <P2 variable name>\n");
    enkf_printf("    [ MASKVARNAME    = <land mask variable name> ]\n");
    enkf_printf("    (else if vtype = numeric)\n");
    enkf_printf("      ZVARNAME       = <Z variable name>\n");
    enkf_printf("    [ ZCVARNAME      = <ZC variable name> ]\n");
    enkf_printf("    [ NUMLEVELSVARNAME = <# of levels variable name> ]\n");
    enkf_printf("    (end if)\n");
    enkf_printf("  [ DEPTHVARNAME   = <depth variable name> ]\n");
    enkf_printf("  [ STRIDE           = <stride for ensemble transforms> ] (1*)\n");
    enkf_printf("  [ ZSTATINTS        = [<z1> <z2>] ... ]\n");
    enkf_printf("\n");
    enkf_printf("  [ <more of the above blocks> ]\n");
    enkf_printf("\n");
    enkf_printf("  Notes:\n");
    enkf_printf("    1. < ... > denotes a description of an entry\n");
    enkf_printf("    2. [ ... ] denotes an optional input\n");
    enkf_printf("    3. (...) is a note\n");
    enkf_printf("    4. * denotes the default value\n");
    enkf_printf("\n");
}

/**
 */
void grid_getsize(grid* g, int* ni, int* nj, int* nk)
{
    if (ni != NULL)
        *ni = g->hgrid->ni;

    if (nj != NULL)
        *nj = g->hgrid->nj;

    if (nk != NULL)
        *nk = g->vgrid->nk;
}

/**
 */
int grid_getsurflayerid(grid* g)
{
    return (g->vgrid->direction == GRIDVDIR_FROMSURF) ? 0 : g->vgrid->nk - 1;
}

/**
 */
char* grid_getname(grid* g)
{
    return g->name;
}

/**
 */
int grid_getid(grid* g)
{
    return g->id;
}

/**
 */
void* grid_getnumlevels(grid* g)
{
    return g->numlevels;
}

/**
 */
double grid_getlonbase(grid* g)
{
    return g->hgrid->lonbase;
}

/**
 */
int grid_getstride(grid* g)
{
    return g->stride;
}

/**
 */
void grid_getzints(grid* g, int* nzints, zint* zints[])
{
    *nzints = g->nzints;
    *zints = g->zints;
}

/**
 */
#if defined(ENKF_PREP) || defined (ENKF_CALC)
int grid_xy2fij(grid* g, double x, double y, double* fij)
{
    if (!isfinite(x) || !isfinite(y))
        return STATUS_OUTSIDEGRID;
    return hgrid_xy2fij(g->hgrid, g->numlevels, x, y, fij);
}
#endif

/**
 */
int grid_z2fk(grid* g, double* fij, double z, double* fk)
{
    int vtype = g->vgrid->type;
    int htype = g->hgrid->type;

    if (fij != NULL && isnan(fij[0] + fij[1])) {
        *fk = NAN;
        return STATUS_OUTSIDEGRID;
    }

    vgrid_z2fk(g->vgrid, fij, z, fk);

    if (isnan(*fk))
        return STATUS_OUTSIDEGRID;

    /*
     * Check depth for z-grid.
     */
    if (vtype == GRIDVTYPE_Z && fij != NULL) {
        if (htype == GRIDHTYPE_RECTANGULAR || htype == GRIDHTYPE_CURVILINEAR || htype == GRIDHTYPE_CURVILINEAR2) {
            int** numlevels = g->numlevels;
            int ksurf = grid_getsurflayerid(g);
            int i1 = floor(fij[0]);
            int i2 = ceil(fij[0]);
            int j1 = floor(fij[1]);
            int j2 = ceil(fij[1]);
            int k;
            int ni, nj;

            grid_getsize(g, &ni, &nj, NULL);
            if (i1 == -1)
                i1 = (g->hgrid->periodic_i) ? ni - 1 : i2;
            if (i2 == ni)
                i2 = (g->hgrid->periodic_i) ? 0 : i1;
            if (j1 == -1)
                j1 = j2;
            if (j2 == nj)
                j2 = j1;

            /*
             * see the note on the similar bit in grid_xy2fij()
             */
            *fk = (float) (*fk);
            k = (ksurf == 0) ? floor(*fk) : ksurf - ceil(*fk);

            if (numlevels[j1][i1] <= k && numlevels[j1][i2] <= k && numlevels[j2][i1] <= k && numlevels[j2][i2] <= k) {
                *fk = NAN;
                return STATUS_LAND;
            } else if (numlevels[j1][i1] <= k || numlevels[j1][i2] <= k || numlevels[j2][i1] <= k || numlevels[j2][i2] <= k) {
                double v = grid_interpolate2d(g, fij, g->depth);

                if (z > v)
                    return STATUS_LAND;
            }
        } else if (htype == GRIDHTYPE_UNSTRUCTURED) {
            int* numlevels = g->numlevels;
            int ksurf = grid_getsurflayerid(g);
            int i0 = floor(fij[0]);
            int i1 = floor(fij[1]);
            int i2 = floor(fij[2]);
            int k;

            *fk = (float) (*fk);
            k = (ksurf == 0) ? floor(*fk) : ksurf - ceil(*fk);

            if (numlevels[i0] <= k && numlevels[i1] <= k && numlevels[i2] <= k) {
                *fk = NAN;
                return STATUS_LAND;
            } else if (numlevels[i0] <= k || numlevels[i1] <= k || numlevels[i2] <= k) {
                double v = grid_interpolate2d(g, fij, g->depth);

                if (z > v)
                    return STATUS_LAND;
            }
        }
    }

    return STATUS_OK;
}

/**
 */
#if defined(ENKF_PREP) || defined(ENKF_CALC)
int grid_z2fk_f(grid* g, double* fij, double z, float* fk)
{
    double fk_d;
    int status = grid_z2fk(g, fij, z, &fk_d);

    *fk = (float) fk_d;

    return status;
}
#endif

/**
 */
#if defined(ENKF_PREP) || defined(ENKF_CALC)
void grid_ij2xy(grid* g, int* ij, double* x, double* y)
{
    hgrid_ij2xy(g->hgrid, ij, x, y);
}
#endif

/**
 */
#if defined(ENKF_PREP)
/** Check whether a point in grid space can be considered watered for
 ** interpolation purposes. The answer is positive if at least one of
 ** (generally) 8 corner nodes of the 3D grid cell the point belongs to is
 ** watered. For points  exactly on the cell face/edge/node the number of nodes
 ** checked effectively reduces to 4/2/1. 
 */
int grid_island(grid* g, double* fij, double fk)
{
    if (g->hgrid->type == GRIDHTYPE_RECTANGULAR || g->hgrid->type == GRIDHTYPE_CURVILINEAR || g->hgrid->type == GRIDHTYPE_CURVILINEAR2) {
        int i1 = (int) floor(fij[0]);
        int i2 = (int) ceil(fij[0]);
        int j1 = (int) floor(fij[1]);
        int j2 = (int) ceil(fij[1]);
        int ksurf = grid_getsurflayerid(g);
        int** numlevels = g->numlevels;
        int k;

        if (isnan(fk))
            k = 0;              /* surface */
        else {
            if (ceil(fk) != floor(fk))
                k = (ksurf == 0) ? ceil(fk) : ksurf - floor(fk);
            else
                k = (ksurf == 0) ? ceil(fk) + 1 : ksurf - floor(fk) + 1;
        }

        if (i1 == -1)
            i1 = (g->hgrid->periodic_i) ? g->hgrid->ni - 1 : i2;

        if (i2 == g->hgrid->ni)
            i2 = (g->hgrid->periodic_i) ? 0 : i1;
        if (j1 == -1)
            j1 = j2;
        if (j2 == g->hgrid->nj)
            j2 = j1;

        if (k == 0)
            return numlevels[j1][i1] == 0 && numlevels[j1][i2] == 0 && numlevels[j2][i1] == 0 && numlevels[j2][i2] == 0;
        else
            return numlevels[j1][i1] < k && numlevels[j1][i2] < k && numlevels[j2][i1] < k && numlevels[j2][i2] < k;
    } else if (g->hgrid->type == GRIDHTYPE_UNSTRUCTURED) {
        /*
         * fij[0..2] = (vertex id + barycentric coordinate) for the 3
         * vertices of the triangle
         */
        int i0 = (int) floor(fij[0]);
        int i1 = (int) floor(fij[1]);
        int i2 = (int) floor(fij[2]);
        int ksurf = grid_getsurflayerid(g);
        int* numlevels = g->numlevels;
        int k;

        if (isnan(fk))
            k = 0;              /* surface */
        else {
            if (ceil(fk) != floor(fk))
                k = (ksurf == 0) ? ceil(fk) : ksurf - floor(fk);
            else
                k = (ksurf == 0) ? ceil(fk) + 1 : ksurf - floor(fk) + 1;
        }

        if (k == 0)
            return numlevels[i0] == 0 && numlevels[i1] == 0 && numlevels[i2] == 0;
        else
            return numlevels[i0] < k && numlevels[i1] < k && numlevels[i2] < k;
    }

    enkf_quit(" programming error ");
    return 0;
}
#endif

/**
 */
float grid_interpolate2d(grid* g, double* fij, void* v)
{
    if (v == NULL)
        return NAN;

    if (g->hgrid->type == GRIDHTYPE_RECTANGULAR || g->hgrid->type == GRIDHTYPE_CURVILINEAR || g->hgrid->type == GRIDHTYPE_CURVILINEAR2 || g->hgrid->type == GRIDHTYPE_2D) {
        int ni, nj;

        grid_getsize(g, &ni, &nj, NULL);
        return interpolate2d_structured(fij, ni, nj, v, g->numlevels, g->hgrid->periodic_i);
    } else if (g->hgrid->type == GRIDHTYPE_UNSTRUCTURED || g->hgrid->type == GRIDHTYPE_1D)
        /*
         * it is assumed here that GRIDHTYPE_1D is used in UPDATE for handling unstructured
         * grids to avoid creating the mapping machinery
         */
        return interpolate2d_unstructured(fij, v, g->numlevels);
    else
        enkf_quit(" programming error ");

    return NAN;
}

/**
 */
#if defined(ENKF_PREP) || defined(ENKF_CALC)
float grid_interpolate3d(grid* g, double* fij, float fk, void* v)
{
    if (v == NULL)
        return NAN;

    if (g->hgrid->type == GRIDHTYPE_RECTANGULAR || g->hgrid->type == GRIDHTYPE_CURVILINEAR || g->hgrid->type == GRIDHTYPE_CURVILINEAR2)
        return interpolate3d_structured(fij, (double) fk, g->hgrid->ni, g->hgrid->nj, g->vgrid->nk, grid_getsurflayerid(g), v, g->numlevels, g->hgrid->periodic_i);
    else if (g->hgrid->type == GRIDHTYPE_UNSTRUCTURED)
        return interpolate3d_unstructured(fij, (double) fk, g->vgrid->nk, grid_getsurflayerid(g), v, g->numlevels);
    else
        enkf_quit(" programming error ");

    return NAN;
}
#endif

/**
 */
int grid_isperiodic_i(grid* g)
{
    return g->hgrid->periodic_i;
}

/**
 */
int grid_isstructured(grid* g)
{
    if (g->hgrid->type == GRIDHTYPE_RECTANGULAR || g->hgrid->type == GRIDHTYPE_CURVILINEAR || g->hgrid->type == GRIDHTYPE_CURVILINEAR2 || g->hgrid->type == GRIDHTYPE_2D || g->hgrid->type == GRIDHTYPE_NONE) {
        assert(g->hgrid->nj > 0);

        return 1;
    } else if (g->hgrid->type == GRIDHTYPE_UNSTRUCTURED || g->hgrid->type == GRIDHTYPE_1D) {
        assert(g->hgrid->nj <= 0);

        return 0;
    } else
        enkf_quit(" programming error ");
    return 1;
}

/**
 */
int grid_isgeographic(grid* g)
{
    return g->hgrid->geographic;
}

/**
 */
static void grids_addgrid(int* ngrid, void*** grids, void* g)
{
    if (*ngrid % GRID_INC == 0)
        (*grids) = realloc((*grids), (*ngrid + GRID_INC) * sizeof(void*));
    (*grids)[*ngrid] = g;
    (*ngrid)++;
}

/**
 */
void grids_create(enkfprm* prm, int* ngrid, void*** grids)
{
    int n = 0;
    gridprm* gprm = NULL;
    int i;

    gridprm_create(prm, &n, &gprm);
    assert(n > 0);

    for (i = 0; i < n; ++i) {
        grid* g = NULL;

        g = grid_create(&gprm[i], i, *grids);
        grids_addgrid(ngrid, grids, g);

        if (grid_getstride(g) == 0)
            g->stride = prm->stride;
    }
    gridprm_destroy(n, gprm);
}

/**
 */
void grids_create_needed(enkfprm* prm, int ngrid, gridprm* gprm, int* needed, void*** grids)
{
    int i;

    *grids = calloc(ngrid, sizeof(void*));
    for (i = 0; i < ngrid; ++i) {
        if (needed != NULL && !needed[i]) {
            enkf_printf("    grid \"%s\" not needed -> skipping\n", gprm[i].name);
            continue;
        }
        (*grids)[i] = grid_create(&gprm[i], i, *grids);
        if (grid_getstride((*grids)[i]) == 0)
            ((grid*) (*grids)[i])->stride = prm->stride;
    }
}

/**
 */
void grids_destroy(int ngrid, void** grids)
{
    int i;

    if (ngrid == 0)
        return;
    for (i = 0; i < ngrid; ++i)
        if (grids[i] != NULL)
            grid_destroy(grids[i]);
    free(grids);
}

/**
 */
#if defined(ENKF_CALC)
kdtree* grid_gettreeXYZ(grid* g, int createifnull)
{
    return hgrid_gettreeXYZ(g->hgrid, createifnull);
}
#endif

/**
 */
#if defined(ENKF_CALC)
void grid_destroytreeXYZ(grid* g)
{
    hgrid_destroytreeXYZ(g->hgrid);
}
#endif

/**
 */
#if defined(ENKF_CALC)
int grids_destroyhtrees(int ngrid, void** grids)
{
    int hadtrees, i;

    for (i = 0, hadtrees = 0; i < ngrid; ++i) {
        grid* g = grids[i];

        if (hgrid_destroynodetree(g->hgrid))
             hadtrees = 1;
    }

    return hadtrees;
}
#endif

/**
 */
char* grid_getdomainname(grid* g)
{
    return g->domainname;
}

/**
 */
int grid_getaliasid(grid* g)
{
    return g->aliasid;
}
