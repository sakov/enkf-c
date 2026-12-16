/******************************************************************************
 *
 * File:        hgrid.c
 *
 * Created:     25/01/2022
 *
 * Author:      Pavel Sakov
 *              Bureau of Meteorology
 *
 * Purpose:     Code for `hgrid' object (generic horizontal grid).
 *
 * Description: Specific grid types are handled via field `gxy' of `hgrid'.
 *
 * Revisions:
 * *****************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include <float.h>
#include "global.h"
#include "utils.h"
#include "ncw.h"
#include "ncutils.h"
#include "gridprm.h"
#include "grid.h"
#include "hgrid.h"
#include "gxy_rect.h"
#include "gxy_curv.h"
#include "gxy_curv2.h"
#include "gxy_unstr.h"

/*
 * for DIAG the grid stuff is the same as for UPDATE
 */
#if defined(ENS_DIAG)
#define ENKF_UPDATE
#endif

struct gxy_1d {
    int n;
};

struct gxy_2d {
    int ni;
    int nj;
};

/**
 */
static gxy_2d* gxy_2d_create(int ni, int nj)
{
    gxy_2d* gxy = malloc(sizeof(gxy_2d));

    gxy->ni = ni;
    gxy->nj = nj;

    return gxy;
}

/**
 */
#if defined(ENKF_UPDATE)
static gxy_1d* gxy_1d_create(int n)
{
    gxy_1d* gxy = malloc(sizeof(gxy_1d));

    gxy->n = n;

    return gxy;
}
#endif

#if !defined(ENKF_UPDATE)
static void hgrid_setlonbase(hgrid* hg)
{
    double xmin = DBL_MAX;
    double xmax = -DBL_MAX;

    if (!hg->geographic)
        return;

    if (hg->type == GRIDHTYPE_RECTANGULAR) {
        gxy_rect* gxy = hg->gxy;
        double* x = gxy_rect_getx(gxy);
        int ni = gxy_rect_getni(gxy);

        if (hg->periodic_i == 2)        /* periodic non-closed grid */
            ni++;

        if (xmin > x[0])
            xmin = x[0];
        if (xmin > x[ni - 1])
            xmin = x[ni - 1];
        if (xmax < x[0])
            xmax = x[0];
        if (xmax < x[ni - 1])
            xmax = x[ni - 1];
    } else if (hg->type == GRIDHTYPE_CURVILINEAR) {
        gxy_curv* gxy = (gxy_curv*) hg->gxy;
        double* x = gxy_curv_getx(gxy)[0];
        int i;

        for (i = 0; i < hg->ni * hg->nj; ++i) {
            if (x[i] < xmin)
                xmin = x[i];
            if (x[i] > xmax)
                xmax = x[i];
        }
    } else if (hg->type == GRIDHTYPE_CURVILINEAR2) {
        gxy_curv2* gxy = (gxy_curv2*) hg->gxy;
        double* x = gxy_curv2_getx(gxy)[0];
        int i;

        for (i = 0; i < hg->ni * hg->nj; ++i) {
            if (x[i] < xmin)
                xmin = x[i];
            if (x[i] > xmax)
                xmax = x[i];
        }
    } else if (hg->type == GRIDHTYPE_UNSTRUCTURED)
        triangulation_getminmax(gxy_unstr_gettriangulation(hg->gxy), &xmin, &xmax, NULL, NULL);

    if (xmin >= 0.0 && xmax <= 360.0)
        hg->lonbase = 0.0;
    else if (xmin >= -180.0 && xmax <= 180.0)
        hg->lonbase = -180.0;
    else
        hg->lonbase = xmin;
}
#endif

/**
 */
hgrid* hgrid_create(void* p, void* g)
{
    gridprm* prm = p;
    hgrid* hg;
    int ncid;
    int varid_x, varid_y;
    int ndims_x, ndims_y;
    size_t ni = 0, nj = 0;

    hg = calloc(1, sizeof(hgrid));
#if defined(ENKF_CALC) && defined(USE_SHMEM)
    hg->sm_comm_win_nodetreeXYZ = MPI_WIN_NULL;
#endif
    hg->type = gridprm_gethtype(prm);
    hg->parent = g;
    hg->lonbase = NAN;
    hg->geographic = prm->geographic;

    if (hg->type == GRIDHTYPE_NONE) {
        hg->ni = 1;
        hg->nj = 1;
        hg->gxy = NULL;

        return hg;
    }

    ncw_open(prm->gdatafname, NC_NOWRITE, &ncid);

    ncw_inq_varid(ncid, prm->xvarname, &varid_x);
    ncw_inq_varndims(ncid, varid_x, &ndims_x);
    ncw_inq_varid(ncid, prm->yvarname, &varid_y);
    ncw_inq_varndims(ncid, varid_y, &ndims_y);

    if (ndims_x == 1 && ndims_y == 1) {
        int dimid_x, dimid_y;

        ncw_inq_vardimid(ncid, varid_x, &dimid_x);
        ncw_inq_vardimid(ncid, varid_y, &dimid_y);

        if (dimid_x != dimid_y) {
            double* x;
            double* y;

            if (hg->type == GRIDHTYPE_UNDEFINED)
                hg->type = GRIDHTYPE_RECTANGULAR;
            else if (hg->type != GRIDHTYPE_RECTANGULAR)
                enkf_quit("%s: grid \"%s\": 1-dimensional coordinates of different size are only possible for HTYPE = RECT", prm->prmfname, prm->name);

            ncw_inq_vardims(ncid, varid_x, 1, NULL, &ni);
            ncw_inq_vardims(ncid, varid_y, 1, NULL, &nj);

            x = malloc(ni * sizeof(double));
            y = malloc(nj * sizeof(double));

            ncu_readvardouble(ncid, varid_x, ni, x);
            ncu_readvardouble(ncid, varid_y, nj, y);

            hg->gxy = gxy_rect_create(hg, ni, nj, x, y);
        } else {
            if (hg->type == GRIDHTYPE_UNDEFINED)
                hg->type = GRIDHTYPE_UNSTRUCTURED;
            else if (hg->type != GRIDHTYPE_UNSTRUCTURED)
                enkf_quit("%s: grid \"%s\": 1-dimensional coordinates of same size are only possible for HTYPE = UNSTRUCT", prm->prmfname, prm->name);
#if defined(ENKF_UPDATE)
            ncw_inq_vardims(ncid, varid_x, 1, NULL, &ni);

            hg->type = GRIDHTYPE_1D;
            hg->gxy = gxy_1d_create(ni);
#else
            triangulation* d = triangulation_read(prm->gdatafname, prm->xvarname, prm->yvarname, prm->trivarname, prm->neivarname);

            hg->gxy = gxy_unstr_create(d);
            ni = d->npoints;
#endif
        }
    } else if (ndims_x == 2 && ndims_y == 2) {
        if (hg->type == GRIDHTYPE_UNDEFINED) {
#if defined(ENKF_UPDATE)
            hg->type = GRIDHTYPE_2D;
#else
            hg->type = (prm->geographic < 2) ? GRIDHTYPE_CURVILINEAR : GRIDHTYPE_CURVILINEAR2;
#endif
        } else if (hg->type != GRIDHTYPE_RECTANGULAR && hg->type != GRIDHTYPE_CURVILINEAR && hg->type != GRIDHTYPE_CURVILINEAR2)
            enkf_quit("%s: grid \"%s\": 2-dimensional coordinates are only possible for HTYPE = CURV or HTYPE = RECT", prm->prmfname, prm->name);
#if defined(ENKF_UPDATE)
        else if (hg->type == GRIDHTYPE_CURVILINEAR || hg->type == GRIDHTYPE_CURVILINEAR2)
            hg->type = GRIDHTYPE_2D;
#endif

        if (hg->type == GRIDHTYPE_2D) {
            size_t dimlen[2];

            ncw_inq_vardims(ncid, varid_x, 2, NULL, dimlen);
            ncw_check_vardims(ncid, varid_y, 2, dimlen);
            nj = dimlen[0];
            ni = dimlen[1];

            hg->type = GRIDHTYPE_2D;
            hg->gxy = gxy_2d_create(ni, nj);
        } else {
            double** x;
            double** y;
            double* xx;
            double* yy;
            size_t dimlen[2];

            ncw_inq_vardims(ncid, varid_x, 2, NULL, dimlen);
            ncw_check_vardims(ncid, varid_y, 2, dimlen);
            nj = dimlen[0];
            ni = dimlen[1];

            x = alloc2d(nj, ni, sizeof(double));
            y = alloc2d(nj, ni, sizeof(double));

            ncu_readvardouble(ncid, varid_x, ni * nj, x[0]);
            ncu_readvardouble(ncid, varid_y, ni * nj, y[0]);

            if (hg->type == GRIDHTYPE_RECTANGULAR) {
                int i, j;

                for (j = 1; j < nj; ++j)
                    for (i = 0; i < ni; ++i)
                        if (x[j][i] != x[0][i])
                            enkf_quit("%s: grid \"%s\": for HTYPE = RECT with 2-dimensional coordinates X coordinates must be identical for each grid row", prm->prmfname, prm->name);
                for (j = 0; j < nj; ++j)
                    for (i = 1; i < ni; ++i)
                        if (y[j][0] != y[j][i])
                            enkf_quit("%s: grid \"%s\": for HTYPE = RECT with 2-dimensional coordinates Y coordinates must be identical for each grid column", prm->prmfname, prm->name);

                xx = malloc(ni * sizeof(double));
                yy = malloc(nj * sizeof(double));
                for (i = 0; i < ni; ++i)
                    xx[i] = x[0][i];
                for (j = 0; j < nj; ++j)
                    yy[j] = y[j][0];
                free(x);
                free(y);
                hg->gxy = gxy_rect_create(hg, ni, nj, xx, yy);
            } else {
#if defined(ENKF_PREP) || defined(ENKF_CALC)
                if (prm->geographic < 2)
                    hg->gxy = gxy_curv_create(hg, ni, nj, x, y, grid_getnumlevels(g));
                else
                    hg->gxy = gxy_curv2_create(hg, ni, nj, x, y, grid_getnumlevels(g));
#else
                enkf_quit("programming error");
#endif
            }
        }
    } else
        enkf_quit("%s: grid \"%s\": unsupported combination of dimensions of X and Y coordinates (%d and %d); they must be either both 1-dimensional or both 2-dimensional", prm->prmfname, prm->name, ndims_x, ndims_y);
    ncw_close(ncid);

    hg->ni = ni;
    hg->nj = nj;

#if defined(ENKF_PREP) || defined(ENKF_CALC)
    hgrid_setlonbase(hg);
#endif

    return hg;
}

/**
 */
void hgrid_destroy(hgrid* hg)
{
    if (hg->type == GRIDHTYPE_RECTANGULAR)
        gxy_rect_destroy(hg->gxy);
#if defined(ENKF_PREP) || defined(ENKF_CALC)
    else if (hg->type == GRIDHTYPE_CURVILINEAR)
        gxy_curv_destroy(hg->gxy);
    else if (hg->type == GRIDHTYPE_CURVILINEAR2)
        gxy_curv2_destroy(hg->gxy);
    else if (hg->type == GRIDHTYPE_UNSTRUCTURED)
        gxy_unstr_destroy(hg->gxy);
#else
    else if (hg->type == GRIDHTYPE_CURVILINEAR || hg->type == GRIDHTYPE_CURVILINEAR2 || hg->type == GRIDHTYPE_UNSTRUCTURED)
        enkf_quit("programming error");
#endif
    else if (hg->type == GRIDHTYPE_1D || hg->type == GRIDHTYPE_2D)
        free(hg->gxy);
#if defined(ENKF_CALC)
    hgrid_destroytreeXYZ(hg);
#endif
    free(hg);
}

/**
 */
#if defined(ENKF_CALC)
int hgrid_destroynodetree(hgrid* hg)
{
    if (hg->type == GRIDHTYPE_CURVILINEAR) {
        gxy_curv_destroykdtree(hg->gxy);
        return 1;
    } else if (hg->type == GRIDHTYPE_CURVILINEAR2) {
        gxy_curv2_destroykdtree(hg->gxy);
        return 1;
    }
    return 0;
}
#endif

/**
 */
void hgrid_describe(hgrid* hg, char* offset)
{
    switch (hg->type) {
    case GRIDHTYPE_1D:
        enkf_printf("%s  h type = 1D (no coords)\n", offset);
        break;
    case GRIDHTYPE_2D:
        enkf_printf("%s  h type = 2D (no coords)\n", offset);
        break;
    case GRIDHTYPE_RECTANGULAR:
        enkf_printf("%s  h type = RECTANGULAR\n", offset);
        enkf_printf("%s  periodic by X = %s\n", offset, (hg->periodic_i) ? "yes" : "no");
        break;
    case GRIDHTYPE_CURVILINEAR:
        enkf_printf("%s  h type = CURVILINEAR\n", offset);
#if defined(ENKF_PREP) || defined(ENKF_CALC)
        enkf_printf("%s  geographic = %s\n", offset, (hg->geographic) ? "yes" : "no");
        gxy_curv_printkdtreesize(hg->gxy, offset);
#endif
        break;
    case GRIDHTYPE_CURVILINEAR2:
        enkf_printf("%s  h type = CURVILINEAR2\n", offset);
#if defined(ENKF_PREP) || defined(ENKF_CALC)
        gxy_curv2_printkdtreesize(hg->gxy, offset);
#endif
        break;
    case GRIDHTYPE_UNSTRUCTURED:
        enkf_printf("%s  h type = UNSTRUCTURED\n", offset);
        break;
    default:
        enkf_printf("%s  h type = NONE\n", offset);
    }
    if (!isnan(hg->lonbase))
        enkf_printf("%s  longitude range = [%.3f, %.3f]\n", offset, hg->lonbase, hg->lonbase + 360.0);
    else
        enkf_printf("%s  longitude range = any\n", offset);
#if defined(ENKF_PREP) || defined(ENKF_CALC)
    if (hg->type == GRIDHTYPE_CURVILINEAR) {
        char offset2[SHORTSTRLEN];

        sprintf(offset2, "%s%s", offset, "  ");
        kd_printinfo(gxy_curv_gettree(hg->gxy), offset2);
    }
#endif
}

/**
 */
#if defined(ENKF_PREP) || defined(ENKF_CALC)
int hgrid_xy2fij(hgrid* hg, void* mask, double x, double y, double* fij)
{
    if (!isnan(hg->lonbase)) {
        x = hg->lonbase + fmod(x - hg->lonbase, 360.0);
        if (x < hg->lonbase)
            x += 360.0;
        if (x >= hg->lonbase + 360.0)   /* (rounding) */
            x = hg->lonbase;
    }

    if (hg->type == GRIDHTYPE_RECTANGULAR || hg->type == GRIDHTYPE_CURVILINEAR || hg->type == GRIDHTYPE_CURVILINEAR2) {
        int i1, i2, j1, j2;

        /*
         * fij[2] is redundant for structured grids. isnan(fij[2]) is used as
         * a test for structured/unstrctured grids in cmp_obs() in
         * enkf_prep.c:main().
         */
        fij[2] = NAN;

        if (hg->type == GRIDHTYPE_RECTANGULAR)
            gxy_rect_xy2fij(hg->gxy, x, y, fij);
        else if (hg->type == GRIDHTYPE_CURVILINEAR)
            (void) gxy_curv_xy2fij(hg->gxy, x, y, fij);
        else if (hg->type == GRIDHTYPE_CURVILINEAR2)
            (void) gxy_curv2_xy2fij(hg->gxy, x, y, fij);
        if (isnan(fij[0] + fij[1]))
            return STATUS_OUTSIDEGRID;

        /*
         * Checking that the observation is in watered point.
         *
         * Note that this section should be consistent with similar sections in
         * interpolate2d() and interpolate3d().
         */
        i1 = floor(fij[0]);
        i2 = ceil(fij[0]);
        j1 = floor(fij[1]);
        j2 = ceil(fij[1]);

        if (i1 == -1)
            i1 = (hg->periodic_i) ? hg->ni - 1 : i2;
        if (i2 == hg->ni)
            i2 = (hg->periodic_i) ? 0 : i1;
        if (j1 == -1)
            j1 = j2;
        if (j2 == hg->nj)
            j2 = j1;

        {
            int** numlevels = mask;

            if (numlevels[j1][i1] == 0 && numlevels[j1][i2] == 0 && numlevels[j2][i1] == 0 && numlevels[j2][i2] == 0) {
                fij[0] = NAN;
                fij[1] = NAN;
                return STATUS_LAND;
            }
        }
    } else if (hg->type == GRIDHTYPE_UNSTRUCTURED) {
        int* numlevels = mask;

        if (!gxy_unstr_xy2fij(hg->gxy, x, y, fij))
            return STATUS_OUTSIDEGRID;

        if (numlevels[(int) fij[0]] == 0 && numlevels[(int) fij[1]] == 0 && numlevels[(int) fij[2]] == 0) {
            fij[0] = NAN;
            fij[1] = NAN;
            fij[2] = NAN;
            return STATUS_LAND;
        }
    } else
        enkf_quit("programming error");

    return STATUS_OK;
}
#endif

/**
 */
#if defined(ENKF_PREP) || defined(ENKF_CALC)
void hgrid_ij2xy(hgrid* hg, int* ij, double* x, double* y)
{
    if (hg->type == GRIDHTYPE_NONE) {
        *x = NAN;
        *y = NAN;
    } else if (hg->type == GRIDHTYPE_RECTANGULAR) {
        int i = ij[0];
        int j = ij[1];

        if (i < 0 || j < 0 || i >= hg->ni || j >= hg->nj) {
            *x = NAN;
            *y = NAN;
        } else {
            *x = gxy_rect_getx(hg->gxy)[i];
            *y = gxy_rect_gety(hg->gxy)[j];
        }
    } else if (hg->type == GRIDHTYPE_CURVILINEAR) {
        int i = ij[0];
        int j = ij[1];

        if (i < 0 || j < 0 || i >= hg->ni || j >= hg->nj) {
            *x = NAN;
            *y = NAN;
        } else {
            *x = gxy_curv_getx(hg->gxy)[j][i];
            *y = gxy_curv_gety(hg->gxy)[j][i];
        }
    } else if (hg->type == GRIDHTYPE_CURVILINEAR2) {
        int i = ij[0];
        int j = ij[1];

        if (i < 0 || j < 0 || i >= hg->ni || j >= hg->nj) {
            *x = NAN;
            *y = NAN;
        } else {
            *x = gxy_curv2_getx(hg->gxy)[j][i];
            *y = gxy_curv2_gety(hg->gxy)[j][i];
        }
    } else if (hg->type == GRIDHTYPE_UNSTRUCTURED) {
        point* p = gxy_unstr_getpoint(hg->gxy, ij[0]);

        if (p == NULL) {
            *x = NAN;
            *y = NAN;
        } else {
            *x = p->x;
            *y = p->y;
        }
    } else
        enkf_quit("programming error");
}
#endif

#if defined(ENKF_CALC)
kdtree* hgrid_gettreeXYZ(hgrid* hg, int createifnull)
{
    char name[MAXSTRLEN];
    kdtree* tree;
    size_t n = 0;

    if (!createifnull || hg->nodetreeXYZ != NULL)
        return hg->nodetreeXYZ;

    snprintf(name, MAXSTRLEN - 4, "%s_XYZ", grid_getname(hg->parent));
    tree = kd_create(name, 3);

    /*
     * Count wet nodes first so shared memory size can be determined on all ranks
     */
    if (hg->type == GRIDHTYPE_RECTANGULAR || hg->type == GRIDHTYPE_CURVILINEAR || hg->type == GRIDHTYPE_CURVILINEAR2) {
        int** numlevels = grid_getnumlevels(hg->parent);
        double** x = (hg->type == GRIDHTYPE_CURVILINEAR) ? gxy_curv_getx(hg->gxy) : (hg->type == GRIDHTYPE_CURVILINEAR2) ? gxy_curv2_getx(hg->gxy) : NULL;
        size_t ii, nij = (size_t) hg->ni * hg->nj;

        for (ii = 0; ii < nij; ++ii) {
            if (numlevels[0][ii] == 0)
                continue;
            if (x != NULL && isnan(x[0][ii]))
                continue;
            n++;
        }
    } else if (hg->type == GRIDHTYPE_UNSTRUCTURED) {
        int* numlevels = grid_getnumlevels(hg->parent);
        size_t ii;

        for (ii = 0; ii < (size_t) hg->ni; ++ii)
            if (numlevels[ii] != 0)
                n++;
    } else
        enkf_quit("programming error");

#if defined(USE_SHMEM)
    {
        size_t kdsize = kd_getstoragesize(tree, n);
        void* storage = NULL;
        int ierror;

        assert(sizeof(MPI_Aint) == sizeof(size_t));
        if (sm_comm_rank == 0) {
            ierror = MPI_Win_allocate_shared(kdsize, sizeof(double), MPI_INFO_NULL, sm_comm, &storage, &hg->sm_comm_win_nodetreeXYZ);
            assert(ierror == MPI_SUCCESS);
            kd_setstorage(tree, n, storage, 1);
        } else {
            MPI_Aint my_size;
            int disp_unit;

            ierror = MPI_Win_allocate_shared(0, sizeof(double), MPI_INFO_NULL, sm_comm, &storage, &hg->sm_comm_win_nodetreeXYZ);
            assert(ierror == MPI_SUCCESS);
            ierror = MPI_Win_shared_query(hg->sm_comm_win_nodetreeXYZ, 0, &my_size, &disp_unit, &storage);
            assert(ierror == MPI_SUCCESS);
            assert((size_t) my_size == kdsize);
            kd_setstorage(tree, n, storage, 0);
            kd_syncsize(tree);
        }
    }
    if (sm_comm_rank == 0)
#endif
    {
        size_t* ids = malloc(n * sizeof(size_t));
        double* coords[3];
        size_t ii, k = 0;

        coords[0] = malloc(n * sizeof(double));
        coords[1] = malloc(n * sizeof(double));
        coords[2] = malloc(n * sizeof(double));

        if (hg->type == GRIDHTYPE_RECTANGULAR) {
            double* x = gxy_rect_getx(hg->gxy);
            double* y = gxy_rect_gety(hg->gxy);
            int** numlevels = grid_getnumlevels(hg->parent);
            size_t nij = (size_t) hg->ni * hg->nj;

            for (ii = 0; ii < nij; ++ii) {
                if (numlevels[0][ii] == 0)
                    continue;
                ids[k] = ii;
                if (hg->geographic) {
                    double ll[2] = { x[ii % hg->ni], y[ii / hg->ni] };
                    double xyz[3];

                    ll2xyz(ll, xyz);
                    coords[0][k] = xyz[0];
                    coords[1][k] = xyz[1];
                    coords[2][k] = xyz[2];
                } else {
                    coords[0][k] = x[ii % hg->ni];
                    coords[1][k] = y[ii / hg->ni];
                    coords[2][k] = 0.0;
                }
                k++;
            }
        } else if (hg->type == GRIDHTYPE_CURVILINEAR || hg->type == GRIDHTYPE_CURVILINEAR2) {
            double** x = (hg->type == GRIDHTYPE_CURVILINEAR) ? gxy_curv_getx(hg->gxy) : gxy_curv2_getx(hg->gxy);
            double** y = (hg->type == GRIDHTYPE_CURVILINEAR) ? gxy_curv_gety(hg->gxy) : gxy_curv2_gety(hg->gxy);
            int** numlevels = grid_getnumlevels(hg->parent);
            size_t nij = (size_t) hg->ni * hg->nj;
            int isgeo = (hg->type == GRIDHTYPE_CURVILINEAR2) ? 1 : hg->geographic;

            for (ii = 0; ii < nij; ++ii) {
                if (numlevels[0][ii] == 0 || isnan(x[0][ii]))
                    continue;
                ids[k] = ii;
                if (isgeo) {
                    double ll[2] = { x[0][ii], y[0][ii] };
                    double xyz[3];

                    ll2xyz(ll, xyz);
                    coords[0][k] = xyz[0];
                    coords[1][k] = xyz[1];
                    coords[2][k] = xyz[2];
                } else {
                    coords[0][k] = x[0][ii];
                    coords[1][k] = y[0][ii];
                    coords[2][k] = 0.0;
                }
                k++;
            }
        } else if (hg->type == GRIDHTYPE_UNSTRUCTURED) {
            int* numlevels = grid_getnumlevels(hg->parent);

            for (ii = 0; ii < (size_t) hg->ni; ++ii) {
                point* p;

                if (numlevels[ii] == 0)
                    continue;
                p = gxy_unstr_getpoint(hg->gxy, ii);
                ids[k] = ii;
                if (hg->geographic) {
                    double ll[2] = { p->x, p->y };
                    double xyz[3];

                    ll2xyz(ll, xyz);
                    coords[0][k] = xyz[0];
                    coords[1][k] = xyz[1];
                    coords[2][k] = xyz[2];
                } else {
                    coords[0][k] = p->x;
                    coords[1][k] = p->y;
                    coords[2][k] = 0.0;
                }
                k++;
            }
        }
        assert(k == n);
        kd_insertnodes(tree, n, coords, ids, NULL, 1);
        free(coords[0]);
        free(coords[1]);
        free(coords[2]);
        free(ids);
        kd_finalise(tree);
    }
#if defined(USE_SHMEM)
    MPI_Win_fence(0, hg->sm_comm_win_nodetreeXYZ);
#endif
    hg->nodetreeXYZ = tree;

    return hg->nodetreeXYZ;
}
#endif

/**
 */
#if defined(ENKF_CALC)
void hgrid_destroytreeXYZ(hgrid* hg)
{
    if (hg->nodetreeXYZ == NULL)
        return;
    kd_destroy(hg->nodetreeXYZ);
    hg->nodetreeXYZ = NULL;
#if defined(USE_SHMEM)
    if (hg->sm_comm_win_nodetreeXYZ != MPI_WIN_NULL) {
        MPI_Win_fence(0, hg->sm_comm_win_nodetreeXYZ);
        MPI_Win_free(&hg->sm_comm_win_nodetreeXYZ);
        assert(hg->sm_comm_win_nodetreeXYZ == MPI_WIN_NULL);
    }
#endif
}
#endif
