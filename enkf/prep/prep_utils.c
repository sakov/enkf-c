/******************************************************************************
 *
 * File:        prep_utils.c        
 *
 * Created:     12/2012
 *
 * Author:      Pavel Sakov
 *              Bureau of Meteorology
 *
 * Description:
 *
 * Revisions:
 *
 *****************************************************************************/

#include <stdlib.h>
#include <limits.h>
#include <stdio.h>
#include <string.h>
#include <float.h>
#include <math.h>
#include <assert.h>
#include "stringtable.h"
#include "ncw.h"
#include "kdtree.h"
#include "global.h"
#include "utils.h"
#include "ncutils.h"
#include "obsprm.h"
#include "grid.h"
#include "model.h"
#include "observations.h"
#include "allreaders.h"
#include "prep_utils.h"

#define NINC 5
#define QCFLAGVALMAX 31

/**
 */
static int obs_badob(observations* obs, int i)
{
    observation* o = &obs->data[i];

    if (o->status != STATUS_OK)
        return 0;
    /*
     * Note: in preparation for implementing vertical localisation it is now
     * allowed to have undefined values (NaNs) for o->depth and o->fk.
     */
    if (o->type < 0 || o->product < 0 || o->instrument < 0 || o->fid < 0 || o->batch < 0 || !isfinite(o->value) || fabs(o->value) > MAXOBSVAL || isnan(o->estd) || o->estd <= 0.0 || !isfinite(o->fij[0]) || !isfinite(o->fij[1]) || !isfinite(o->lon) || !isfinite(o->lat))
        return 1;
    return 0;
}

/**
 */
static void readobs(obssection* section, model* m, obsread_fn reader, observations* obs)
{
    int otid = obstype_getid(obs->nobstypes, obs->obstypes, section->type, 1);
    obstype* ot = &obs->obstypes[otid];
    grid* g = model_getgridbyid(m, ot->gridid);
    int nfiles = 0;
    char** fnames = NULL;
    int hasobs = 0;
    int i;

    nfiles = 0;
    get_obsfiles(section, &nfiles, &fnames);
    for (i = 0; i < nfiles; ++i) {
        int nobs0 = obs->nobs;
        int fid, j;

        enkf_printf("      reading %s:\n", fnames[i]);
        fid = st_add_ifabsent(obs->datafiles, fnames[i], -1);
        if (fid > SHRT_MAX)
            enkf_quit("too many observation data files (> %d)", SHRT_MAX);
        reader(fnames[i], fid, section, g, obs);

        enkf_printf("        # obs added = %d\n", obs->nobs - nobs0);
        if (obs->nobs > nobs0)
            hasobs = 1;
        for (j = nobs0; j < obs->nobs; ++j)
            obs->data[j].section = section->id;
        enkf_flush();
        free(fnames[i]);
    }
    free(fnames);

    if (section->mandatory && !hasobs)
        enkf_quit("no observations (unset MANDATORY = yes for this section to proceed)");
}

/** Add observations from a certain provider.
 *  This procedure contains generic/common operations done after reading the
 *  data.
 */
void obs_add(observations* obs, model* m, obssection* section)
{
    int nobs0 = obs->nobs;
    int otid = obstype_getid(obs->nobstypes, obs->obstypes, section->type, 1);
    obstype* ot = &obs->obstypes[otid];
    int applylog = model_getvarislog(m, model_getvarid(m, ot->varnames[0], 1));

    grid* g = model_getgridbyid(m, ot->gridid);

    double mindepth = NAN;
    double maxdepth = NAN;
    double zmin = NAN;
    double zmax = NAN;
    double ymin = NAN;
    double ymax = NAN;
    double footprint = 0.0;
    double varshift = 0.0;
    double varscale = 1.0;
    int stride = 0;
    obsread_fn reader;
    int i, ngood, npars;

    enkf_printf("    PRODUCT = %s, TYPE = %s, reader = %s\n", section->product, section->type, section->reader);
    st_add_ifabsent(obs->products, section->product, -1);

    /*
     * search for and take notice of parameters common for all readers, and
     * remove them from the parameter list
     */
    for (i = 0; i < section->npars; ++i) {
        if (strcasecmp(section->pars[i].name, "MINDEPTH") == 0) {
            if (!str2double(section->pars[i].value, &mindepth))
                enkf_quit("observation prm file: can not convert MINDEPTH = \"%s\" to double\n", section->pars[i].value);
            else {
                free(section->pars[i].name);
                free(section->pars[i].value);
                section->pars[i].name = NULL;
                section->pars[i].value = NULL;
            }
        } else if (strcasecmp(section->pars[i].name, "MAXDEPTH") == 0) {
            if (!str2double(section->pars[i].value, &maxdepth))
                enkf_quit("observation prm file: can not convert MAXDEPTH = \"%s\" to double\n", section->pars[i].value);
            else {
                free(section->pars[i].name);
                free(section->pars[i].value);
                section->pars[i].name = NULL;
                section->pars[i].value = NULL;
            }
        } else if (strcasecmp(section->pars[i].name, "ZMIN") == 0) {
            if (!str2double(section->pars[i].value, &zmin))
                enkf_quit("observation prm file: can not convert ZMIN = \"%s\" to double\n", section->pars[i].value);
            else {
                free(section->pars[i].name);
                free(section->pars[i].value);
                section->pars[i].name = NULL;
                section->pars[i].value = NULL;
            }
        } else if (strcasecmp(section->pars[i].name, "ZMAX") == 0) {
            if (!str2double(section->pars[i].value, &zmax))
                enkf_quit("observation prm file: can not convert ZMAX = \"%s\" to double\n", section->pars[i].value);
            else {
                free(section->pars[i].name);
                free(section->pars[i].value);
                section->pars[i].name = NULL;
                section->pars[i].value = NULL;
            }
        } else if (strcasecmp(section->pars[i].name, "YMIN") == 0) {
            if (!str2double(section->pars[i].value, &ymin))
                enkf_quit("observation prm file: can not convert YMIN = \"%s\" to double\n", section->pars[i].value);
            else {
                free(section->pars[i].name);
                free(section->pars[i].value);
                section->pars[i].name = NULL;
                section->pars[i].value = NULL;
            }
        } else if (strcasecmp(section->pars[i].name, "YMAX") == 0) {
            if (!str2double(section->pars[i].value, &ymax))
                enkf_quit("observation prm file: can not convert YMAX = \"%s\" to double\n", section->pars[i].value);
            else {
                free(section->pars[i].name);
                free(section->pars[i].value);
                section->pars[i].name = NULL;
                section->pars[i].value = NULL;
            }
        } else if (strcasecmp(section->pars[i].name, "FOOTPRINT") == 0) {
            if (!str2double(section->pars[i].value, &footprint))
                enkf_quit("observation prm file: can not convert FOOTPRINT = \"%s\" to double\n", section->pars[i].value);
            else {
                free(section->pars[i].name);
                free(section->pars[i].value);
                section->pars[i].name = NULL;
                section->pars[i].value = NULL;
            }
        } else if (strcasecmp(section->pars[i].name, "VARSHIFT") == 0) {
            if (!str2double(section->pars[i].value, &varshift))
                enkf_quit("observation prm file: can not convert VARSHIFT = \"%s\" to double\n", section->pars[i].value);
            else {
                free(section->pars[i].name);
                free(section->pars[i].value);
                section->pars[i].name = NULL;
                section->pars[i].value = NULL;
            }
        } else if (strcasecmp(section->pars[i].name, "VARSCALE") == 0) {
            if (!str2double(section->pars[i].value, &varscale))
                enkf_quit("observation prm file: can not convert VARSCALE = \"%s\" to double\n", section->pars[i].value);
            else {
                free(section->pars[i].name);
                free(section->pars[i].value);
                section->pars[i].name = NULL;
                section->pars[i].value = NULL;
            }
        } else if (strcasecmp(section->pars[i].name, "STRIDE") == 0) {
            if (!str2int(section->pars[i].value, &stride))
                enkf_quit("observation prm file: can not convert STRIDE = \"%s\" to double\n", section->pars[i].value);
            else {
                free(section->pars[i].name);
                free(section->pars[i].value);
                section->pars[i].name = NULL;
                section->pars[i].value = NULL;
            }
        }
        /*
         * for historic compatibility; now use "STRIDE" instead of "THIN"
         */
        else if (strcasecmp(section->pars[i].name, "THIN") == 0) {
            if (!str2int(section->pars[i].value, &stride))
                enkf_quit("observation prm file: can not convert THIN = \"%s\" to double\n", section->pars[i].value);
            else {
                free(section->pars[i].name);
                free(section->pars[i].value);
                section->pars[i].name = NULL;
                section->pars[i].value = NULL;
            }
        } else if (strcasecmp(section->pars[i].name, "LOCATION_BASED_THINNING_TYPE") == 0) {
            if (strcasecmp(section->pars[i].value, "XY") == 0)
                obs->location_based_thinning_type[section->id] = LOCATIONTHINNINGTYPE_XY;
            else if (strcasecmp(section->pars[i].value, "XYZ") == 0)
                obs->location_based_thinning_type[section->id] = LOCATIONTHINNINGTYPE_XYZ;
            else if (strcasecmp(section->pars[i].value, "CELL") == 0)
                obs->location_based_thinning_type[section->id] = LOCATIONTHINNINGTYPE_CELL;
            else {
                int value;

                if (str2bool(section->pars[i].value, &value) && value == 0)
                    obs->location_based_thinning_type[section->id] = LOCATIONTHINNINGTYPE_NIL;
                else
                    enkf_quit("%s: LOCATION_BASED_THINNING_TYPE: unknown thinning type \"%s\"", section->prmfname, section->pars[i].value);
            }
            free(section->pars[i].name);
            free(section->pars[i].value);
            section->pars[i].name = NULL;
            section->pars[i].value = NULL;
        }
    }
    /*
     * compact parameters
     */
    npars = 0;
    for (i = 0; i < section->npars; ++i) {
        if (section->pars[i].name != NULL) {
            section->pars[npars].name = section->pars[i].name;
            section->pars[npars].value = section->pars[i].value;
            npars++;
        }
    }
    section->npars = npars;

    reader = get_obsreadfn(section);
    readobs(section, m, reader, obs);   /* add the data to obs */

    {
        double lonbase = grid_getlonbase(g);

        if (!isnan(lonbase)) {
            for (i = nobs0; i < obs->nobs; ++i) {
                observation* o = &obs->data[i];

                if (o->lon < lonbase)
                    o->lon += 360.0;
                else if (o->lon >= lonbase + 360.0)
                    o->lon -= 360.0;
            }
        }
    }

    enkf_printf("      section summary:\n");

    /*
     * common checks
     */
    if (obs->nobs - nobs0 > 0) {
        int ninf = 0;
        int nmin = 0;
        int nmax = 0;
        int noutow = 0;
        int noutod = 0;
        int nland = 0;
        int nshallow = 0;
        int nthin = 0;
        int nexcluded = 0;
        int n;

        enkf_printf("        id = %d - %d\n", nobs0, obs->nobs - 1);
        for (i = nobs0; i < obs->nobs; ++i) {
            observation* o = &obs->data[i];

            if (o->status != STATUS_OK)
                continue;
            if (o->time - obs->da_time < ot->obswindow_min) {
                o->status = STATUS_OUTSIDEOBSWINDOW;
                noutow++;
                continue;
            }
            if (o->time - obs->da_time >= ot->obswindow_max) {
                o->status = STATUS_OUTSIDEOBSWINDOW;
                noutow++;
                continue;
            }
            o->value *= varscale;
            o->value += varshift;
            if (!isfinite(o->value)) {
                o->status = STATUS_RANGE;
                ninf++;
                continue;
            }
            if (o->value < ot->allowed_min) {
                o->status = STATUS_RANGE;
                nmin++;
                continue;
            }
            if (o->value > ot->allowed_max) {
                o->status = STATUS_RANGE;
                nmax++;
                continue;
            }
            if (o->lon <= ot->xmin || o->lon >= ot->xmax || o->lat <= ot->ymin || o->lat >= ot->ymax || o->depth < ot->zmin || o->depth > ot->zmax || o->lat <= ymin || o->lat >= ymax || o->depth < zmin || o->depth > zmax) {
                o->status = STATUS_OUTSIDEOBSDOMAIN;
                noutod++;
                continue;
            }
            {
                void* depth = grid_getdepth(g);

                if (depth != NULL) {
                    /*
                     * need fabsf() here because some models have negative depths
                     */
                    o->model_depth = fabsf(grid_interpolate2d(g, o->fij, depth));
                    if (!isfinite(o->model_depth) || o->model_depth == 0 || o->depth > o->model_depth) {
                        o->status = STATUS_LAND;
                        nland++;
                        continue;
                    }
                } else if (grid_island(g, o->fij, o->fk)) {
                    o->status = STATUS_LAND;
                    nland++;
                    continue;
                }
            }
            if (isfinite(mindepth)) {
                if (grid_getdepth(g) == NULL)
                    enkf_quit("MINDEPTH specified for the obs reader, but no depth specified for grid \"%s\"", grid_getname(g));
                if (o->model_depth < mindepth || !isfinite(o->model_depth)) {
                    o->status = STATUS_SHALLOW;
                    nshallow++;
                    continue;
                }
            }
            if (isfinite(maxdepth)) {
                if (grid_getdepth(g) == NULL)
                    enkf_quit("MAXDEPTH specified for the obs reader, but no depth specified for grid \"%s\"", grid_getname(g));
                if (o->model_depth > maxdepth || !isfinite(o->model_depth)) {
                    o->status = STATUS_SHALLOW;
                    nshallow++;
                    continue;
                }
            }
            if (stride > 1 && (i - nobs0) % stride != 0) {
                o->status = STATUS_THINNED;
                nthin++;
                continue;
            }

            if (footprint > 0.0)
                o->footprint = footprint;
            else
                o->footprint = 0.0;
        }

        for (n = 0; n < ot->nexclude; ++n) {
            obsregion* r = &ot->exclude[n];

            if (r->maskfname == NULL) {
                for (i = nobs0; i < obs->nobs; ++i) {
                    observation* o = &obs->data[i];

                    if (o->status != STATUS_OK)
                        continue;
                    if (inloninterval(o->lon, r->x1, r->x2) && o->lat >= r->y1 && o->lat <= r->y2) {
                        o->status = STATUS_EXCLUDED;
                        nexcluded++;
                    }
                }
            } else {
                int mvid = model_getvarid(m, obs->obstypes[otid].varnames[0], 1);
                int* mask = NULL;
                int ncid, varid;
                int ni, nj;

                ncw_open(r->maskfname, NC_NOWRITE, &ncid);
                ncw_inq_varid(ncid, r->maskvarname, &varid);

                model_getvargridsize(m, mvid, &ni, &nj, NULL);
                if (nj > 0) {
                    int nij = ni * nj;

                    ncw_check_varsize(ncid, varid, nij);
                    mask = malloc(nij * sizeof(int));
                    ncw_get_var_int(ncid, varid, mask);

                    for (i = nobs0; i < obs->nobs; ++i) {
                        observation* o = &obs->data[i];
                        int oi, oj;

                        if (o->status != STATUS_OK)
                            continue;
                        oi = (int) o->fij[0];
                        oj = (int) o->fij[1];
                        if (oi == ni)
                            oi--;
                        if (oj == nj)
                            oj--;
                        if (mask[oj * ni + oi] != 0) {
                            o->status = STATUS_EXCLUDED;
                            nexcluded++;
                        }
                    }
                } else
                    enkf_quit("region mask not implmented for unstructured grids");
                ncw_close(ncid);
                free(mask);
            }
        }

        if (applylog) {
            for (i = nobs0; i < obs->nobs; ++i) {
                observation* o = &obs->data[i];

                if (o->status != STATUS_OK)
                    continue;
                o->value = log10(o->value);
                if (!isfinite(o->value)) {
                    o->status = STATUS_RANGE;
                    ninf++;
                }
            }
        }

        if (noutow > 0)
            enkf_printf("          %d observations outside obs. window\n", noutow);
        if (noutod > 0)
            enkf_printf("          %d obbservations outside obs. domain\n", noutod);
        if (ninf > 0)
            enkf_printf("          %d observations not finite\n", ninf);
        if (nmin > 0)
            enkf_printf("          %d observations below allowed minimum of %.4g\n", nmin, ot->allowed_min);
        if (nmax > 0)
            enkf_printf("          %d observations above allowed maximum of %.4g\n", nmax, ot->allowed_max);
        if (nland > 0)
            enkf_printf("          %d observations on land\n", nland);
        if (nshallow > 0)
            enkf_printf("          %d observations in shallow areas\n", nshallow);
        if (nthin > 0)
            enkf_printf("          %d observations thinned\n", nthin);
        if (nexcluded > 0)
            enkf_printf("          %d observations in excluded regions\n", nexcluded);
    }

    obs->compacted = 0;
    enkf_printf("        total %d observations\n", obs->nobs - nobs0);
    for (ngood = 0, i = nobs0; i < obs->nobs; ++i)
        if (obs->data[i].status == STATUS_OK)
            ngood++;
    enkf_printf("        %d valid observations\n", ngood);

    /*
     * report time range 
     */
    if (obs->nobs - nobs0 > 0) {
        double day_min = DBL_MAX;
        double day_max = -DBL_MAX;

        for (i = nobs0; i < obs->nobs; ++i) {
            observation* o = &obs->data[i];

            if (!isnan(o->time))
                o->time -= obs->da_time;
            else
                o->time = 0.0;
            if (o->status != STATUS_OK)
                continue;
            if (o->time < day_min)
                day_min = o->time;
            if (o->time > day_max)
                day_max = o->time;
        }
        if (day_min <= day_max) {
            enkf_printf("        min day = %.3f\n", day_min);
            enkf_printf("        max day = %.3f\n", day_max);
        }
    }

    if (obs->nobs - nobs0 > 0 && applylog && section->nestds == 0)
        enkf_quit("%s: observation error must be specified explicitly for observations of type associated with log-transformed model variables", ot->name);

    /*
     * add specified errors 
     */
    if (obs->nobs - nobs0 > 0 && section->nestds > 0) {
        int o;

        for (i = 0; i < section->nestds; ++i) {
            std_entry* estd = &section->estds[i];

            if (estd->type == STDTYPE_VALUE) {
                double v = ((double*) estd->data)[0];

                if (estd->op == ARITHMETIC_EQ)
                    enkf_printf("      setting error_std to %.3g\n", v);
                else if (estd->op == ARITHMETIC_PLUS)
                    enkf_printf("      adding error_std of %.3g\n", v);
                else if (estd->op == ARITHMETIC_MULT)
                    enkf_printf("      multiplying error_std by %.3g\n", v);
                else if (estd->op == ARITHMETIC_MIN)
                    enkf_printf("      setting minimum error_std to %.3g\n", v);
                else if (estd->op == ARITHMETIC_MAX)
                    enkf_printf("      setting maximum error_std to %.3g\n", v);
                else
                    enkf_quit("programming error");

                for (o = nobs0; o < obs->nobs; ++o) {
                    observation* oo = &obs->data[o];

                    if (oo->status != STATUS_OK)
                        continue;
                    if (estd->op == ARITHMETIC_EQ)
                        oo->estd = v;
                    else if (estd->op == ARITHMETIC_PLUS)
                        oo->estd = sqrt(oo->estd * oo->estd + v * v);
                    else if (estd->op == ARITHMETIC_MULT)
                        oo->estd *= v;
                    else if (estd->op == ARITHMETIC_MIN)
                        oo->estd = (oo->estd < v) ? v : oo->estd;
                    else if (estd->op == ARITHMETIC_MAX)
                        oo->estd = (oo->estd > v) ? v : oo->estd;
                    else
                        enkf_quit("programming error");
                }
            } else if (estd->type == STDTYPE_FILE) {
                char* fname = (char*) estd->data;
                int ni, nj, nk;

                if (estd->op == ARITHMETIC_EQ)
                    enkf_printf("      setting error_std to %s from %s\n", estd->varname, fname);
                else if (estd->op == ARITHMETIC_PLUS)
                    enkf_printf("      adding error_std of %s from %s\n", estd->varname, fname);
                else if (estd->op == ARITHMETIC_MULT)
                    enkf_printf("      multiplying error_std by %s from %s\n", estd->varname, fname);
                else if (estd->op == ARITHMETIC_MIN)
                    enkf_printf("      setting minimum error_std to %s from %s\n", estd->varname, fname);
                else if (estd->op == ARITHMETIC_MAX)
                    enkf_printf("      setting maximum error_std to %s from %s\n", estd->varname, fname);
                else
                    enkf_quit("programming error");

                grid_getsize(g, &ni, &nj, &nk);

                if (ot->issurface) {
                    void* v;

                    if (grid_isstructured(g)) {
                        v = alloc2d(nj, ni, sizeof(float));
                        ncu_readfield(fname, estd->varname, -1, grid_getsurflayerid(g), ni, nj, nk, ((float**) v)[0]);
                    } else {
                        v = calloc(ni, sizeof(float));
                        ncu_readfield(fname, estd->varname, -1, grid_getsurflayerid(g), ni, 0, nk, v);
                    }
                    for (o = nobs0; o < obs->nobs; ++o) {
                        observation* oo = &obs->data[o];
                        float vv;

                        if (oo->status != STATUS_OK)
                            continue;

                        vv = grid_interpolate2d(g, oo->fij, v);
                        if (estd->op == ARITHMETIC_EQ)
                            oo->estd = vv;
                        else if (estd->op == ARITHMETIC_PLUS)
                            oo->estd = sqrt(oo->estd * oo->estd + vv * vv);
                        else if (estd->op == ARITHMETIC_MULT)
                            oo->estd *= vv;
                        else if (estd->op == ARITHMETIC_MIN)
                            oo->estd = (oo->estd < vv) ? vv : oo->estd;
                        else if (estd->op == ARITHMETIC_MAX)
                            oo->estd = (oo->estd > vv) ? vv : oo->estd;
                        else
                            enkf_quit("programming error");
                    }
                    free(v);
                } else {
                    void* v;

                    if (grid_isstructured(g)) {
                        v = alloc3d(nk, nj, ni, sizeof(float));
                        ncu_read3dfield(fname, estd->varname, -1, ni, nj, nk, ((float***) v)[0][0]);
                    } else {
                        v = alloc2d(nk, ni, sizeof(float));
                        ncu_read3dfield(fname, estd->varname, -1, ni, 0, nk, ((float**) v)[0]);
                    }
                    for (o = nobs0; o < obs->nobs; ++o) {
                        observation* oo = &obs->data[o];
                        float vv;

                        if (oo->status != STATUS_OK)
                            continue;

                        vv = (float) grid_interpolate3d(g, oo->fij, oo->fk, v);
                        if (estd->op == ARITHMETIC_EQ)
                            oo->estd = vv;
                        else if (estd->op == ARITHMETIC_PLUS)
                            oo->estd = sqrt(oo->estd * oo->estd + vv * vv);
                        else if (estd->op == ARITHMETIC_MULT)
                            oo->estd *= vv;
                        else if (estd->op == ARITHMETIC_MIN)
                            oo->estd = (oo->estd < vv) ? vv : oo->estd;
                        else if (estd->op == ARITHMETIC_MAX)
                            oo->estd = (oo->estd > vv) ? vv : oo->estd;
                        else
                            enkf_quit("programming error");
                    }
                    free(v);
                }
            }
        }
    }
    fflush(stdout);

    /*
     * (o->time is relative to da_time at this point; NaN times have been set
     * to 0)
     */
    if (isfinite(ot->errordoublingtime)) {
        for (i = nobs0; i < obs->nobs; ++i) {
            observation* o = &obs->data[i];

            if (o->status != STATUS_OK)
                continue;
            o->estd *= pow(2.0, fabs(o->time) / ot->errordoublingtime);
        }
    }

    for (i = nobs0; i < obs->nobs; ++i) {
        if (obs_badob(obs, i)) {
            enkf_printf("        bad observation detected: ");
            obs_printob(obs, i);
            enkf_quit("bad observation");
        }
    }
}

/**
 */
int obs_checkforland(observations* obs, model* m)
{
    int hasland = 0;
    grid* g = NULL;
    int type_prev;
    int i;

    for (i = 0, type_prev = -1; i < obs->nobs; ++i) {
        observation* o = &obs->data[i];

        if (o->type != type_prev) {
            obstype* ot = &obs->obstypes[o->type];
            int vid = model_getvarid(m, ot->varnames[0], 1);

            g = model_getvargrid(m, vid);
        }

        if (grid_island(g, o->fij, o->fk)) {
            o->status = STATUS_LAND;
            hasland = 1;
        }
        type_prev = o->type;
    }

    return hasland;
}

/**
 */
void get_obsfiles(obssection* section, int* nfiles, char*** fnames)
{
    int i;

    for (i = 0; i < section->nfiles; ++i)
        if (!find_files(section->fnames[i], nfiles, fnames))
            enkf_quit("no files \"%s\" found", section->fnames[i]);
}

/**
 */
void print_obsstats(observations* obs, observations* sobs)
{
    int i;

    if (sobs == NULL)
        sobs = obs;

    enkf_printf("    type    #used    #dropped #out_grd #out_obs #out_wnd #land    #shallow #badbatch#badvalue#thinned #excluded#superobs\n");
    enkf_printf("    -----------------------------------------------------------------------------------------------------------\n");
    for (i = 0; i < obs->nobstypes; ++i) {
        obstype* ot = &obs->obstypes[i];

        enkf_printf("    %-7s %-8d %-8d %-8d %-8d %-8d %-8d %-8d %-8d %-8d %-8d %-8d %-8d\n", ot->name, ot->ngood, ot->nobs - ot->ngood, ot->noutside_grid, ot->noutside_obsdomain, ot->noutside_obswindow, ot->nland, ot->nshallow, ot->nbadbatch, ot->nrange, ot->nthinned, ot->nexcluded, sobs->obstypes[i].nobs);
    }
    enkf_printf("    total   %-8d %-8d %-8d %-8d %-8d %-8d %-8d %-8d %-8d %-8d %-8d %-8d\n", obs->ngood, obs->nobs - obs->ngood, obs->noutside_grid, obs->noutside_obsdomain, obs->noutside_obswindow, obs->nland, obs->nshallow, obs->nbadbatch, obs->nrange, obs->nthinned, obs->nexcluded, sobs->nobs);
}

#define NLONNAMES 4
char* LONNAMES[] = { "lon",
    "longitude",
    "Longitude",
    "LONGITUDE"
};

/**
 */
char* get_lonname(int ncid, char* lonname)
{
    int i;

    if (lonname != NULL) {
        ncw_inq_varid(ncid, lonname, &i);
        return lonname;
    }
    for (i = 0; i < NLONNAMES; ++i)
        if (ncw_var_exists(ncid, LONNAMES[i]))
            return LONNAMES[i];

    return NULL;
}

#define NLATNAMES 4
static char* LATNAMES[] = { "lat",
    "latitude",
    "Latitude",
    "LATITUDE"
};

/**
 */
char* get_latname(int ncid, char* latname)
{
    int i;

    if (latname != NULL) {
        ncw_inq_varid(ncid, latname, &i);
        return latname;
    }
    for (i = 0; i < NLATNAMES; ++i)
        if (ncw_var_exists(ncid, LATNAMES[i]))
            return LATNAMES[i];

    return NULL;
}

#define NZNAMES 4
static char* ZNAMES[] = { "z",
    "depth",
    "Depth",
    "DEPTH"
};

/**
 */
char* get_zname(int ncid, char* zname)
{
    int i;

    if (zname != NULL) {
        ncw_inq_varid(ncid, zname, &i);
        return zname;
    }
    for (i = 0; i < NZNAMES; ++i)
        if (ncw_var_exists(ncid, ZNAMES[i]))
            return ZNAMES[i];

    return NULL;
}

#define NTNAMES 4
static char* TNAMES[] = { "t",
    "time",
    "Time",
    "TIME"
};

/**
 */
static void get_timenames(int ncid, int* varids, char** timenames)
{
    int i, nfound;

    if (timenames[0] != NULL) {
        if (timenames[1] != NULL)
            ncw_inq_varid(ncid, timenames[1], &varids[1]);
        ncw_inq_varid(ncid, timenames[0], &varids[0]);
        nfound = (timenames[1] == NULL) ? 1 : 2;
    } else {
        for (i = 0, nfound = 0; i < NTNAMES; ++i) {
            if (ncw_var_exists(ncid, TNAMES[i])) {
                ncw_inq_varid(ncid, TNAMES[i], &varids[0]);
                timenames[0] = strdup(TNAMES[i]);
                nfound = 1;
                break;
            }
        }
    }

    if (nfound == 0)
        enkf_quit("%s: no time variable found", ncw_get_path(ncid));
    if (nfound == 2) {
        size_t size[2];

        for (i = 0; i < 2; ++i)
            ncw_inq_varsize(ncid, varids[i], &size[i]);
        if (size[1] == 1)
            return;
        if (size[1] > 1 && size[0] == 1) {
            char* tmpc = timenames[0];
            int tmpi = varids[0];

            timenames[0] = timenames[1];
            timenames[1] = tmpc;
            varids[0] = varids[1];
            varids[1] = tmpi;

            return;
        }
        enkf_quit("%s: both possible time variables \"%s\" and \"%s\" have size greater than 1", ncw_get_path(ncid), timenames[0], timenames[1]);
    }
}

/** Returns scaling multiple to convert time units to days.
 */
static double tunits2days(char* tunits)
{
    double mult = NAN;

    if (strchr(tunits, ' ') != NULL)
        enkf_quit("tunits2days(): the input = \"%s\" is not supposed to contain spaces", tunits);
    if (strncasecmp(tunits, "sec", 3) == 0)
        mult = 1.0 / 86400.0;
    else if (strncasecmp(tunits, "hou", 3) == 0)
        mult = 1.0 / 24.0;
    else if (strncasecmp(tunits, "day", 3) == 0)
        mult = 1.0;
    else
        enkf_quit("can not convert \"%s\" to days", tunits);

    return mult;
}

/** Reads observation time. Can handle compound time represented as sum of
 ** a base time (of size 1) and offset time.
 * @param section - section data for the block of observations
 * @param ncid - input data file
 * @param size - output: length of the time vector
 * @param time - output: time vector
 */
void get_time(obssection* section, int ncid, size_t* size, double** time)
{
    char* timenames[2] = { NULL, NULL };
    int varids[2] = { -1, -1 };
    char tunits[MAXSTRLEN];
    double tunits_multiple = NAN, tunits_offset = 0.0;
    int i;

    for (i = 0; i < section->npars; ++i) {
        if (strcasecmp(section->pars[i].name, "TIMENAME") == 0) {
            free(timenames[0]);
            free(timenames[1]);
            timenames[0] = strdup(section->pars[i].value);
            timenames[1] = NULL;
        } else if (strcasecmp(section->pars[i].name, "TIMENAMES") == 0) {
            char seps[] = " ,";
            char* line = strdup(section->pars[i].value);
            char* token;

            free(timenames[0]);
            free(timenames[1]);
            timenames[1] = NULL;
            token = strtok(line, seps);
            if (token == NULL)
                enkf_quit("%s: no entries found after TIMENAMES", section->prmfname);
            timenames[0] = strdup(token);
            token = strtok(NULL, seps);
            if (token != NULL)
                timenames[1] = strdup(token);
            free(line);
        }
    }
    get_timenames(ncid, varids, timenames);
    if (timenames[1] != NULL) {
        double offset = 0.0;

        ncw_get_att_text_n(ncid, varids[1], "units", tunits, sizeof(tunits));
        tunits_convert(tunits, &tunits_multiple, &tunits_offset);
        ncu_readvardouble(ncid, varids[1], 1, &offset);
        tunits_offset = offset * tunits_multiple + tunits_offset;
    }
    if (enkf_geophysical) {
        ncw_get_att_text_n(ncid, varids[0], "units", tunits, sizeof(tunits));
        if (timenames[1] != NULL)
            tunits_multiple = tunits2days(tunits);
        else
            tunits_convert(tunits, &tunits_multiple, &tunits_offset);
    } else {
        tunits_multiple = 1.0;
        tunits_offset = 0.0;
    }
    ncw_inq_varsize(ncid, varids[0], size);
    if (*size == 0)
        enkf_quit("get_time(): \"%s\": zero-length time variable", ncw_get_path(ncid));
    *time = malloc(*size * sizeof(double));
    ncu_readvardouble(ncid, varids[0], *size, *time);
    for (i = 0; i < *size; ++i)
        (*time)[i] = (*time)[i] * tunits_multiple + tunits_offset;

    free(timenames[0]);
    free(timenames[1]);
}

#define NINSTNAMES 6
static char* INSTNAMES[] = { "instrument",
    "Instrument",
    "INSTRUMENT",
    "platform",
    "Platform",
    "PLATFORM"
};

/** Try getting the instrument tag from a number of default attributes, first
 ** for the specified variable (if not NULL), and then global
 */
int get_insttag(int ncid, char* varname, char* insttag)
{
    int i;

    if (varname != NULL) {
        int varid;

        ncw_inq_varid(ncid, varname, &varid);
        for (i = 0; i < NINSTNAMES; ++i) {
            if (ncw_att_exists(ncid, varid, INSTNAMES[i])) {
                nc_type type;
                size_t len;

                ncw_inq_att(ncid, varid, INSTNAMES[i], &type, &len);
                if (type == NC_CHAR && len < MAXSTRLEN) {
                    ncw_get_att_text_n(ncid, varid, INSTNAMES[i], insttag, MAXSTRLEN);
                    return 1;
                }
            }
        }
    }
    for (i = 0; i < NINSTNAMES; ++i) {
        if (ncw_att_exists(ncid, NC_GLOBAL, INSTNAMES[i])) {
            nc_type type;
            size_t len;

            ncw_inq_att(ncid, NC_GLOBAL, INSTNAMES[i], &type, &len);
            if (type == NC_CHAR && len < MAXSTRLEN) {
                ncw_get_att_text_n(ncid, NC_GLOBAL, INSTNAMES[i], insttag, MAXSTRLEN);
                return 1;
            }
        }
    }

    return 0;
}

/**
 */
void get_qcflags(obssection* section, int* nqcflagvars, char*** qcflagvarnames, uint32_t** qcflagmasks)
{
    int i;

    assert(*nqcflagvars == 0);
    assert(*qcflagvarnames == NULL);
    assert(*qcflagmasks == NULL);

    for (i = 0; i < section->npars; ++i) {
        if (strcasecmp(section->pars[i].name, "QCFLAGVARNAME") == 0 || strcasecmp(section->pars[i].name, "QCFLAGNAME") == 0) {
            if (*nqcflagvars % NINC == 0)
                *qcflagvarnames = realloc(*qcflagvarnames, (*nqcflagvars + NINC) * sizeof(char*));
            (*qcflagvarnames)[*nqcflagvars] = section->pars[i].value;

            /*
             * make sure that the entry "QCFLAGVARNAME" or "QCFLAGNAME" is
             * followed by "QCFLAGVALS"
             */
            if (section->npars == i + 1 || strcasecmp(section->pars[i + 1].name, "QCFLAGVALS") != 0)
                enkf_quit("%s: parameter \"%s\" must be followed by parameter \"QCFLAGVALS\"\n", section->prmfname, section->pars[i].name);
        } else if (strcasecmp(section->pars[i].name, "QCFLAGVALS") == 0) {
            char seps[] = " ,";
            char* line0 = strdup(section->pars[i].value);
            char* line = line0;
            char* token;
            int val;
            int ii;

            if (i == 0 || (strcasecmp(section->pars[i - 1].name, "QCFLAGVARNAME") != 0 && strcasecmp(section->pars[i - 1].name, "QCFLAGNAME") != 0))
                enkf_quit("%s: parameter \"QCFLAGVALS\" must be preceeded by parameter \"QCFLAGVARNAME\"\n", section->prmfname);

            if (*nqcflagvars % NINC == 0)
                *qcflagmasks = realloc(*qcflagmasks, (*nqcflagvars + NINC) * sizeof(uint32_t));

            (*qcflagmasks)[*nqcflagvars] = 0;
            while ((token = strtok(line, seps)) != NULL) {
                if (!str2int(token, &val))
                    enkf_quit("%s: could not convert QCFLAGVALS entry \"%s\" to integer", section->prmfname, token);
                if (val < 0 || val > 31)
                    enkf_quit("%s: QCFLAGVALS entry = %d (supposed to be in [0,31] interval", section->prmfname, val);
                (*qcflagmasks)[*nqcflagvars] |= 1u << val;
                line = NULL;
            }
            free(line0);
            if ((*qcflagmasks)[*nqcflagvars] == 0)
                enkf_quit("%s: no valid flag entries found after QCFLAGVALS\n", section->prmfname);
            enkf_printf("        QCFLAGVARNAME = %s\n", (*qcflagvarnames)[*nqcflagvars]);
            enkf_printf("        QCFLAG values used =");
            for (ii = 0; ii <= QCFLAGVALMAX; ++ii)
                if ((*qcflagmasks)[*nqcflagvars] & (1u << ii))
                    enkf_printf(" %d", ii);
            enkf_printf("\n");
            (*nqcflagvars)++;
        }
    }
}

/**
 */
void describe_commonreaderparams(void)
{
    enkf_printf("  Parameters common to all readers:\n\
    - VARSCALE (-)\n\
        scale factor (applied before VARSHIFT)\n\
    - VARSHIFT (-)\n\
        data offset to be added (e.g. -273.15 to convert from K to C)\n\
    - FOOTPRINT (-)\n\
        footprint of observations in km\n\
    - MINDEPTH (-)\n\
        minimal allowed model depth\n\
    - MAXDEPTH (-)\n\
        maximal allowed model depth\n\
    - STRIDE (-)\n\
        stride interval\n\
    - YMIN (-)\n\
        minimal allowed latitude\n\
    - YMAX (-)\n\
        maximal allowed latitude\n\
    - ZMIN (-)\n\
        minimal allowed depth\n\
    - ZMAX (-)\n\
        maximal allowed depth\n");
}

/**
 */
void describe_commongenericreaderparams(void)
{
    enkf_printf("\n\
  There are a number of parameters that must (marked below with \"+\") or may (\"-\")\n\
  be specified in the corresponding section of the observation data parameter file.\n\
  For non-specified parameters a list of default variable names will be checked and\n\
  the first matching variable will be used as the paramater value.\n\
\n\
  Each parameter needs to be entered as follows:\n\
    PARAMETER <name> = <value> ...\n\
\n\
  Parameters common to generic readers:\n\
    - VARNAME (+)\n\
    - TIMENAME (+) (\"t\" | \"[tT]ime\" | \"TIME\")\n\
    - or TIMENAMES (+) (when time = base_time + offset)\n\
    - LONNAME (+) (\"lon\" | \"[lL]ongitude\" | \"LONGITUDE\")\n\
    - LATNAME (+) (\"lat\" | \"[lL]atitude\" | \"LATITUDE\")\n\
    - ZNAME (+) (\"z\" | \"[dD]epth\" | \"DEPTH\") | ZVALUE (+)\n\
        \"ZNAME\" is needed for 3D data, \"ZVALUE\" for 2D data (can be NaN)\n\
    - STDNAME (-) (\"std\")\n\
        dispersion of the collated data\n\
    - ESTDNAME (-) (\"error_std\")\n\
        error STD; if absent then needs to be specified in the corresponding\n\
        section of the observation data parameter file\n\
    - BATCHNAME (-) (\"batch\")\n\
        name of the variable used for batch ID (e.g. \"pass\" for SLA)\n\
    - INSTRUMENT (-)\n\
        instrument string that will be used for calculating instrument stats\n\
        (overrides the global attribute \"instrument\" in the data file)\n\
    - INSTATTNAME (-)\n\
        name of the global attribute for the instrument string\n\
    - INSTPREFIX (-)\n\
        prefix that will be added in front of the instrument string\n\
    - QCFLAGNAME (-)\n\
        name of the QC flag variable, possible values 0 <= qcflag <= 31\n\
    - QCFLAGVALS (-)\n\
        the list of allowed values of QC flag variable\n\
        Note: it is possible to have multiple entries of QCFLAGNAME and\n\
        QCFLAGVALS combination, e.g.:\n\
          PARAMETER QCFLAGNAME = TEMP_quality_control\n\
          PARAMETER QCFLAGVALS = 1\n\
          PARAMETER QCFLAGNAME = DEPTH_quality_control\n\
          PARAMETER QCFLAGVALS = 1\n\
          PARAMETER QCFLAGNAME = LONGITUDE_quality_control\n\
          PARAMETER QCFLAGVALS = 1,8\n\
          PARAMETER QCFLAGNAME = LATITUDE_quality_control\n\
          PARAMETER QCFLAGVALS = 1,8\n\
        An observation is considered valid if each of the specified flags takes\n\
        a permitted value.\n\
    - LOCATION_BASED_THINNING_TYPE\n\
        XYZ* | XY | CELL | NIL\n\
    - ADDVAR (-)\n\
        name of the variable to be added to the main variable (can be repeated)\n\
    - SUBVAR (-)\n\
        name of the variable to be subtracted from the main variable (can be repeated)\n");
}
