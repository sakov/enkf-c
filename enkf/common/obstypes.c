/******************************************************************************
 *
 * File:        obstypes.c        
 *
 * Created:     18/08/2014
 *
 * Author:      Pavel Sakov
 *              Bureau of Meteorology
 *
 * Description: Handles "obstype" structure, which provides interface between
 *              observations and model.
 *
 * Revisions:
 *
 *****************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>
#include <assert.h>
#include <string.h>
#include <math.h>
#include <limits.h>
#include "kdtree.h"
#include "global.h"
#include "utils.h"
#include "ncw.h"
#include "ncutils.h"
#include "grid.h"
#include "model.h"
#include "enkfprm.h"
#include "obstypes.h"

#define NINC 10

/**
 */
static void obstype_new(obstype* type, int i, char* name)
{
    type->id = i;
    type->issurface = -1;
    type->statsonly = 0;
    type->name = strdup(name);
    type->nvar = 0;
    type->varnames = NULL;
    type->alias = NULL;
    type->logapplied = 0;
    type->offset_fname = NULL;
    type->offset_varname = NULL;
    type->mld_varname = NULL;
    type->mld_threshold = NAN;
    type->hfunction = NULL;
    type->allowed_min = -DBL_MAX;
    type->allowed_max = DBL_MAX;
    type->isasync = 0;
    type->async_tstep = NAN;
    type->async_centred = 1;    /* interval 0 is centred at assimilation
                                 * time, suitable for instantaneous fields */
    type->async_tname = NULL;
    type->nlocrad = 0;
    type->locrad = NULL;
    type->locweight = NULL;
    type->sqrt_taper = 0;
    type->rfactor = 1.0;
    type->errordoublingtime = NAN;
    type->nlobsmax = -1;
    type->estdmin = 0.0;
    type->can_thin = 1;
    type->vid = -1;
    type->gridid = -1;
    type->sob_stride = -1;
    type->xmin = -DBL_MAX;
    type->xmax = DBL_MAX;
    type->ymin = -DBL_MAX;
    type->ymax = DBL_MAX;
    type->zmin = -DBL_MAX;
    type->zmax = DBL_MAX;
    type->nobs = 0;
    type->ngood = 0;
    type->noutside_grid = 0;
    type->noutside_obsdomain = 0;
    type->noutside_obswindow = 0;
    type->nland = 0;
    type->nshallow = 0;
    type->nbadbatch = 0;
    type->nbadfc = 0;
    type->nrange = 0;
    type->nthinned = 0;
    type->nsubgrid = 0;
    type->nmodified = 0;
    type->obswindow_min = NAN;
    type->obswindow_max = NAN;
    type->time_min = DBL_MAX;
    type->time_max = -DBL_MAX;
    type->ndomains = 0;
    type->domainnames = NULL;
    type->nexclude = 0;
    type->exclude = NULL;
}

/**
 */
static void obstype_check(obstype* type)
{
    assert(type->name != NULL);
    if (type->issurface == -1)
        enkf_quit("\"%s\": ISSURFACE not specified\n", type->name);
    if (type->nvar == 0)
        enkf_quit("\"%s\": VAR not specified\n", type->name);
    if (type->rfactor <= 0)
        enkf_quit("\"%s\": RFACTOR = %f\n", type->name, type->rfactor);
    if (type->nlobsmax < 0)
        enkf_quit("\"%s\": NLOBSMAX = %d\n", type->name, type->nlobsmax);
    if (type->sob_stride < 1)
        enkf_quit("\"%s\": SOBSTRIDE = %d must be >= 1\n", type->name, type->sob_stride);
    if (type->hfunction == NULL)
        enkf_quit("\"%s\": HFUNCTION not specified\n", type->name);
}

/**
 */
static void obstype_print(obstype* type)
{
    int i;

    if (rank != 0)
        return;

    enkf_printf("    NAME = %s\n", type->name);
    if (type->ndomains > 0) {
        enkf_printf("    DOMAINS =");
        for (i = 0; i < type->ndomains; ++i)
            enkf_printf(" %s", type->domainnames[i]);
        enkf_printf("\n");
    }
    enkf_printf("    ISSURFACE = %d\n", (type->issurface) ? 1 : 0);
    if (type->statsonly)
        enkf_printf("    STATSONLY = 1\n");
    enkf_printf("      VAR =");
    for (i = 0; i < type->nvar; ++i)
        enkf_printf(" %s", type->varnames[i]);
    enkf_printf("\n");
    if (strcasecmp(type->alias, type->varnames[0]) != 0)
        enkf_printf("      ALIAS = %s\n", type->alias);
    enkf_printf("      ID = %d\n", type->id);
    if (type->offset_fname != NULL)
        enkf_printf("      OFFSET = %s %s\n", type->offset_fname, type->offset_varname);
    enkf_printf("      HFUNCTION = %s\n", type->hfunction);
    enkf_printf("      ALLOWED MIN = %.3g\n", type->allowed_min);
    enkf_printf("      ALLOWED MAX = %.3g\n", type->allowed_max);
    enkf_printf("      ASYNCHRONOUS = %s", (type->isasync) ? "yes" : "no");
    if (type->isasync) {
        enkf_printf(", DT = %.3f (%s)", type->async_tstep, (type->async_centred) ? "centre-aligned" : "endpoint-aligned");
        enkf_printf(", TNAME = %s", type->async_tname);
    }
    enkf_printf("\n");
    enkf_printf("      LOCRAD  =");
    for (i = 0; i < type->nlocrad; ++i)
        enkf_printf(" %.3g", type->locrad[i]);
    if (type->sqrt_taper)
        enkf_printf(" SQRT");
    enkf_printf("\n");
    enkf_printf("      LOCWEIGHT = ");
    for (i = 0; i < type->nlocrad; ++i)
        enkf_printf(" %.3g", type->locweight[i]);
    enkf_printf("\n");
    enkf_printf("      RFACTOR = %.3g\n", type->rfactor);
    if (isfinite(type->errordoublingtime))
        enkf_printf("      ERROR_DOUBLING_TIME = %.3f\n", type->errordoublingtime);
    if (type->nlobsmax != INT_MAX)
        enkf_printf("      NLOBSMAX = %d\n", type->nlobsmax);
    if (type->estdmin > 0.0)
        enkf_printf("      ERROR_STD_MIN = %.3g\n", type->estdmin);
    if (type->xmin > -DBL_MAX || type->xmax < DBL_MAX || type->ymin > -DBL_MAX || type->ymax < DBL_MAX || type->zmin > -DBL_MAX || type->zmax < DBL_MAX)
        enkf_printf("      SPATIAL DOMAIN = %.3g %.3g %.3g %.3g %.3g %.3g\n", type->xmin, type->xmax, type->ymin, type->ymax, type->zmin, type->zmax);
    if (isfinite(type->obswindow_min)) {
        enkf_printf("      WINDOWMIN = %.3f\n", type->obswindow_min);
        enkf_printf("      WINDOWMAX = %.3f\n", type->obswindow_max);
    }
    if (type->sob_stride != 1)
        enkf_printf("      SOB_STRIDE = %d\n", type->sob_stride);
    enkf_printf("      PERMIT_LOCATION_BASED_THINNING = %s\n", (type->can_thin) ? "YES" : "NO");

    for (i = 0; i < type->nexclude; ++i) {
        obsregion* r = &type->exclude[i];

        if (r->maskfname == NULL)
            enkf_printf("    EXCLUDE: %.3f <= lon <= %.3f, %.3f <= lat <= %.3f\n", r->x1, r->x2, r->y1, r->y2);
        else
            enkf_printf("    EXCLUDE: MASK = %s %s\n", r->maskfname, r->maskvarname);
    }
}

/**
 */
void obstypes_read(enkfprm* prm, char fname[], int* n, obstype** types)
{
    FILE* f = NULL;
    char buf[MAXSTRLEN];
    int line;
    obstype* now = NULL;
    int i;

    /*
     * exclude regions for all observation types
     * (these are entered outside particular observation type blocks)
     */
    int nexclude = 0;
    obsregion* exclude = NULL;

    assert(*n == 0);

    f = enkf_fopen(fname, "r");
    line = 0;
    while (fgets(buf, MAXSTRLEN, f) != NULL) {
        char seps[] = " =\t\n";
        char* token;

        line++;
        if (buf[0] == '#')
            continue;
        if ((token = strtok(buf, seps)) == NULL)
            continue;
        if (strcasecmp(token, "NAME") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: NAME not specified", fname, line);
            if (obstype_getid(*n, *types, token, 0) >= 0)
                enkf_quit("%s: l.%d: type \"%s\" already specified", fname, line, token);

            *types = realloc(*types, (*n + 1) * sizeof(obstype));
            now = &(*types)[*n];
            obstype_new(now, *n, token);
            (*n)++;
            continue;
        } else if (strcasecmp(token, "EXCLUDE") == 0) {
            obsregion* r = NULL;

            if (now == NULL) {
                if (nexclude % NINC == 0)
                    exclude = realloc(exclude, (nexclude + NINC) * sizeof(obsregion));
                r = &exclude[nexclude];
            } else {
                if (now->nexclude % NINC == 0)
                    now->exclude = realloc(now->exclude, (now->nexclude + NINC) * sizeof(obsregion));
                r = &now->exclude[now->nexclude];
            }
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: exclude region not specified", fname, line);
            if (!str2double(token, &r->x1)) {
                int ncid, status;

                if (!file_exists(token))
                    enkf_quit("%s, l.%d: could not convert \"%s\" to double or find such file", fname, line, token);
                status = nc_open(token, NC_NOWRITE, &ncid);
                if (status != NC_NOERR)
                    enkf_quit("%s, l.%d: %s: not a NetCDF file\n", fname, line, token);
                r->maskfname = strdup(token);
                if ((token = strtok(NULL, seps)) == NULL)
                    enkf_quit("%s, l.%d: could not find variable name after \"%s\"", fname, line, r->maskfname);
                if (!ncw_var_exists(ncid, token))
                    enkf_quit("%s, l.%d: %s: could not find variable \"%s\"", fname, line, r->maskfname, token);
                ncw_close(ncid);
                r->maskvarname = strdup(token);
                r->x1 = NAN;
                r->x2 = NAN;
                r->y1 = NAN;
                r->y2 = NAN;
            } else {
                if ((token = strtok(NULL, seps)) == NULL)
                    enkf_quit("%s, l.%d: maximal longitude not specified", fname, line);
                if (!str2double(token, &r->x2))
                    enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
                if ((token = strtok(NULL, seps)) == NULL)
                    enkf_quit("%s, l.%d: minimal latitude not specified", fname, line);
                if (!str2double(token, &r->y1))
                    enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
                if ((token = strtok(NULL, seps)) == NULL)
                    enkf_quit("%s, l.%d: maximal latitude not specified", fname, line);
                if (!str2double(token, &r->y2))
                    enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
                r->maskfname = NULL;
                r->maskvarname = NULL;
            }
            if (now == NULL)
                nexclude++;
            else
                now->nexclude++;
            continue;
        }

        if (now == NULL)
            enkf_quit("%s, l.%d: NAME not specified", fname, line);

        if (strcasecmp(token, "ISSURFACE") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: ISSURFACE not specified", fname, line);
            if (now->issurface >= 0)
                enkf_quit("%s, l.%d: ISSURFACE already specified", fname, line);
            if (!str2bool(token, &now->issurface))
                enkf_quit("%s, l.%d: could not convert \"%s\" to boolean", fname, line, token);
        } else if (strcasecmp(token, "STATSONLY") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: STATSONLY not specified", fname, line);
            if (!str2bool(token, &now->statsonly))
                enkf_quit("%s, l.%d: could not convert \"%s\" to boolean", fname, line, token);
        } else if (strcasecmp(token, "VAR") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: VAR not specified", fname, line);
            if (now->varnames != NULL)
                enkf_quit("%s, l.%d: VAR already specified", fname, line);
            while (token != NULL) {
                if (now->nvar % NINC == 0)
                    now->varnames = realloc(now->varnames, (now->nvar + NINC) * sizeof(char*));
                now->varnames[now->nvar] = strdup(token);
                now->nvar++;
                token = strtok(NULL, seps);
            }
        } else if (strcasecmp(token, "ALIAS") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: ALIAS not specified", fname, line);
            if (now->alias != NULL)
                enkf_quit("%s, l.%d: ALIAS entry already specified", fname, line);
            now->alias = strdup(token);
        } else if (strcasecmp(token, "OFFSET") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: OFFSET file name not specified", fname, line);
            if (now->offset_fname != NULL)
                enkf_quit("%s, l.%d: OFFSET entry already specified", fname, line);
            now->offset_fname = strdup(token);
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: OFFSET variable name not specified", fname, line);
            now->offset_varname = strdup(token);
        } else if (strcasecmp(token, "MLD_VARNAME") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: MLD_VARNAME not specified", fname, line);
            if (now->mld_varname != NULL)
                enkf_quit("%s, l.%d: MLD_VARNAME entry already specified", fname, line);
            now->mld_varname = strdup(token);
        } else if (strcasecmp(token, "MLD_THRESH") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: MLD_THRESH not specified", fname, line);
            if (!isnan(now->mld_threshold))
                enkf_quit("%s, l.%d: MLD_THRESH already specified", fname, line);
            if (!str2double(token, &now->mld_threshold))
                enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
        } else if (strcasecmp(token, "HFUNCTION") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: HFUNCTION not specified", fname, line);
            if (now->hfunction != NULL)
                enkf_quit("%s, l.%d: HFUNCTION already specified", fname, line);
            now->hfunction = strdup(token);
        } else if (strcasecmp(token, "MINVALUE") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: MINVALUE not specified", fname, line);
            if (!str2double(token, &now->allowed_min))
                enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
        } else if (strcasecmp(token, "MAXVALUE") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: MAXVALUE not specified", fname, line);
            if (!str2double(token, &now->allowed_max))
                enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
        } else if (strncasecmp(token, "ASYNC", 5) == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: ASYNC time interval not specified", fname, line);
            now->isasync = 1;
            /*
             * expect either a valid time interval or a boolean value = false
             */
            if (!str2double(token, &now->async_tstep) || now->async_tstep == 0.0) {
                if (!str2bool(token, &now->isasync) || now->isasync)
                    enkf_quit("%s, l.%d: could not convert \"%s\" to double or interpret as \"false\"", fname, line, token);
                if (!now->isasync)
                    continue;
            }
            if (now->async_tstep < 0.0)
                enkf_quit("%s, l.%d: negative length of time binning interval", fname, line);
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: time binning interval alignment not specified", fname, line);
            if (token[0] == 'c' || token[0] == 'C')
                now->async_centred = 1;
            else if (token[0] == 'e' || token[0] == 'E')
                now->async_centred = 0;
            else
                enkf_quit("%s, l.%d: the time binning intervals can be either \"c\" (centre-aligned) or \"e\" (endpoint-aligned) with analysis time", fname, line);
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: time name not specified", fname, line);
            now->async_tname = strdup(token);
        } else if (strcasecmp(token, "LOCRAD") == 0) {
            int sid = 0;

            /*
             * a repeated LOCRAD entry overrides the previous one
             */
            free(now->locrad);
            now->locrad = NULL;
            free(now->locweight);
            now->locweight = NULL;
            now->nlocrad = 0;
            while ((token = strtok(NULL, seps)) != NULL) {
                if (now->nlocrad == sid) {
                    now->locrad = realloc(now->locrad, sizeof(double) * (now->nlocrad + 1));
                    now->nlocrad++;
                }
                if (!str2double(token, &now->locrad[sid])) {
                    if (strncasecmp(token, "sqrt", 4) == 0)
                        prm->sqrt_taper = 1;
                    else
                        enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
                } else
                    sid++;
            }
            if (now->nlocrad == 0)
                enkf_quit("%s, l.%d: LOCRAD not specified", fname, line);
        } else if (strcasecmp(token, "LOCWEIGHT") == 0) {
            int sid = 0;

            if (now->nlocrad > 0) {
                if (now->locweight == NULL)
                    now->locweight = malloc(sizeof(double) * now->nlocrad);
            } else
                enkf_quit("%s, l.%d: LOCRAD must be entered before LOCWEIGHT", fname, line);
            while ((token = strtok(NULL, seps)) != NULL) {
                if (sid >= now->nlocrad)
                    enkf_quit("%s, l.%d: LOCWEIGHT has more entries than LOCRAD", fname, line);
                if (!str2double(token, &now->locweight[sid]))
                    enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
                sid++;
            }
            if (now->nlocrad > sid)
                enkf_quit("%s, l.%d: LOCWEIGHT entered but not specified or its dimension does not match that of LOCRAD", fname, line);
        } else if (strcasecmp(token, "RFACTOR") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: RFACTOR not specified", fname, line);
            if (!str2double(token, &now->rfactor))
                enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
        } else if (strcasecmp(token, "ERROR_DOUBLING_TIME") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: ERROR_DOUBLING_TIME not specified", fname, line);
            if (!str2double(token, &now->errordoublingtime))
                enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
        } else if (strcasecmp(token, "NLOBSMAX") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: NLOBSMAX not specified", fname, line);
            if (!str2int(token, &now->nlobsmax))
                enkf_quit("%s, l.%d: could not convert \"%s\" to int", fname, line, token);
        } else if (strcasecmp(token, "ERROR_STD_MIN") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: ERROR_STD_MIN not specified", fname, line);
            if (!str2double(token, &now->estdmin))
                enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
        } else if (strcasecmp(token, "XMIN") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: XMIN not specified", fname, line);
            if (!str2double(token, &now->xmin))
                enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
        } else if (strcasecmp(token, "XMAX") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: XMAX not specified", fname, line);
            if (!str2double(token, &now->xmax))
                enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
        } else if (strcasecmp(token, "YMIN") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: YMIN not specified", fname, line);
            if (!str2double(token, &now->ymin))
                enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
        } else if (strcasecmp(token, "YMAX") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: YMAX not specified", fname, line);
            if (!str2double(token, &now->ymax))
                enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
        } else if (strcasecmp(token, "ZMIN") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: ZMIN not specified", fname, line);
            if (!str2double(token, &now->zmin))
                enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
        } else if (strcasecmp(token, "ZMAX") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: ZMAX not specified", fname, line);
            if (!str2double(token, &now->zmax))
                enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
        } else if (strcasecmp(token, "WINDOWMIN") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: WINDOWMIN not specified", fname, line);
            else if (!str2double(token, &now->obswindow_min))
                enkf_quit("%s, l.%d: could convert WINDOWMIN entry", fname, line);
        } else if (strcasecmp(token, "WINDOWMAX") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: WINDOWMAX not specified", fname, line);
            else if (!str2double(token, &now->obswindow_max))
                enkf_quit("%s, l.%d: could convert WINDOWMAX entry", fname, line);
        } else if (strcasecmp(token, "DOMAINS") == 0) {
            if (now->ndomains != 0)
                enkf_quit("%s, l.%d: DOMAINS specified twice", fname, line);
            while ((token = strtok(NULL, seps)) != NULL) {
                if (now->ndomains % NINC == 0)
                    now->domainnames = realloc(now->domainnames, (now->ndomains + NINC) * sizeof(char*));
                now->domainnames[now->ndomains] = strdup(token);
                now->ndomains++;
            }
            if (now->ndomains == 0)
                enkf_quit("%s, l.%d: DOMAINS not specified", fname, line);
        } else if (strcasecmp(token, "SOBSTRIDE") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: SOBSTRIDE not specified", fname, line);
            if (now->sob_stride >= 0)
                enkf_quit("%s, l.%d: SOBSTRIDE specified twice", fname, line);
            if (!str2int(token, &now->sob_stride))
                enkf_quit("%s, l.%d: could not convert \"%s\" to int", fname, line, token);
        } else if (strcasecmp(token, "PERMIT_LOCATION_BASED_THINNING") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: PERMIT_LOCATION_BASED_THINNING not specified", fname, line);
            if (!str2bool(token, &now->can_thin))
                enkf_quit("%s, l.%d: could not convert \"%s\" to boolean", fname, line, token);
        } else
            enkf_quit("%s, l.%d: unknown token \"%s\"", fname, line, token);
    }
    fclose(f);

    for (i = 0; i < *n; ++i) {
        obstype* type = &(*types)[i];

        if (type->alias == NULL && type->varnames != NULL)
            type->alias = strdup(type->varnames[0]);

        if (type->nlocrad == 0) {
            int j;

#if defined(ENKF_CALC)
            if (prm->nlocrad == 0 && !enkf_fstatsonly)
                enkf_quit("LOCRAD specified neither in %s or %s for obstype %s", prm->fname, fname, type->name);
#endif
            type->nlocrad = prm->nlocrad;
            type->locrad = malloc(type->nlocrad * sizeof(double));
            type->locweight = malloc(type->nlocrad * sizeof(double));
            for (j = 0; j < type->nlocrad; ++j) {
                type->locrad[j] = prm->locrad[j];
                type->locweight[j] = prm->locweight[j];
            }
            type->sqrt_taper = prm->sqrt_taper;
        } else if (type->locweight == NULL) {
            if (type->nlocrad == 1) {
                type->locweight = malloc(sizeof(double));
                type->locweight[0] = 1.0;
            } else
                enkf_quit("%s: LOCWEIGHT not specified for multi-scale observation type \"%s\"", fname, type->name);
        } else {
            double sum = 0.0;
            int j;

            for (j = 0; j < type->nlocrad; ++j)
                sum += type->locweight[j];
            assert(sum > 0.0);
            for (j = 0; j < type->nlocrad; ++j)
                type->locweight[j] /= sum;
        }
        type->rfactor *= prm->rfactor_base;

        if (type->hfunction == NULL)
            type->hfunction = strdup("standard");
        if (type->nlobsmax < 0)
            type->nlobsmax = prm->nlobsmax;
        if (type->sob_stride < 0)
            type->sob_stride = prm->sob_stride;
        /*
         * add common exclude regions to each observation type
         */
        if (nexclude > 0) {
            int j;

            type->exclude = realloc(type->exclude, (type->nexclude + nexclude) * sizeof(obsregion));
            for (j = 0; j < nexclude; ++j) {
                obsregion* src = &exclude[j];
                obsregion* dst = &type->exclude[type->nexclude + j];

                /*
                 * (these have either valid values or NaNs)
                 */
                dst->x1 = src->x1;
                dst->x2 = src->x2;
                dst->y1 = src->y1;
                dst->y2 = src->y2;
                if (src->maskfname != NULL) {
                    dst->maskfname = strdup(src->maskfname);
                    dst->maskvarname = strdup(src->maskvarname);
                } else {
                    dst->maskfname = NULL;
                    dst->maskvarname = NULL;
                }
            }
            type->nexclude += nexclude;
        }
    }
    if (nexclude > 0) {
        for (i = 0; i < nexclude; ++i) {
            free(exclude[i].maskfname);
            free(exclude[i].maskvarname);
        }
        free(exclude);
    }

    for (i = 0; i < *n; ++i) {
        obstype_check(&(*types)[i]);
        obstype_print(&(*types)[i]);
    }
}

/**
 */
void obstypes_describeprm(void)
{
    enkf_printf("\n");
    enkf_printf("  Observation types parameter file format:\n");
    enkf_printf("\n");
    enkf_printf("  [ EXCLUDE     = <lon1> <lon2> <lat1> <lat2> | <mask file> <varname>]\n");
    enkf_printf("    NAME        = <name>\n");
    enkf_printf("  [ DOMAINS     = <domain name> ... ]\n");
    enkf_printf("    ISSURFACE   = {yes | no}\n");
    enkf_printf("  [ STATSONLY   = {yes | no*} ]\n");
    enkf_printf("    VAR         = <model variable name> ...\n");
    enkf_printf("  [ ALIAS       = <variable name used in file names> ]   (VAR*)\n");
    enkf_printf("  [ OFFSET      = <file name> <variable name> ]          (none*)\n");
    enkf_printf("  [ MLD_VARNAME = <model varname> ]                      (none*)\n");
    enkf_printf("  [ MLD_THRESH  = <threshold> ]                          (NaN*)\n");
    enkf_printf("  [ HFUNCTION   = <H function name> ]                    (standard*)\n");
    enkf_printf("  [ ASYNC       = {<time interval> {centre | endpoint} <time varname>} | {no|false|0} (0*)\n");
    enkf_printf("  [ LOCRAD      = <loc. radius in km> ... [SQRT] ]\n");
    enkf_printf("  [ LOCWEIGHT   = <loc. weight> ... ]                    (# LOCRAD > 1)\n");
    enkf_printf("  [ RFACTOR     = <rfactor> ]                            (1*)\n");
    enkf_printf("  [ ERROR_DOUBLING_TIME = <time in days> ]               (inf*)\n");
    enkf_printf("  [ NLOBSMAX    = <max. allowed number of local obs.> ]  (inf*)\n");
    enkf_printf("  [ ERROR_STD_MIN = <min. allowed superob error> ]       (0*)\n");
    enkf_printf("  [ SOBSTRIDE   = <stride for superobing> ]              (1*)\n");
    enkf_printf("  [ PERMIT_LOCATION_BASED_THINNING = {yes* | no} ]\n");
    enkf_printf("  [ MINVALUE    = <minimal allowed value> ]              (-inf*)\n");
    enkf_printf("  [ MAXVALUE    = <maximal allowed value> ]              (+inf*)\n");
    enkf_printf("  [ XMIN        = <minimal allowed X coordinate> ]       (-inf*)\n");
    enkf_printf("  [ XMAX        = <maximal allowed X coordinate> ]       (+inf*)\n");
    enkf_printf("  [ YMIN        = <minimal allowed Y coordinate> ]       (-inf*)\n");
    enkf_printf("  [ YMAX        = <maximal allowed Y coordinate> ]       (+inf*)\n");
    enkf_printf("  [ ZMIN        = <minimal allowed Z coordinate> ]       (-inf*)\n");
    enkf_printf("  [ ZMAX        = <maximal allowed Z coordinate> ]       (+inf*)\n");
    enkf_printf("  [ WINDOWMIN   = <start of obs window in days from analysis> ] (-inf*)\n");
    enkf_printf("  [ WINDOWMAX   = <end of obs window in days from analysis> ]   (+inf*)\n");
    enkf_printf("  [ EXCLUDE     = <lon1> <lon2> <lat1> <lat2> | <mask file> <varname>]\n");
    enkf_printf("    ...\n");
    enkf_printf("\n");
    enkf_printf("  [ <more of the above blocks> ]\n");
    enkf_printf("\n");
    enkf_printf("  Notes:\n");
    enkf_printf("    1. { ... | ... | ... } denotes the list of possible choices\n");
    enkf_printf("    2. [ ... ] denotes an optional input\n");
    enkf_printf("    3. ( ... ) is a note\n");
    enkf_printf("    4. * denotes the default value\n");
    enkf_printf("    5. < ... > denotes a description of an entry\n");
    enkf_printf("\n");
}

/**
 */
void obstypes_set(int n, obstype* types, model* m)
{
    int i;

    for (i = 0; i < n; ++i) {
        obstype* ot = &types[i];
        int mvid = model_getvarid(m, types[i].varnames[0], 1);
        int ni, nj, nk;
        int j;

        model_getvargridsize(m, mvid, &ni, &nj, &nk);

        ot->logapplied = model_getvarislog(m, mvid);
        ot->vid = mvid;
        ot->gridid = model_getvargridid(m, mvid);
        ot->geographic = grid_isgeographic(model_getgridbyid(m, ot->gridid));
        if (ot->ndomains > 0)
            for (j = 0; j < ot->ndomains; ++j)
                if (model_getdomainid(m, ot->domainnames[j]) < 0)
                    enkf_quit("OBSTYPE = %s: no grid is associated with domain \"%s\"\n", ot->name, ot->domainnames[j]);

        /*
         * sob stride can only be 1 for unstructured grids
         */
        if (nj == 0 && ot->sob_stride > 1)
            enkf_quit("  obstype \"%s\": superobing stride (\"SOBSTRIDE\") = %d can only be 1 on unstructured grids", ot->name, ot->sob_stride);

#if defined(ENKF_CALC)
        if (ot->offset_fname != NULL) {
            char tag[MAXSTRLEN];
            int ncid, varid;

            if (ot->logapplied)
                enkf_quit("%s: can not specify offset for observations associated with log-transformed model variables", ot->name);

            snprintf(tag, MAXSTRLEN, "%s:OFFSET", ot->name);

            ncw_open(ot->offset_fname, NC_NOWRITE, &ncid);
            ncw_inq_varid(ncid, ot->offset_varname, &varid);
            if (nj > 0) {
                if (ncu_getnD(ot->offset_fname, ot->offset_varname) == 1) {
                    float* v = NULL;

                    if (ot->issurface)
                        enkf_quit("%s: 1D offset is not allowed for a 2D observation type", ot->name);
                    ncw_check_varsize(ncid, varid, nk);
                    v = malloc(nk * sizeof(float));
                    ncu_readvarfloat(ncid, varid, nk, v);
                    model_adddata(m, tag, mvid, ALLOCTYPE_1D, v);
                } else if (ncu_getnD(ot->offset_fname, ot->offset_varname) == 2) {
                    float** v = NULL;

                    v = alloc2d(nj, ni, sizeof(float));
                    ncu_readvarfloat(ncid, varid, ni * nj, v[0]);
                    model_adddata(m, tag, mvid, ALLOCTYPE_2D, v);
                } else if (ncu_getnD(ot->offset_fname, ot->offset_varname) == 3) {
                    float*** v = NULL;

                    if (ot->issurface)
                        enkf_quit("%s: 3D offset is not allowed for a 2D observation type", ot->name);
                    v = alloc3d(nk, nj, ni, sizeof(float));
                    ncu_readvarfloat(ncid, varid, (size_t) ni * nj * nk, v[0][0]);
                    model_adddata(m, tag, mvid, ALLOCTYPE_3D, v);
                } else
                    enkf_quit("programming error");
            } else {
                if (ncu_getnD(ot->offset_fname, ot->offset_varname) == 1) {
                    float* v = NULL;

                    ncw_check_varsize(ncid, varid, ni);
                    v = malloc(ni * sizeof(float));
                    ncu_readvarfloat(ncid, varid, ni, v);
                    model_adddata(m, tag, mvid, ALLOCTYPE_1D, v);
                } else if (ncu_getnD(ot->offset_fname, ot->offset_varname) == 2) {
                    float** v = NULL;

                    v = alloc2d(nk, ni, sizeof(float));
                    ncu_readvarfloat(ncid, varid, ni * nk, v[0]);
                    model_adddata(m, tag, mvid, ALLOCTYPE_2D, v);
                } else
                    enkf_quit("programming error");
            }
            ncw_close(ncid);
        }
#endif
    }
}

/**
 */
void obstypes_destroy(int n, obstype* types)
{
    int i, j;

    if (n == 0)
        return;

    for (i = 0; i < n; ++i) {
        obstype* ot = &types[i];

        free(ot->name);
        for (j = 0; j < ot->nvar; ++j)
            free(ot->varnames[j]);
        free(ot->varnames);
        free(ot->alias);
        free(ot->hfunction);
        if (ot->offset_fname != NULL) {
            free(ot->offset_fname);
            free(ot->offset_varname);
        }
        if (ot->async_tname != NULL)
            free(ot->async_tname);
        if (ot->mld_varname != NULL)
            free(ot->mld_varname);
        free(ot->locrad);
        free(ot->locweight);
        if (ot->ndomains > 0) {
            for (j = 0; j < ot->ndomains; ++j)
                free(ot->domainnames[j]);
            free(ot->domainnames);
        }
        if (ot->nexclude > 0) {
            for (j = 0; j < ot->nexclude; ++j) {
                obsregion* r = &ot->exclude[j];

                if (r->maskfname != NULL) {
                    free(r->maskfname);
                    free(r->maskvarname);
                }
            }
            free(ot->exclude);
        }
    }

    free(types);
}

/**
 */
int obstype_getid(int n, obstype types[], char* name, int hastosucceed)
{
    int i;

    for (i = 0; i < n; ++i)
        if (strcmp(types[i].name, name) == 0)
            return i;

    if (hastosucceed)
        enkf_quit("failed to identify observation type \"%s\"", name);

    return -1;
}

/**
 */
double obstype_calclcoeff(obstype* type, double dist)
{
    double sum = 0.0;
    int i;

    for (i = 0; i < type->nlocrad; ++i)
        if (dist <= type->locrad[i])
            sum += type->locweight[i] * taper_gc(dist / type->locrad[i]);

    return (type->sqrt_taper && sum > 0.0) ? sqrt(sum) : sum;
}

/**
 */
double obstype_getmaxlocrad(obstype* type)
{
    double max = 0.0;
    int i;

    for (i = 0; i < type->nlocrad; ++i)
        if (type->locrad[i] > max)
            max = type->locrad[i];
    return max;
}
