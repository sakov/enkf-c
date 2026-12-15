/******************************************************************************
 *
 * File:        enkfprm.c        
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
#include <stdio.h>
#include <string.h>
#include <float.h>
#include <math.h>
#include <limits.h>
#include <assert.h>
#include "ncw.h"
#include "global.h"
#include "utils.h"
#if defined(ENKF_CALC) || defined(ENKF_UPDATE)
#include "dasystem.h"
#include "pointlog.h"
#endif
#include "enkfprm.h"

#define NINC 10

/*
 * enkfprm_check() runs on all ranks because it also normalises the parameters.
 * The checks give identical results on all ranks, so only rank 0 reports and
 * quits; the other ranks wait to be terminated by rank 0.
 */
static void enkfprm_waitforquit(void)
{
#if defined(MPI)
    MPI_Barrier(MPI_COMM_WORLD);
#endif
    exit(1);
}

#define CHECK_QUIT(...) \
    do { \
        if (rank == 0) \
            enkf_quit(__VA_ARGS__); \
        else \
            enkfprm_waitforquit(); \
    } while (0)

/**
 */
static void enkfprm_check(enkfprm* prm)
{
#if !defined(ENKF_PREP)
    if (prm->mode == MODE_NONE)
        CHECK_QUIT("%s: MODE not specified", prm->fname);
#endif
#if defined(ENKF_PREP)
    if (prm->obsprm == NULL)
        CHECK_QUIT("%s: OBS not specified", prm->fname);
    if (prm->time == NULL)
        CHECK_QUIT("%s: TIME not specified", prm->fname);
#endif
    if (prm->modelprm == NULL)
        CHECK_QUIT("%s: MODEL not specified", prm->fname);
    if (prm->gridprm == NULL)
        CHECK_QUIT("%s: GRID not specified", prm->fname);
#if defined(ENKF_PREP) || defined(ENKF_CALC)
    if (prm->obstypeprm == NULL)
        CHECK_QUIT("%s: OBSTYPES not specified", prm->fname);
#endif
#if defined(ENKF_CALC) || defined(ENKF_UPDATE) || defined(ENS_DIAG)
    if (prm->mode == MODE_ENKF) {
        if (prm->ensdir_dynamic == NULL)
            CHECK_QUIT("%s: ENSDIR_DYNAMIC must be defined for MODE = EnKF", prm->fname);
        if (prm->enssize_dynamic == 0)
            CHECK_QUIT("%s: ENSSIZE_DYNAMIC must be positive", prm->fname);
    } else if (prm->mode == MODE_ENOI) {
        if (prm->nstatic == 0 && !enkf_fstatsonly)
            CHECK_QUIT("%s: ENSDIR_STATIC must be defined for MODE = EnOI (except when CALC is run with --fstats-only)", prm->fname);
        if (prm->enssize_dynamic >= 0 && prm->enssize_dynamic != 1)
            CHECK_QUIT("%s: ENSSIZE_DYNAMIC can be set to 1 only for MODE = ENOI", prm->fname);
        prm->enssize_dynamic = 1;
        if (enkf_fstatsonly)
            prm->nstatic = 0;
        {
            int i;

            for (i = 0; i < prm->nstatic; ++i) {
                if (isnan(prm->gamma[i]))
                    prm->gamma[i] = 1.0;
                else if (prm->gamma[i] <= 0.0)
                    CHECK_QUIT("%s: GAMMA must be positive", prm->fname);
            }
        }
    } else if (prm->mode == MODE_HYBRID) {
        if (prm->ensdir_dynamic == NULL)
            CHECK_QUIT("%s: ENSDIR_DYNAMIC must be defined for MODE = Hybrid", prm->fname);
        if (prm->nstatic == 0)
            CHECK_QUIT("%s: ENSDIR_STATIC must be defined for MODE = Hybrid", prm->fname);
        if (prm->enssize_dynamic == 0)
            CHECK_QUIT("%s: ENSSIZE_DYNAMIC must be positive", prm->fname);
        {
            int i;

            for (i = 0; i < prm->nstatic; ++i) {
                if (isnan(prm->gamma[i]))
                    prm->gamma[i] = 1.0;
                else if (prm->gamma[i] <= 0.0)
                    CHECK_QUIT("%s: GAMMA must be positive", prm->fname);
            }
        }
    }
#endif
#if defined(ENKF_CALC)
    if (prm->nlocrad == 0 && !enkf_fstatsonly)
        CHECK_QUIT("%s: LOCRAD not specified", prm->fname);
#endif
#if defined(ENKF_UPDATE)
    if (prm->fieldbufsize > 1 && prm->nfieldsplit > 1)
        CHECK_QUIT("%s: it is only possible to set either FIELDSPLIT or FIELDBUFFERSIZE greater than 1", prm->fname);
#endif
#if defined(ENS_DIAG)
    if (prm->nfieldsplit != 1)
        CHECK_QUIT("%s: FIELDSPLIT = %d can only be set to 1 for ens_diag", prm->fname, prm->nfieldsplit);
#endif
    if (prm->stride < 1)
        CHECK_QUIT("%s: STRIDE = %d must be >= 1", prm->fname, prm->stride);
    if (prm->sob_stride < 1)
        CHECK_QUIT("%s: SOBSTRIDE = %d must be >= 1", prm->fname, prm->sob_stride);
    if (prm->fieldbufsize < 1)
        CHECK_QUIT("%s: FIELDBUFFERSIZE = %d must be >= 1", prm->fname, prm->fieldbufsize);
    if (prm->nfieldsplit < 1)
        CHECK_QUIT("%s: FIELDSPLIT = %d must be >= 1", prm->fname, prm->nfieldsplit);
    if (prm->ncformat != NC_CLASSIC_MODEL && prm->ncformat != NC_64BIT_OFFSET && prm->ncformat != NC_NETCDF4)
        CHECK_QUIT("programming error");
    if (prm->nccompression > 0 && prm->ncformat != NC_NETCDF4)
        CHECK_QUIT("%s: NCFORMAT must be set to NETCDF4 when NCCOMPRESSION > 0\n", prm->fname);
    if (prm->nccompression < 0 || prm->nccompression > 9)
        CHECK_QUIT("%s: NCCOMPRESSION must be in the interval between 0 and 9\n", prm->fname);
}

/**
 */
enkfprm* enkfprm_read(char fname[])
{
    enkfprm* prm = NULL;
    FILE* f = NULL;
    char buf[MAXSTRLEN];
    int line;
    int i;

    prm = calloc(1, sizeof(enkfprm));
    prm->fname = fname;
    prm->mode = MODE_NONE;
    prm->scheme = SCHEME_DEFAULT;
    prm->alpha = ALPHA_DEFAULT;
    prm->time = NULL;
    prm->obswindow_min = NAN;
    prm->obswindow_max = NAN;
    prm->modelprm = NULL;
    prm->gridprm = NULL;

    prm->obstypeprm = NULL;
    prm->obsprm = NULL;

    prm->ensdir_dynamic = NULL;
    prm->enssize_dynamic = -1;
    prm->nstatic = 0;
    prm->ensdir_static = NULL;
    prm->enssize_static = NULL;
    prm->gamma = NULL;

    prm->kfactor = NAN;
    prm->rfactor_base = 1.0;
    prm->inflation = 1.0;
    prm->inf_ratio = INFRATIO_DEFAULT;
    prm->nlocrad = 0;
    prm->locrad = NULL;
    prm->sqrt_taper = 0;
    prm->locweight = NULL;
    prm->nlobsmax = INT_MAX;
    prm->stride = 1;
    prm->sob_stride = 1;
    prm->fieldbufsize = 1;
    prm->nfieldsplit = 1;
    prm->ncformat = NETCDF_FORMAT;
    prm->nccompression = 0;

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
        if (strcasecmp(token, "MODE") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: MODE not specified", fname, line);
            else {
                if (strcasecmp(token, "ENKF") == 0)
                    prm->mode = MODE_ENKF;
                else if (strcasecmp(token, "ENOI") == 0)
                    prm->mode = MODE_ENOI;
                else if (strcasecmp(token, "HYBRID") == 0)
                    prm->mode = MODE_HYBRID;
                else
                    enkf_quit("%s, l.%d: mode \"%s\" is not known", fname, line, token);
            }
        } else if (strcasecmp(token, "SCHEME") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: SCHEME not specified", fname, line);
            else {
                if (strcasecmp(token, "DENKF") == 0)
                    prm->scheme = SCHEME_DENKF;
                else if (strcasecmp(token, "ETKF") == 0)
                    prm->scheme = SCHEME_ETKF;
                else
                    enkf_quit("%s, l.%d: scheme \"%s\" is not implemented", fname, line, token);
            }
        } else if (strcasecmp(token, "ALPHA") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: ALPHA not specified", fname, line);
            else if (!str2double(token, &prm->alpha))
                enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
        } else if (strcasecmp(token, "TIME") == 0 || strcasecmp(token, "DATE") == 0) {
            char seps_date[] = "=\n";

            if ((token = strtok(NULL, seps_date)) == NULL)
                enkf_quit("%s, l.%d: TIME not specified", fname, line);
            else if (prm->time != NULL)
                enkf_quit("%s, l.%d: TIME specified twice", fname, line);
            else {
                while (*token == ' ')
                    token++;
                prm->time = strdup(token);
            }
        } else if (strcasecmp(token, "WINDOWMIN") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: WINDOWMIN not specified", fname, line);
            else if (!str2double(token, &prm->obswindow_min))
                enkf_quit("%s, l.%d: could convert WINDOWMIN entry", fname, line);
        } else if (strcasecmp(token, "WINDOWMAX") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: WINDOWMAX not specified", fname, line);
            else if (!str2double(token, &prm->obswindow_max))
                enkf_quit("%s, l.%d: could convert WINDOWMAX entry", fname, line);
        } else if (strcasecmp(token, "MODEL") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: MODEL not specified", fname, line);
            else if (prm->modelprm != NULL)
                enkf_quit("%s, l.%d: MODEL specified twice", fname, line);
            else
                prm->modelprm = strdup(token);
        } else if (strcasecmp(token, "GRID") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: GRID not specified", fname, line);
            else if (prm->gridprm !=NULL)
                enkf_quit("%s, l.%d: GRID specified twice", fname, line);
            else
                prm->gridprm = strdup(token);
        } else if (strcasecmp(token, "OBS") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: OBS not specified", fname, line);
            else if (prm->obsprm != NULL)
                enkf_quit("%s, l.%d: OBS specified twice", fname, line);
            else
                prm->obsprm = strdup(token);
        } else if (strcasecmp(token, "OBSTYPES") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: OBSTYPES not specified", fname, line);
            else if (prm->obstypeprm != NULL)
                enkf_quit("%s, l.%d: OBSTYPES specified twice", fname, line);
            else
                prm->obstypeprm = strdup(token);
        } else if (strcasecmp(token, "ENSDIR") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: ENSDIR not specified", fname, line);
            if (prm->mode == MODE_ENKF) {
                if (prm->ensdir_dynamic != NULL)
                    enkf_quit("%s, l.%d: ENSDIR (or ENSDIR_DYNAMIC) specified twice", fname, line);
                prm->ensdir_dynamic = strdup(token);
            } else if (prm->mode == MODE_ENOI) {
                if (prm->nstatic % NINC == 0) {
                    int ii;

                    prm->ensdir_static = realloc(prm->ensdir_static, (prm->nstatic + NINC) * sizeof(char*));
                    prm->enssize_static = realloc(prm->enssize_static, (prm->nstatic + NINC) * sizeof(int));
                    prm->gamma = realloc(prm->gamma, (prm->nstatic + NINC) * sizeof(double));

                    for (ii = prm->nstatic; ii < prm->nstatic + NINC; ++ii) {
                        prm->ensdir_static[ii] = NULL;
                        prm->enssize_static[ii] = -1;
                        prm->gamma[ii] = NAN;
                    }
                }
                prm->ensdir_static[prm->nstatic] = strdup(token);
                prm->nstatic++;
            } else if (prm->mode == MODE_HYBRID)
                enkf_quit("using ENSDIR for MODE = HYBRID is ambiguous, use ENSDIR_DYNAMIC and ENSDIR_STATIC instead");
            else if (prm->mode == MODE_NONE)
                enkf_quit("it is necessary to specify MODE before setting ENSDIR");
            else
                enkf_quit("programming error");
        } else if (strcasecmp(token, "ENSDIR_DYNAMIC") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: ENSDIR_DYNAMIC not specified", fname, line);
            else if (prm->ensdir_dynamic != NULL)
                enkf_quit("%s, l.%d: ENSDIR_DYNAMIC specified twice", fname, line);
            else
                prm->ensdir_dynamic = strdup(token);
        } else if (strcasecmp(token, "ENSDIR_STATIC") == 0) {
            if (prm->mode == MODE_ENKF)
                enkf_quit("%s, l.%d: ENSDIR_STATIC cannot be specified for MODE = ENKF", fname, line);
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: ENSDIR_STATIC not specified", fname, line);
            if (prm->nstatic % NINC == 0) {
                int ii;

                prm->ensdir_static = realloc(prm->ensdir_static, (prm->nstatic + NINC) * sizeof(char*));
                prm->enssize_static = realloc(prm->enssize_static, (prm->nstatic + NINC) * sizeof(int));
                prm->gamma = realloc(prm->gamma, (prm->nstatic + NINC) * sizeof(double));

                for (ii = prm->nstatic; ii < prm->nstatic + NINC; ++ii) {
                    prm->ensdir_static[ii] = NULL;
                    prm->enssize_static[ii] = -1;
                    prm->gamma[ii] = NAN;
                }
            }
            prm->ensdir_static[prm->nstatic] = strdup(token);
            prm->nstatic++;
        } else if (strcasecmp(token, "ENSSIZE") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: ENSSIZE not specified", fname, line);
            if (prm->mode == MODE_ENKF) {
                if (prm->enssize_dynamic >= 0)
                    enkf_quit("%s, l.%d: ENSSIZE (or ENSSIZE_DYNAMIC) specified twice", fname, line);
                else if (!str2int(token, &prm->enssize_dynamic))
                    enkf_quit("%s, l.%d: could not convert ENSSIZE (or ENSSIZE_DYNAMIC) entry to int", fname, line);
            } else if (prm->mode == MODE_ENOI) {
                if (prm->nstatic == 0)
                    enkf_quit("%s, l.%d: ENSSIZE should be preceded by ENSDIR_STATIC in a block specifying static ensemble", fname, line);
                if (prm->enssize_static[prm->nstatic - 1] >= 0)
                    enkf_quit("%s, l.%d: ENSSIZE (or ENSSIZE_STATIC) specified twice for ensemble directory \"%s\"", fname, line, prm->ensdir_static[prm->nstatic - 1]);
                else if (!str2int(token, &prm->enssize_static[prm->nstatic - 1]))
                    enkf_quit("%s, l.%d: could not convert ENSSIZE (or ENSSIZE_STATIC) entry to int", fname, line);
            } else if (prm->mode == MODE_HYBRID)
                enkf_quit("using ENSSIZE for MODE = HYBRID is ambiguous, use ENSSIZE_DYNAMIC and ENSSIZE_STATIC instead");
            else if (prm->mode == MODE_NONE)
                enkf_quit("it is necessary to specify MODE before setting ENSSIZE");
            else
                enkf_quit("programming error");
        } else if (strcasecmp(token, "ENSSIZE_DYNAMIC") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: ENSSIZE_DYNAMIC not specified", fname, line);
            else if (prm->enssize_dynamic >= 0)
                enkf_quit("%s, l.%d: ENSSIZE_DYNAMIC specified twice", fname, line);
            else if (!str2int(token, &prm->enssize_dynamic))
                enkf_quit("%s, l.%d: could not convert ENSSIZE_DYNAMIC entry to int", fname, line);
        } else if (strcasecmp(token, "ENSSIZE_STATIC") == 0) {
            if (prm->mode == MODE_ENKF)
                enkf_quit("%s, l.%d: ENSSIZE_STATIC cannot be specified for MODE = ENKF", fname, line);
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: ENSSIZE_STATIC not specified", fname, line);
            if (prm->nstatic == 0)
                enkf_quit("%s, l.%d: ENSSIZE_STATIC should be preceded by ENSDIR_STATIC in the block specifying a static ensemble", fname, line);
            if (prm->enssize_static[prm->nstatic - 1] >= 0)
                enkf_quit("%s, l.%d: ENSSIZE_STATIC specified twice for ensemble directory \"%s\"", fname, line, prm->ensdir_static[prm->nstatic - 1]);
            if (!str2int(token, &prm->enssize_static[prm->nstatic - 1]))
                enkf_quit("%s, l.%d: could not convert ENSSIZE_STATIC entry to int", fname, line);
        } else if (strcasecmp(token, "GAMMA") == 0) {
            if (prm->mode == MODE_ENKF)
                enkf_quit("%s, l.%d: GAMMA cannot be specified for MODE = ENKF", fname, line);
            if (prm->nstatic == 0)
                enkf_quit("%s, l.%d: GAMMA should be preceded by ENSDIR_STATIC in a block specifying static ensemble", fname, line);
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: GAMMA not specified", fname, line);
            else if (!str2double(token, &prm->gamma[prm->nstatic - 1]))
                enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
        } else if (strcasecmp(token, "BGDIR") == 0) {
            if (prm->mode != MODE_ENOI)
                enkf_quit("%s, l.%d: BGDIR can be speicified for MODE = ENOI only", fname, line);
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: BGDIR not specified", fname, line);
            else if (prm->ensdir_dynamic != NULL)
                enkf_quit("%s, l.%d: either BGDIR or ENSDIR_DYNAMIC have been already specified", fname, line);
            prm->ensdir_dynamic = strdup(token);
        } else if (strcasecmp(token, "KFACTOR") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: KFACTOR not specified", fname, line);
            else if (isfinite(prm->kfactor))
                enkf_quit("%s, l.%d: KFACTOR specified twice", fname, line);
            else if (!str2double(token, &prm->kfactor))
                enkf_quit("%s, l.%d: could convert KFACTOR entry", fname, line);
        } else if (strcasecmp(token, "RFACTOR") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: observation type for RFACTOR not specified", fname, line);
            if (!str2double(token, &prm->rfactor_base))
                enkf_quit("%s, l.%d: could not convert RFACTOR \"%s\" to double", fname, line, token);
        } else if (strcasecmp(token, "LOCRAD") == 0) {
            int sid = 0;

            /*
             * a repeated LOCRAD entry overrides the previous one
             */
            free(prm->locrad);
            prm->locrad = NULL;
            free(prm->locweight);
            prm->locweight = NULL;
            prm->nlocrad = 0;
            while ((token = strtok(NULL, seps)) != NULL) {
                if (prm->nlocrad == sid) {
                    prm->locrad = realloc(prm->locrad, sizeof(double) * (prm->nlocrad + 1));
                    prm->nlocrad++;
                }
                if (!str2double(token, &prm->locrad[sid])) {
                    if (strncasecmp(token, "sqrt", 4) == 0)
                        prm->sqrt_taper = 1;
                    else
                        enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
                } else
                    sid++;
            }
            if (prm->nlocrad == 0)
                enkf_quit("%s, l.%d: LOCRAD not specified", fname, line);
        } else if (strcasecmp(token, "LOCWEIGHT") == 0) {
            int sid = 0;

            if (prm->nlocrad > 0) {
                if (prm->locweight == NULL)
                    prm->locweight = malloc(sizeof(double) * prm->nlocrad);
            } else
                enkf_quit("%s, l.%d: LOCRAD must be entered before LOCWEIGHT", fname, line);
            while ((token = strtok(NULL, seps)) != NULL) {
                if (sid >= prm->nlocrad)
                    enkf_quit("%s, l.%d: LOCWEIGHT has more entries than LOCRAD", fname, line);
                if (!str2double(token, &prm->locweight[sid]))
                    enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
                sid++;
            }
            if (prm->nlocrad > sid)
                enkf_quit("%s, l.%d: LOCWEIGHT entered but not specified or its dimension does not match that of LOCRAD", fname, line);
        } else if (strcasecmp(token, "NLOBSMAX") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: NLOBSMAX not specified", fname, line);
            if (!str2int(token, &prm->nlobsmax))
                enkf_quit("%s, l.%d: could not convert \"%s\" to int", fname, line, token);
        } else if (strcasecmp(token, "STRIDE") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: STRIDE not specified", fname, line);
            if (prm->stride != 1)
                enkf_quit("%s, l.%d: STRIDE specified twice", fname, line);
            if (!str2int(token, &prm->stride))
                enkf_quit("%s, l.%d: could not convert STRIDE value", fname, line);
        } else if (strcasecmp(token, "ZSTATINTS") == 0) {
            char zseps[] = " =\t\n[](){}";

            if (prm->nzints < 0)
                prm->nzints = 0;
            while ((token = strtok(NULL, zseps)) != NULL) {
                if (prm->nzints % NINC == 0)
                    prm->zints = realloc(prm->zints, (prm->nzints + NINC) * sizeof(zint));
                if (!str2double(token, &prm->zints[prm->nzints].z1))
                    enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
                if ((token = strtok(NULL, zseps)) == NULL)
                    enkf_quit("%s, l.%d: maximal depth/height for an interval not specified", fname, line);
                if (!str2double(token, &prm->zints[prm->nzints].z2))
                    enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
                prm->nzints++;
            }
            /*
             * a temporal setting, to indicate that an empty range has been
             * entered (as opposed to no entry)
             */
            if (prm->nzints == 0)
                prm->nzints = -1;
        } else if (strcasecmp(token, "SOBSTRIDE") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: SOBSTRIDE not specified", fname, line);
            if (prm->sob_stride != 1)
                enkf_quit("%s, l.%d: SOBSTRIDE specified twice", fname, line);
            if (!str2int(token, &prm->sob_stride))
                enkf_quit("%s, l.%d: could not convert SOBSTRIDE value", fname, line);
        } else if (strcasecmp(token, "FIELDBUFFERSIZE") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: FIELDBUFFERSIZE not specified", fname, line);
            if (prm->fieldbufsize != 1)
                enkf_quit("%s, l.%d: FIELDBUFFERSIZE specified twice", fname, line);
            if (!str2int(token, &prm->fieldbufsize))
                enkf_quit("%s, l.%d: could not convert FIELDBUFFERSIZE value", fname, line);
        } else if (strcasecmp(token, "FIELDSPLIT") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: FIELDSPLIT not specified", fname, line);
            if (prm->nfieldsplit != 1)
                enkf_quit("%s, l.%d: FIELDSPLIT specified twice", fname, line);
            if (!str2int(token, &prm->nfieldsplit))
                enkf_quit("%s, l.%d: could not convert FIELDSPLIT value", fname, line);
        } else if (strcasecmp(token, "INFLATION") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: INFLATION not specified", fname, line);
            if (!str2double(token, &prm->inflation))
                enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
            if ((token = strtok(NULL, seps)) != NULL) {
                if (strcasecmp(token, "PLAIN") == 0)
                    prm->inf_ratio = NAN;
                else if (!str2double(token, &prm->inf_ratio))
                    enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
            }
        } else if (strcasecmp(token, "REGION") == 0) {
            char* space;
            char* newtoken;
            region* r = NULL;

            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: REGION name not specified", fname, line);
            if (prm->nregions % NINC == 0)
                prm->regions = realloc(prm->regions, (prm->nregions + NINC) * sizeof(region));

            r = &prm->regions[prm->nregions];
            newtoken = token;
            while ((space = strchr(newtoken, '_')) != NULL) {
                *space = ' ';
                newtoken = space + 1;
            }
            r->name = strdup(token);
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: minimal longitude not specified", fname, line);
            if (!str2double(token, &r->x1))
                enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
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
            prm->nregions++;
        } else if (strcasecmp(token, "POINTLOG") == 0) {
#if defined(ENKF_CALC) || defined(ENKF_UPDATE)
            double lon, lat;

            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: \"LON\" coordinate for POINTLOG not specified", fname, line);
            if (!str2double(token, &lon))
                enkf_quit("%s, l.%d: could convert \"LON\" entry", fname, line);
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: \"LAT\" coordinate for POINTLOG not specified", fname, line);
            if (!str2double(token, &lat))
                enkf_quit("%s, l.%d: could convert \"LAT\" entry", fname, line);
            if ((token = strtok(NULL, seps)) != NULL && token[0] != '#')
                plogs_add(&prm->nplog, &prm->plogs, lon, lat, token);
            else
                plogs_add(&prm->nplog, &prm->plogs, lon, lat, NULL);
#endif
        } else if (strcasecmp(token, "EXITACTION") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: EXITACTION not specified", fname, line);
            if (strcasecmp(token, "BACKTRACE") == 0)
                enkf_exitaction = EXITACTION_BACKTRACE;
            else if (strcasecmp(token, "SEGFAULT") == 0)
                enkf_exitaction = EXITACTION_SEGFAULT;
            else
                enkf_quit("%s, l.%d: EXITACTION \"%s\" not known", fname, line, token);
        } else if (strcasecmp(token, "BADBATCHES") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: BADBATCHES not specified", fname, line);
            if (prm->nbadbatchspecs % NINC == 0)
                prm->badbatchspecs = realloc(prm->badbatchspecs, (prm->nbadbatchspecs + NINC) * sizeof(badbatchspec));
            prm->badbatchspecs[prm->nbadbatchspecs].obstype = strdup(token);

            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: maximal allowed bias magnitude not defined", fname, line);
            if (!str2double(token, &prm->badbatchspecs[prm->nbadbatchspecs].maxbias))
                enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: maximal allowed MAD not defined", fname, line);
            if (!str2double(token, &prm->badbatchspecs[prm->nbadbatchspecs].maxmad))
                enkf_quit("%s, l.%d: could not convert \"%s\" to double", fname, line, token);
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: minimal # obs. not defined", fname, line);
            if (!str2int(token, &prm->badbatchspecs[prm->nbadbatchspecs].minnobs))
                enkf_quit("%s, l.%d: could not convert \"%s\" to int", fname, line, token);
            if ((token = strtok(NULL, seps)) != NULL && token[0] != '#')
                enkf_quit("%s, l.%d: unexpected entry \"%s\" in BADBATCHES", fname, line, token);
            prm->nbadbatchspecs++;
        } else if (strcasecmp(token, "NCFORMAT") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: NCFORMAT not specified", fname, line);
            if (strcasecmp(token, "CLASSIC") == 0)
                prm->ncformat = NC_CLASSIC_MODEL;
            else if (strcasecmp(token, "64BIT") == 0)
                prm->ncformat = NC_64BIT_OFFSET;
            else if (strcasecmp(token, "NETCDF4") == 0)
                prm->ncformat = NC_NETCDF4;
            else
                enkf_quit("%s, l.%d: could not recognise specified NetCDF format\"%s\"", fname, line, token);
        } else if (strcasecmp(token, "NCCOMPRESSION") == 0) {
            if ((token = strtok(NULL, seps)) == NULL)
                enkf_quit("%s, l.%d: NCCOMPRESSION not specified", fname, line);
            if (!str2int(token, &prm->nccompression))
                enkf_quit("%s, l.%d: could not convert NCCOMPRESSION value", fname, line);
        } else
            enkf_quit("%s, l.%d: unknown token \"%s\"", fname, line, token);
    }                           /* while */

    if (prm->alpha < 0.0 || prm->alpha > 1.0)
        enkf_quit("ALPHA = %.3g outside [0,1] interval", prm->alpha);

    /*
     * normalise localisation weights
     */
    if (prm->nlocrad > 0) {
        if (prm->locweight == NULL) {
            if (prm->nlocrad == 1) {
                prm->locweight = malloc(sizeof(double));
                prm->locweight[0] = 1.0;
            } else
                enkf_quit("%s: LOCWEIGHT not specified for multi-scale localisation", fname);
        } else {
            double sum = 0.0;

            for (i = 0; i < prm->nlocrad; ++i)
                sum += prm->locweight[i];
            assert(sum > 0.0);
            for (i = 0; i < prm->nlocrad; ++i)
                prm->locweight[i] /= sum;
        }
    }

    if (prm->nregions == 0) {
        region* r = malloc(sizeof(region));

        prm->nregions = 1;
        prm->regions = r;
        r->name = strdup("Global");
        r->x1 = -999;
        r->x2 = 999;
        r->y1 = -999;
        r->y2 = 999;
    }

    for (i = 0; i < prm->nbadbatchspecs; ++i) {
        badbatchspec* bb = &prm->badbatchspecs[i];

        if (bb->maxmad < fabs(bb->maxbias))
            bb->maxmad = fabs(bb->maxbias);
    }

    fclose(f);
    enkfprm_check(prm);

    if (prm->time != NULL)
        enkf_analysistime = strdup(prm->time);

    return prm;
}

/**
 */
void enkfprm_destroy(enkfprm* prm)
{
    int i;

    free(prm->obsprm);
    free(prm->modelprm);
    free(prm->gridprm);

    free(prm->obstypeprm);

    free(prm->time);
    free(prm->ensdir_dynamic);
    for (i = 0; i < prm->nstatic; ++i)
        if (prm->ensdir_static[i] != NULL)
            free(prm->ensdir_static[i]);
    if (prm->nstatic > 0) {
        free(prm->ensdir_static);
        free(prm->enssize_static);
        free(prm->gamma);
    }
    if (prm->locrad != NULL)
        free(prm->locrad);
    if (prm->locweight != NULL)
        free(prm->locweight);
    if (prm->nregions > 0) {
        for (i = 0; i < prm->nregions; ++i)
            free(prm->regions[i].name);
        free(prm->regions);
    }
#if defined(ENKF_CALC) || defined(ENKF_UPDATE)
    plogs_destroy(prm->nplog, prm->plogs);
#endif
    if (prm->nbadbatchspecs > 0) {
        for (i = 0; i < prm->nbadbatchspecs; ++i)
            free(prm->badbatchspecs[i].obstype);

        free(prm->badbatchspecs);
    }
    free(prm->zints);

    free(prm);
}

/**
 */
void enkfprm_print(enkfprm* prm, char offset[])
{
#if !defined(ENKF_PREP)
    int i;
#endif

#if defined(ENKF_PREP) || defined(ENKF_CALC)
    enkf_printf("%sTIME = \"%s\"\n", offset, prm->time);
#endif
#if defined(ENKF_PREP)
    if (!isnan(prm->obswindow_min)) {
        enkf_printf("%sWINDOWMIN = %.3f\n", offset, prm->obswindow_min);
        enkf_printf("%sWINDOWMAX = %.3f\n", offset, prm->obswindow_max);
    }
#endif

#if defined(ENKF_CALC) || defined(ENKF_UPDATE)
    if (prm->mode == MODE_NONE)
        enkf_printf("%sMODE = NONE\n", offset);
    else if (prm->mode == MODE_ENKF)
        enkf_printf("%sMODE = EnKF\n", offset);
    else if (prm->mode == MODE_ENOI)
        enkf_printf("%sMODE = EnOI\n", offset);
    else if (prm->mode == MODE_HYBRID)
        enkf_printf("%sMODE = Hybrid\n", offset);
    if (prm->mode == MODE_ENKF || prm->mode == MODE_HYBRID) {
        if (prm->mode == MODE_HYBRID && prm->enssize_dynamic == 1)
            prm->scheme = SCHEME_NONE;
        else if (prm->scheme == SCHEME_NONE)
            prm->scheme = SCHEME_DENKF;
        if (prm->scheme == SCHEME_DENKF)
            enkf_printf("%sSCHEME = DEnKF\n", offset);
        else if (prm->scheme == SCHEME_ETKF)
            enkf_printf("%sSCHEME = ETKF\n", offset);
        if (1.0 - prm->alpha > 1.0e-6 && prm->scheme != SCHEME_NONE)
            enkf_printf("%s  ALPHA = %.3g\n", offset, prm->alpha);
    }
#endif
    enkf_printf("%sMODEL PRM = \"%s\"\n", offset, prm->modelprm);
    enkf_printf("%sGRID PRM = \"%s\"\n", offset, prm->gridprm);

#if defined(ENKF_PREP) || defined(ENKF_CALC)
    enkf_printf("%sOBS TYPES PRM = \"%s\"\n", offset, prm->obstypeprm);
    enkf_printf("%sOBS PRM = \"%s\"\n", offset, prm->obsprm);
#endif
#if !defined(ENKF_PREP)
    if (prm->mode == MODE_ENKF) {
        enkf_printf("%sENSEMBLE DIR = \"%s\"\n", offset, prm->ensdir_dynamic);
        if (prm->enssize_dynamic > 0)
            enkf_printf("%sENSEMBLE SIZE = %d\n", offset, prm->enssize_dynamic);
        else
            enkf_printf("%sENSEMBLE SIZE = <FULL>\n", offset);
    } else if (prm->mode == MODE_ENOI) {
        enkf_printf("%sBGDIR = \"%s\"\n", offset, prm->ensdir_dynamic);
        if (!enkf_fstatsonly) {
            if (prm->nstatic == 1) {
                enkf_printf("%sENSEMBLE DIR = \"%s\"\n", offset, prm->ensdir_static[0]);
                if (prm->enssize_static[0] > 0)
                    enkf_printf("%sENSEMBLE SIZE = %d\n", offset, prm->enssize_static[0]);
                else
                    enkf_printf("%sENSEMBLE SIZE = <FULL>\n", offset);
                enkf_printf("%sGAMMA = %f\n", offset, prm->gamma[0]);
            } else {
                for (i = 0; i < prm->nstatic; ++i) {
                    enkf_printf("%sensemble %d:\n", offset, i);
                    enkf_printf("%s  ENSEMBLE DIR = \"%s\"\n", offset, prm->ensdir_static[i]);
                    if (prm->enssize_static[i] > 0)
                        enkf_printf("%s  ENSEMBLE SIZE = %d\n", offset, prm->enssize_static[i]);
                    else
                        enkf_printf("%s  ENSEMBLE SIZE = <FULL>\n", offset);
                    enkf_printf("%s  GAMMA = %f\n", offset, prm->gamma[i]);
                }
            }
        }
    } else if (prm->mode == MODE_HYBRID) {
        enkf_printf("%sDYNAMIC ENSEMBLE DIR = \"%s\"\n", offset, prm->ensdir_dynamic);
        if (prm->enssize_dynamic >= 0)
            enkf_printf("%sDYNAMIC ENSEMBLE SIZE = %d\n", offset, prm->enssize_dynamic);
        else
            enkf_printf("%sDYNAMIC ENSEMBLE SIZE = <FULL>\n", offset);
        if (prm->nstatic == 1) {
            enkf_printf("%sSTATIC ENSEMBLE DIR = \"%s\"\n", offset, prm->ensdir_static[0]);
            if (prm->enssize_static[0] > 0)
                enkf_printf("%sSTATIC ENSEMBLE SIZE = %d\n", offset, prm->enssize_static[0]);
            else
                enkf_printf("%sSTATIC ENSEMBLE SIZE = <FULL>\n", offset);
            enkf_printf("%sGAMMA = %f\n", offset, prm->gamma[0]);
        } else {
            for (i = 0; i < prm->nstatic; ++i) {
                enkf_printf("%sstatic ensemble %d:\n", offset, i);
                enkf_printf("%s  ENSEMBLE DIR = \"%s\"\n", offset, prm->ensdir_static[i]);
                if (prm->enssize_static[i] > 0)
                    enkf_printf("%s  ENSEMBLE SIZE = %d\n", offset, prm->enssize_static[i]);
                else
                    enkf_printf("%s  ENSEMBLE SIZE = <FULL>\n", offset);
                enkf_printf("%s  GAMMA = %f\n", offset, prm->gamma[i]);
            }
        }
    }
#endif
    if (!enkf_fstatsonly) {
#if defined(ENKF_CALC)
        enkf_printf("%sRFACTOR BASE = %.1f\n", offset, prm->rfactor_base);
#endif
#if defined(ENKF_UPDATE)
        enkf_printf("%sINFLATION BASE = %.4f\n", offset, prm->inflation);
        if (!isnan(prm->inf_ratio))
            enkf_printf("%sINFLATION MODE = CAPPED, MAX RATIO = %.2f\n", offset, prm->inf_ratio);
        else
            enkf_printf("%sINFLATION MODE = PLAIN\n", offset);
#endif
#if defined(ENKF_CALC)
        if (isfinite(prm->kfactor))
            enkf_printf("%sKFACTOR = %.1f\n", offset, prm->kfactor);
        else
            enkf_printf("%sKFACTOR = n/a\n", offset);
        enkf_printf("%sLOCRAD  =", offset);
        for (i = 0; i < prm->nlocrad; ++i)
            enkf_printf(" %.3g", prm->locrad[i]);
        if (prm->sqrt_taper)
            enkf_printf(" SQRT");
        enkf_printf("\n");
        enkf_printf("%sLOCWEIGHT = ", offset);
        for (i = 0; i < prm->nlocrad; ++i)
            enkf_printf(" %.3g", prm->locweight[i]);
        enkf_printf("\n");
        if (prm->nlobsmax != INT_MAX)
            enkf_printf("%sNLOBSMAX = %d\n", offset, prm->nlobsmax);
#endif
#if defined(ENKF_CALC) || defined(ENKF_UPDATE)
        enkf_printf("%sSTRIDE = %d\n", offset, prm->stride);
#endif
#if defined(ENKF_PREP)
        if (prm->sob_stride != 1)
            enkf_printf("%sSOBSTRIDE = %d\n", offset, prm->sob_stride);
#endif
#if defined(ENKF_UPDATE)
        enkf_printf("%sFIELDBUFFERSIZE = %d\n", offset, prm->fieldbufsize);
        enkf_printf("%sFIELDSPLIT = %d\n", offset, prm->nfieldsplit);
#endif
    }
#if defined(ENKF_CALC)
    for (i = 0; i < prm->nregions; ++i) {
        region* r = &prm->regions[i];

        enkf_printf("%sREGION %s: x = [%.1f, %.1f], y = [%.1f, %.1f]", offset, r->name, r->x1, r->x2, r->y1, r->y2);
        enkf_printf("\n");
    }
#endif
#if defined(ENKF_CALC) || defined(ENKF_UPDATE)
    if (!enkf_fstatsonly) {
        for (i = 0; i < prm->nplog; ++i) {
            pointlog* plog = &prm->plogs[i];

            enkf_printf("%sPOINTLOG %.3f %.3f %s\n", offset, plog->lon, plog->lat, (plog->gridname == NULL) ? "" : plog->gridname);
        }
    }
#endif
#if defined(ENKF_CALC)
    for (i = 0; i < prm->nbadbatchspecs; ++i) {
        badbatchspec* bb = &prm->badbatchspecs[i];

        enkf_printf("%sBADBATCHES = %s %.3f %.3f %d\n", offset, bb->obstype, bb->maxbias, bb->maxmad, bb->minnobs);
    }
    if (prm->nzints != 0) {
        enkf_printf("%s  ZSTATINTS = ", offset);
        for (i = 0; i < prm->nzints; ++i)
            enkf_printf("[%.0f %.0f] ", prm->zints[i].z1, prm->zints[i].z2);
        enkf_printf("\n");
    }
#endif
    if (prm->ncformat == NC_CLASSIC_MODEL)
        enkf_printf("%sNCFORMAT = CLASSIC\n", offset);
    else if (prm->ncformat == NC_64BIT_OFFSET)
        enkf_printf("%sNCFORMAT = 64BIT\n", offset);
    else if (prm->ncformat == NC_NETCDF4)
        enkf_printf("%sNCFORMAT = NETCDF4\n", offset);
    else
        enkf_quit("programming error");
    enkf_printf("%sNCCOMPRESSION = %d\n", offset, prm->nccompression);
    enkf_printflags(offset);
}

/**
 */
void enkfprm_describeprm(void)
{
    enkf_printf("\n");
    enkf_printf("  Main parameter file format:\n");
    enkf_printf("\n");
    enkf_printf("    TIME            = {<#> days since <YYYY-MM-DD> | <value>}\n");
    enkf_printf("  [ WINDOWMIN       = <start of obs window in days from analysis> ] (-inf*)\n");
    enkf_printf("  [ WINDOWMAX       = <end of obs window in days from analysis> ]   (+inf*)\n");
    enkf_printf("    MODE            = { ENKF | ENOI | HYBRID }\n");
    enkf_printf("    MODEL           = <model prm file>\n");
    enkf_printf("    GRID            = <grid prm file>\n");
    enkf_printf("    OBSTYPES        = <obs. types prm file>\n");
    enkf_printf("    OBS             = <obs. data prm file>\n");
    enkf_printf("  (for MODE = ENKF:)\n");
    enkf_printf("    [ SCHEME                        = { DENKF* | ETKF } ]\n");
    enkf_printf("    [ ALPHA                         = <alpha> ]                 (1*)\n");
    enkf_printf("      { ENSDIR | ENSDIR_DYNAMIC }   = <ensemble directory>\n");
    enkf_printf("    [ { ENSSIZE | ENSSIZE_DYNAMIC } = <ensemble size> ]         (<full>*)\n");
    enkf_printf("  (for MODE = ENOI:)\n");
    enkf_printf("      { BGDIR | ENSDIR_DYNAMIC }    = <background directory>\n");
    enkf_printf("\n");
    enkf_printf("      { ENSDIR | ENSDIR_STATIC }    = <ensemble directory>\n");
    enkf_printf("    [ { ENSSIZE | ENSSIZE_STATIC }  = <ensemble size> ]         (<full>*)\n");
    enkf_printf("    [ GAMMA                         = <gamma> ]                 (<1*>)\n");
    enkf_printf("\n");
    enkf_printf("    [ < more of static ensemble blocks > ]\n");
    enkf_printf("\n");
    enkf_printf("  (for MODE = HYBRID:)\n");
    enkf_printf("    [ SCHEME                        = { DENKF* | ETKF } ]\n");
    enkf_printf("    [ ALPHA                         = <alpha> ]                 (1*)\n");
    enkf_printf("      ENSDIR_DYNAMIC                = <dynamic ensemble directory>\n");
    enkf_printf("    [ ENSSIZE_DYNAMIC               = <dynamic ensemble size> ] (<full>*)\n");
    enkf_printf("\n");
    enkf_printf("      ENSDIR_STATIC                 = <static ensemble directory>\n");
    enkf_printf("    [ ENSSIZE_STATIC                = <static ensemble size> ]  (<full>*)\n");
    enkf_printf("      GAMMA                         = <gamma>\n");
    enkf_printf("\n");
    enkf_printf("    [ < more of static ensemble blocks > ]\n");
    enkf_printf("\n");
    enkf_printf("  [ KFACTOR         = <kfactor> ]                               (NaN*)\n");
    enkf_printf("  [ RFACTOR         = <rfactor> ]                               (1*)\n");
    enkf_printf("    LOCRAD          = <loc. radius in km> ... [SQRT]\n");
    enkf_printf("    LOCWEIGHT       = <loc. weight> ...                         (# LOCRAD > 1)\n");
    enkf_printf("  [ NLOBSMAX        = <max. number of local obs. of each type> ]\n");
    enkf_printf("  [ STRIDE          = <stride for ensemble transforms> ]        (1*)\n");
    enkf_printf("  [ SOBSTRIDE       = <stride for superobing> ]                 (1*)\n");
    enkf_printf("  [ FIELDBUFFERSIZE = <field buffer size> ]                     (1*)\n");
    enkf_printf("  [ FIELDSPLIT      = <field split factor> ]                    (1*)\n");
    enkf_printf("  [ INFLATION       = <inflation> [ <VALUE>* | PLAIN ]          (1*)\n");
    enkf_printf("  [ REGION          = <name> <lon1> <lon2> <lat1> <lat2>\n");
    enkf_printf("    ...\n");
    enkf_printf("  [ POINTLOG        <lon> <lat> [grid name]]\n");
    enkf_printf("    ...\n");
    enkf_printf("  [ EXITACTION      = { BACKTRACE* | SEGFAULT } ]\n");
    enkf_printf("  [ BADBATCHES      = <obstype> <max. bias> <max. mad> <min # obs.> ]\n");
    enkf_printf("    ...\n");
    enkf_printf("  [ ZSTATINTS       = [<z1> <z2>] ... ]\n");
    enkf_printf("  [ NCFORMAT        = { CLASSIC | 64BIT | NETCDF4 } ]           (NETCDF4*)\n");
    enkf_printf("  [ NCCOMPRESSION   = <compression level> ]                     (0*)\n");
    enkf_printf("\n");
    enkf_printf("  Notes:\n");
    enkf_printf("    1. { ... | ... | ... } denotes the list of possible choices\n");
    enkf_printf("    2. [ ... ] denotes an optional input\n");
    enkf_printf("    3. ( ... ) is a note\n");
    enkf_printf("    4. * denotes the default value\n");
    enkf_printf("    5. < ... > denotes a description of an entry\n");
    enkf_printf("    6. ... denotes repeating the previous item an arbitrary number of times\n");
    enkf_printf("    7. TIME entry is also a flag for geophysical/non-geophysical system,\n");
    enkf_printf("       depending on the presence of \"days since\"\n");
    enkf_printf("\n");
}

/**
 */
void enkfprm_describeprm_ensdiag(void)
{
    enkf_printf("\n");
    enkf_printf("  Main parameter file format:\n");
    enkf_printf("\n");
    enkf_printf("    MODE            = { ENKF | ENOI | HYBRID }\n");
    enkf_printf("    GAMMA           = <gamma>                       (MODE = HYBRID)\n");
    enkf_printf("    MODEL           = <model prm file>\n");
    enkf_printf("    GRID            = <grid prm file>\n");
    enkf_printf("  (for MODE = ENKF:)\n");
    enkf_printf("      { ENSDIR | ENSDIR_DYNAMIC }   = <ensemble directory>\n");
    enkf_printf("    [ { ENSSIZE | ENSSIZE_DYNAMIC } = <ensemble size> ]      (<full>*)\n");
    enkf_printf("  (for MODE = ENOI:)\n");
    enkf_printf("      { BGDIR | ENSDIR_DYNAMIC }    = <background directory>\n");
    enkf_printf("\n");
    enkf_printf("      { ENSDIR | ENSDIR_STATIC }    = <ensemble directory>\n");
    enkf_printf("    [ { ENSSIZE | ENSSIZE_STATIC }  = <ensemble size> ]      (<full>*)\n");
    enkf_printf("    [ GAMMA                         = <gamma> ]              (<1*>)\n");
    enkf_printf("\n");
    enkf_printf("    [ < more of static ensemble blocks > ]\n");
    enkf_printf("\n");
    enkf_printf("  (for MODE = HYBRID:)\n");
    enkf_printf("      ENSDIR_DYNAMIC                = <dynamic ensemble directory>\n");
    enkf_printf("    [ ENSSIZE_DYNAMIC               = <dynamic ensemble size> ](<full>*)\n");
    enkf_printf("\n");
    enkf_printf("      ENSDIR_STATIC                 = <static ensemble directory>\n");
    enkf_printf("    [ ENSSIZE_STATIC                = <static ensemble size> ] (<full>*)\n");
    enkf_printf("      GAMMA                         = <gamma>\n");
    enkf_printf("\n");
    enkf_printf("    [ < more of static ensemble blocks > ]\n");
    enkf_printf("\n");
    enkf_printf("  [ FIELDBUFFERSIZE = <field buffer size> ]         (1*)\n");
    enkf_printf("  [ FIELDSPLIT      = <field split factor> ]        (1*)\n");
    enkf_printf("  [ NCCOMPRESSION   = <compression level> ]         (0*)\n");
    enkf_printf("\n");
    enkf_printf("  Notes:\n");
    enkf_printf("    1. { ... | ... | ... } denotes the list of possible entries\n");
    enkf_printf("    2. [ ... ] denotes an optional input\n");
    enkf_printf("    3. ( ... ) is a note\n");
    enkf_printf("    4. * denotes the default value\n");
    enkf_printf("    5. < ... > denotes a description of an entry\n");
    enkf_printf("    6. ... denotes repeating the previous item an arbitrary number of times\n");
    enkf_printf("\n");
}
