/******************************************************************************
 *
 * File:        enkf_prep.c        
 *
 * Created:     12/2012
 *
 * Author:      Pavel Sakov
 *              Bureau of Meteorology
 *
 * Description: The main program for PREP.
 *
 *              PREP reads observations into a uniform array, conducts
 *              super-obing and writes prepared observations to observations.nc.
 *              See EnKF-C User Guide for details.
 *
 * Revisions:
  *****************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <assert.h>
#include <limits.h>
#include <math.h>
#include "version.h"
#include "global.h"
#include "utils.h"
#include "enkfprm.h"
#include "obsprm.h"
#include "grid.h"
#include "model.h"
#include "observations.h"
#include "prep_utils.h"

#define WRITEORIGOBS_NONE 0
#define WRITEORIGOBS_WITHINMODELDOMAIN 1
#define WRITEORIGOBS_ALL 2

/*
 * describe this superobservation and exit (-1 = normal workflow)
 */
int describe_superob_id = -1;

/*
 * superobing can be switched off
 */
int do_superob = 1;

/*
 * superobing across instruments can be switched on
 */
int do_superob_acrossinst = 0;

/*
 * superobing across batches can be switched off
 */
int do_superob_acrossbatches = 1;

int write_orig_obs = WRITEORIGOBS_NONE;

/*
 * Location based thinning is specified for each section of the observation data
 * parameter file. (Default = thin data with exactly the same X,Y,Z
 * coordinates.) This option turns off location based thinning in all data.
 */
int do_thin = 1;

/**
 */
static void usage(void)
{
    enkf_printf("  Usage: enkf_prep <prm file> [<options>]\n");
    enkf_printf("  Options:\n");
    enkf_printf("  --consider-subgrid-variability\n");
    enkf_printf("      increase error of superobservations according to subgrid variability\n");
    enkf_printf("  --describe-prm-format [main|model|grid|obstypes|obsdata]\n");
    enkf_printf("      describe format of a parameter file and exit\n");
    enkf_printf("  --describe-reader <reader>\n");
    enkf_printf("      decribe reader and exit\n");
    enkf_printf("  --describe-superob <sob #>\n");
    enkf_printf("      print composition of this superobservation and exit\n");
    enkf_printf("  --list-readers\n");
    enkf_printf("      list available readers and exit\n");
    enkf_printf("  --no-superobing\n");
    enkf_printf("  --no-superobing-across-batches\n");
    enkf_printf("  --no-thinning\n");
    enkf_printf("  --superob-across-instruments\n");
    enkf_printf("  --write-orig-obs\n");
    enkf_printf("      write original obs within model domain to %s\n", FNAME_OBS);
    enkf_printf("  --write-all-orig-obs\n");
    enkf_printf("      write all original obs to %s\n", FNAME_OBS);
    enkf_printf("  --version\n");
    enkf_printf("      print version and exit\n");

    exit(0);
}

/**
 */
static void parse_commandline(int argc, char* argv[], char** fname)
{
    int i;

    if (argc < 2)
        usage();

    i = 1;
    while (i < argc) {
        if (argv[i][0] != '-') {
            if (*fname == NULL) {
                *fname = argv[i];
                i++;
                continue;
            } else
                usage();
        } else if (strcmp(argv[i], "--consider-subgrid-variability") == 0) {
            enkf_considersubgridvar = 1;
            i++;
            continue;
        } else if (strcmp(argv[i], "--describe-prm-format") == 0) {
            if (i < argc - 1) {
                if (strcmp(argv[i + 1], "main") == 0)
                    enkfprm_describeprm();
                else if (strcmp(argv[i + 1], "model") == 0)
                    model_describeprm();
                else if (strcmp(argv[i + 1], "grid") == 0)
                    grid_describeprm();
                else if (strcmp(argv[i + 1], "obstypes") == 0)
                    obstypes_describeprm();
                else if (strcmp(argv[i + 1], "obsdata") == 0)
                    obsprm_describeprm();
                else
                    usage();
            } else
                enkfprm_describeprm();
            exit(0);
        } else if (strcmp(argv[i], "--describe-reader") == 0) {
            i++;
            if (i >= argc)
                enkf_quit("usage: reader name not found");
            describe_reader(argv[i]);
            exit(0);
        } else if (strcmp(argv[i], "--describe-superob") == 0) {
            i++;
            if (i >= argc)
                enkf_quit("usage: superob ID not found");
            if (!str2int(argv[i], &describe_superob_id))
                enkf_quit("usage: could not convert \"%s\" to integer", argv[i]);
            i++;
            continue;
        } else if (strcmp(argv[i], "--list-readers") == 0) {
            list_readers();
            exit(0);
        } else if (strcmp(argv[i], "--no-superobing") == 0) {
            do_superob = 0;
            i++;
            continue;
        } else if (strcmp(argv[i], "--no-superobing-across-batches") == 0) {
            do_superob_acrossbatches = 0;
            i++;
            continue;
        } else if (strcmp(argv[i], "--no-thinning") == 0) {
            do_thin = 0;
            i++;
            continue;
        } else if (strcmp(argv[i], "--superob-across-instruments") == 0) {
            do_superob_acrossinst = 1;
            i++;
            continue;
        } else if (strcmp(argv[i], "--write-orig-obs") == 0) {
            write_orig_obs = WRITEORIGOBS_WITHINMODELDOMAIN;
            i++;
            continue;
        } else if (strcmp(argv[i], "--write-all-orig-obs") == 0) {
            write_orig_obs = WRITEORIGOBS_ALL;
            i++;
            continue;
        } else if (strcmp(argv[i], "--version") == 0) {
            enkf_printversion();
            exit(0);
        } else
            enkf_quit("command line: option \"%s\" not recognised", argv[i]);
    }

    if (*fname == NULL)
        enkf_quit("command line: parameter file not specified");
}

typedef struct {
    int idx;
    int type;
    int inst;
    int batch;
    int tshift;
    float footprint;
    int cell[3];
} obssortkey;

/**
 */
static int cmp_sortkey(const void* p1, const void* p2)
{
    obssortkey* k1 = (obssortkey *) p1;
    obssortkey* k2 = (obssortkey *) p2;

    if (k1->type > k2->type)
        return 1;
    if (k1->type < k2->type)
        return -1;

    if (k1->inst > k2->inst)
        return 1;
    if (k1->inst < k2->inst)
        return -1;

    if (k1->batch > k2->batch)
        return 1;
    if (k1->batch < k2->batch)
        return -1;

    if (k1->tshift > k2->tshift)
        return 1;
    if (k1->tshift < k2->tshift)
        return -1;

    if (k1->footprint > k2->footprint)
        return 1;
    if (k1->footprint < k2->footprint)
        return -1;

    if (k1->cell[0] > k2->cell[0])
        return 1;
    if (k1->cell[0] < k2->cell[0])
        return -1;

    if (k1->cell[1] > k2->cell[1])
        return 1;
    if (k1->cell[1] < k2->cell[1])
        return -1;

    if (k1->cell[2] > k2->cell[2])
        return 1;
    if (k1->cell[2] < k2->cell[2])
        return -1;

    if (k1->idx > k2->idx)
        return 1;
    if (k1->idx < k2->idx)
        return -1;

    return 0;
}

/**
 */
static int cmp_superobkey(obssortkey * k1, obssortkey * k2)
{
    if (k1->type != k2->type)
        return 1;
    if (k1->inst != k2->inst)
        return 1;
    if (k1->batch != k2->batch)
        return 1;
    if (k1->tshift != k2->tshift)
        return 1;
    if (k1->footprint != k2->footprint)
        return 1;
    if (k1->cell[0] != k2->cell[0] || k1->cell[1] != k2->cell[1] || k1->cell[2] != k2->cell[2])
        return 1;
    return 0;
}

/**
 */
static int* obs_sort_for_superob(observations* obs)
{
    int n = obs->ngood;
    obssortkey* keys;
    int* groupid;
    int i;

    if (n == 0)
        return NULL;

    keys = malloc((size_t) n * sizeof(obssortkey));
    for (i = 0; i < n; ++i) {
        observation* o = &obs->data[i];
        obstype* ot = &obs->obstypes[o->type];
        int stride = ot->sob_stride;
        obssortkey* k = &keys[i];

        k->idx = i;
        k->type = o->type;
        k->inst = (do_superob_acrossinst) ? 0 : o->instrument;
        k->batch = (do_superob_acrossbatches) ? 0 : o->batch;
        k->tshift = (ot->isasync) ? get_tshift(o->time, ot->async_tstep, ot->async_centred) : 0;
        k->footprint = o->footprint;

        if (stride == 0) {
            k->cell[0] = o->id;
            k->cell[1] = 0;
            k->cell[2] = 0;
        } else if (isnan(o->fij[2])) {
            double offset = (double) (stride % 2) / 2.0;

            k->cell[0] = (int) floor((o->fij[0] + offset) / stride);
            k->cell[1] = (int) floor((o->fij[1] + offset) / stride);
            k->cell[2] = (isnan(o->fk)) ? INT_MAX : (int) floor(o->fk + 0.5);
        } else {
            k->cell[0] = (int) floor(o->fij[0]);
            k->cell[1] = (int) floor(o->fij[1]);
            k->cell[2] = (int) floor(o->fij[2]);
        }
    }

    qsort(keys, (size_t) n, sizeof(obssortkey), cmp_sortkey);

    /*
     * assign sequential superob group IDs and permute obs->data in place
     */
    groupid = malloc((size_t) n * sizeof(int));
    groupid[0] = 0;
    for (i = 1; i < n; ++i)
        groupid[i] = groupid[i - 1] + (cmp_superobkey(&keys[i - 1], &keys[i]) != 0);

    for (i = 0; i < n; ++i) {
        if (keys[i].idx != i) {
            observation tmp = obs->data[i];
            int curr = i;

            while (keys[curr].idx != i) {
                int next = keys[curr].idx;

                obs->data[curr] = obs->data[next];
                keys[curr].idx = curr;
                curr = next;
            }
            obs->data[curr] = tmp;
            keys[curr].idx = curr;
        }
    }
    free(keys);

    return groupid;
}

/**
 */
int main(int argc, char* argv[])
{
    char* fname_prm = NULL;
    enkfprm* prm = NULL;
    model* m = NULL;
    int nsection = 0;
    obssection* sections = NULL;
    observations* obs = NULL;
    observations* sobs = NULL;
    int i;

    parse_commandline(argc, argv, &fname_prm);

    enkf_init(&argc, &argv);

    enkf_printf("  running PREP for EnKF-C version %s:\n", ENKF_VERSION);
    print_commandinfo(argc, argv);
    enkf_printtime("  ");

    enkf_printf("  reading prep specs from \"%s\":\n", fname_prm);
    prm = enkfprm_read(fname_prm);
    enkfprm_print(prm, "    ");

    enkf_printf("  reading observation specs from \"%s\":\n", prm->obsprm);
    obsprm_read(prm->obsprm, &nsection, &sections);

    enkf_printf("  creating model and observations:\n");
    obs = obs_create_fromprm(prm);
    m = model_create(prm, obs->nobstypes, obs->obstypes);
    obstypes_set(obs->nobstypes, obs->obstypes, m);
    obs->allobs = (write_orig_obs == WRITEORIGOBS_ALL) ? 1 : 0;
    obs->model = m;

    /*
     * set location based thinning to default
     */
    obs->location_based_thinning_type = malloc(nsection * sizeof(int));
    for (i = 0; i < nsection; ++i)
        obs->location_based_thinning_type[i] = LOCATIONTHINNINGTYPE_DEFAULT;

    enkf_printf("  reading observations:\n");
    for (i = 0; i < nsection; i++)
        obs_add(obs, m, &sections[i]);
    obsprm_destroy(nsection, sections);
    enkf_printtime("  ");
    enkf_printf("  compacting obs:\n");
    obs_compact(obs);
    obs_calcstats(obs);

    if (write_orig_obs && describe_superob_id < 0) {
        enkf_printf("  writing observations to \"%s\":\n", FNAME_OBS);
        obs_write(obs, FNAME_OBS);
    }

    if (do_superob) {
        int ngood0 = obs->ngood;
        int* groupid = NULL;

        enkf_printtime("  ");
        enkf_printf("  sorting:\n");
        enkf_flush();
        groupid = obs_sort_for_superob(obs);
        enkf_printtime("  ");
        enkf_printf("  superobing:\n");
        enkf_flush();
        obs_superob(obs, groupid, &sobs, describe_superob_id, do_thin);
        free(groupid);

        if (describe_superob_id >= 0)
            goto finalise;

        enkf_printtime("  ");
        enkf_printf("  checking for superobs on land:\n");
        enkf_flush();
        if (obs_checkforland(sobs, m)) {
            int* aux = NULL;

            /*
             * temporarily store the original superob ids in "aux" to be able
             * to remap the superob ids of the original obs after compaction
             */
            if (write_orig_obs) {
                aux = malloc(sobs->nobs * sizeof(int));
                for (i = 0; i < sobs->nobs; ++i) {
                    aux[i] = sobs->data[i].aux;
                    sobs->data[i].aux = i;
                }
            }
            obs_compact(sobs);
            if (write_orig_obs) {
                int* newids = malloc(sobs->nobs * sizeof(int));

                for (i = 0; i < sobs->nobs; ++i) {
                    int i0 = sobs->data[i].aux;

                    newids[i0] = (sobs->data[i].status == STATUS_OK) ? i : -1;
                    sobs->data[i].aux = aux[i0];
                }
                for (i = 0; i < ngood0; ++i)
                    obs->data[i].aux = newids[obs->data[i].aux];
                free(newids);
                free(aux);
            }
            for (i = 0; i < sobs->nobs; ++i)
                if (sobs->data[i].status != STATUS_OK)
                    break;
            assert(i != sobs->nobs);
            enkf_printf("    deleted %d observation(s)\n", sobs->nobs - i);
            sobs->nobs = i;
            obs_calcstats(sobs);
        } else
            enkf_printf("    all good\n");

        enkf_printtime("  ");
        enkf_printf("  writing superobservations to \"%s\":\n", FNAME_SOBS);
        obs_write(sobs, FNAME_SOBS);

        /*
         * write superob indices to the file with original observations 
         */
        if (write_orig_obs) {
            /*
             * mark obs not merged into any superob, and restore the original
             * order (the one written to FNAME_OBS)
             */
            for (i = ngood0; i < obs->nobs; ++i)
                obs->data[i].aux = -1;
            obs_inorder(obs);
            obs_writeaux(obs, FNAME_OBS);
        }

        if (enkf_considersubgridvar) {
            int firsttime = 1;

            for (i = 0; i < sobs->nobstypes; ++i) {
                obstype* ot = &sobs->obstypes[i];

                if (ot->nsubgrid > 0) {
                    if (firsttime) {
                        enkf_printf("  # obs with increased error due to subgrid variability:\n");
                        firsttime = 0;
                    }
                    enkf_printf("    %s %d (%.2f%%)\n", ot->name, ot->nsubgrid, (double) ot->nsubgrid / (double) ot->ngood * 100.0);
                }
            }
        }
    } else
        obs_write(obs, FNAME_SOBS);

    enkf_printf("  printing observation summary:\n");
    print_obsstats(obs, sobs);

  finalise:

    obs_destroy(sobs);
    obs_destroy(obs);
    model_destroy(m);
    enkfprm_destroy(prm);

    enkf_finish();

    return 0;
}
