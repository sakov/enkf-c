/******************************************************************************
 *
 * File:        obstypes.h       
 *
 * Created:     18/08/2014
 *
 * Author:      Pavel Sakov
 *              Bureau of Meteorology
 *
 * Description:
 *
 * Revisions:
 *
 *****************************************************************************/

#if !defined(_OBSTYPES_H)

/*
 * An obsregion is defined either by lon/lat rectangle or by mask file/variable
 * with mask on the grid of the model variable the observation type of the
 * obsregion is associated with.
 */
typedef struct {
    double x1, x2, y1, y2;
    char* maskfname;
    char* maskvarname;
} obsregion;

typedef struct {
    int id;
    char* name;
    int issurface;
    int statsonly;
    int nvar;
    char** varnames;
    char* alias;                /* variable name used in file names */
    int logapplied;
    char* offset_fname;
    char* offset_varname;
    char* mld_varname;
    double mld_threshold;
    char* hfunction;
    double allowed_min;
    double allowed_max;
    int isasync;
    double async_tstep;
    int async_centred;
    char* async_tname;
    int nlocrad;
    double* locrad;
    double* locweight;
    int sqrt_taper;
    double rfactor;
    double errordoublingtime;
    int nlobsmax;
    double estdmin;

    int vid;
    int gridid;
    int geographic;

    /*
     * Stride for superobing. "0" means to use the common value defined in
     * the top prm file (default = 1). 
     */
    int sob_stride;

    /*
     * whether observations of this type with identical locations are allowed
     * to be thinned (default = yes)
     */
    int can_thin;

    double xmin;
    double xmax;
    double ymin;
    double ymax;
    double zmin;
    double zmax;

    int nobs;
    int ngood;
    int noutside_grid;
    int noutside_obsdomain;
    int noutside_obswindow;
    int nland;
    int nshallow;
    int nbadbatch;
    int nbadfc;
    int nrange;
    int nsubgrid;
    int nthinned;
    int nexcluded;
    int nmodified;

    /*
     * allowed time range of observations 
     */
    double obswindow_min;
    double obswindow_max;

    /*
     * actual time range of observations 
     */
    double time_min;
    double time_max;

    /*
     * domains observations of this type are visible from
     */
    int ndomains;
    char** domainnames;

    /*
     * regions where observations are ignored
     */
    int nexclude;
    obsregion* exclude;
} obstype;

void obstypes_destroy(int n, obstype* types);
int obstype_getid(int n, obstype types[], char* name, int hastosucceed);
void obstypes_read(enkfprm* prm, char fname[], int* n, obstype** types);
void obstypes_describeprm(void);
void obstypes_set(int n, obstype* types, model* m);
double obstype_calclcoeff(obstype* type, double dist);
double obstype_getmaxlocrad(obstype* type);

#define _OBSTYPES_H
#endif
