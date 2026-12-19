/* C ABI for three isolated, generated MadGraph standalone libraries.
   Use one process per worker. The Fortran libraries have global state.
   Call mg_init() before starting the timer, with no concurrent file IO. */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

typedef void (*tree_fn)(const double *, double *);
static tree_fn born, real_emission;
static int (*virtual_me)(const double *, double *);
static int ready, status;
static void (*helicity_me)(const double *, int *, double *, double *, double *, int *);

static int load_tree(const char *name, tree_fn *fn) {
    if (chdir(name)) return 1;
    char lib[PATH_MAX];
    if (!realpath("tree.so",lib)) return 1;
    void *h = dlopen(lib, RTLD_NOW | RTLD_LOCAL);
    if (!h) { fprintf(stderr,"%s\n",dlerror()); return 2; }
    void (*init)(void) = dlsym(h, "initialize_t");
    *fn = dlsym(h, "eval_t");
    if (!init || !*fn) return 3;
    init();
    return chdir("..");
}

static int initialize(void) {
    Dl_info info;
    char path[PATH_MAX], folder[512];
    if (!dladdr((void *)&initialize, &info) || !realpath(info.dli_fname, path))
        return 1;
    *strrchr(path,'/') = 0;
    if (chdir(path) || chdir(TAG) || !getcwd(path,sizeof path)) return 2;
    if (strlen(path) >= sizeof folder - 64 || strchr(path,' ')) return 3;
    memset(folder,' ',sizeof folder);
    memcpy(folder, path, strlen(path));
    if (!realpath("virtual.so",path)) return 4;
    void *h = dlopen(path, RTLD_NOW | RTLD_LOCAL);
    if (!h) { fprintf(stderr,"%s\n",dlerror()); return 4; }
    void (*init)(char *) = dlsym(h, "initialize_v");
    virtual_me = dlsym(h,"eval_v");
    helicity_me = dlsym(h,"ml5_0_sloopmatrixhel_thres_");
    if (!init || !virtual_me || !helicity_me) return 5;
    init(folder);
    if (!INDUCED && (load_tree("born",&born) || load_tree("real",&real_emission)))
        return 6;
    return 0;
}

int mg_init(void) {
    if (ready) return 0;
    char original[PATH_MAX];
    if (!getcwd(original,sizeof original)) return 7;
    int result = initialize();
    if (chdir(original)) return 8;
    ready = !result;
    return result;
}

int mg_born(const double *p, double *w) {
    if (!ready || !born) return -1;
    born(p,w);
    return !isfinite(*w) || *w < 0;
}

int mg_real(const double *p, double *w) {
    if (!ready || !real_emission) return -1;
    real_emission(p,w);
    return !isfinite(*w) || *w < 0;
}

int mg_status(void) { return status; }

int mg_virtual(const double *p, double *w) {
    if (!ready) return -1;
    status = virtual_me(p,w);
    for (int i=0;i<4;++i) if (!isfinite(w[i])) return -2;
    if (status >= 400 || status < 100) return status ? status : -3;
    return 0;
}

/* Uniform six-photon helicity sample. The standalone fixed-helicity result
   contains 1/4!, with no initial average. Undo that and include 64/4. */
int mg_hel(const double *p, int h, double *w) {
    if (!ready || !INDUCED || h < 0 || h >= 64) return -1;
    int hel = 1+h;
    double result[8]={0}, requested=-1., accuracy[2]={0};
    helicity_me(p,&hel,result,&requested,accuracy,&status);
    for (int i=0;i<4;++i) {
        w[i] = result[i]*24.*16.;
        if (!isfinite(w[i])) return -2;
    }
    if (status >= 400 || status < 100) return status ? status : -3;
    return 0;
}
