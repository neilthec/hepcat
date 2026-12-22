#pragma once
#include "inputs.h"
#ifdef HC_DECAY
static inline double event_weight(const double*) { return hc_squared; }
#else
#ifdef __cplusplus
extern "C"
#endif
#ifdef HC_MAP_CUT
double hc_mapped_part(const double *, int);
static inline double event_weight(const double* p) { return hc_mapped_part(p, HC_COMPONENT); }
#elif defined(HC_COMPONENT)
double hc_event_part(const double *, int);
static inline double event_weight(const double* p) { return hc_event_part(p, HC_COMPONENT); }
#else
double hc_event(const double *);
static inline double event_weight(const double* p) { return hc_event(p); }
#endif

#endif
