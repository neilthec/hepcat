#include "weight.h"

void hc_weight_(const double* momenta, double* weight) {
    *weight = event_weight(momenta);
}
