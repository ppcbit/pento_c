#ifndef pento_c_GNIGcdf
#define pento_c_GNIGcdf

#include <flint/arb_types.h>

void GNIGcdf(arb_t GNIGcdfval, const int *r, const int r_cnt, const arb_t bb, const arb_ptr l,
             const arb_t aa, const arb_t w, const int prec);

#endif