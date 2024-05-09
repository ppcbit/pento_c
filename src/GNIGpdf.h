#ifndef pento_c_GNIGpdf
#define pento_c_GNIGpdf

#include <flint/arb_types.h>

void GNIGpdf(arb_t GNIGpdfval, const int *r, const int r_cnt, const arb_t bb, const arb_ptr l,
             const arb_t aa, const arb_t w, const int prec);

#endif