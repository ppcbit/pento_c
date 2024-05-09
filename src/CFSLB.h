#ifndef pento_c_CFSLB
#define pento_c_CFSLB

#include <flint/arb_types.h>
#include <flint/acb_types.h>

void CFSLB(acb_t F, const arb_ptr a_vec, const arb_ptr b_vec, const int alpha_cnt, const arb_t t,
           const int prec);

#endif