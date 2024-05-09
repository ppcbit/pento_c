#ifndef pento_c_Der
#define pento_c_Der

#include <flint/arb_types.h>

void Der(arb_ptr mm, const arb_ptr a_vec, const arb_ptr b_vec, const int alpha_cnt, const int nd,
         const int prec1, const int prec2);

#endif