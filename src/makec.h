#ifndef pento_c_makec
#define pento_c_makec

#include <flint/arb_types.h>

void makec(arb_mat_t c_mat, const int r_vec[], const arb_ptr l_vec, const int p, const int prec);

#endif