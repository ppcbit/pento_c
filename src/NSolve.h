#ifndef pento_c_NSolve
#define pento_c_NSolve

#include <flint/arb_types.h>

void NSolve(arb_mat_t x_mat, const arb_mat_t A_mat, const arb_mat_t b_mat, const int nrows,
            const int ncols, const int prec);

#endif