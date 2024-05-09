#include <assert.h>
#include <flint/arb_mat.h>
#include "NSolve.h"

void NSolve(arb_mat_t x_mat, const arb_mat_t A_mat, const arb_mat_t b_mat, const int nrows,
            const int ncols, const int prec)
{

    assert(nrows == ncols);

    arb_mat_solve(x_mat, A_mat, b_mat, prec);
}