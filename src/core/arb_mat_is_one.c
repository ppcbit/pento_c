#include "arb_mat_is_one.h"

int arb_mat_is_one(const arb_mat_t A)
{
    slong i, j, n, m;

    n = arb_mat_nrows(A);
    m = arb_mat_ncols(A);

    for (i = 0; i < n; i++)
        for (j = 0; j < m; j++)
            if (!arb_is_one(arb_mat_entry(A, i, j)))
                return 0;

    return 1;
}