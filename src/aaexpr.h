#ifndef pento_c_aaexpr
#define pento_c_aaexpr

#include <flint/arb_types.h>

void aaexpr(arb_t aa, const arb_ptr aj, const arb_ptr bj, const arb_ptr bjs, const int *mj,
            const arb_ptr mm, const int i, const int cnt, const int prec);

#endif