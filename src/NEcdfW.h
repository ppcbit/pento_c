#ifndef pento_c_NEcdfW
#define pento_c_NEcdfW

#include <flint/arb_types.h>

void NEcdfW(arb_t NEcdfWval, const arb_ptr a, const arb_ptr b, int a_cnt, const arb_t w,
            const int nm, const int aexpr, const int prec, const int prec1, const int prec2);

#endif