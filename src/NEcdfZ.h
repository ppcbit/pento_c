#ifndef pento_c_NEcdfZ
#define pento_c_NEcdfZ

#include <flint/arb_types.h>

void NEcdfZ(arb_t NEcdfZval, const arb_ptr a, const arb_ptr b, int a_cnt, const arb_t z,
            const int nm, const int aexpr, const int prec, const int prec1, const int prec2);

#endif