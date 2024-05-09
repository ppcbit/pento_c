#ifndef pento_c_NEpdfZ
#define pento_c_NEpdfZ

#include <flint/arb_types.h>

void NEpdfZ(arb_t NEpdfZval, const arb_ptr a, const arb_ptr b, int a_cnt, const arb_t z,
            const int nm, const int aexpr, const int prec, const int prec1, const int prec2);

#endif