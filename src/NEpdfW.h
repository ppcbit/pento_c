#ifndef pento_c_NEpdfW
#define pento_c_NEpdfW

#include <flint/arb_types.h>

void NEpdfW(arb_t NEpdfWval, const arb_ptr a, const arb_ptr b, int a_cnt, const arb_t w,
            const int nm, const int aexpr, const int prec, const int prec1, const int prec2);

#endif