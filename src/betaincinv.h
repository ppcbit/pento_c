#ifndef pento_c_betaincinv
#define pento_c_betaincinv

#include <flint/arb_types.h>

int betaincinv(arb_ptr out, const arb_t inp, void *params, slong order, slong prec);

#endif