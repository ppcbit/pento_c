#ifndef pento_c_approximation_moment
#define pento_c_approximation_moment

#include <flint/arb_types.h>

void moment(arb_t moment, arb_t a, arb_t b, int t, int order, int prec);

#endif