#ifndef pento_c_approximation
#define pento_c_approximation

#include <flint/arb_types.h>

void moment(arb_t moment, arb_t a, arb_t b, int t, int order, int prec);
void approximate_beta(arb_t c, arb_t d, arb_t moment_1, arb_t moment_2, int prec);

#endif