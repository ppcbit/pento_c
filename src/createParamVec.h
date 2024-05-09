#ifndef pento_c_createParamVec
#define pento_c_createParamVec

#include <flint/arb_types.h>

arb_ptr createParamVec(const char *param, arb_ptr vec, int *cnt, const slong prec);

#endif