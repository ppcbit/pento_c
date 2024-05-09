#ifndef pento_c_NEParams
#define pento_c_NEParams

#include <flint/arb_types.h>
#include "types.h"

void NEParams(NEParams_struct *params, const arb_ptr alpha_vec, const arb_ptr beta_vec,
              const int alpha_cnt, const int nm, const int aexpr, const int prec, const int prec1,
              const int prec2);

#endif