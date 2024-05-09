#ifndef pento_c_MomMG
#define pento_c_MomMG

#include <flint/arb_types.h>

void MomMG(arb_t mm, const arb_ptr gamma_vec, const arb_ptr b_vec, const arb_ptr beta_vec,
           const int h, const int gamma_cnt, const int b_cnt, const int beta_cnt, const int prec);

#endif