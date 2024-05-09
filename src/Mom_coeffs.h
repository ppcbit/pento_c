#ifndef pento_c_MomMG_coeffs
#define pento_c_MomMG_coeffs

#include <flint/arb_types.h>

void MomMG_coeffs(arb_mat_t A_mat, arb_mat_t b_mat, const arb_ptr mm, const arb_ptr coeff_b_vec,
                  const arb_ptr coeff_beta_vec, const int nm, const int coeff_gamma_cnt,
                  const int coeff_b_cnt, const int coeff_beta_cnt, const int prec);

#endif