#include <assert.h>
#include <stdlib.h>
#include <flint/arb.h>
#include <flint/arb_mat.h>
#include "Mom_coeffs.h"

void MomMG_coeffs(arb_mat_t A_mat, arb_mat_t b_mat, const arb_ptr mm, const arb_ptr coeff_b_vec,
                  const arb_ptr coeff_beta_vec, const int nm, const int coeff_gamma_cnt,
                  const int coeff_b_cnt, const int coeff_beta_cnt, const int prec)
{

    assert(coeff_b_cnt == nm + 1);
    assert(coeff_b_cnt == coeff_beta_cnt);
    assert(coeff_gamma_cnt == coeff_b_cnt - 1);

    arb_t term_2, term_3;
    int *h_vec;

    h_vec = malloc(nm * sizeof(int));

    for (int i = 0; i < nm; ++i)
    {
        h_vec[i] = i + 1;
    }

    arb_init(term_2);
    arb_init(term_3);
    arb_mat_zero(A_mat);

    for (int j = 0; j < nm; ++j)
    {
        for (int i = 0; i < coeff_gamma_cnt; ++i)
        {

            /* Pochhammer[1+b, -1+h]*/
            arb_add_ui(term_2, &(coeff_b_vec[i]), 1, prec);
            arb_rising_ui(term_2, term_2, h_vec[j] - 1, prec);

            /* b */
            arb_mul(term_2, term_2, &(coeff_b_vec[i]), prec);

            /* beta ^ -h*/
            arb_pow_ui(term_3, &(coeff_beta_vec[i]), h_vec[j], prec);
            arb_div(term_2, term_2, term_3, prec);

            arb_set(arb_mat_entry(A_mat, h_vec[j] - 1, i), term_2);
        }
    }

    for (int j = 0; j < nm; ++j)
    {
        for (int i = 0; i < coeff_gamma_cnt; ++i)
        {

            /* Pochhammer[1+b, -1+h]*/
            arb_add_ui(term_2, &(coeff_b_vec[coeff_gamma_cnt]), 1, prec);
            arb_rising_ui(term_2, term_2, h_vec[j] - 1, prec);

            /* b */
            arb_mul(term_2, term_2, &(coeff_b_vec[coeff_gamma_cnt]), prec);

            /* beta ^ -h*/
            arb_pow_ui(term_3, &(coeff_beta_vec[coeff_gamma_cnt]), h_vec[j], prec);
            arb_div(term_2, term_2, term_3, prec);
            arb_sub(arb_mat_entry(A_mat, h_vec[j] - 1, i), arb_mat_entry(A_mat, h_vec[j] - 1, i),
                    term_2, prec);
        }
        arb_sub(arb_mat_entry(b_mat, j, 0), &(mm[j]), term_2, prec);
    }

    free(h_vec);
    arb_clear(term_2);
    arb_clear(term_3);
}