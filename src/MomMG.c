#include <assert.h>
#include <flint/arb.h>
#include "MomMG.h"

void MomMG(arb_t mm, const arb_ptr gamma_vec, const arb_ptr b_vec, const arb_ptr beta_vec,
           const int h, const int gamma_cnt, const int b_cnt, const int beta_cnt, const int prec)
{

    assert(b_cnt == beta_cnt);
    assert(gamma_cnt == b_cnt - 1);

    arb_t term_1, term_2, term_3;

    arb_init(term_1);
    arb_zero(term_1);

    for (int i = 0; i < gamma_cnt; ++i)
    {
        arb_add(term_1, term_1, &(gamma_vec[i]), prec);
    }

    arb_neg(term_1, term_1);
    arb_add_ui(term_1, term_1, 1, prec);

    arb_init(term_2);
    arb_init(term_3);
    arb_zero(mm);

    for (int i = 0; i < b_cnt; ++i)
    {
        arb_add_ui(term_2, &(b_vec[i]), 1, prec);
        arb_rising_ui(term_2, term_2, h - 1, prec);
        if (i != b_cnt - 1)
        {
            arb_mul(term_2, term_2, &(gamma_vec[i]), prec);
        }
        else
        {
            arb_mul(term_2, term_2, term_1, prec);
        }
        arb_mul(term_2, term_2, &(b_vec[i]), prec);
        arb_pow_ui(term_3, &(beta_vec[i]), h, prec);
        arb_div(term_2, term_2, term_3, prec);
        arb_add(mm, mm, term_2, prec);
    }

    arb_clear(term_1);
    arb_clear(term_2);
    arb_clear(term_3);
}