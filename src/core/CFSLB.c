#include <flint/arb.h>
#include <flint/acb.h>
#include "CFSLB.h"

void CFSLB(acb_t F, const arb_ptr a_vec, const arb_ptr b_vec, const int alpha_cnt, const arb_t t,
           const int prec)
{

    arb_t term_1, term_2, term_3;
    acb_t term_4, term_5;

    acb_set_ui(F, 0);

    arb_init(term_1);
    arb_init(term_2);
    arb_init(term_3);
    acb_init(term_4);
    acb_init(term_5);

    arb_neg(term_3, t);

    for (int i = 0; i < alpha_cnt; ++i)
    {

        arb_add(term_1, &(a_vec[i]), &(b_vec[i]), prec);
        arb_set(term_2, &(a_vec[i]));

        acb_set_arb_arb(term_4, term_1, term_3);
        acb_set_arb_arb(term_5, term_2, term_3);

        arb_lgamma(term_1, term_1, prec);
        arb_lgamma(term_2, term_2, prec);
        arb_sub(term_2, term_1, term_2, prec);

        acb_lgamma(term_5, term_5, prec);
        acb_lgamma(term_4, term_4, prec);
        acb_sub(term_5, term_5, term_4, prec);

        acb_add_arb(term_5, term_5, term_2, prec);
        // acb_exp(term_5, term_5, prec);
        acb_add(F, F, term_5, prec);
    }

    acb_exp(F, F, prec);

    arb_clear(term_1);
    arb_clear(term_2);
    arb_clear(term_3);
    acb_clear(term_4);
    acb_clear(term_5);
}