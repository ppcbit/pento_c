#include <flint/arb.h>
#include <flint/arb_hypgeom.h>

void moment(arb_t moment, arb_t a, arb_t b, int t, int order, int prec)
{
    arb_t term_1;
    arb_t term_2;
    arb_t term_3;
    arb_t term_4;
    arb_t z;

    arb_init(term_1);
    arb_init(term_2);
    arb_init(term_3);
    arb_init(term_4);
    arb_init(z);

    arb_one(z);

    arb_add_ui(term_1, a, order * 1, prec);

    arb_add_si(term_2, b, order * -1, prec);
    arb_add_ui(term_2, term_2, order * t, prec);

    arb_add(term_3, a, b, prec);
    arb_add_ui(term_3, term_3, order * t, prec);

    arb_lgamma(term_1, term_1, prec);
    arb_lgamma(term_2, term_2, prec);
    arb_lgamma(term_3, term_3, prec);
    arb_hypgeom_beta_lower(term_4, a, b, z, 0, prec);
    arb_log(term_4, term_4, prec);

    arb_add(moment, term_1, term_2, prec);
    arb_sub(moment, moment, term_3, prec);
    arb_sub(moment, moment, term_4, prec);

    arb_exp(moment, moment, prec);

    arb_clear(term_1);
    arb_clear(term_2);
    arb_clear(term_3);
    arb_clear(term_4);
}

void approximate_beta(arb_t c, arb_t d, arb_t moment_1, arb_t moment_2, int prec)
{

    arb_t term_1;
    arb_t term_2;
    arb_t term_3;

    arb_init(term_1);
    arb_init(term_2);
    arb_init(term_3);

    arb_sub(term_1, moment_1, moment_2, prec);

    arb_pow_ui(term_2, moment_1, 2, prec);
    arb_neg(term_2, term_2);
    arb_add(term_2, term_2, moment_2, prec);

    arb_set(term_3, moment_1);
    arb_mul(c, term_1, term_3, prec);
    arb_div(c, c, term_2, prec);

    arb_neg(term_3, moment_1);
    arb_add_ui(term_3, term_3, 1, prec);
    arb_mul(d, term_1, term_3, prec);
    arb_div(d, d, term_2, prec);

    arb_clear(term_1);
    arb_clear(term_2);
    arb_clear(term_3);
}