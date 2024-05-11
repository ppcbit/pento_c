#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <flint/arb_hypgeom.h>
#include "GNIGcdf.h"
#include "maxValue.h"
#include "makec.h"

void GNIGcdf(arb_t GNIGcdfval, const int *r, const int r_cnt, const arb_t bb, const arb_ptr l,
             const arb_t aa, const arb_t w, const int prec)
{

    arb_mat_t c_mat;
    arb_t term_1, term_2, term_3, term_4, term_5, term_6, term_7, term_8, term_9, term_10, term_11,
        term_12;

    arb_mat_init(c_mat, r_cnt, maxValue(r, r_cnt));
    arb_mat_ones(c_mat);

    makec(c_mat, r, l, r_cnt, prec);

    arb_init(term_1);
    arb_init(term_2);
    arb_init(term_3);
    arb_init(term_4);
    arb_init(term_5);
    arb_init(term_6);
    arb_init(term_7);
    arb_init(term_8);
    arb_init(term_9);
    arb_init(term_10);
    arb_init(term_11);
    arb_init(term_12);

    arb_pow(term_1, aa, bb, prec);
    arb_pow(term_2, w, bb, prec);

    arb_mul(term_2, term_1, term_2, prec);

    arb_add_ui(term_1, bb, 1, prec);
    arb_rgamma(term_3, term_1, prec);

    arb_mul(term_2, term_2, term_3, prec);

    arb_neg(term_4, aa);
    arb_mul(term_4, term_4, w, prec);

    arb_hypgeom_1f1(term_3, bb, term_1, term_4, 0, prec);

    arb_mul(term_2, term_2, term_3,
            prec); /* a^b*w^b/Gamma[b + 1]*Hypergeometric1F1[b, b + 1, -a w] */

    arb_one(term_1);

    for (int j = 0; j < r_cnt; ++j)
    {
        arb_pow_ui(term_3, &(l[j]), r[j], prec);
        arb_mul(term_1, term_1, term_3, prec);
    }

    arb_pow(term_3, aa, bb, prec);
    arb_mul(term_1, term_1, term_3, prec); /* Product[ll[[j]]^r[[j]], {j, 1, g}]*a^b */

    arb_zero(term_10);

    for (int j = 0; j < r_cnt; ++j)
    {
        arb_neg(term_5, &(l[j]));
        arb_mul(term_5, term_5, w, prec);
        arb_exp(term_5, term_5, prec); /* Exp[-ll[[j]]*w] */
        arb_zero(term_9);
        for (int k = 0; k < r[j]; ++k)
        {
            arb_pow_ui(term_3, &(l[j]), k + 1, prec);
            arb_div(term_3, arb_mat_entry(c_mat, j, k), term_3, prec);
            arb_fac_ui(term_12, k, prec);
            arb_mul(term_3, term_3, term_12, prec); /* c[[j]][[k]]/ll[[j]]^k*(k - 1)! */
            arb_zero(term_8);
            for (int i = 0; i < k + 1; ++i)
            {
                arb_add_ui(term_4, bb, i, prec);
                arb_pow(term_4, w, term_4, prec);
                arb_pow_ui(term_11, &(l[j]), i, prec);
                arb_mul(term_4, term_4, term_11, prec);
                arb_add_ui(term_11, bb, 1 + i, prec);
                arb_rgamma(term_11, term_11, prec);
                arb_mul(term_4, term_4, term_11, prec); /* w^(b + i)*ll[[j]]^i/Gamma[b + 1 + i] */
                arb_sub(term_6, aa, &(l[j]), prec);
                arb_mul(term_6, term_6, w, prec);
                arb_neg(term_6, term_6);
                arb_add_ui(term_7, bb, 1 + i, prec);
                arb_hypgeom_1f1(term_6, bb, term_7, term_6, 0, prec); /* resn[[j, i + 1]] */
                arb_mul(term_6, term_6, term_4, prec);
                arb_add(term_8, term_8, term_6, prec);
            }
            arb_mul(term_8, term_8, term_3, prec);
            arb_add(term_9, term_9, term_8, prec);
        }
        arb_mul(term_9, term_9, term_5, prec);
        arb_add(term_10, term_10, term_9, prec);
    }

    arb_mul(term_10, term_10, term_1, prec);
    arb_sub(GNIGcdfval, term_2, term_10, prec);

    arb_mat_clear(c_mat);
    arb_clear(term_1);
    arb_clear(term_2);
    arb_clear(term_3);
    arb_clear(term_4);
    arb_clear(term_5);
    arb_clear(term_6);
    arb_clear(term_7);
    arb_clear(term_8);
    arb_clear(term_9);
    arb_clear(term_10);
    arb_clear(term_11);
    arb_clear(term_12);
}