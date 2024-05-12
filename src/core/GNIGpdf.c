#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <flint/arb_hypgeom.h>
#include "GNIGpdf.h"
#include "maxValue.h"
#include "makec.h"

void GNIGpdf(arb_t GNIGpdfval, const int *r, const int r_cnt, const arb_t bb, const arb_ptr l,
             const arb_t aa, const arb_t w, const int prec)
{

    arb_mat_t c_mat;
    arb_t term_1, term_2, term_3, term_4, term_5, term_6, term_7, term_8;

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

    arb_one(term_1);

    for (int j = 0; j < r_cnt; ++j)
    {
        arb_pow_ui(term_2, &(l[j]), r[j], prec);
        arb_mul(term_1, term_1, term_2, prec);
    }

    arb_pow(term_2, aa, bb, prec);
    arb_mul(term_1, term_1, term_2, prec); /* Product[ll[[j]]^r[[j]], {j, 1, g}]*a^b */

    arb_zero(term_2);

    for (int j = 0; j < r_cnt; ++j)
    {
        arb_neg(term_3, &(l[j]));
        arb_mul(term_3, term_3, w, prec);
        arb_exp(term_3, term_3, prec); /* Exp[-ll[[j]]*w] */
        arb_zero(term_7);
        for (int k = 0; k < r[j]; ++k)
        {
            arb_fac_ui(term_4, k, prec);
            arb_add_ui(term_5, bb, k + 1, prec);
            arb_rgamma(term_6, term_5, prec);
            arb_mul(term_6, term_6, term_4, prec);
            arb_add_ui(term_5, bb, k, prec);
            arb_pow(term_5, w, term_5, prec);
            arb_mul(term_5, term_5, term_6, prec);
            arb_mul(term_5, term_5, arb_mat_entry(c_mat, j, k),
                    prec); /* c[[j]][[k]]*Gamma[k]/Gamma[k + b]*w^(k + b - 1) */
            arb_sub(term_4, aa, &(l[j]), prec);
            arb_mul(term_4, term_4, w, prec);
            arb_neg(term_4, term_4);
            arb_add_ui(term_6, bb, k + 1, prec);
            arb_hypgeom_1f1(term_4, bb, term_6, term_4, 0, prec); /* resn[[j, k]] */
            // arb_printd(term_4, 10);
            // printf("\n");
            arb_mul(term_4, term_4, term_5, prec);
            arb_add(term_7, term_7, term_4, prec);
        }
        // printf("==========================\n");
        arb_mul(term_8, term_7, term_3, prec);
        arb_add(term_2, term_2, term_8, prec);
    }

    arb_mul(GNIGpdfval, term_2, term_1, prec);

    arb_mat_clear(c_mat);
    arb_clear(term_1);
    arb_clear(term_2);
    arb_clear(term_3);
    arb_clear(term_4);
    arb_clear(term_5);
    arb_clear(term_6);
    arb_clear(term_7);
    arb_clear(term_8);
}