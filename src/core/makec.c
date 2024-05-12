#include <assert.h>
#include <flint/arb.h>
#include <flint/arb_mat.h>
#include "makec.h"
#include "arb_mat_is_one.h"

void makec(arb_mat_t c_mat, const int r_vec[], const arb_ptr l_vec, const int p, const int prec)
{

    assert(arb_mat_is_one(c_mat));

    arb_t term_1, term_2, term_3, term_4, term_5;

    arb_init(term_1);
    arb_init(term_2);
    arb_init(term_3);
    arb_init(term_4);
    arb_init(term_5);

    for (int j = 0; j < p; ++j)
    {
        arb_fac_ui(term_1, r_vec[j] - 1, prec);
        arb_ui_div(term_1, 1, term_1, prec);
        arb_one(term_2);
        for (int i = 0; i < p; ++i)
        {
            if (i != j)
            {
                arb_sub(term_3, &(l_vec[i]), &(l_vec[j]), prec);
                arb_pow_ui(term_3, term_3, r_vec[i], prec);
                arb_ui_div(term_3, 1, term_3, prec);
                arb_mul(term_2, term_2, term_3, prec);
            }
        }
        arb_mul(term_2, term_1, term_2, prec);
        arb_set(arb_mat_entry(c_mat, j, r_vec[j] - 1), term_2);
    }

    for (int j = 0; j < p; ++j)
    {
        for (int k = 1; k < r_vec[j]; ++k)
        {
            arb_zero(term_5);
            for (int i = 1; i < k + 1; ++i)
            {
                arb_fac_ui(term_1, r_vec[j] - k + i - 1, prec);
                arb_fac_ui(term_4, r_vec[j] - k - 1, prec);
                arb_div(term_1, term_1, term_4, prec);
                arb_zero(term_3);
                for (int h = 0; h < p; ++h)
                {
                    if (h != j)
                    {
                        arb_sub(term_2, &(l_vec[j]), &(l_vec[h]), prec);
                        arb_pow_ui(term_2, term_2, i, prec);
                        arb_ui_div(term_2, 1, term_2, prec);
                        arb_mul_ui(term_2, term_2, r_vec[h], prec);
                        arb_add(term_3, term_2, term_3, prec);
                    }
                }
                arb_mul(term_1, term_3, term_1, prec);
                arb_mul(term_1, term_1, arb_mat_entry(c_mat, j, r_vec[j] - 1 - (k - i)), prec);
                arb_add(term_5, term_1, term_5, prec);
            }
            arb_div_ui(term_5, term_5, k, prec);
            arb_set(arb_mat_entry(c_mat, j, r_vec[j] - 1 - k), term_5);
        }
    }

    arb_clear(term_1);
    arb_clear(term_2);
    arb_clear(term_3);
    arb_clear(term_4);
    arb_clear(term_5);
}