#include <assert.h>
#include <cargs.h>
#include <flint/acb.h>
#include <flint/acb_calc.h>
#include <flint/acb_hypgeom.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>
#include <flint/arb_calc.h>
#include <flint/arb_hypgeom.h>
#include <flint/arb_mat.h>
#include <flint/arf.h>
#include <flint/fmpq.h>
#include <flint/profiler.h>
#include <float.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#define min(a, b)               \
    ({                          \
        __typeof__(a) _a = (a); \
        __typeof__(b) _b = (b); \
        _a < _b ? _a : _b;      \
    })

static struct cag_option options[] = {{.identifier = 'a',
                                       .access_letters = "a",
                                       .access_name = "",
                                       .value_name = "",
                                       .description = ""},
                                      {.identifier = 'b',
                                       .access_letters = "b",
                                       .access_name = "",
                                       .value_name = "",
                                       .description = ""},
                                      {.identifier = 'g',
                                       .access_letters = "g",
                                       .access_name = "",
                                       .value_name = "",
                                       .description = ""},
                                      {.identifier = 'x',
                                       .access_letters = "x",
                                       .access_name = "",
                                       .value_name = "",
                                       .description = ""}};

typedef struct
{
    arb_mat_t NEParams_weights;
    int *NEParams_ms;
    int NEParams_ms_length;
    arb_ptr NEParams_asr;
    int NEParams_asr_length;
    arb_t NEParams_r;
    arb_t NEParams_aa;
} NEParams_struct;

typedef struct
{
    arb_ptr par_a;
    arb_ptr par_b;
    int par_a_cnt;
    int par_nm;
    int par_aexpr;
    int par_prec;
    int par_prec1;
    int par_prec2;
    arb_t par_q;
} NE_struct;

int maxValue(const int arr[], const int size)
{
    size_t i;
    int max_val = arr[0];

    for (i = 1; i < size; ++i)
    {
        if (arr[i] > max_val)
        {
            max_val = arr[i];
        }
    }
    return max_val;
}

void makec(arb_mat_t c_mat, const int r_vec[], const arb_ptr l_vec, const int p, const int prec)
{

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

arb_ptr createParamVec(const char *param, arb_ptr vec, int *cnt, const slong prec)
{
    char *token, *str, *tofree;
    arb_t tmp;
    mag_t rad;
    int i = 0;

    tofree = str = strdup(param); // We own str's memory now.
    char *cch = strchr(str, ',');

    while (cch != NULL)
    {
        *cnt = (*cnt) + 1;
        cch = strchr(cch + 1, ',');
    }

    arb_init(tmp);
    mag_init(rad);
    mag_zero(rad);
    vec = _arb_vec_init((*cnt));

    while ((token = strsep(&str, ",")))
    {
        arb_set_str(tmp, token, prec);
        arb_set(&(vec[i]), tmp);
        mag_set(arb_radref(&(vec[i])), rad);
        i = i + 1;
    }

    arb_clear(tmp);
    mag_clear(rad);
    free(tofree);
    return vec;
}

void CFSLB(acb_t F, const arb_ptr a_vec, const arb_ptr b_vec, const int alpha_cnt, const arb_t t,
           const int prec)
{

    arb_t term_1, term_2, term_3;
    acb_t term_4, term_5;

    acb_set_ui(F, 1);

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
        acb_exp(term_5, term_5, prec);
        acb_mul(F, F, term_5, prec);
    }

    arb_clear(term_1);
    arb_clear(term_2);
    arb_clear(term_3);
    acb_clear(term_4);
    acb_clear(term_5);
}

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

void Der(arb_ptr mm, const arb_ptr a_vec, const arb_ptr b_vec, const int alpha_cnt, const int nd,
         const int prec1, const int prec2)
{

    arb_t tt, tmp, tmp2, tmp3;
    acb_t tmp5, tmp6;
    mag_t rad;
    acb_ptr tmp4, yy;
    arb_ptr tt_vec;

    arb_init(tt);

    arb_set_str(tt, "1e-55", prec2);

    mag_init(rad);
    mag_zero(rad);
    mag_set(arb_radref(tt), rad);

    arb_init(tmp);
    arb_init(tmp2);
    arb_init(tmp3);
    tt_vec = _arb_vec_init(nd + 1);

    arb_neg(tmp, tt);

    arb_mul_ui(tmp2, tt, 2, prec2);
    arb_div_ui(tmp2, tmp2, nd, prec2);
    for (int i = 0; i < nd + 1; ++i)
    {
        arb_mul_ui(tmp3, tmp2, i, prec2);
        arb_add(tmp3, tmp, tmp3, prec2);
        arb_set(&(tt_vec[i]), tmp3);
    }

    yy = _acb_vec_init(nd + 1);
    for (int i = 0; i < nd + 1; ++i)
    {
        CFSLB(&(yy[i]), a_vec, b_vec, alpha_cnt, &(tt_vec[i]), prec2);
    }

    tmp4 = _acb_vec_init(nd);
    acb_init(tmp5);
    acb_init(tmp6);

    for (int i = 0; i < nd; ++i)
    {
        for (int j = 0; j < nd - i; ++j)
        {
            if (i == 0)
            {
                acb_sub(&(tmp4[j]), &(yy[j + 1]), &(yy[j]), prec2);
            }
            else
            {
                acb_sub(&(tmp4[j]), &(tmp4[j + 1]), &(tmp4[j]), prec2);
            }
            acb_div_ui(&(tmp4[j]), &(tmp4[j]), 2, prec2);
            acb_div_arb(&(tmp4[j]), &(tmp4[j]), tt, prec2);
            acb_mul_ui(&(tmp4[j]), &(tmp4[j]), nd, prec2);
        }
        int ll = nd - i;
        if ((ll % 2) == 0)
        {
            acb_add(tmp5, &(tmp4[(ll / 2) - 1]), &(tmp4[(ll / 2)]), prec2);
            acb_div_ui(tmp5, tmp5, 2, prec2);
            acb_onei(tmp6);
            acb_pow_si(tmp6, tmp6, -(i + 1), prec2);
            acb_mul(tmp5, tmp5, tmp6, prec2);
            arb_set(&(mm[i]), acb_realref(tmp5));
        }
        else
        {
            acb_onei(tmp6);
            acb_pow_si(tmp6, tmp6, i - 1, prec2);
            acb_mul(tmp6, &(tmp4[((ll + 1) / 2) - 1]), tmp6, prec2);
            arb_set(&(mm[i]), acb_realref(tmp6));
        }
        arb_abs(&(mm[i]), &(mm[i]));
    }

    arb_clear(tt);
    mag_clear(rad);
    arb_clear(tmp);
    arb_clear(tmp2);
    arb_clear(tmp3);
    acb_clear(tmp5);
    acb_clear(tmp6);
    _arb_vec_clear(tt_vec, nd + 1);
    _acb_vec_clear(yy, nd + 1);
    _acb_vec_clear(tmp4, nd);
}

void aaexpr(arb_t aa, const arb_ptr aj, const arb_ptr bj, const arb_ptr bjs, const int *mj,
            const arb_ptr mm, const int i, const int cnt, const int prec)
{

    arb_t tmp, tmp2, tmp3;
    arb_init(tmp);
    arb_init(tmp2);
    arb_init(tmp3);

    switch (i)
    {
    case 1:

        arb_add(aa, &(aj[0]), &(bjs[0]), prec);

        for (int j = 1; j < cnt; ++j)
        {
            arb_add(tmp, &(aj[j]), &(bjs[j]), prec);
            arb_min(aa, aa, tmp, prec);
        }

        break;

    case 2:

        arb_zero(aa);

        for (int j = 0; j < cnt; ++j)
        {
            arb_add(tmp, &(aj[j]), &(bjs[j]), prec);
            arb_add(aa, aa, tmp, prec);
        }

        arb_div_ui(aa, aa, cnt, prec);

        break;

    case 3:

        arb_zero(aa);
        arb_zero(tmp3);

        for (int j = 0; j < cnt; ++j)
        {
            arb_sub(tmp, &(bj[j]), &(bjs[j]), prec);
            arb_add(tmp2, &(aj[j]), &(bjs[j]), prec);
            arb_mul(tmp2, tmp, tmp2, prec);
            arb_add(aa, aa, tmp2, prec);
            arb_add(tmp3, tmp3, tmp, prec);
        }

        arb_div(aa, aa, tmp3, prec);

        break;

    case 4:

        arb_zero(aa);
        arb_zero(tmp3);

        for (int j = 0; j < cnt; ++j)
        {
            arb_add(tmp2, &(aj[j]), &(bjs[j]), prec);
            arb_mul_ui(tmp2, tmp2, mj[j], prec);
            arb_add(aa, aa, tmp2, prec);
            arb_add_ui(tmp3, tmp3, mj[j], prec);
        }

        arb_div(aa, aa, tmp3, prec);

        break;

    case 5:

        arb_zero(aa);
        arb_zero(tmp3);

        for (int j = 0; j < cnt; ++j)
        {
            arb_sub(tmp, &(bj[j]), &(bjs[j]), prec);
            arb_mul_ui(tmp, tmp, mj[j], prec);
            arb_add(tmp2, &(aj[j]), &(bjs[j]), prec);
            arb_mul(tmp2, tmp2, tmp, prec);
            arb_add(aa, aa, tmp2, prec);
            arb_add(tmp3, tmp3, tmp, prec);
        }

        arb_div(aa, aa, tmp3, prec);

        break;

    case 6:

        arb_pow_ui(tmp, &(mm[0]), 2, prec);
        arb_sub(tmp, &(mm[1]), tmp, prec);
        arb_div(aa, &(mm[0]), tmp, prec);

        break;

    default:
        arb_pow_ui(tmp, &(mm[0]), 2, prec);
        arb_sub(tmp, &(mm[1]), tmp, prec);
        arb_div(aa, &(mm[0]), tmp, prec);
    }

    arb_clear(tmp);
    arb_clear(tmp2);
    arb_clear(tmp3);
}

void NSolve(arb_mat_t x_mat, const arb_mat_t A_mat, const arb_mat_t b_mat, const int nrows,
            const int ncols, const int prec)
{

    assert(nrows == ncols);

    arb_mat_solve(x_mat, A_mat, b_mat, prec);
}

void NEParams(NEParams_struct *params, const arb_ptr alpha_vec, const arb_ptr beta_vec,
              const int alpha_cnt, const int nm, const int aexpr, const int prec, const int prec1,
              const int prec2)
{

    assert((aexpr >= 1) & (aexpr <= 6));

    typedef struct
    {
        arb_mat_t res;
        int m;
    } res_struct;

    typedef struct
    {
        arb_t ajl_a;
        int ajl_m;
    } ajl_struct;

    arb_mat_t res, A_mat, b_mat;
    res_struct *res_struct_vec;
    ajl_struct *ajl_struct_vec;
    arb_ptr aj, bj, bjs, bs, ajl, a_tmp, b_tmp, mm;
    fmpz_t tmp;
    arb_t tmp2;
    arb_ptr coeff_b_vec, coeff_beta_vec;
    int *mj;
    int res_struct_vec_index;
    int ajl_struct_vec_index;
    int res_struct_vec_matches_flag;
    int ajl_struct_vec_matches_flag;
    int ajl_length;

    arb_mat_t weights;
    int *ms;
    int ms_length;
    arb_ptr as;
    int as_length;
    arb_t r;
    arb_t aa;

    bs = _arb_vec_init(alpha_cnt);
    fmpz_init(tmp);
    arb_init(tmp2);
    arb_mat_init(res, alpha_cnt, 2);

    ajl_length = 0;
    for (int i = 0; i < alpha_cnt; ++i)
    {
        arb_set(arb_mat_entry(res, i, 0), &(alpha_vec[i]));
        arb_set(arb_mat_entry(res, i, 1), &(beta_vec[i]));
        arb_floor(&(bs[i]), &(beta_vec[i]), prec2);
        arb_get_unique_fmpz(tmp, &(bs[i]));
        ajl_length = ajl_length + (int)fmpz_get_ui(tmp);
    }

    ajl = _arb_vec_init(ajl_length);

    int loop = 0;
    for (int i = 0; i < alpha_cnt; ++i)
    {
        arb_get_unique_fmpz(tmp, &(bs[i]));
        for (int j = 0; j < (int)fmpz_get_ui(tmp); ++j)
        {
            arb_add_ui(tmp2, &(alpha_vec[i]), j, prec2);
            arb_set(&(ajl[loop]), tmp2);
            loop++;
        }
    }

    res_struct_vec = malloc(alpha_cnt * sizeof(res_struct));

    res_struct_vec_index = 0;
    for (int i = 0; i < alpha_cnt; ++i)
    {
        if (i == 0)
        {
            arb_mat_init(res_struct_vec[res_struct_vec_index].res, 1, 2);
            arb_set(arb_mat_entry(res_struct_vec[res_struct_vec_index].res, 0, 0),
                    arb_mat_entry(res, i, 0));
            arb_set(arb_mat_entry(res_struct_vec[res_struct_vec_index].res, 0, 1),
                    arb_mat_entry(res, i, 1));
            res_struct_vec[res_struct_vec_index].m = 1;
            res_struct_vec_index++;
        }
        else
        {
            res_struct_vec_matches_flag = 0;
            for (int j = 0; j < res_struct_vec_index; ++j)
            {
                if ((arf_equal(arb_midref(arb_mat_entry(res, i, 0)),
                               arb_midref(arb_mat_entry(res_struct_vec[j].res, 0, 0)))) &
                    (arf_equal(arb_midref(arb_mat_entry(res, i, 1)),
                               arb_midref(arb_mat_entry(res_struct_vec[j].res, 0, 1)))))
                {
                    res_struct_vec[j].m++;
                    res_struct_vec_matches_flag = 1;
                }
            }
            if (res_struct_vec_matches_flag == 0)
            {
                arb_mat_init(res_struct_vec[res_struct_vec_index].res, 1, 2);
                arb_set(arb_mat_entry(res_struct_vec[res_struct_vec_index].res, 0, 0),
                        arb_mat_entry(res, i, 0));
                arb_set(arb_mat_entry(res_struct_vec[res_struct_vec_index].res, 0, 1),
                        arb_mat_entry(res, i, 1));
                res_struct_vec[res_struct_vec_index].m = 1;
                res_struct_vec_index++;
            }
        }
    }

    ajl_struct_vec = malloc(ajl_length * sizeof(ajl_struct));

    ajl_struct_vec_index = 0;
    for (int i = 0; i < ajl_length; ++i)
    {
        if (i == 0)
        {
            arb_init(ajl_struct_vec[ajl_struct_vec_index].ajl_a);
            arb_set(ajl_struct_vec[ajl_struct_vec_index].ajl_a, &(ajl[i]));
            ajl_struct_vec[ajl_struct_vec_index].ajl_m = 1;
            ajl_struct_vec_index++;
        }
        else
        {
            ajl_struct_vec_matches_flag = 0;
            for (int j = 0; j < ajl_struct_vec_index; ++j)
            {
                if ((arf_equal(arb_midref(&(ajl[i])), arb_midref(ajl_struct_vec[j].ajl_a))))
                {
                    ajl_struct_vec[j].ajl_m++;
                    ajl_struct_vec_matches_flag = 1;
                }
            }
            if (ajl_struct_vec_matches_flag == 0)
            {
                arb_init(ajl_struct_vec[ajl_struct_vec_index].ajl_a);
                arb_set(ajl_struct_vec[ajl_struct_vec_index].ajl_a, &(ajl[i]));
                ajl_struct_vec[ajl_struct_vec_index].ajl_m = 1;
                ajl_struct_vec_index++;
            }
        }
    }

    aj = _arb_vec_init(res_struct_vec_index);
    bj = _arb_vec_init(res_struct_vec_index);
    bjs = _arb_vec_init(res_struct_vec_index);
    mj = malloc(res_struct_vec_index * sizeof(int));

    for (int i = 0; i < res_struct_vec_index; ++i)
    {
        arb_set(&(aj[i]), arb_mat_entry(res_struct_vec[i].res, 0, 0));
        arb_set(&(bj[i]), arb_mat_entry(res_struct_vec[i].res, 0, 1));
        mj[i] = res_struct_vec[i].m;
        arb_floor(&(bjs[i]), &(bj[i]), prec2);
    }

    as = _arb_vec_init(ajl_struct_vec_index);
    ms = malloc(ajl_struct_vec_index * sizeof(int));

    for (int i = 0; i < ajl_struct_vec_index; ++i)
    {
        arb_set(&(as[i]), ajl_struct_vec[i].ajl_a);
        ms[i] = ajl_struct_vec[i].ajl_m;
    }

    params->NEParams_asr = as;
    params->NEParams_ms = ms;
    params->NEParams_asr_length = ajl_struct_vec_index;
    params->NEParams_ms_length = ajl_struct_vec_index;

    a_tmp = _arb_vec_init(alpha_cnt);
    b_tmp = _arb_vec_init(alpha_cnt);

    for (int i = 0; i < alpha_cnt; ++i)
    {
        arb_add(tmp2, &(alpha_vec[i]), &(bs[i]), prec2);
        arb_set(&(a_tmp[i]), tmp2);
        arb_sub(tmp2, &(beta_vec[i]), &(bs[i]), prec2);
        arb_set(&(b_tmp[i]), tmp2);
    }

    mm = _arb_vec_init(nm);
    Der(mm, a_tmp, b_tmp, alpha_cnt, nm, prec1, prec2);

    arb_init(r);
    arb_zero(r);

    for (int i = 0; i < alpha_cnt; ++i)
    {
        arb_sub(tmp2, &(beta_vec[i]), &(bs[i]), prec2);
        arb_add(r, r, tmp2, prec2);
    }

    arb_init(params->NEParams_r);
    arb_set(params->NEParams_r, r);

    arb_init(aa);

    int i = 0;
    if (nm > 3)
    {
        i = aexpr;
    }
    else
    {
        i = min(6, aexpr);
    }

    aaexpr(aa, aj, bj, bjs, mj, mm, i, res_struct_vec_index, prec2);

    arb_init(params->NEParams_aa);
    arb_set(params->NEParams_aa, aa);

    int coeff_gamma_cnt = nm;

    int coeff_b_cnt = nm + 1;
    coeff_b_vec = _arb_vec_init(coeff_b_cnt);

    for (int i = 0; i < coeff_b_cnt; ++i)
    {
        arb_add_ui(tmp2, r, i, prec2);
        arb_set(&(coeff_b_vec[i]), tmp2);
    }

    int coeff_beta_cnt = nm + 1;
    coeff_beta_vec = _arb_vec_init(coeff_beta_cnt);

    for (int i = 0; i < coeff_beta_cnt; ++i)
    {
        arb_set(&(coeff_beta_vec[i]), aa);
    }

    arb_mat_init(A_mat, nm, coeff_gamma_cnt);
    arb_mat_init(b_mat, nm, 1);
    MomMG_coeffs(A_mat, b_mat, mm, coeff_b_vec, coeff_beta_vec, nm, coeff_gamma_cnt, coeff_b_cnt,
                 coeff_beta_cnt, prec2);

    arb_mat_init(weights, coeff_gamma_cnt, 1);
    NSolve(weights, A_mat, b_mat, nm, coeff_gamma_cnt, prec2);

    arb_mat_init(params->NEParams_weights, weights->r, weights->c);
    arb_mat_set(params->NEParams_weights, weights);

    meminfo_t meminfo;
    get_memory_usage(meminfo);

    for (int i = 0; i < ajl_struct_vec_index; ++i)
    {
        arb_clear(ajl_struct_vec[i].ajl_a);
    }

    for (int i = 0; i < res_struct_vec_index; ++i)
    {
        arb_mat_clear(res_struct_vec[i].res);
    }

    free(res_struct_vec);
    free(ajl_struct_vec);
    free(mj);
    _arb_vec_clear(aj, res_struct_vec_index);
    _arb_vec_clear(bj, res_struct_vec_index);
    _arb_vec_clear(bs, res_struct_vec_index);
    _arb_vec_clear(ajl, ajl_length);
    _arb_vec_clear(bjs, res_struct_vec_index);
    fmpz_clear(tmp);
    arb_clear(tmp2);
    arb_mat_clear(res);
    _arb_vec_clear(a_tmp, alpha_cnt);
    _arb_vec_clear(b_tmp, alpha_cnt);
    _arb_vec_clear(mm, nm);
    _arb_vec_clear(coeff_b_vec, coeff_b_cnt);
    _arb_vec_clear(coeff_beta_vec, coeff_beta_cnt);
    arb_mat_clear(A_mat);
    arb_mat_clear(b_mat);
    arb_clear(r);
    arb_clear(aa);
    arb_mat_clear(weights);
}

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
            arb_mul(term_4, term_4, term_5, prec);
            arb_add(term_7, term_7, term_4, prec);
        }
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

void NEpdfW(arb_t NEpdfWval, const arb_ptr a, const arb_ptr b, int a_cnt, const arb_t w,
            const int nm, const int aexpr, const int prec, const int prec1, const int prec2)
{

    arb_mat_t NEParams_weights;
    int *NEParams_ms;
    int NEParams_ms_length;
    arb_ptr NEParams_asr;
    int NEParams_asr_length;
    arb_t NEParams_r;
    arb_t NEParams_aa;
    NEParams_struct params;
    arb_ptr GNIGpdfvals;
    arb_t bb, term_1, term_2, term_3, term_4;

    NEParams(&params, a, b, a_cnt, nm, aexpr, prec, prec1, prec2);

    GNIGpdfvals = _arb_vec_init(nm);
    arb_init(bb);
    arb_init(term_1);
    arb_init(term_2);
    arb_init(term_3);
    arb_init(term_4);

    arb_zero(term_1);

    for (int j = 0; j < nm; ++j)
    {

        arb_add_ui(bb, params.NEParams_r, j, prec);
        GNIGpdf(&(GNIGpdfvals[j]), params.NEParams_ms, params.NEParams_ms_length, bb,
                params.NEParams_asr, params.NEParams_aa, w, prec);

        arb_mul(term_2, &(GNIGpdfvals[j]), arb_mat_entry(params.NEParams_weights, j, 0), prec);
        arb_add(term_1, term_1, term_2, prec);
    }

    arb_zero(term_2);

    for (int j = 0; j < params.NEParams_weights->r; ++j)
    {
        arb_add(term_2, term_2, arb_mat_entry(params.NEParams_weights, j, 0), prec);
    }

    arb_neg(term_2, term_2);
    arb_add_ui(term_2, term_2, 1, prec);

    arb_add_ui(term_3, term_3, nm, prec);
    GNIGpdf(term_4, params.NEParams_ms, params.NEParams_ms_length, term_3, params.NEParams_asr,
            params.NEParams_aa, w, prec);
    arb_mul(term_2, term_2, term_4, prec);
    arb_add(NEpdfWval, term_2, term_1, prec);

    free(params.NEParams_ms);               /* freeing the original "ms" */
    arb_clear(params.NEParams_r);           /* clear because it is a copy */
    arb_clear(params.NEParams_aa);          /* clear because it is a copy */
    arb_mat_clear(params.NEParams_weights); /* clear because it is a copy */
    _arb_vec_clear(params.NEParams_asr,
                   params.NEParams_asr_length); /* clearing the original "as" */
    _arb_vec_clear(GNIGpdfvals, nm);
    arb_clear(bb);
    arb_clear(term_1);
    arb_clear(term_2);
    arb_clear(term_3);
    arb_clear(term_4);
}

void NEpdfZ(arb_t NEpdfZval, const arb_ptr a, const arb_ptr b, int a_cnt, const arb_t z,
            const int nm, const int aexpr, const int prec, const int prec1, const int prec2)
{

    arb_mat_t NEParams_weights;
    int *NEParams_ms;
    int NEParams_ms_length;
    arb_ptr NEParams_asr;
    int NEParams_asr_length;
    arb_t NEParams_r;
    arb_t NEParams_aa;
    NEParams_struct params;
    arb_ptr GNIGpdfvals;
    arb_t w, bb, term_1, term_2, term_3, term_4;

    NEParams(&params, a, b, a_cnt, nm, aexpr, prec, prec1, prec2);

    GNIGpdfvals = _arb_vec_init(nm);
    arb_init(bb);
    arb_init(term_1);
    arb_init(term_2);
    arb_init(term_3);
    arb_init(term_4);
    arb_init(w);

    arb_zero(term_1);
    arb_log(w, z, prec);
    arb_neg(w, w);

    for (int j = 0; j < nm; ++j)
    {

        arb_add_ui(bb, params.NEParams_r, j, prec);
        GNIGpdf(&(GNIGpdfvals[j]), params.NEParams_ms, params.NEParams_ms_length, bb,
                params.NEParams_asr, params.NEParams_aa, w, prec);

        arb_mul(term_2, &(GNIGpdfvals[j]), arb_mat_entry(params.NEParams_weights, j, 0), prec);
        arb_add(term_1, term_1, term_2, prec);
    }

    arb_zero(term_2);

    for (int j = 0; j < params.NEParams_weights->r; ++j)
    {
        arb_add(term_2, term_2, arb_mat_entry(params.NEParams_weights, j, 0), prec);
    }

    arb_neg(term_2, term_2);
    arb_add_ui(term_2, term_2, 1, prec);

    arb_add_ui(term_3, term_3, nm, prec);

    arb_div(w, w, z, prec);
    GNIGpdf(term_4, params.NEParams_ms, params.NEParams_ms_length, term_3, params.NEParams_asr,
            params.NEParams_aa, w, prec);
    arb_mul(term_2, term_2, term_4, prec);
    arb_add(NEpdfZval, term_2, term_1, prec);

    free(params.NEParams_ms);               /* freeing the original "ms" */
    arb_clear(params.NEParams_r);           /* clear because it is a copy */
    arb_clear(params.NEParams_aa);          /* clear because it is a copy */
    arb_mat_clear(params.NEParams_weights); /* clear because it is a copy */
    _arb_vec_clear(params.NEParams_asr,
                   params.NEParams_asr_length); /* clearing the original "as" */
    _arb_vec_clear(GNIGpdfvals, nm);
    arb_clear(bb);
    arb_clear(term_1);
    arb_clear(term_2);
    arb_clear(term_3);
    arb_clear(term_4);
    arb_clear(w);
}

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

void NEcdfW(arb_t NEcdfWval, const arb_ptr a, const arb_ptr b, int a_cnt, const arb_t w,
            const int nm, const int aexpr, const int prec, const int prec1, const int prec2)
{

    arb_mat_t NEParams_weights;
    int *NEParams_ms;
    int NEParams_ms_length;
    arb_ptr NEParams_asr;
    int NEParams_asr_length;
    arb_t NEParams_r;
    arb_t NEParams_aa;
    NEParams_struct params;
    arb_ptr GNIGcdfvals;
    arb_t bb, term_1, term_2, term_3, term_4;

    NEParams(&params, a, b, a_cnt, nm, aexpr, prec, prec1, prec2);

    GNIGcdfvals = _arb_vec_init(nm);
    arb_init(bb);
    arb_init(term_1);
    arb_init(term_2);
    arb_init(term_3);
    arb_init(term_4);

    arb_zero(term_1);

    for (int j = 0; j < nm; ++j)
    {

        arb_add_ui(bb, params.NEParams_r, j, prec);
        GNIGcdf(&(GNIGcdfvals[j]), params.NEParams_ms, params.NEParams_ms_length, bb,
                params.NEParams_asr, params.NEParams_aa, w, prec);

        arb_mul(term_2, &(GNIGcdfvals[j]), arb_mat_entry(params.NEParams_weights, j, 0), prec);
        arb_add(term_1, term_1, term_2, prec);
    }

    arb_zero(term_2);

    for (int j = 0; j < params.NEParams_weights->r; ++j)
    {
        arb_add(term_2, term_2, arb_mat_entry(params.NEParams_weights, j, 0), prec);
    }

    arb_neg(term_2, term_2);
    arb_add_ui(term_2, term_2, 1, prec);

    arb_add_ui(term_3, term_3, nm, prec);
    GNIGcdf(term_4, params.NEParams_ms, params.NEParams_ms_length, term_3, params.NEParams_asr,
            params.NEParams_aa, w, prec);
    arb_mul(term_2, term_2, term_4, prec);
    arb_add(NEcdfWval, term_2, term_1, prec);

    free(params.NEParams_ms);               /* freeing the original "ms" */
    arb_clear(params.NEParams_r);           /* clear because it is a copy */
    arb_clear(params.NEParams_aa);          /* clear because it is a copy */
    arb_mat_clear(params.NEParams_weights); /* clear because it is a copy */
    _arb_vec_clear(params.NEParams_asr,
                   params.NEParams_asr_length); /* clearing the original "as" */
    _arb_vec_clear(GNIGcdfvals, nm);
    arb_clear(bb);
    arb_clear(term_1);
    arb_clear(term_2);
    arb_clear(term_3);
    arb_clear(term_4);
}

void NEcdfZ(arb_t NEcdfZval, const arb_ptr a, const arb_ptr b, int a_cnt, const arb_t z,
            const int nm, const int aexpr, const int prec, const int prec1, const int prec2)
{

    arb_mat_t NEParams_weights;
    int *NEParams_ms;
    int NEParams_ms_length;
    arb_ptr NEParams_asr;
    int NEParams_asr_length;
    arb_t NEParams_r;
    arb_t NEParams_aa;
    NEParams_struct params;
    arb_ptr GNIGcdfvals;
    arb_t w, bb, term_1, term_2, term_3, term_4;

    NEParams(&params, a, b, a_cnt, nm, aexpr, prec, prec1, prec2);

    GNIGcdfvals = _arb_vec_init(nm);
    arb_init(bb);
    arb_init(term_1);
    arb_init(term_2);
    arb_init(term_3);
    arb_init(term_4);
    arb_init(w);

    arb_zero(term_1);
    arb_log(w, z, prec);
    arb_neg(w, w);

    for (int j = 0; j < nm; ++j)
    {

        arb_add_ui(bb, params.NEParams_r, j, prec);
        GNIGcdf(&(GNIGcdfvals[j]), params.NEParams_ms, params.NEParams_ms_length, bb,
                params.NEParams_asr, params.NEParams_aa, w, prec);

        arb_mul(term_2, &(GNIGcdfvals[j]), arb_mat_entry(params.NEParams_weights, j, 0), prec);
        arb_add(term_1, term_1, term_2, prec);
    }

    arb_zero(term_2);

    for (int j = 0; j < params.NEParams_weights->r; ++j)
    {
        arb_add(term_2, term_2, arb_mat_entry(params.NEParams_weights, j, 0), prec);
    }

    arb_neg(term_2, term_2);
    arb_add_ui(term_2, term_2, 1, prec);

    arb_add_ui(term_3, term_3, nm, prec);
    GNIGcdf(term_4, params.NEParams_ms, params.NEParams_ms_length, term_3, params.NEParams_asr,
            params.NEParams_aa, w, prec);
    arb_mul(term_2, term_2, term_4, prec);
    arb_add(NEcdfZval, term_2, term_1, prec);
    arb_neg(NEcdfZval, NEcdfZval);
    arb_add_ui(NEcdfZval, NEcdfZval, 1, prec);

    free(params.NEParams_ms);               /* freeing the original "ms" */
    arb_clear(params.NEParams_r);           /* clear because it is a copy */
    arb_clear(params.NEParams_aa);          /* clear because it is a copy */
    arb_mat_clear(params.NEParams_weights); /* clear because it is a copy */
    _arb_vec_clear(params.NEParams_asr,
                   params.NEParams_asr_length); /* clearing the original "as" */
    _arb_vec_clear(GNIGcdfvals, nm);
    arb_clear(bb);
    arb_clear(term_1);
    arb_clear(term_2);
    arb_clear(term_3);
    arb_clear(term_4);
    arb_clear(w);
}

int NEcdfZbisect(arb_ptr out, const arb_t inp, void *params, slong order, slong prec)
{

    NE_struct *par = params;
    arb_t q;
    arb_init(q);

    if (order == 1)
    {
        if (arb_is_zero(inp))
        {
            arb_one(&(out[0]));
            arb_neg(&(out[0]), &(out[0]));
        }
        else
        {
            NEcdfZ(&(out[0]), par->par_a, par->par_b, par->par_a_cnt, inp, par->par_nm,
                   par->par_aexpr, par->par_prec, par->par_prec1, par->par_prec2);
            arb_neg(q, par->par_q);
            arb_add(&(out[0]), &(out[0]), q, prec);
        }
    }
    else
    {
        printf("Not Implemented !");
        exit(0);
    }

    arb_clear(q);
    return 0;
}

int main(int argc, char **argv)
{

    cag_option_context context;
    const char *avalue = NULL, *bvalue = NULL, *xvalue = NULL, *gammavalue = NULL;
    int *r_vec;
    arb_ptr alpha_vec, beta_vec, x_vec, l_vec, c_vec, gamma_vec, b_vec;
    arb_mat_t c_mat;
    arb_t mm, NEcdfWval, NEpdfWval, NEcdfZval, NEpdfZval;
    int p = 3;
    int alpha_cnt = 1;
    int beta_cnt = 1;
    int gamma_cnt = 1;
    int x_cnt = 1;
    int prec = 500;

    cag_option_init(&context, options, CAG_ARRAY_SIZE(options), argc, argv);

    while (cag_option_fetch(&context))
    {
        switch (cag_option_get_identifier(&context))
        {
        case 'a':
            avalue = cag_option_get_value(&context);
            alpha_vec = createParamVec(avalue, alpha_vec, &alpha_cnt, prec);
            break;
        case 'b':
            bvalue = cag_option_get_value(&context);
            beta_vec = createParamVec(bvalue, beta_vec, &beta_cnt, prec);
            break;
        case 'x':
            xvalue = cag_option_get_value(&context);
            x_vec = createParamVec(xvalue, x_vec, &x_cnt, prec);
            break;
        case 'g':
            gammavalue = cag_option_get_value(&context);
            gamma_vec = createParamVec(gammavalue, gamma_vec, &gamma_cnt, prec);
            break;
        default:
            abort();
        }
    }

    r_vec = malloc(p * sizeof(int));

    r_vec[0] = 2;
    r_vec[1] = 9;
    r_vec[2] = 4;

    l_vec = _arb_vec_init(p);

    arb_set_str(&(l_vec[0]), "5", prec);
    arb_set_str(&(l_vec[1]), "6", prec);
    arb_set_str(&(l_vec[2]), "7", prec);

    arb_mat_init(c_mat, p, maxValue(r_vec, p));
    arb_mat_ones(c_mat);

    makec(c_mat, r_vec, l_vec, p, prec);

    arb_init(mm);
    int h = 9;
    int b_cnt = beta_cnt;

    b_vec = _arb_vec_init(b_cnt);
    /* _arb_vec_set(b_vec, beta_vec, b_cnt); */

    for (int i = 0; i < b_cnt; ++i)
    {
        arb_add_ui(&(b_vec[i]), &(beta_vec[i]), 1, 1500);
    }

    MomMG(mm, gamma_vec, b_vec, beta_vec, h, gamma_cnt, b_cnt, beta_cnt, 1500);

    arb_t w;
    mag_t rad;
    arb_init(w);
    mag_init(rad);
    mag_zero(rad);
    arb_set_str(w, "0.861693", prec);
    mag_set(arb_radref(w), rad);

    arb_init(NEcdfWval);
    NEcdfW(NEcdfWval, alpha_vec, beta_vec, alpha_cnt, w, 4, 6, 500, 500, 1500);

    arb_init(NEpdfWval);
    NEpdfW(NEpdfWval, alpha_vec, beta_vec, alpha_cnt, w, 4, 6, 500, 500, 1500);

    arb_t z;
    arb_init(z);
    arb_set_str(z, "0.157062", prec);
    mag_set(arb_radref(z), rad);

    arb_init(NEcdfZval);
    NEcdfZ(NEcdfZval, alpha_vec, beta_vec, alpha_cnt, z, 4, 6, 500, 500, 1500);

    arb_init(NEpdfZval);
    NEpdfZ(NEpdfZval, alpha_vec, beta_vec, alpha_cnt, z, 4, 6, 500, 500, 1500);

    arf_struct *mid;

    mid = arb_midref(NEcdfWval);
    arf_printd(mid, 100);
    flint_printf("\n");

    mid = arb_midref(NEpdfWval);
    arf_printd(mid, 100);
    flint_printf("\n");

    mid = arb_midref(NEcdfZval);
    arf_printd(mid, 100);
    flint_printf("\n");

    mid = arb_midref(NEpdfZval);
    arf_printd(mid, 100);
    flint_printf("\n");

    NE_struct params;

    /*     arb_ptr out;
        arb_t inp;

        arb_init(inp);
        arb_set_str(inp, "1", prec);
        mag_set(arb_radref(inp), rad); */

    arb_init(params.par_q);
    arb_set_str(params.par_q, "0.5", prec);
    mag_set(arb_radref(params.par_q), rad);

    params.par_a = _arb_vec_init(alpha_cnt);
    _arb_vec_set(params.par_a, alpha_vec, alpha_cnt);

    params.par_b = _arb_vec_init(alpha_cnt);
    _arb_vec_set(params.par_b, beta_vec, beta_cnt);

    params.par_a_cnt = alpha_cnt;
    params.par_aexpr = 6;
    params.par_nm = 4;
    params.par_prec = 500;
    params.par_prec1 = 500;
    params.par_prec2 = 1500;

    /*     int order = 1;
        out = _arb_vec_init(order);
        func(out, inp, &(params), order, prec); */

    arf_interval_t r, start;
    arf_interval_init(r);
    arf_interval_init(start);
    arf_set_ui(&start->a, 0);
    arf_set_ui(&start->b, 1);

    arb_calc_refine_root_bisect(r, NEcdfZbisect, &(params), start, 10, prec);
    flint_printf("interval: ");
    arf_interval_printd(r, 15);
    flint_printf("\n");

    SHOW_MEMORY_USAGE;

    free(r_vec);
    _arb_vec_clear(alpha_vec, alpha_cnt);
    _arb_vec_clear(beta_vec, beta_cnt);
    _arb_vec_clear(x_vec, x_cnt);
    _arb_vec_clear(l_vec, p);
    arb_mat_clear(c_mat);
    arb_clear(mm);
    _arb_vec_clear(gamma_vec, gamma_cnt);
    _arb_vec_clear(b_vec, b_cnt);
    arb_clear(w);
    arb_clear(z);
    mag_clear(rad);
    arb_clear(NEcdfWval);
    arb_clear(NEpdfWval);
    arb_clear(NEcdfZval);
    arb_clear(NEpdfZval);
    arb_clear(params.par_q);
    _arb_vec_clear(params.par_a, alpha_cnt);
    _arb_vec_clear(params.par_b, beta_cnt);
    arf_interval_clear(r);
    arf_interval_clear(start);
    return 0;
}