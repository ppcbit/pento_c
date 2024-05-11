#include <assert.h>
#include <stdlib.h>
#include <flint/profiler.h>
#include <flint/arb.h>
#include <flint/arb_mat.h>
#include "NEParams.h"
#include "Der.h"
#include "aaexpr.h"
#include "Mom_coeffs.h"
#include "NSolve.h"
#include "min.h"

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