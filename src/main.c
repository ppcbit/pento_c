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
#include "maxValue.h"
#include "makec.h"
#include "CFSLB.h"
#include "MomMG.h"
#include "Mom_coeffs.h"
#include "Der.h"
#include "aaexpr.h"
#include "NSolve.h"
#include "types.h"
#include "NEParams.h"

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