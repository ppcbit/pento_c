#include <assert.h>
#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <flint/profiler.h>
#include <flint/arb_calc.h>
#include <pento_c/maxValue.h>
#include <pento_c/makec.h>
#include <pento_c/CFSLB.h>
#include <pento_c/MomMG.h>
#include <pento_c/Mom_coeffs.h>
#include <pento_c/Der.h>
#include <pento_c/aaexpr.h>
#include <pento_c/NSolve.h>
#include <pento_c/types.h>
#include <pento_c/GNIGpdf.h>
#include <pento_c/NEpdfW.h>
#include <pento_c/NEpdfZ.h>
#include <pento_c/GNIGcdf.h>
#include <pento_c/NEcdfW.h>
#include <pento_c/NEcdfZ.h>
#include <pento_c/NEcdfZbisect.h>
#include <pento_c/createParamVec.h>
#include <cargs.h>

int main(int argc, char **argv)
{

    cag_option_context context;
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
    const char *avalue = NULL, *bvalue = NULL, *xvalue = NULL, *gammavalue = NULL;
    int *r_vec;
    arb_ptr alpha_vec, beta_vec, x_vec, l_vec, gamma_vec, b_vec;
    arb_mat_t c_mat;
    arb_t mm, NEcdfWval, NEpdfWval, NEcdfZval, NEpdfZval;
    int p = 3;
    int alpha_cnt = 1;
    int beta_cnt = 1;
    int gamma_cnt = 1;
    int x_cnt = 1;
    int prec = 500;

    // This makes sure that there are no complains regaring -wmaybe-uninitialized
    alpha_vec = _arb_vec_init(alpha_cnt);
    beta_vec = _arb_vec_init(beta_cnt);
    x_vec = _arb_vec_init(x_cnt);
    gamma_vec = _arb_vec_init(gamma_cnt);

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
    NEcdfW(NEcdfWval, alpha_vec, beta_vec, alpha_cnt, w, 4, 6, 1500);

    arb_init(NEpdfWval);
    NEpdfW(NEpdfWval, alpha_vec, beta_vec, alpha_cnt, w, 4, 6, 1500);

    arb_t z;
    arb_init(z);
    arb_set_str(z, "0.157062", prec);
    mag_set(arb_radref(z), rad);

    arb_init(NEcdfZval);
    NEcdfZ(NEcdfZval, alpha_vec, beta_vec, alpha_cnt, z, 4, 6, 1500);

    arb_init(NEpdfZval);
    NEpdfZ(NEpdfZval, alpha_vec, beta_vec, alpha_cnt, z, 4, 6, 1500);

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
    params.par_prec = 1500;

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