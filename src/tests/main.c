#include <stdlib.h>
#include <cargs.h>
#include <flint/arb.h>
#include <flint/profiler.h>
#include <flint/arb_calc.h>
#include <flint/arb_hypgeom.h>
#include <pento_c/types.h>
#include <pento_c/NEcdfZbisect.h>
#include <pento_c/NEcdfWbisect.h>
#include <pento_c/approximation.h>
#include <pento_c/betaincinv.h>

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
                                          {.identifier = 't',
                                           .access_letters = "t",
                                           .access_name = "",
                                           .value_name = "",
                                           .description = ""},
                                          {.identifier = 'q',
                                           .access_letters = "q",
                                           .access_name = "",
                                           .value_name = "",
                                           .description = ""}};
    const char *avalue = NULL, *bvalue = NULL, *tvalue = NULL, *qvalue = NULL;
    arb_t a, b, q, moment_1, moment_2, c, d;
    arb_ptr alpha_vec, beta_vec;
    int t = 1, alpha_cnt = 1, beta_cnt = 1;
    int prec = 200;
    mag_t rad;
    NE_struct *params;

    mag_init(rad);
    mag_zero(rad);

    arb_init(a);
    arb_init(b);
    arb_init(q);
    arb_init(moment_1);
    arb_init(moment_2);
    arb_init(c);
    arb_init(d);

    // This makes sure that there are no complains regaring -wmaybe-uninitialized
    alpha_vec = _arb_vec_init(alpha_cnt);
    beta_vec = _arb_vec_init(beta_cnt);

    cag_option_init(&context, options, CAG_ARRAY_SIZE(options), argc, argv);

    while (cag_option_fetch(&context))
    {
        switch (cag_option_get_identifier(&context))
        {
        case 'a':
            avalue = cag_option_get_value(&context);
            arb_set_str(a, avalue, prec);
            mag_set(arb_radref(a), rad);
            break;
        case 'b':
            bvalue = cag_option_get_value(&context);
            arb_set_str(b, bvalue, prec);
            mag_set(arb_radref(b), rad);
            break;
        case 't':
            tvalue = cag_option_get_value(&context);
            t = atoi(tvalue);
            break;
        case 'q':
            qvalue = cag_option_get_value(&context);
            arb_set_str(q, qvalue, prec);
            mag_set(arb_radref(q), rad);
            break;
        default:
            abort();
        }
    }

    alpha_cnt = t + 1;
    beta_cnt = t + 1;
    alpha_vec = _arb_vec_init(alpha_cnt);
    beta_vec = _arb_vec_init(beta_cnt);

    for (int i = 0; i < alpha_cnt; ++i)
    {
        if (i == 0)
        {
            arb_set(&(alpha_vec[i]), a);
            arb_set(&(beta_vec[i]), b);
        }
        else
        {
            arb_set(&(alpha_vec[i]), b);
            arb_set(&(beta_vec[i]), a);
        }
    }

    // _arb_vec_printd(alpha_vec, alpha_cnt, 10);
    // _arb_vec_printd(beta_vec, beta_cnt, 10);

    params = malloc(1 * sizeof(NE_struct));

    params->par_a = alpha_vec;
    params->par_b = beta_vec;
    params->par_a_cnt = alpha_cnt;
    params->par_prec = 7000;
    params->par_nm = 4;
    params->par_aexpr = 6;
    arb_init(params->par_q);
    arb_set(params->par_q, q);

    arf_interval_t r, start;
    arf_interval_init(r);
    arf_interval_init(start);
    arf_set_ui(&start->a, 0);
    // arf_set_ui(&start->b, 1);
    arf_set_d(&start->b, 0.1);
    // arf_set_ui(&start->b, 10);

    // arb_calc_refine_root_bisect(r, NEcdfZbisect, params, start, 10, prec);
    // arb_calc_refine_root_bisect(r, NEcdfWbisect, params, start, 10, prec);

    printf("interval: ");
    arf_interval_printd(r, 15);
    printf("\n");

    moment(moment_1, a, b, t + 1, 1, prec);
    moment(moment_2, a, b, t + 1, 2, prec);

    arb_printd(moment_1, 10);
    printf("\n");

    arb_printd(moment_2, 10);
    printf("\n");

    approximate_beta(c, d, moment_1, moment_2, prec);

    arb_printd(c, 10);
    printf("\n");

    arb_printd(d, 10);
    printf("\n");

    arb_init(params->par_c);
    arb_set(params->par_c, c);
    arb_init(params->par_d);
    arb_set(params->par_d, d);

    arb_calc_refine_root_bisect(r, betaincinv, params, start, 10, prec);

    printf("interval: ");
    arf_interval_printd(r, 15);
    printf("\n");

    SHOW_MEMORY_USAGE;

    arb_clear(a);
    arb_clear(b);
    arb_clear(q);
    arb_clear(moment_1);
    arb_clear(moment_2);
    arb_clear(c);
    arb_clear(d);
    _arb_vec_clear(alpha_vec, alpha_cnt);
    _arb_vec_clear(beta_vec, beta_cnt);
    mag_clear(rad);
    free(params);
    arf_interval_clear(r);
    arf_interval_clear(start);

    return 0;
}