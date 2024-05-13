#include <stdarg.h>
#include <stddef.h>
#include <stdint.h>
#include <setjmp.h>
#include <cmocka.h>
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/arb_mat.h>
#include <pento_c/CFSLB.h>
#include <pento_c/maxValue.h>
#include <pento_c/makec.h>
#include <pento_c/GNIGpdf.h>
#include <pento_c/GNIGcdf.h>
#include <pento_c/maxValue.h>
#include <pento_c/MomMG.h>
#include <pento_c/NEParams.h>
#include <pento_c/types.h>

typedef struct
{
    char *l[5];
    arb_ptr alpha_vec;
    int alpha_cnt;
    arb_ptr beta_vec;
    int beta_cnt;
    arb_ptr gamma_vec;
    int gamma_cnt;
    int prec;
    mag_t rad;
    NEParams_struct params;
} Test_struct;

static int before_all(void **state)
{

    char *l[5] = {"1.1", "2.1", "3.4", "5.6", "7.9"};
    char *gamma[5] = {"0.1", "0.1", "0.1", "0.1", "0.1"};
    char *a[6] = {"12.3", "13.4", "15.6", "12.3", "13.4", "12.3"};
    char *b[6] = {"2.3", "3.4", "5.6", "2.3", "3.4", "2.3"};

    Test_struct *group_setup;

    group_setup = malloc(1 * sizeof(Test_struct));

    mag_init(group_setup->rad);
    mag_zero(group_setup->rad);
    group_setup->prec = 200;
    group_setup->gamma_cnt = 5;
    group_setup->gamma_vec = _arb_vec_init(group_setup->gamma_cnt);
    group_setup->alpha_cnt = 6;
    group_setup->alpha_vec = _arb_vec_init(group_setup->alpha_cnt);
    group_setup->beta_cnt = 6;
    group_setup->beta_vec = _arb_vec_init(group_setup->beta_cnt);

    for (int i = 0; i < 5; ++i)
    {
        group_setup->l[i] = l[i];
        arb_set_str(&(group_setup->gamma_vec[i]), gamma[i], group_setup->prec);
        mag_set(arb_radref(&(group_setup->gamma_vec[i])), group_setup->rad);
    }

    for (int i = 0; i < 6; ++i)
    {
        arb_set_str(&(group_setup->alpha_vec[i]), a[i], group_setup->prec);
        mag_set(arb_radref(&(group_setup->alpha_vec[i])), group_setup->rad);
        arb_set_str(&(group_setup->beta_vec[i]), b[i], group_setup->prec);
        mag_set(arb_radref(&(group_setup->beta_vec[i])), group_setup->rad);
    }

    *state = group_setup;
    return 0;
}

static int after_all(void **state)
{
    Test_struct *s;
    s = *state;

    _arb_vec_clear(s->gamma_vec, s->gamma_cnt);
    _arb_vec_clear(s->beta_vec, s->beta_cnt);
    _arb_vec_clear(s->alpha_vec, s->alpha_cnt);
    mag_clear(s->rad);
    free(s->params.NEParams_ms);
    arb_clear(s->params.NEParams_r);
    arb_clear(s->params.NEParams_aa);
    arb_mat_clear(s->params.NEParams_weights);
    _arb_vec_clear(s->params.NEParams_asr,
                   s->params.NEParams_asr_length);
    free(s);
    return 0;
}

static void test_maxValue(void **state)
{

    const int r[5] = {1, 2, 3, 4, 5};
    const int r_cnt = 5;

    assert_int_equal(maxValue(r, r_cnt), 5);
}

static void test_CFSLB(void **state)
{

    Test_struct *s;
    s = *state;

    acb_t F;
    acb_t F_;
    arb_t t;

    arb_init(t);
    arb_set_str(t, "0", s->prec);
    mag_set(arb_radref(t), s->rad);
    acb_init(F);
    acb_init(F_);

    CFSLB(F, s->alpha_vec, s->beta_vec, s->alpha_cnt, t, s->prec);
    // acb_printd(F, 10);
    acb_one(F_);
    // acb_printd(F_, 10);
    assert_true(acb_overlaps(F, F_));

    arb_clear(t);
    acb_clear(F);
    acb_clear(F_);
}

static void test_makec(void **state)
{

    Test_struct *s;
    s = *state;

    const int r_vec[5] = {1, 2, 3, 4, 5};

    arb_ptr l_vec;
    arb_mat_t c_mat;
    arb_mat_t c_mat_;
    int p = 5;

    l_vec = _arb_vec_init(p);

    for (int i = 0; i < p; ++i)
    {
        arb_set_str(&l_vec[i], s->l[i], s->prec);
        mag_set(arb_radref(&l_vec[i]), s->rad);
    }

    arb_mat_init(c_mat, p, maxValue(r_vec, p));
    arb_mat_ones(c_mat);

    makec(c_mat, r_vec, l_vec, p, s->prec);

    arb_mat_printd(c_mat, 10);

    _arb_vec_clear(l_vec, p);
    arb_mat_clear(c_mat);
}

static void test_GNIGpdf(void **state)
{
    Test_struct *s;
    s = *state;

    arb_t GNIGpdfval;
    const int r[5] = {1, 2, 3, 4, 5};
    const int r_cnt = 5;
    arb_t bb;
    arb_t aa;
    arb_t w;

    arb_ptr l_vec;

    l_vec = _arb_vec_init(r_cnt);

    for (int i = 0; i < r_cnt; ++i)
    {
        arb_set_str(&l_vec[i], s->l[i], s->prec);
        mag_set(arb_radref(&l_vec[i]), s->rad);
    }

    arb_init(GNIGpdfval);
    arb_init(bb);
    arb_set_str(bb, "1.3", s->prec);
    mag_set(arb_radref(bb), s->rad);
    arb_init(aa);
    arb_set_str(aa, "1.3", s->prec);
    mag_set(arb_radref(aa), s->rad);
    arb_init(w);
    arb_set_str(w, "0.1", s->prec);
    mag_set(arb_radref(w), s->rad);

    GNIGpdf(GNIGpdfval, r, r_cnt, bb, l_vec, aa, w, s->prec);
    arb_printd(GNIGpdfval, 10);
    printf("\n");

    _arb_vec_clear(l_vec, r_cnt);
    arb_clear(GNIGpdfval);
    arb_clear(aa);
    arb_clear(bb);
    arb_clear(w);
}

static void test_GNIGcdf(void **state)
{
    Test_struct *s;
    s = *state;

    arb_t GNIGcdfval;
    const int r[5] = {1, 2, 3, 4, 5};
    const int r_cnt = 5;
    arb_t bb;
    arb_t aa;
    arb_t w;

    arb_ptr l_vec;

    l_vec = _arb_vec_init(r_cnt);

    for (int i = 0; i < r_cnt; ++i)
    {
        arb_set_str(&l_vec[i], s->l[i], s->prec);
        mag_set(arb_radref(&l_vec[i]), s->rad);
    }

    arb_init(GNIGcdfval);
    arb_init(bb);
    arb_set_str(bb, "5.6", s->prec);
    mag_set(arb_radref(bb), s->rad);
    arb_init(aa);
    arb_set_str(aa, "7.4", s->prec);
    mag_set(arb_radref(aa), s->rad);
    arb_init(w);
    arb_set_str(w, "0.2", s->prec);
    mag_set(arb_radref(w), s->rad);

    GNIGcdf(GNIGcdfval, r, r_cnt, bb, l_vec, aa, w, s->prec);
    arb_printd(GNIGcdfval, 10);
    printf("\n");

    _arb_vec_clear(l_vec, r_cnt);
    arb_clear(GNIGcdfval);
    arb_clear(aa);
    arb_clear(bb);
    arb_clear(w);
}

static void test_MomMG(void **state)
{

    Test_struct *s;
    s = *state;

    arb_ptr b_vec;
    arb_t mm;
    int prec = 1500;

    arb_init(mm);
    int h = 9;
    int b_cnt = s->beta_cnt;

    b_vec = _arb_vec_init(b_cnt);

    for (int i = 0; i < b_cnt; ++i)
    {
        arb_add_ui(&(b_vec[i]), &(s->beta_vec[i]), 1, prec);
    }

    MomMG(mm, s->gamma_vec, b_vec, s->beta_vec, h, s->gamma_cnt, b_cnt, s->beta_cnt, prec);
    arb_printd(mm, 10);

    arb_clear(mm);
    _arb_vec_clear(b_vec, b_cnt);
}

static void test_NEParams(void **state)
{

    Test_struct *s;
    s = *state;

    NEParams(&(s->params), s->alpha_vec, s->beta_vec, s->alpha_cnt, 4, 6, 500, 500,
             1500);
    arb_printd(s->params.NEParams_aa, 10);
}

int main(void)
{
    const struct CMUnitTest tests[] = {
        cmocka_unit_test(test_maxValue),
        cmocka_unit_test(test_CFSLB),
        cmocka_unit_test(test_makec),
        cmocka_unit_test(test_GNIGpdf),
        cmocka_unit_test(test_GNIGcdf),
        cmocka_unit_test(test_MomMG),
        cmocka_unit_test(test_NEParams),
    };

    return cmocka_run_group_tests(tests, before_all, after_all);
}