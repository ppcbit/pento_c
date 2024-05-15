#include <stdlib.h>
#include <math.h>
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
#include <pento_c/NEcdfW.h>
#include <pento_c/NEpdfW.h>
#include <pento_c/NEcdfZ.h>
#include <pento_c/NEpdfZ.h>
#include <pento_c/betadtr.h>

typedef struct
{
    arb_ptr alpha_vec;
    int alpha_cnt;
    arb_ptr beta_vec;
    int beta_cnt;
    arb_ptr gamma_vec;
    int gamma_cnt;
    int prec;
    mag_t rad;
    NEParams_struct params;
    float w;
    float z;
} Test_struct;

static int compare_float(const void *a, const void *b)
{
    float float_a = *((float *)a);
    float float_b = *((float *)b);

    if (float_a == float_b)
        return 0;
    else if (float_a < float_b)
        return -1;
    else
        return 1;
}

static int before_all(void **state)
{

    const char *gamma[5] = {"0.1", "0.1", "0.1", "0.1", "0.1"};
    const char *a[6] = {"12.3", "13.4", "15.6", "12.3", "13.4", "12.3"};
    const char *b[6] = {"2.3", "3.4", "5.6", "2.3", "3.4", "2.3"};

    const size_t size = 2000000;
    const size_t quantile_05 = (size_t)size * .05;
    const size_t quantile_01 = (size_t)size * .01;
    float vv;
    float r1;
    float r2;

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

    // https://stackoverflow.com/questions/7902228/segmentation-fault-large-arrays
    float *pb = malloc(size * sizeof(float));
    float *slb = malloc(size * sizeof(float));

    for (size_t i = 0; i < size; ++i)
    {
        r1 = 1;
        r2 = 0;
        for (int j = 0; j < 6; ++j)
        {
            vv = genbet(atof(a[j]), atof(b[j])); // Note that C seems to allow implicit casting of double to float
            r1 = r1 * vv;
            pb[i] = r1;
            r2 = r2 - log(vv);
            slb[i] = r2;
        }
    }

    qsort(pb, size, sizeof(float), compare_float);
    qsort(slb, size, sizeof(float), compare_float);

    group_setup->z = pb[quantile_01];
    group_setup->w = slb[quantile_01];

    *state = group_setup;
    free(pb);
    free(slb);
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

    NEParams(&(s->params), s->alpha_vec, s->beta_vec, s->alpha_cnt, 4, 6, 1500);
    arb_printd(s->params.NEParams_r, 10);
}

static void test_GNIGpdf(void **state)
{
    Test_struct *s;
    s = *state;

    arb_t GNIGpdfval;
    arb_init(GNIGpdfval);
    arb_t bb;
    arb_init(bb);
    int nm = 4;
    arb_t w;
    arb_init(w);
    arb_set_str(w, "0.861693", s->prec);
    mag_set(arb_radref(w), s->rad);

    for (int j = 0; j < nm; ++j)
    {
        arb_add_ui(bb, s->params.NEParams_r, j, s->prec);
        GNIGpdf(GNIGpdfval, s->params.NEParams_ms, s->params.NEParams_ms_length, bb,
                s->params.NEParams_asr, s->params.NEParams_aa, w, s->prec);
        arb_printd(GNIGpdfval, 10);
        printf("\n");
    }

    arb_clear(GNIGpdfval);
    arb_clear(bb);
    arb_clear(w);
}

static void test_makec(void **state)
{

    Test_struct *s;
    s = *state;

    arb_mat_t c_mat;
    arb_mat_init(c_mat, s->params.NEParams_ms_length, maxValue(s->params.NEParams_ms, s->params.NEParams_ms_length));
    arb_mat_ones(c_mat);

    makec(c_mat, s->params.NEParams_ms, s->params.NEParams_asr, s->params.NEParams_ms_length, s->prec);

    arb_mat_printd(c_mat, 10);
    arb_mat_clear(c_mat);
}

static void test_GNIGcdf(void **state)
{
    Test_struct *s;
    s = *state;

    arb_t GNIGcdfval;
    arb_init(GNIGcdfval);
    arb_t bb;
    arb_init(bb);
    int nm = 4;
    arb_t w;
    arb_init(w);
    arb_set_str(w, "0.861693", s->prec);
    mag_set(arb_radref(w), s->rad);

    for (int j = 0; j < nm; ++j)
    {
        arb_add_ui(bb, s->params.NEParams_r, j, s->prec);
        GNIGcdf(GNIGcdfval, s->params.NEParams_ms, s->params.NEParams_ms_length, bb,
                s->params.NEParams_asr, s->params.NEParams_aa, w, s->prec);
        arb_printd(GNIGcdfval, 10);
        printf("\n");
    }

    arb_clear(GNIGcdfval);
    arb_clear(bb);
    arb_clear(w);
}

static void test_NEcdfW(void **state)
{
    Test_struct *s;
    s = *state;

    arb_t NEcdfWval;
    arb_init(NEcdfWval);
    arb_t w;
    arb_init(w);
    arb_set_d(w, s->w);
    mag_set(arb_radref(w), s->rad);

    NEcdfW(NEcdfWval, s->alpha_vec, s->beta_vec, s->alpha_cnt, w, 4, 6, 1500);
    arb_printd(NEcdfWval, 10);
    printf("\n");

    arb_clear(NEcdfWval);
    arb_clear(w);
}

static void test_NEpdfW(void **state)
{
    Test_struct *s;
    s = *state;

    arb_t NEpdfWval;
    arb_init(NEpdfWval);
    arb_t w;
    arb_init(w);
    arb_set_d(w, s->w);
    mag_set(arb_radref(w), s->rad);

    NEpdfW(NEpdfWval, s->alpha_vec, s->beta_vec, s->alpha_cnt, w, 4, 6, 1500);
    arb_printd(NEpdfWval, 10);
    printf("\n");

    arb_clear(NEpdfWval);
    arb_clear(w);
}

static void test_NEcdfZ(void **state)
{
    Test_struct *s;
    s = *state;

    arb_t NEcdfZval;
    arb_init(NEcdfZval);
    arb_t z;
    arb_init(z);
    arb_set_d(z, s->z);
    mag_set(arb_radref(z), s->rad);

    NEcdfZ(NEcdfZval, s->alpha_vec, s->beta_vec, s->alpha_cnt, z, 4, 6, 1500);
    arb_printd(NEcdfZval, 10);
    printf("\n");

    arb_clear(NEcdfZval);
    arb_clear(z);
}

static void test_NEpdfZ(void **state)
{
    Test_struct *s;
    s = *state;

    arb_t NEpdfZval;
    arb_init(NEpdfZval);
    arb_t z;
    arb_init(z);
    arb_set_d(z, s->z);
    mag_set(arb_radref(z), s->rad);

    NEpdfZ(NEpdfZval, s->alpha_vec, s->beta_vec, s->alpha_cnt, z, 4, 6, 1500);
    arb_printd(NEpdfZval, 10);
    printf("\n");

    arb_clear(NEpdfZval);
    arb_clear(z);
}

int main(void)
{
    const struct CMUnitTest tests[] = {
        cmocka_unit_test(test_maxValue),
        cmocka_unit_test(test_CFSLB),
        cmocka_unit_test(test_MomMG),
        cmocka_unit_test(test_NEParams),
        cmocka_unit_test(test_makec),
        cmocka_unit_test(test_GNIGpdf),
        cmocka_unit_test(test_GNIGcdf),
        cmocka_unit_test(test_NEcdfW),
        cmocka_unit_test(test_NEpdfW),
        cmocka_unit_test(test_NEcdfZ),
        cmocka_unit_test(test_NEpdfZ),
    };

    return cmocka_run_group_tests(tests, before_all, after_all);
}