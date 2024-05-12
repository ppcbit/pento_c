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

static void test_maxValue(void **state)
{

    const int r[5] = {1, 2, 3, 4, 5};
    const int r_cnt = 5;

    assert_int_equal(maxValue(r, r_cnt), 5);
}

static void test_CFSLB(void **state)
{

    const char *a[6];

    a[0] = "12.3";
    a[1] = "13.4";
    a[2] = "15.6";
    a[3] = "12.3";
    a[4] = "13.4";
    a[5] = "12.3";

    const char *b[6];

    b[0] = "2.3";
    b[1] = "3.4";
    b[2] = "5.6";
    b[3] = "2.3";
    b[4] = "3.4";
    b[5] = "2.3";

    acb_t F;
    acb_t F_;
    arb_ptr a_vec;
    arb_ptr b_vec;
    int alpha_cnt = 6;
    arb_t t;
    int prec = 200;

    mag_t rad;
    mag_init(rad);
    mag_zero(rad);

    a_vec = _arb_vec_init(alpha_cnt);
    b_vec = _arb_vec_init(alpha_cnt);
    arb_init(t);
    arb_set_str(t, "0", prec);
    mag_set(arb_radref(t), rad);
    acb_init(F);
    acb_init(F_);

    for (int i = 0; i < alpha_cnt; ++i)
    {
        arb_set_str(&a_vec[i], a[i], prec);
        mag_set(arb_radref(&a_vec[i]), rad);
        arb_set_str(&b_vec[i], b[i], prec);
        mag_set(arb_radref(&b_vec[i]), rad);
    }

    CFSLB(F, a_vec, b_vec, alpha_cnt, t, prec);
    // acb_printd(F, 10);
    acb_one(F_);
    // acb_printd(F_, 10);
    assert_true(acb_overlaps(F, F_));

    mag_clear(rad);
    arb_clear(t);
    _arb_vec_clear(a_vec, alpha_cnt);
    _arb_vec_clear(b_vec, alpha_cnt);
    acb_clear(F);
    acb_clear(F_);
}

static void test_makec(void **state)
{

    const char *l[5];

    l[0] = "1.1";
    l[1] = "2.1";
    l[2] = "3.4";
    l[3] = "5.6";
    l[4] = "7.9";

    const int r_vec[5] = {1, 2, 3, 4, 5};

    arb_ptr l_vec;
    arb_mat_t c_mat;
    arb_mat_t c_mat_;
    int p = 5;
    int prec = 200;

    mag_t rad;
    mag_init(rad);
    mag_zero(rad);

    l_vec = _arb_vec_init(p);

    for (int i = 0; i < p; ++i)
    {
        arb_set_str(&l_vec[i], l[i], prec);
        mag_set(arb_radref(&l_vec[i]), rad);
    }

    arb_mat_init(c_mat, p, maxValue(r_vec, p));
    arb_mat_ones(c_mat);

    makec(c_mat, r_vec, l_vec, p, prec);

    arb_mat_printd(c_mat, 10);

    mag_clear(rad);
    _arb_vec_clear(l_vec, p);
    arb_mat_clear(c_mat);
}

static void test_GNIGpdf(void **state)
{
    arb_t GNIGpdfval;
    const int r[5] = {1, 2, 3, 4, 5};
    const int r_cnt = 5;
    arb_t bb;
    const char *l[5];
    arb_t aa;
    arb_t w;
    int prec = 200;

    l[0] = "1.1";
    l[1] = "2.1";
    l[2] = "3.4";
    l[3] = "5.6";
    l[4] = "7.9";

    arb_ptr l_vec;

    mag_t rad;
    mag_init(rad);
    mag_zero(rad);

    l_vec = _arb_vec_init(r_cnt);

    for (int i = 0; i < r_cnt; ++i)
    {
        arb_set_str(&l_vec[i], l[i], prec);
        mag_set(arb_radref(&l_vec[i]), rad);
    }

    arb_init(GNIGpdfval);
    arb_init(bb);
    arb_set_str(bb, "1.3", prec);
    mag_set(arb_radref(bb), rad);
    arb_init(aa);
    arb_set_str(aa, "1.3", prec);
    mag_set(arb_radref(aa), rad);
    arb_init(w);
    arb_set_str(w, "0.1", prec);
    mag_set(arb_radref(w), rad);

    GNIGpdf(GNIGpdfval, r, r_cnt, bb, l_vec, aa, w, prec);
    arb_printd(GNIGpdfval, 10);
    printf("\n");

    mag_clear(rad);
    _arb_vec_clear(l_vec, r_cnt);
    arb_clear(GNIGpdfval);
    arb_clear(aa);
    arb_clear(bb);
    arb_clear(w);
}

static void test_GNIGcdf(void **state)
{
    arb_t GNIGcdfval;
    const int r[5] = {1, 2, 3, 4, 5};
    const int r_cnt = 5;
    arb_t bb;
    const char *l[5];
    arb_t aa;
    arb_t w;
    int prec = 200;

    l[0] = "1.1";
    l[1] = "2.1";
    l[2] = "3.4";
    l[3] = "5.6";
    l[4] = "7.9";

    arb_ptr l_vec;

    mag_t rad;
    mag_init(rad);
    mag_zero(rad);

    l_vec = _arb_vec_init(r_cnt);

    for (int i = 0; i < r_cnt; ++i)
    {
        arb_set_str(&l_vec[i], l[i], prec);
        mag_set(arb_radref(&l_vec[i]), rad);
    }

    arb_init(GNIGcdfval);
    arb_init(bb);
    arb_set_str(bb, "5.6", prec);
    mag_set(arb_radref(bb), rad);
    arb_init(aa);
    arb_set_str(aa, "7.4", prec);
    mag_set(arb_radref(aa), rad);
    arb_init(w);
    arb_set_str(w, "0.2", prec);
    mag_set(arb_radref(w), rad);

    GNIGcdf(GNIGcdfval, r, r_cnt, bb, l_vec, aa, w, prec);
    arb_printd(GNIGcdfval, 10);
    printf("\n");

    mag_clear(rad);
    _arb_vec_clear(l_vec, r_cnt);
    arb_clear(GNIGcdfval);
    arb_clear(aa);
    arb_clear(bb);
    arb_clear(w);
}

int main(void)
{
    const struct CMUnitTest tests[] = {
        cmocka_unit_test(test_maxValue),
        cmocka_unit_test(test_CFSLB),
        cmocka_unit_test(test_makec),
        cmocka_unit_test(test_GNIGpdf),
        cmocka_unit_test(test_GNIGcdf),
    };

    return cmocka_run_group_tests(tests, NULL, NULL);
}