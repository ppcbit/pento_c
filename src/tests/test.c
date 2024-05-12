#include <stdarg.h>
#include <stddef.h>
#include <stdint.h>
#include <setjmp.h>
#include <cmocka.h>
#include <flint/arb.h>
#include <flint/acb.h>
#include <pento_c/CFSLB.h>

/* A test case that does nothing and succeeds. */
static void null_test_success(void **state)
{
    (void)state; /* unused */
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

    for (int i = 0; i < alpha_cnt; ++i)
    {
        arb_set_str(&a_vec[i], a[i], prec);
        mag_set(arb_radref(&a_vec[i]), rad);
        arb_set_str(&b_vec[i], b[i], prec);
        mag_set(arb_radref(&b_vec[i]), rad);
    }

    CFSLB(F, a_vec, b_vec, alpha_cnt, t, prec);
    acb_printd(F, 10);

    mag_clear(rad);
    arb_clear(t);
    _arb_vec_clear(a_vec, alpha_cnt);
    _arb_vec_clear(b_vec, alpha_cnt);
    acb_clear(F);
}

int main(void)
{
    const struct CMUnitTest tests[] = {
        cmocka_unit_test(null_test_success),
        cmocka_unit_test(test_CFSLB),
    };

    return cmocka_run_group_tests(tests, NULL, NULL);
}