#include <flint/arb.h>
#include "aaexpr.h"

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