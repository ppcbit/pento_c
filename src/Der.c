#include <flint/acb_types.h>
#include <flint/arb.h>
#include <flint/acb.h>
#include "Der.h"
#include "CFSLB.h"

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