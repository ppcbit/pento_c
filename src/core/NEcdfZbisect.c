#include <stdlib.h>
#include <flint/arb.h>
#include "NEcdfZbisect.h"
#include "types.h"
#include "NEcdfZ.h"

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