#include <stdlib.h>
#include <flint/arb.h>
#include <flint/arb_hypgeom.h>
#include "betaincinv.h"
#include "types.h"

int betaincinv(arb_ptr out, const arb_t inp, void *params, slong order, slong prec)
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
            arb_hypgeom_beta_lower(&(out[0]), par->par_c, par->par_d, inp, 1, par->par_prec);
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