#include <stdlib.h>
#include <flint/arb.h>
#include <flint/arb_mat.h>
#include "NEcdfZ.h"
#include "types.h"
#include "NEParams.h"
#include "GNIGcdf.h"

void NEcdfZ(arb_t NEcdfZval, const arb_ptr a, const arb_ptr b, int a_cnt, const arb_t z,
            const int nm, const int aexpr, const int prec, const int prec1, const int prec2)
{

    arb_mat_t NEParams_weights;
    int *NEParams_ms;
    int NEParams_ms_length;
    arb_ptr NEParams_asr;
    int NEParams_asr_length;
    arb_t NEParams_r;
    arb_t NEParams_aa;
    NEParams_struct params;
    arb_ptr GNIGcdfvals;
    arb_t w, bb, term_1, term_2, term_3, term_4;

    NEParams(&params, a, b, a_cnt, nm, aexpr, prec, prec1, prec2);

    GNIGcdfvals = _arb_vec_init(nm);
    arb_init(bb);
    arb_init(term_1);
    arb_init(term_2);
    arb_init(term_3);
    arb_init(term_4);
    arb_init(w);

    arb_zero(term_1);
    arb_log(w, z, prec);
    arb_neg(w, w);

    for (int j = 0; j < nm; ++j)
    {

        arb_add_ui(bb, params.NEParams_r, j, prec);
        GNIGcdf(&(GNIGcdfvals[j]), params.NEParams_ms, params.NEParams_ms_length, bb,
                params.NEParams_asr, params.NEParams_aa, w, prec);

        arb_mul(term_2, &(GNIGcdfvals[j]), arb_mat_entry(params.NEParams_weights, j, 0), prec);
        arb_add(term_1, term_1, term_2, prec);
    }

    arb_zero(term_2);

    for (int j = 0; j < params.NEParams_weights->r; ++j)
    {
        arb_add(term_2, term_2, arb_mat_entry(params.NEParams_weights, j, 0), prec);
    }

    arb_neg(term_2, term_2);
    arb_add_ui(term_2, term_2, 1, prec);

    arb_add_ui(term_3, term_3, nm, prec);
    GNIGcdf(term_4, params.NEParams_ms, params.NEParams_ms_length, term_3, params.NEParams_asr,
            params.NEParams_aa, w, prec);
    arb_mul(term_2, term_2, term_4, prec);
    arb_add(NEcdfZval, term_2, term_1, prec);
    arb_neg(NEcdfZval, NEcdfZval);
    arb_add_ui(NEcdfZval, NEcdfZval, 1, prec);

    free(params.NEParams_ms);               /* freeing the original "ms" */
    arb_clear(params.NEParams_r);           /* clear because it is a copy */
    arb_clear(params.NEParams_aa);          /* clear because it is a copy */
    arb_mat_clear(params.NEParams_weights); /* clear because it is a copy */
    _arb_vec_clear(params.NEParams_asr,
                   params.NEParams_asr_length); /* clearing the original "as" */
    _arb_vec_clear(GNIGcdfvals, nm);
    arb_clear(bb);
    arb_clear(term_1);
    arb_clear(term_2);
    arb_clear(term_3);
    arb_clear(term_4);
    arb_clear(w);
}