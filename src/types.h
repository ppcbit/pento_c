#ifndef pento_c_types
#define pento_c_types

#include <flint/arb_types.h>

typedef struct
{
    arb_mat_t NEParams_weights;
    int *NEParams_ms;
    int NEParams_ms_length;
    arb_ptr NEParams_asr;
    int NEParams_asr_length;
    arb_t NEParams_r;
    arb_t NEParams_aa;
} NEParams_struct;

typedef struct
{
    arb_ptr par_a;
    arb_ptr par_b;
    int par_a_cnt;
    int par_nm;
    int par_aexpr;
    int par_prec;
    arb_t par_q;
    arb_t par_c;
    arb_t par_d;
} NE_struct;

#endif