#ifndef PENTO_C_TYPES
#define PENTO_C_TYPES

#include <flint/arb_types.h>
#include <cargs.h>

static struct cag_option options[] = {{.identifier = 'a',
                                       .access_letters = "a",
                                       .access_name = "",
                                       .value_name = "",
                                       .description = ""},
                                      {.identifier = 'b',
                                       .access_letters = "b",
                                       .access_name = "",
                                       .value_name = "",
                                       .description = ""},
                                      {.identifier = 'g',
                                       .access_letters = "g",
                                       .access_name = "",
                                       .value_name = "",
                                       .description = ""},
                                      {.identifier = 'x',
                                       .access_letters = "x",
                                       .access_name = "",
                                       .value_name = "",
                                       .description = ""}};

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
    int par_prec1;
    int par_prec2;
    arb_t par_q;
} NE_struct;

#endif