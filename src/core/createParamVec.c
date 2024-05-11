#include <stdlib.h>
#include <string.h>
#include <flint/arb.h>
#include "createParamVec.h"

arb_ptr createParamVec(const char *param, arb_ptr vec, int *cnt, const slong prec)
{
    char *token, *str, *tofree;
    arb_t tmp;
    mag_t rad;
    int i = 0;

    tofree = str = strdup(param); // We own str's memory now.
    char *cch = strchr(str, ',');

    while (cch != NULL)
    {
        *cnt = (*cnt) + 1;
        cch = strchr(cch + 1, ',');
    }

    arb_init(tmp);
    mag_init(rad);
    mag_zero(rad);
    vec = _arb_vec_init((*cnt));

    while ((token = strsep(&str, ",")))
    {
        arb_set_str(tmp, token, prec);
        arb_set(&(vec[i]), tmp);
        mag_set(arb_radref(&(vec[i])), rad);
        i = i + 1;
    }

    arb_clear(tmp);
    mag_clear(rad);
    free(tofree);
    return vec;
}