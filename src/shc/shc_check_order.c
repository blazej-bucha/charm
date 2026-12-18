/* Header files */
/* ------------------------------------------------------------------------- */
#include <config.h>
#include <stdio.h>
#include "../prec.h"
#include "../err/err_set.h"
#include "shc_check_order.h"
/* ------------------------------------------------------------------------- */






/* Checks that spherical harmonic order "m" is not larger than spherical
 * harmonic degree "n". */
void CHARM(shc_check_order)(unsigned long n,
                            unsigned long m,
                            CHARM(err) *err)
{
    if (m > n)
    {
        char msg[CHARM_ERR_MAX_MSG];
        snprintf(msg, CHARM_ERR_MAX_MSG,
                "Spherical harmonic order \"m = %lu\" cannot be larger "
                "than spherical harmonic degree \"n = %lu\".", m, n);
        CHARM(err_set)(err, __FILE__, __LINE__, __func__, CHARM_EFILEIO, msg);
    }


    return;
}
