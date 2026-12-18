/* Header files */
/* ------------------------------------------------------------------------- */
#include <config.h>
#include "../prec.h"
#include <stdio.h>
#include <mpfr.h>
#include "../err/err_set.h"
#include "mpfr_flush_unreleased_memory.h"
#include "mpfr_ndarray.h"
#include "mpfr_ndarray_check.h"
/* ------------------------------------------------------------------------- */






/* Internal function to compute unnormalized Legendre function of argument
 * "cos(psi)" for all degrees and orders up to "nmax" and "mmax", respectively,
 * using "NBITS" for "mpfr_t".  The output is stored in "pnm"; Legendre
 * function of degree "n" and order "m" is to be accessed as
 *
 *      pnm->data[m * pnm->shape[1] + n]
 *
 * */
void CHARM(mpfr_legendre)(mpfr_ndarray *pnm,
                          unsigned long nmax,
                          unsigned long mmax,
                          const mpfr_t psi,
                          mpfr_prec_t NBITS,
                          CHARM(err) *err)
{
    if (CHARM(mpfr_ndarray_check)(pnm, 2, (size_t)(mmax + 1),
                                  (size_t)(nmax + 1)))
    {
        CHARM(err_set)(err, __FILE__, __LINE__, __func__, CHARM_EFUNCARG,
                       "Wrong shape of the input \"pnm\" mpfr_ndarray.");
        return;
    }


    /* Set all array elements of "pnm->data" to zero */
    for (size_t i = 0; i < pnm->size; i++)
        mpfr_set_ui(pnm->data[i], 0, MPFR_RNDN);


    mpfr_t cospsi, sinpsi, tmp;
    mpfr_inits2(NBITS, cospsi, sinpsi, tmp, (mpfr_ptr)NULL);


    /* P00 */
    mpfr_set_ui(pnm->data[0], 1, MPFR_RNDN);
    if (nmax == 0)
        goto EXIT;


    if (mmax > nmax)
        goto EXIT;


    mpfr_cos(cospsi, psi, MPFR_RNDN);
    mpfr_sin(sinpsi, psi, MPFR_RNDN);


    /* P10 */
    mpfr_set(pnm->data[1], cospsi, MPFR_RNDN);


    /* Zonal Legendre functions for n > 1 */
    for (unsigned long n = 2; n <= nmax; n++)
    {
        mpfr_mul_ui(pnm->data[n], cospsi, 2 * n - 1, MPFR_RNDN);
        mpfr_mul(pnm->data[n], pnm->data[n], pnm->data[n - 1], MPFR_RNDN);
        mpfr_mul_ui(tmp, pnm->data[n - 2], n - 1, MPFR_RNDN);
        mpfr_sub(pnm->data[n], pnm->data[n], tmp, MPFR_RNDN);
        mpfr_div_ui(pnm->data[n], pnm->data[n], n, MPFR_RNDN);
    }


    if (mmax == 0)
        goto EXIT;


    size_t idx;
    size_t offset = pnm->shape[1];


    /* Tesseral Legendre functions */
    for (unsigned long m = 1; m <= mmax; m++)
    {
        /* Sectorial Legendre functions */
        idx = m * offset + m;
        mpfr_mul_ui(pnm->data[idx], sinpsi, 2 * m - 1, MPFR_RNDN);
        mpfr_mul(pnm->data[idx], pnm->data[idx],
                 pnm->data[(m - 1) * offset + (m - 1)], MPFR_RNDN);


        if (m < nmax)
        {
            /* Semi-sectorial Legendre functions */
            idx = m * offset + (m + 1);
            mpfr_mul_ui(pnm->data[idx], sinpsi, 2 * m + 1, MPFR_RNDN);
            mpfr_mul(pnm->data[idx], pnm->data[idx],
                     pnm->data[(m - 1) * offset + m], MPFR_RNDN);


            /* Tesseral Legendre functions */
            for (unsigned long n = m + 2; n <= nmax; n++)
            {
                idx = m * offset + n;
                mpfr_mul_ui(pnm->data[idx], cospsi, 2 * n - 1, MPFR_RNDN);
                mpfr_mul(pnm->data[idx], pnm->data[idx],
                         pnm->data[m * offset + (n - 1)], MPFR_RNDN);
                mpfr_mul_ui(tmp, pnm->data[m * offset + (n - 2)], n + m - 1,
                            MPFR_RNDN);
                mpfr_sub(pnm->data[idx], pnm->data[idx], tmp, MPFR_RNDN);
                mpfr_div_ui(pnm->data[idx], pnm->data[idx], n - m, MPFR_RNDN);
            }
        }
    }


EXIT:
    mpfr_clears(cospsi, sinpsi, tmp, (mpfr_ptr)NULL);
    mpfr_free_cache();
    FLUSH_UNRELEASED_MEMORY;


    return;
}

