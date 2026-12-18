/* Header files */
/* ------------------------------------------------------------------------- */
#include <config.h>
#include <stdio.h>
#include <stdlib.h>
#include "../prec.h"
#include "misc_fprintf_real.h"
/* ------------------------------------------------------------------------- */






/* A small function to print a floating point number to a text file.  Not
 * a part of the CHarm's API. */
int CHARM(misc_fprintf_real)(FILE *stream, const char *format, REAL c)
{
#if CHARM_QUAD


    int n;
    char buf[256];


    n = quadmath_snprintf(buf, sizeof(buf), format, c);
    if (((size_t)n >= sizeof(buf)) || (n < 0))
        return -1;


    return fprintf(stream, "%s", buf);


#else


    return fprintf(stream, format, c);


#endif
}
