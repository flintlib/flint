/*
    Copyright (C) 2026 Vincent Delecroix

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz_mpoly.h"
#include "acb.h"
#include "qqbar.h"

/* The largest number of term evaluations (assignments times terms) for
   which the public function takes the maximum over the assignments once
   the cap on the precision is reached: up to it, the maximum costs no more
   than the zero test it completes. */
#define QQBAR_IS_ZERO_MAX_WORK 10000

/* The first working precision; the precision doubles from it. */
#define IS_ZERO_START_PREC 64

/* Once the separation bound b is known, a ball whose radius is of order
   2^-prec times the magnitude of the terms cannot fall below 2^-b for prec
   below b: the next precision is at least b plus this margin. */
#define IS_ZERO_BOUND_MARGIN 32

truth_t
_qqbar_evaluate_fmpz_mpoly_is_zero_enclosure(const fmpz_mpoly_t f,
    qqbar_srcptr x, slong D, slong prec_max, slong max_work,
    const fmpz_mpoly_ctx_t ctx)
{
    slong n = ctx->minfo->nvars;
    slong j, prec, next, b;
    int have_b;
    int * used;
    truth_t result;
    fmpz_mpoly_t g;
    acb_ptr z;
    acb_t v;
    mag_t m;

    if (D < 0)
        flint_throw(FLINT_ERROR, "(%s): negative degree bound D = %wd\n",
            __func__, D);

    fmpz_mpoly_init(g, ctx);
    _qqbar_evaluate_fmpz_mpoly_merge(g, f, x, ctx);

    /* merging keeps the value at x: a zero polynomial has the value 0 */
    if (g->length == 0)
    {
        fmpz_mpoly_clear(g, ctx);
        return T_TRUE;
    }

    used = flint_malloc(FLINT_MAX(n, 1) * sizeof(int));
    fmpz_mpoly_used_vars(used, g, ctx);

    z = _acb_vec_init(FLINT_MAX(n, 1));
    acb_init(v);
    mag_init(m);

    /* a working precision of at least 2 bits */
    prec_max = FLINT_MAX(prec_max, 2);
    prec = FLINT_MIN(IS_ZERO_START_PREC, prec_max);
    have_b = 0;
    b = WORD_MAX;
    result = T_UNKNOWN;

    for (;;)
    {
        for (j = 0; j < n; j++)
            if (used[j])
                qqbar_get_acb(z + j, x + j, prec);

        fmpz_mpoly_evaluate_acb(v, g, z, prec, ctx);

        /* the ball contains E */
        if (!acb_contains_zero(v))
        {
            result = T_FALSE;
            goto cleanup;
        }

        if (!have_b)
        {
            b = _qqbar_evaluate_fmpz_mpoly_separation_bits(g, x, D, 0, ctx);
            have_b = 1;

            if (b == -WORD_MAX)
            {
                result = T_TRUE;
                goto cleanup;
            }
        }

        /* |E| is at most the upper end of |ball|, and |E| < 2^-b forces
           E = 0 */
        acb_get_mag(m, v);
        if (b != WORD_MAX && mag_cmp_2exp_si(m, -b) < 0)
        {
            result = T_TRUE;
            goto cleanup;
        }

        if (prec >= prec_max)
            break;

        next = (prec > prec_max / 2) ? prec_max : 2 * prec;
        if (b != WORD_MAX && next < b + IS_ZERO_BOUND_MARGIN)
            next = b + IS_ZERO_BOUND_MARGIN;
        prec = FLINT_MIN(next, prec_max);
    }

    /* The cap is reached and the last ball holds 0. The maximum of |Q| over
       the assignments is a valid B in the norm form of the bound, so the
       bits b1 it gives are a separation bound as well; each assignment
       costs one ball evaluation of the T terms of the merged polynomial. */
    if (max_work > 0 && max_work / g->length > 0)
    {
        slong b1 = _qqbar_evaluate_fmpz_mpoly_separation_bits(g, x, D,
            max_work / g->length, ctx);

        if (b1 < b && (b1 == -WORD_MAX || mag_cmp_2exp_si(m, -b1) < 0))
            result = T_TRUE;
    }

cleanup:
    _acb_vec_clear(z, FLINT_MAX(n, 1));
    acb_clear(v);
    mag_clear(m);
    flint_free(used);
    fmpz_mpoly_clear(g, ctx);

    return result;
}

truth_t
qqbar_evaluate_fmpz_mpoly_is_zero_enclosure(const fmpz_mpoly_t f,
    qqbar_srcptr x, slong D, slong prec_max, const fmpz_mpoly_ctx_t ctx)
{
    return _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure(f, x, D, prec_max,
        QQBAR_IS_ZERO_MAX_WORK, ctx);
}
