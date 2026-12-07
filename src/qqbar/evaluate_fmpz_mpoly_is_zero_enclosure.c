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

/* The first working precision. */
#define IS_ZERO_START_PREC 64

/* The factor of the precision from one step to the next, unless the step
   lands earlier on the predicted precision. A larger factor takes fewer
   passes to reach a precision far above the start, at the price of a last
   pass at up to this factor times the precision needed. */
#define IS_ZERO_GROWTH 4

/* The separation bound isolates all the complex roots of the minimal
   polynomials of the used entries, at a cost that grows with their degree;
   from some degree on it exceeds the passes up to IS_ZERO_BOUND_PREC,
   which prove many nonzero values with some cancellation. When a used
   entry has a minimal polynomial of degree at least IS_ZERO_DEFER_DEGREE,
   the bound is computed at the first ball containing 0 at a working
   precision of at least IS_ZERO_BOUND_PREC (or at prec_max if smaller),
   and a ball containing 0 below it only leads to the next pass. For lower
   degrees the bound costs less than those passes cost a zero, and it is
   computed at the first ball containing 0. */
#define IS_ZERO_BOUND_PREC 256
#define IS_ZERO_DEFER_DEGREE 12

/* The bits added to the predicted precision, so that the ball at that
   precision falls below 2^-b despite the rounding of the prediction. */
#define IS_ZERO_BOUND_MARGIN 32

/* Exponents and bounds beyond this size are clamped to it before they are
   added, so that the sum of two of them fits a word. */
#define IS_ZERO_CLAMP (WORD_MAX / 4)

/* The precision at which a ball containing 0 is expected to fall below
   2^-b, from a ball at precision prec of modulus m. The radius of a ball at
   precision p is of order 2^-p times the magnitude of the terms, so passing
   from prec to p divides it by about 2^(p - prec): with m <= 2^e, the
   precision prec + e + b brings it near 2^-b. When the exponent of m is not
   available, b alone is used, as no ball below b bits can prove a zero.
   For prec < prec_max, the result is in (prec, prec_max], and prec_max
   when b alone gives nothing above prec. */
static slong
_is_zero_predicted_prec(slong prec, slong b, const mag_t m, slong prec_max)
{
    slong c, e, d;

    c = FLINT_MAX(FLINT_MIN(b, IS_ZERO_CLAMP), -IS_ZERO_CLAMP);

    if (mag_is_finite(m) && fmpz_fits_si(MAG_EXPREF(m)))
    {
        e = fmpz_get_si(MAG_EXPREF(m));
        e = FLINT_MAX(FLINT_MIN(e, IS_ZERO_CLAMP), -IS_ZERO_CLAMP);
        d = FLINT_MAX(e + c, 0) + IS_ZERO_BOUND_MARGIN;
        return (d >= prec_max - prec) ? prec_max : prec + d;
    }

    d = c + IS_ZERO_BOUND_MARGIN;
    return (d <= prec || d >= prec_max) ? prec_max : d;
}

truth_t
_qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_ball(acb_t res,
    const fmpz_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max,
    slong max_work, const fmpz_mpoly_ctx_t ctx)
{
    slong n = ctx->minfo->nvars;
    slong j, prec, next, b, bound_prec, degree;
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
        if (res != NULL)
            acb_zero(res);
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

    /* at most prec_max, so that the bound is known at the cap */
    degree = 0;
    for (j = 0; j < n; j++)
        if (used[j])
            degree = FLINT_MAX(degree, qqbar_degree(x + j));
    bound_prec = (degree >= IS_ZERO_DEFER_DEGREE)
        ? FLINT_MIN(IS_ZERO_BOUND_PREC, prec_max) : 0;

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

        if (!have_b && prec >= bound_prec)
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

        /* a step that would pass the predicted precision stops on it */
        next = (prec > prec_max / IS_ZERO_GROWTH) ? prec_max
            : IS_ZERO_GROWTH * prec;
        if (b != WORD_MAX)
            next = FLINT_MIN(next, _is_zero_predicted_prec(prec, b, m, prec_max));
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
    if (res != NULL)
    {
        if (result == T_FALSE)
            acb_swap(res, v);
        else
            acb_zero(res);
    }

    _acb_vec_clear(z, FLINT_MAX(n, 1));
    acb_clear(v);
    mag_clear(m);
    flint_free(used);
    fmpz_mpoly_clear(g, ctx);

    return result;
}

truth_t
_qqbar_evaluate_fmpz_mpoly_is_zero_enclosure(const fmpz_mpoly_t f,
    qqbar_srcptr x, slong D, slong prec_max, slong max_work,
    const fmpz_mpoly_ctx_t ctx)
{
    return _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_ball(NULL, f, x, D,
        prec_max, max_work, ctx);
}

truth_t
qqbar_evaluate_fmpz_mpoly_is_zero_enclosure(const fmpz_mpoly_t f,
    qqbar_srcptr x, slong D, slong prec_max, const fmpz_mpoly_ctx_t ctx)
{
    return _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_ball(NULL, f, x, D,
        prec_max, QQBAR_IS_ZERO_MAX_WORK, ctx);
}
