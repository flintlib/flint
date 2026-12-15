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
   from some degree on it exceeds the passes up to QQBAR_IS_ZERO_BOUND_PREC,
   which prove many nonzero values with some cancellation. When a used
   entry has a minimal polynomial of degree at least IS_ZERO_DEFER_DEGREE,
   the bound is computed at the first ball containing 0 at a working
   precision of at least QQBAR_IS_ZERO_BOUND_PREC (or at prec_max if
   smaller), and a ball containing 0 below it only leads to the next pass.
   For lower degrees the bound costs less than those passes cost a zero,
   and it is computed at the first ball containing 0. */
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

void
_qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_init(_qqbar_is_zero_enclosure_t S,
    const fmpz_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max,
    const fmpz_mpoly_ctx_t ctx)
{
    slong n = ctx->minfo->nvars;
    slong j, degree;

    if (D < 0)
        flint_throw(FLINT_ERROR, "(%s): negative degree bound D = %wd\n",
            __func__, D);

    S->x = x;
    S->ctx = ctx;
    S->D = D;
    S->used = NULL;
    S->z = NULL;
    S->have_b = 0;
    S->b = WORD_MAX;
    S->evaluated = 0;
    S->result = T_UNKNOWN;
    acb_init(&S->v);
    mag_init(&S->m);

    fmpz_mpoly_init(&S->poly, ctx);
    _qqbar_evaluate_fmpz_mpoly_merge(&S->poly, f, x, ctx);

    /* a working precision of at least 2 bits */
    prec_max = FLINT_MAX(prec_max, 2);
    S->prec = FLINT_MIN(IS_ZERO_START_PREC, prec_max);
    S->bound_prec = 0;

    /* merging keeps the value at x: a zero polynomial has the value 0 */
    if (S->poly.length == 0)
    {
        S->result = T_TRUE;
        return;
    }

    S->used = flint_malloc(FLINT_MAX(n, 1) * sizeof(int));
    fmpz_mpoly_used_vars(S->used, &S->poly, ctx);
    S->z = _acb_vec_init(FLINT_MAX(n, 1));

    /* at most prec_max, so that the bound is known at the cap */
    degree = 0;
    for (j = 0; j < n; j++)
        if (S->used[j])
            degree = FLINT_MAX(degree, qqbar_degree(x + j));
    S->bound_prec = (degree >= IS_ZERO_DEFER_DEGREE)
        ? FLINT_MIN(QQBAR_IS_ZERO_BOUND_PREC, prec_max) : 0;
}

truth_t
_qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_run(_qqbar_is_zero_enclosure_t S,
    slong prec_max)
{
    slong n = S->ctx->minfo->nvars;
    slong j, next;

    if (S->result != T_UNKNOWN)
        return S->result;

    prec_max = FLINT_MAX(prec_max, 2);

    for (;;)
    {
        if (!S->evaluated)
        {
            for (j = 0; j < n; j++)
                if (S->used[j])
                    qqbar_get_acb(S->z + j, S->x + j, S->prec);

            fmpz_mpoly_evaluate_acb(&S->v, &S->poly, S->z, S->prec, S->ctx);
            S->evaluated = 1;

            /* the ball contains E */
            if (!acb_contains_zero(&S->v))
            {
                S->result = T_FALSE;
                return S->result;
            }

            acb_get_mag(&S->m, &S->v);
        }

        /* Outside the evaluation: a pass stopped before its bound (a
           caller raising bound_prec for a while) gets it on resuming. */
        if (!S->have_b && S->prec >= S->bound_prec)
        {
            S->b = _qqbar_evaluate_fmpz_mpoly_separation_bits(&S->poly,
                S->x, S->D, 0, S->ctx);
            S->have_b = 1;

            if (S->b == -WORD_MAX)
            {
                S->result = T_TRUE;
                return S->result;
            }
        }

        /* |E| is at most the upper end of |ball|, and |E| < 2^-b forces
           E = 0 */
        if (S->b != WORD_MAX && mag_cmp_2exp_si(&S->m, -S->b) < 0)
        {
            S->result = T_TRUE;
            return S->result;
        }

        if (S->prec >= prec_max)
            return T_UNKNOWN;

        /* a step that would pass the predicted precision stops on it */
        next = (S->prec > prec_max / IS_ZERO_GROWTH) ? prec_max
            : IS_ZERO_GROWTH * S->prec;
        if (S->b != WORD_MAX)
            next = FLINT_MIN(next,
                _is_zero_predicted_prec(S->prec, S->b, &S->m, prec_max));
        S->prec = FLINT_MIN(next, prec_max);
        S->evaluated = 0;
    }
}

truth_t
_qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_maximum(
    _qqbar_is_zero_enclosure_t S, slong max_work)
{
    slong b1;

    if (S->result != T_UNKNOWN)
        return S->result;

    /* The cap is reached and the last ball holds 0. The maximum of |Q| over
       the assignments is a valid B in the norm form of the bound, so the
       bits b1 it gives are a separation bound as well; each assignment
       costs one ball evaluation of the T terms of the merged polynomial. */
    if (max_work > 0 && max_work / S->poly.length > 0)
    {
        b1 = _qqbar_evaluate_fmpz_mpoly_separation_bits(&S->poly, S->x, S->D,
            max_work / S->poly.length, S->ctx);

        if (b1 < S->b && (b1 == -WORD_MAX || mag_cmp_2exp_si(&S->m, -b1) < 0))
            S->result = T_TRUE;
    }

    return S->result;
}

void
_qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_clear(_qqbar_is_zero_enclosure_t S)
{
    slong n = S->ctx->minfo->nvars;

    if (S->z != NULL)
        _acb_vec_clear(S->z, FLINT_MAX(n, 1));
    flint_free(S->used);
    acb_clear(&S->v);
    mag_clear(&S->m);
    fmpz_mpoly_clear(&S->poly, S->ctx);
}

truth_t
_qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_ball(acb_t res,
    const fmpz_mpoly_t f, qqbar_srcptr x, slong D, slong prec_max,
    slong max_work, const fmpz_mpoly_ctx_t ctx)
{
    _qqbar_is_zero_enclosure_t S;
    truth_t result;

    _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_init(S, f, x, D, prec_max,
        ctx);

    result = _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_run(S, prec_max);
    if (result == T_UNKNOWN)
        result = _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_maximum(S,
            max_work);

    if (res != NULL)
    {
        if (result == T_FALSE)
            acb_swap(res, &S->v);
        else
            acb_zero(res);
    }

    _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_clear(S);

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
