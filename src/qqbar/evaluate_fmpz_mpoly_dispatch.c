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

/* Beyond this number of bits in a coefficient of the merged polynomial,
   exactification is not tried before the separation bound: it has no
   limit of height there, and it carries the height of the coefficients
   through every intermediate result, while the cost of the balls grows
   only linearly with it. */
#define DISPATCH_HEIGHT_BITS 64

/* The bits of the separation bound per unit of the degree limit of
   exactification. Both routes run the operations of the evaluation of the
   merged polynomial, on balls of about b bits for the passes still needed
   and on algebraic numbers of degree at most the limit L for
   exactification, which may run most of them before one exceeds the
   limit. An operation on algebraic numbers of degree L costs about as
   much as one on balls of this number of bits times L, so beyond the
   limit b over this number a failure costs more than the passes it would
   save. */
#define DISPATCH_BITS_PER_DEGREE 2048

/* The largest degree limit of exactification. Nothing bounds the time of
   exactification without a limit, while the enclosures reach any bound
   within prec_max: beyond this limit the enclosures are left to decide. */
#define DISPATCH_DEGREE_LIMIT_MAX 4096

/* Below this degree limit, exactification waits for the enclosures to
   give up at prec_max. Exactification runs at least one operation on
   algebraic numbers per term whatever the limit and fails only once an
   operation exceeds it, and few evaluations stay within so low a limit:
   its failure, the likely outcome, costs about as much as the passes it
   would save. */
#define DISPATCH_DEGREE_LIMIT_BEFORE 8

/* The largest power of 2 at most b / DISPATCH_BITS_PER_DEGREE, clamped to
   [2, DISPATCH_DEGREE_LIMIT_MAX]. */
static slong
_dispatch_degree_limit(slong b)
{
    slong q, L;

    q = b / DISPATCH_BITS_PER_DEGREE;
    if (q >= DISPATCH_DEGREE_LIMIT_MAX)
        return DISPATCH_DEGREE_LIMIT_MAX;

    L = 2;
    while (2 * L <= q)
        L *= 2;

    return L;
}

/* The limit of the bits of the heights in exactification at the degree
   limit L, negative for none. An algebraic number of degree L whose
   minimal polynomial has coefficients of H bits takes about L H bits, and
   the balls that reach the bound take b: with H at most b / L,
   exactification works on numbers no larger than these balls. A bound
   coming from large coefficients or large exponents then gives a limit
   that the first operations on the large numbers exceed. Without a bound
   the balls prove no zero, and nothing limits the heights.

   A coefficient of the merged polynomial above the limit is itself such
   a large number, and the products by it are not counted against the
   limit: exactification before the passes resume is skipped then. */
static slong
_dispatch_bits_limit(slong b, slong L)
{
    return (b == WORD_MAX) ? -1 : FLINT_MAX(b / L, 1);
}

/* The degree limit and the largest size of the merged polynomial (its
   number of terms times one more than its total degree, which bounds the
   operations of its evaluation) for exactification between the first ball
   containing 0 and the separation bound. The bound works on the minimal
   polynomials of the entries and a zero needs a further pass that reaches
   it, at a cost that does not shrink with the polynomial, while each
   operation on numbers of degree at most the limit is cheap: on a small
   polynomial, exactification costs less than the bound and that pass
   whether it succeeds or fails. A larger polynomial runs many operations
   before one exceeds the limit, and a larger limit lets single operations
   cost more than the bound. */
#define DISPATCH_EARLY_DEGREE_LIMIT 4
#define DISPATCH_EARLY_SIZE 32

/* Whether exactification is tried before the separation bound: h is small,
   with small coefficients, and no entry it uses has a degree above the
   limit (an operation on such an entry exceeds the limit). */
static int
_dispatch_early(const fmpz_mpoly_t h, qqbar_srcptr x,
    const fmpz_mpoly_ctx_t ctx)
{
    slong n = ctx->minfo->nvars;
    slong j;
    int * used;
    int early = 1;

    if (h->length == 0 || h->length > DISPATCH_EARLY_SIZE)
        return 0;

    if (FLINT_ABS(fmpz_mpoly_max_bits(h)) > DISPATCH_HEIGHT_BITS)
        return 0;

    if (h->length * (1 + fmpz_mpoly_total_degree_si(h, ctx))
            > DISPATCH_EARLY_SIZE)
        return 0;

    used = flint_malloc(FLINT_MAX(n, 1) * sizeof(int));
    fmpz_mpoly_used_vars(used, h, ctx);
    for (j = 0; j < n; j++)
        if (used[j] && qqbar_degree(x + j) > DISPATCH_EARLY_DEGREE_LIMIT)
            early = 0;
    flint_free(used);

    return early;
}

truth_t
_qqbar_evaluate_fmpz_mpoly_dispatch(int * exact, qqbar_t y, acb_t res,
    const fmpz_mpoly_t f, qqbar_srcptr x, int sign, slong D, slong prec_max,
    const fmpz_mpoly_ctx_t ctx)
{
    _qqbar_is_zero_enclosure_t S;
    _qqbar_conjugate_t C;
    fmpz_mpoly_t h;
    const fmpz_mpoly_struct * merged;
    truth_t result;
    /* the limits of exactification from the bound (a degree limit of 0
       when the bound is not reached), and the largest degree limit that
       failed */
    slong limit = 0, bits = -1, failed = 0;
    slong bound_prec, height;

    if (D < 0)
        flint_throw(FLINT_ERROR, "(%s): negative degree bound D = %wd\n",
            __func__, D);

    if (sign != 0 && sign != 1 && sign != -1)
        flint_throw(FLINT_ERROR, "(%s): sign = %d is not 0, 1 or -1\n",
            __func__, sign);

    *exact = 0;

    /* The passes run on f itself, merged by the state, or on f(x) +- f(conj
       x); exactification runs on the merged f in both cases. */
    if (sign == 0)
    {
        _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_init(S, f, x, D,
            prec_max, ctx);
        merged = &S->poly;
    }
    else
    {
        _qqbar_evaluate_fmpz_mpoly_conjugate_init(C, f, x, sign, ctx);
        _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_init(S, &C->poly, C->x, D,
            prec_max, &C->ctx);
        fmpz_mpoly_init(h, ctx);
        _qqbar_evaluate_fmpz_mpoly_merge(h, f, x, ctx);
        merged = h;
    }

    /* the first pass alone: its bound is left for the resumed run, which
       a ball without 0 or exactification makes useless */
    bound_prec = S->bound_prec;
    S->bound_prec = WORD_MAX;
    result = _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_run(S, S->prec);
    S->bound_prec = bound_prec;

    if (result == T_UNKNOWN && _dispatch_early(merged, x, ctx))
    {
        if (qqbar_evaluate_fmpz_mpoly(y, merged, x,
                DISPATCH_EARLY_DEGREE_LIMIT, -1, ctx))
        {
            *exact = 1;
            goto cleanup;
        }

        failed = DISPATCH_EARLY_DEGREE_LIMIT;
    }

    result = _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_run(S,
        FLINT_MIN(QQBAR_IS_ZERO_BOUND_PREC, prec_max));

    if (result == T_UNKNOWN)
    {
        /* the last pass is at or above the precision of the bound */
        FLINT_ASSERT(S->have_b);

        limit = _dispatch_degree_limit(S->b);
        bits = _dispatch_bits_limit(S->b, limit);

        height = FLINT_ABS(fmpz_mpoly_max_bits(merged));

        if (limit >= DISPATCH_DEGREE_LIMIT_BEFORE
            && (bits < 0 || height <= bits))
        {
            if (qqbar_evaluate_fmpz_mpoly(y, merged, x, limit, bits, ctx))
            {
                *exact = 1;
                goto cleanup;
            }

            failed = limit;
        }

        result = _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_run(S,
            prec_max);
        if (result == T_UNKNOWN)
            result = _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_maximum(S,
                QQBAR_IS_ZERO_MAX_WORK);

        /* a limit at most one that failed fails as well */
        if (result == T_UNKNOWN && limit > failed
            && qqbar_evaluate_fmpz_mpoly(y, merged, x, limit, bits, ctx))
            *exact = 1;
    }

cleanup:
    if (res != NULL)
    {
        if (!*exact && result == T_FALSE)
            acb_swap(res, &S->v);
        else
            acb_zero(res);
    }

    _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_clear(S);
    if (sign != 0)
    {
        fmpz_mpoly_clear(h, ctx);
        _qqbar_evaluate_fmpz_mpoly_conjugate_clear(C);
    }

    return *exact ? T_UNKNOWN : result;
}
