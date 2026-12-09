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
   exactification is not tried. The separation bound grows with the height
   of the coefficients while the cost of the balls grows only linearly with
   it; exactification carries the height through every intermediate result,
   so a large bound coming from a large height does not mean that it is
   cheaper than the enclosures. */
#define DISPATCH_HEIGHT_BITS 64

/* The bits of the separation bound per unit of the degree limit of
   exactification. Exactification that fails at the limit L costs about as
   much as one that succeeds at L / 2, so a limit is worth trying only when
   the passes it saves cost more; the passes still needed reach about b
   bits, so b measures their remaining cost, and the limit grows with it. */
#define DISPATCH_BITS_PER_DEGREE 128

/* The largest degree limit of exactification. Nothing bounds the time of
   exactification without a limit, while the enclosures reach any bound
   within prec_max: beyond this limit the enclosures are left to decide. */
#define DISPATCH_DEGREE_LIMIT_MAX 4096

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
    slong height;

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

    height = FLINT_ABS(fmpz_mpoly_max_bits(merged));

    if (height <= DISPATCH_HEIGHT_BITS)
    {
        result = _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_run(S,
            FLINT_MIN(QQBAR_IS_ZERO_BOUND_PREC, prec_max));

        if (result == T_UNKNOWN)
        {
            /* the last pass is at or above the precision of the bound */
            FLINT_ASSERT(S->have_b);

            if (qqbar_evaluate_fmpz_mpoly(y, merged, x,
                    _dispatch_degree_limit(S->b), -1, ctx))
            {
                *exact = 1;
                goto cleanup;
            }
        }
    }

    result = _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_run(S, prec_max);
    if (result == T_UNKNOWN)
        result = _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_maximum(S,
            QQBAR_IS_ZERO_MAX_WORK);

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
