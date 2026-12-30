/*
    Copyright (C) 2018 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpq_mpoly.h"

/* whether an output aliases an input in a way the division below does not
   handle (the remainder may alias the dividend) */
static int
_fmpq_mpoly_divrem_ideal_aliased(fmpq_mpoly_struct * const * Q,
        const fmpq_mpoly_struct * R, const fmpq_mpoly_struct * A,
        fmpq_mpoly_struct * const * B, slong len)
{
    slong i, j;

    for (i = 0; i < len; i++)
    {
        if (R == B[i] || Q[i] == A)
            return 1;

        for (j = 0; j < len; j++)
            if (Q[i] == B[j])
                return 1;
    }

    return 0;
}

void fmpq_mpoly_divrem_ideal(fmpq_mpoly_struct ** Q, fmpq_mpoly_t R,
              const fmpq_mpoly_t A, fmpq_mpoly_struct * const * B, slong len,
                                                    const fmpq_mpoly_ctx_t ctx)
{
    slong i;
    fmpz_t scale;
    fmpq_t t;
    fmpz_mpoly_struct ** Qarr, ** Barr;
    TMP_INIT;

    if (_fmpq_mpoly_divrem_ideal_aliased(Q, R, A, B, len))
    {
        fmpq_mpoly_struct * TQ, ** TQarr;
        fmpq_mpoly_t TR2;

        TQ = (fmpq_mpoly_struct *) flint_malloc(len*sizeof(fmpq_mpoly_struct));
        TQarr = (fmpq_mpoly_struct **) flint_malloc(len*sizeof(fmpq_mpoly_struct *));
        for (i = 0; i < len; i++)
        {
            fmpq_mpoly_init(TQ + i, ctx);
            TQarr[i] = TQ + i;
        }
        fmpq_mpoly_init(TR2, ctx);

        fmpq_mpoly_divrem_ideal(TQarr, TR2, A, B, len, ctx);

        for (i = 0; i < len; i++)
        {
            fmpq_mpoly_swap(Q[i], TQ + i, ctx);
            fmpq_mpoly_clear(TQ + i, ctx);
        }
        fmpq_mpoly_swap(R, TR2, ctx);
        fmpq_mpoly_clear(TR2, ctx);
        flint_free(TQ);
        flint_free(TQarr);
        return;
    }

    /* check none of the divisor polynomials is zero */
    for (i = 0; i < len; i++)
    {
        if (fmpq_mpoly_is_zero(B[i], ctx))
        {
            flint_throw(FLINT_DIVZERO, "Divide by zero in fmpq_mpoly_divrem_ideal");
        }
    }

    /* dividend is zero, write out quotients and remainder */
    if (fmpq_mpoly_is_zero(A, ctx))
    {
        for (i = 0; i < len; i++)
            fmpq_mpoly_zero(Q[i], ctx);
        fmpq_mpoly_zero(R, ctx);
        return;
    }

    TMP_START;
    Qarr = (fmpz_mpoly_struct **) TMP_ALLOC(len*sizeof(fmpz_mpoly_struct *));
    Barr = (fmpz_mpoly_struct **) TMP_ALLOC(len*sizeof(fmpz_mpoly_struct *));

    for (i = 0; i < len; i++)
    {
        Qarr[i] = Q[i]->zpoly;
        Barr[i] = B[i]->zpoly;
    }
    fmpz_init(scale);
    fmpz_mpoly_quasidivrem_ideal_heap(scale, Qarr, R->zpoly,
                                               A->zpoly, Barr, len, ctx->zctx);

    fmpq_init(t);
    fmpq_div_fmpz(t, A->content, scale);
    for (i = 0; i < len; i++)
        fmpq_div(Q[i]->content, t, B[i]->content);
    fmpq_swap(t, R->content);
    fmpq_clear(t);
    fmpz_clear(scale);

    for (i = 0; i < len; i++)
        fmpq_mpoly_reduce(Q[i], ctx);
    fmpq_mpoly_reduce(R, ctx);

    TMP_END;
}
