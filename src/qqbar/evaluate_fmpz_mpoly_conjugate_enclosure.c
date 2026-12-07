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

truth_t
_qqbar_evaluate_fmpz_mpoly_conjugate_enclosure(acb_t res,
    const fmpz_mpoly_t f, qqbar_srcptr x, int sign, slong D, slong prec_max,
    const fmpz_mpoly_ctx_t ctx)
{
    slong n = ctx->minfo->nvars;
    slong i;
    slong * c;
    fmpz_mpoly_ctx_t ctx2;
    fmpz_mpoly_t g, h;
    qqbar_ptr y;
    truth_t result;

    if (D < 0)
        flint_throw(FLINT_ERROR, "(%s): negative degree bound D = %wd\n",
            __func__, D);

    if (sign != 1 && sign != -1)
        flint_throw(FLINT_ERROR, "(%s): sign = %d is not 1 or -1\n",
            __func__, sign);

    /* a constant f is real: f(x) + sign f(conj x) is (1 + sign) f */
    if (n == 0)
    {
        fmpz_mpoly_init(g, ctx);
        fmpz_mpoly_scalar_mul_si(g, f, 1 + sign, ctx);
        result = _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_ball(res, g, x,
            D, prec_max, QQBAR_IS_ZERO_MAX_WORK, ctx);
        fmpz_mpoly_clear(g, ctx);
        return result;
    }

    fmpz_mpoly_ctx_init(ctx2, 2 * n, ctx->minfo->ord);
    fmpz_mpoly_init(g, ctx2);
    fmpz_mpoly_init(h, ctx2);
    c = flint_malloc(n * sizeof(slong));
    y = _qqbar_vec_init(2 * n);

    /* the entries x, then their conjugates */
    for (i = 0; i < n; i++)
    {
        qqbar_set(y + i, x + i);
        qqbar_conj(y + n + i, x + i);
    }

    for (i = 0; i < n; i++)
        c[i] = i;
    fmpz_mpoly_compose_fmpz_mpoly_gen(g, f, c, ctx, ctx2);

    for (i = 0; i < n; i++)
        c[i] = n + i;
    fmpz_mpoly_compose_fmpz_mpoly_gen(h, f, c, ctx, ctx2);

    if (sign > 0)
        fmpz_mpoly_add(g, g, h, ctx2);
    else
        fmpz_mpoly_sub(g, g, h, ctx2);

    result = _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_ball(res, g, y, D,
        prec_max, QQBAR_IS_ZERO_MAX_WORK, ctx2);

    _qqbar_vec_clear(y, 2 * n);
    flint_free(c);
    fmpz_mpoly_clear(g, ctx2);
    fmpz_mpoly_clear(h, ctx2);
    fmpz_mpoly_ctx_clear(ctx2);

    return result;
}
