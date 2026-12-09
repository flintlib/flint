/*
    Copyright (C) 2026 Vincent Delecroix

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_mpoly.h"
#include "acb.h"
#include "qqbar.h"

void
_qqbar_evaluate_fmpz_mpoly_conjugate_init(_qqbar_conjugate_t C,
    const fmpz_mpoly_t f, qqbar_srcptr x, int sign,
    const fmpz_mpoly_ctx_t ctx)
{
    slong n = ctx->minfo->nvars;
    slong i;
    slong * c;
    fmpz_mpoly_t h;

    if (sign != 1 && sign != -1)
        flint_throw(FLINT_ERROR, "(%s): sign = %d is not 1 or -1\n",
            __func__, sign);

    fmpz_mpoly_ctx_init(&C->ctx, 2 * n, ctx->minfo->ord);
    fmpz_mpoly_init(&C->poly, &C->ctx);
    C->len = 2 * n;

    /* a constant f is real: f(x) + sign f(conj x) is (1 + sign) f */
    if (n == 0)
    {
        fmpz_t a;

        C->x = NULL;
        fmpz_init(a);
        fmpz_mpoly_get_fmpz(a, f, ctx);
        fmpz_mul_si(a, a, 1 + sign);
        fmpz_mpoly_set_fmpz(&C->poly, a, &C->ctx);
        fmpz_clear(a);
        return;
    }

    fmpz_mpoly_init(h, &C->ctx);
    c = flint_malloc(n * sizeof(slong));
    C->x = _qqbar_vec_init(2 * n);

    /* the entries x, then their conjugates */
    for (i = 0; i < n; i++)
    {
        qqbar_set(C->x + i, x + i);
        qqbar_conj(C->x + n + i, x + i);
    }

    for (i = 0; i < n; i++)
        c[i] = i;
    fmpz_mpoly_compose_fmpz_mpoly_gen(&C->poly, f, c, ctx, &C->ctx);

    for (i = 0; i < n; i++)
        c[i] = n + i;
    fmpz_mpoly_compose_fmpz_mpoly_gen(h, f, c, ctx, &C->ctx);

    if (sign > 0)
        fmpz_mpoly_add(&C->poly, &C->poly, h, &C->ctx);
    else
        fmpz_mpoly_sub(&C->poly, &C->poly, h, &C->ctx);

    flint_free(c);
    fmpz_mpoly_clear(h, &C->ctx);
}

void
_qqbar_evaluate_fmpz_mpoly_conjugate_clear(_qqbar_conjugate_t C)
{
    if (C->x != NULL)
        _qqbar_vec_clear(C->x, C->len);
    fmpz_mpoly_clear(&C->poly, &C->ctx);
    fmpz_mpoly_ctx_clear(&C->ctx);
}

truth_t
_qqbar_evaluate_fmpz_mpoly_conjugate_enclosure(acb_t res,
    const fmpz_mpoly_t f, qqbar_srcptr x, int sign, slong D, slong prec_max,
    const fmpz_mpoly_ctx_t ctx)
{
    _qqbar_conjugate_t C;
    truth_t result;

    if (D < 0)
        flint_throw(FLINT_ERROR, "(%s): negative degree bound D = %wd\n",
            __func__, D);

    _qqbar_evaluate_fmpz_mpoly_conjugate_init(C, f, x, sign, ctx);

    result = _qqbar_evaluate_fmpz_mpoly_is_zero_enclosure_ball(res, &C->poly,
        C->x, D, prec_max, QQBAR_IS_ZERO_MAX_WORK, &C->ctx);

    _qqbar_evaluate_fmpz_mpoly_conjugate_clear(C);

    return result;
}
