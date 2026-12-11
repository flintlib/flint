/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "ulong_extras.h"
#include "mpn_extras.h"
#include "fmpz.h"
#include "ecpp/impl.h"

/* Square roots modulo a probable prime N > 2. */

int
ecpp_sqrt_ctx_init(ecpp_sqrt_ctx_t ctx, const fmpz_t N)
{
    slong n = fmpz_size(N);
    fmpz_t t;

    fmpz_init_set(ctx->N, N);
    ctx->n = n;
    ctx->d = flint_malloc(2 * FLINT_MAX(n, 1) * sizeof(ulong));
    ctx->dinv = ctx->d + FLINT_MAX(n, 1);
    ctx->norm = 0;

    if (fmpz_cmp_ui(N, 3) < 0 || fmpz_is_even(N))
        return 0;

    fmpz_get_ui_array(ctx->d, n, N);
    ctx->norm = flint_clz(ctx->d[n - 1]);

    fmpz_init(t);
    fmpz_mul_2exp(t, N, ctx->norm);
    if (n == 1)
        ctx->dinv[0] = n_preinvert_limb(fmpz_get_ui(t));
    else
    {
        nn_ptr dn = flint_malloc(n * sizeof(ulong));
        fmpz_get_ui_array(dn, n, t);
        flint_mpn_preinvn(ctx->dinv, dn, n);
        flint_free(dn);
    }
    fmpz_clear(t);

    return 1;
}

void
ecpp_sqrt_ctx_clear(ecpp_sqrt_ctx_t ctx)
{
    fmpz_clear(ctx->N);
    flint_free(ctx->d);
}

int
ecpp_sqrt_fmpz(fmpz_t r, const fmpz_t x0, const ecpp_sqrt_ctx_t ctx)
{
    const fmpz * N = ctx->N;
    slong n = ctx->n;
    fmpz_t x, t;
    nn_ptr a;
    int ok;

    fmpz_init(x);
    fmpz_init(t);
    fmpz_mod(x, x0, N);

    if (fmpz_is_zero(x))
    {
        fmpz_zero(r);
        ok = 1;
    }
    else
    {
        a = flint_malloc(2 * n * sizeof(ulong));
        fmpz_get_ui_array(a, n, x);
        /* 1: root; 0: the Jacobi symbol (x/N) is -1; -1: the algorithm
           failed (inconclusive, though only expected for composite N) */
        ok = flint_mpn_sqrtmod_preinv(a + n, a, ctx->d, n,
                (n == 1) ? NULL : ctx->dinv, ctx->norm);
        fmpz_set_ui_array(r, a + n, n);
        flint_free(a);

        /* check the root: N is only a probable prime, and a wrong root
           proves that it is composite */
        if (ok == 1)
        {
            fmpz_mul(t, r, r);
            fmpz_sub(t, t, x);
            if (!fmpz_divisible(t, N))
                ok = 0;
        }
        else if (ok != 0)
        {
            ok = -1;
        }
    }

    fmpz_clear(x);
    fmpz_clear(t);
    return ok;
}

int
ecpp_sqrt_si(fmpz_t r, slong x, const ecpp_sqrt_ctx_t ctx)
{
    fmpz_t t;
    int ok;

    fmpz_init_set_si(t, x);
    ok = ecpp_sqrt_fmpz(r, t, ctx);
    fmpz_clear(t);
    return ok;
}
