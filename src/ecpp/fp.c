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

/*
    Arithmetic modulo N of n limbs with the preinverted division of
    mpn_extras: with norm the number of leading zero bits of N, residues x
    are stored as x 2^norm, fully reduced modulo d = N 2^norm, which is the
    convention of flint_mpn_mulmod_preinvn (and of n_mulmod_preinv for
    n = 1). Additive operations are then just operations modulo d. For an
    odd N of two limbs, residues are stored in Montgomery form instead
    (see impl.h).
*/

void
ecpp_fp_ctx_init(ecpp_fp_ctx_t ctx, const fmpz_t N)
{
    slong n = fmpz_size(N);

    if (n > ECPP_FP_MAX_LIMBS || fmpz_cmp_ui(N, 2) < 0)
        flint_throw(FLINT_ERROR, "ecpp_fp_ctx_init: bad modulus\n");

    ctx->n = n;
    ctx->N = flint_malloc(4 * n * sizeof(ulong));
    ctx->d = ctx->N + n;
    ctx->dinv = ctx->N + 2 * n;
    ctx->one = ctx->N + 3 * n;

    fmpz_get_ui_array(ctx->N, n, N);
    ctx->norm = flint_clz(ctx->N[n - 1]);

    if (ctx->norm != 0)
        mpn_lshift(ctx->d, ctx->N, n, ctx->norm);
    else
        flint_mpn_copyi(ctx->d, ctx->N, n);

    if (n == 1)
        ctx->dinv[0] = n_preinvert_limb(ctx->d[0]);
    else
        flint_mpn_preinvn(ctx->dinv, ctx->d, n);

    ctx->mont = (n == 2 && (ctx->N[0] & 1));

    if (ctx->mont)
    {
        fmpz_t t;
        ctx->mod = ctx->N;
        ctx->ninv = -n_binvert(ctx->N[0]);
        fmpz_init(t);
        fmpz_one(t);
        fmpz_mul_2exp(t, t, 2 * FLINT_BITS);
        fmpz_mod(t, t, N);
        fmpz_get_ui_array(ctx->one, 2, t);
        fmpz_clear(t);
    }
    else
    {
        ctx->mod = ctx->d;
        ctx->ninv = 0;
        flint_mpn_zero(ctx->one, n);
        ctx->one[0] = UWORD(1) << ctx->norm;
    }
}

void
ecpp_fp_ctx_clear(ecpp_fp_ctx_t ctx)
{
    flint_free(ctx->N);
}

void
_ecpp_fp_mul_n(nn_ptr r, nn_srcptr a, nn_srcptr b, const ecpp_fp_ctx_t ctx)
{
    if (ctx->n == 1)
        r[0] = n_mulmod_preinv(a[0], b[0], ctx->d[0], ctx->dinv[0], ctx->norm);
    else
        flint_mpn_mulmod_preinvn(r, a, b, ctx->n, ctx->d, ctx->dinv, ctx->norm);
}

void
ecpp_fp_neg(nn_ptr r, nn_srcptr a, const ecpp_fp_ctx_t ctx)
{
    slong n = ctx->n;

    if (flint_mpn_zero_p(a, n))
        flint_mpn_zero(r, n);
    else
        mpn_sub_n(r, ctx->mod, a, n);
}

int
ecpp_fp_is_zero(nn_srcptr a, const ecpp_fp_ctx_t ctx)
{
    return flint_mpn_zero_p(a, ctx->n);
}

int
ecpp_fp_equal(nn_srcptr a, nn_srcptr b, const ecpp_fp_ctx_t ctx)
{
    return flint_mpn_equal_p(a, b, ctx->n);
}

void
ecpp_fp_set_fmpz(nn_ptr r, const fmpz_t x, const ecpp_fp_ctx_t ctx)
{
    slong n = ctx->n;
    fmpz_t t, N;

    fmpz_init(t);
    fmpz_init(N);
    fmpz_set_ui_array(N, ctx->N, n);
    fmpz_mod(t, x, N);
    if (ctx->mont)
    {
        fmpz_mul_2exp(t, t, 2 * FLINT_BITS);
        fmpz_mod(t, t, N);
    }
    else
        fmpz_mul_2exp(t, t, ctx->norm);
    fmpz_get_ui_array(r, n, t);
    fmpz_clear(t);
    fmpz_clear(N);
}

void
ecpp_fp_get_fmpz(fmpz_t x, nn_srcptr a, const ecpp_fp_ctx_t ctx)
{
    if (ctx->mont)
    {
        /* a / 2^128 */
        ulong t[2], u[2] = { 1, 0 };
        _ecpp_fp_mul_2(t, a, u, ctx);
        fmpz_set_ui_array(x, t, 2);
    }
    else
    {
        fmpz_set_ui_array(x, a, ctx->n);
        fmpz_fdiv_q_2exp(x, x, ctx->norm);
    }
}
