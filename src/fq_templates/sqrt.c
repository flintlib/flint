/*
    Copyright (C) 2020 William Hart
    Copyright (C) 2024 William Hart
    Copyright (C) 2026 Jay Christie

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#ifdef T

#include "templates.h"

/*
    Square root in a field of degree 2 over GF(p), p odd, using only GF(p).

    Let g be the generator, with g^2 + c1 g + c0 = 0, and a = x + y g. If
    b^2 = a and s = N(b), then s^2 = N(a) and Tr(b)^2 = Tr(a) + 2s, and since
    b^2 - Tr(b) b + s = 0, b = (a + s) / Tr(b). Conversely, if s^2 = N(a),
    then (Tr(a) + 2s)(Tr(a) - 2s) = Tr(a)^2 - 4N(a) = (c1^2 - 4c0) y^2.
    The discriminant is not a square, so for y != 0 exactly one of the two
    signs of s gives a square Tr(a) + 2s, and that one is nonzero.

    For y = 0, either x is a square in GF(p) or x (c1^2 - 4c0) is one, and
    c1^2 - 4c0 = (c1 + 2g)^2.
*/
#if defined(FQ_NMOD_H)
static int
_fq_nmod_sqrt_quadratic(fq_nmod_t rop, const fq_nmod_t op,
                                                      const fq_nmod_ctx_t ctx)
{
    const nmod_t mod = ctx->mod;
    ulong c0, c1, x, y, s, t, u;

    /* the monic modulus; c0 != 0 */
    c0 = ctx->a[0];
    c1 = (ctx->len == 3) ? ctx->a[1] : 0;

    x = op->coeffs[0];

    if (op->length == 1)
    {
        if (nmod_sqrt(&s, x, mod))
        {
            fq_nmod_set_ui(rop, s, ctx);
            return 1;
        }

        t = nmod_add(c0, c0, mod);
        t = nmod_sub(nmod_mul(c1, c1, mod), nmod_add(t, t, mod), mod);
        nmod_sqrt(&s, nmod_mul(x, t, mod), mod);
        s = nmod_div(s, t, mod);
        x = nmod_mul(s, c1, mod);
        y = nmod_add(s, s, mod);
    }
    else
    {
        y = op->coeffs[1];

        /* N(a) = x (x - c1 y) + c0 y^2, Tr(a) = x + (x - c1 y) */
        t = nmod_sub(x, nmod_mul(c1, y, mod), mod);
        u = nmod_add(nmod_mul(x, t, mod),
                nmod_mul(c0, nmod_mul(y, y, mod), mod), mod);
        t = nmod_add(x, t, mod);

        if (!nmod_sqrt(&s, u, mod))
            return 0;

        if (!nmod_sqrt(&u, nmod_add(t, nmod_add(s, s, mod), mod), mod))
        {
            s = nmod_neg(s, mod);
            nmod_sqrt(&u, nmod_add(t, nmod_add(s, s, mod), mod), mod);
        }

        u = nmod_inv(u, mod);
        x = nmod_mul(nmod_add(x, s, mod), u, mod);
        y = nmod_mul(y, u, mod);
    }

    nmod_poly_fit_length(rop, 2);
    rop->coeffs[0] = x;
    rop->coeffs[1] = y;     /* nonzero */
    rop->length = 2;

    return 1;
}
#else
static int
_fq_sqrt_quadratic(fq_t rop, const fq_t op, const fq_ctx_t ctx)
{
    const fmpz * p = fq_ctx_prime(ctx);
    fmpz_t s, t, u, x, y;
    int res = 1;

    fmpz_init(s);
    fmpz_init(t);
    fmpz_init(u);
    fmpz_init(x);
    fmpz_init(y);

    fmpz_set(x, op->coeffs + 0);

    if (op->length == 1)
    {
        if (fmpz_sqrtmod(s, x, p))
        {
            fq_set_fmpz(rop, s, ctx);
            goto cleanup;
        }

        fmpz_mul_si(t, ctx->a + 0, -4);
        if (ctx->len == 3)
            fmpz_addmul(t, ctx->a + 1, ctx->a + 1);
        fmpz_mod(t, t, p);
        fmpz_mul(u, x, t);
        fmpz_sqrtmod(s, u, p);
        fmpz_invmod(t, t, p);
        fmpz_mod_mul(s, s, t, ctx->ctxp);
        if (ctx->len == 3)
            fmpz_mod_mul(x, s, ctx->a + 1, ctx->ctxp);
        else
            fmpz_zero(x);
        fmpz_mod_add(y, s, s, ctx->ctxp);
    }
    else
    {
        fmpz_set(y, op->coeffs + 1);

        /* N(a) = x (x - c1 y) + c0 y^2, Tr(a) = x + (x - c1 y) */
        fmpz_set(t, x);
        if (ctx->len == 3)
            fmpz_submul(t, ctx->a + 1, y);
        fmpz_mod(t, t, p);
        fmpz_mod_mul(u, y, y, ctx->ctxp);
        fmpz_mul(u, u, ctx->a + 0);
        fmpz_addmul(u, x, t);
        fmpz_add(t, t, x);

        if (!fmpz_sqrtmod(s, u, p))
        {
            res = 0;
            goto cleanup;
        }

        fmpz_addmul_ui(t, s, 2);
        if (!fmpz_sqrtmod(u, t, p))
        {
            fmpz_submul_ui(t, s, 4);
            fmpz_neg(s, s);
            fmpz_sqrtmod(u, t, p);
        }

        fmpz_invmod(u, u, p);
        fmpz_add(x, x, s);
        fmpz_mul(x, x, u);
        fmpz_mod(x, x, p);
        fmpz_mod_mul(y, y, u, ctx->ctxp);
    }

    fmpz_poly_fit_length(rop, 2);
    fmpz_swap(rop->coeffs + 0, x);
    fmpz_swap(rop->coeffs + 1, y);      /* nonzero */
    _fmpz_poly_set_length(rop, 2);

cleanup:
    fmpz_clear(s);
    fmpz_clear(t);
    fmpz_clear(u);
    fmpz_clear(x);
    fmpz_clear(y);

    return res;
}
#endif

int TEMPLATE(T, sqrt)(TEMPLATE(T, t) rop, const TEMPLATE(T, t) op,
                                                  const TEMPLATE(T, ctx_t) ctx)
{
    int res = 1;

    if (TEMPLATE(T, is_zero)(op, ctx) || TEMPLATE(T, is_one)(op, ctx))
        TEMPLATE(T, set)(rop, op, ctx);
#if defined(FQ_NMOD_H) || defined(FQ_ZECH_H)
    else if (TEMPLATE(T, ctx_prime)(ctx) == 2)
#else
    else if (fmpz_cmp_ui(TEMPLATE(T, ctx_prime)(ctx), 2) == 0)
#endif
        TEMPLATE(T, pth_root)(rop, op, ctx);
    else if (TEMPLATE(T, ctx_degree)(ctx) == 2)
        res = _TEMPLATE(T, sqrt_quadratic)(rop, op, ctx);
    else
    {
        TEMPLATE(T, t) z, c, t, b, temp;
        fmpz_t ord, Q, Q2;
        flint_bitcnt_t S;
        slong M, i, j;

        TEMPLATE(T, init)(z, ctx);
        TEMPLATE(T, init)(c, ctx);
        TEMPLATE(T, init)(t, ctx);
        TEMPLATE(T, init)(b, ctx);
        TEMPLATE(T, init)(temp, ctx);

        fmpz_init(ord);
        fmpz_init(Q);
        fmpz_init(Q2);

        if (ctx->is_conway)
            TEMPLATE(T, gen)(z, ctx);
        else
        {
            flint_rand_t state;

            flint_rand_init(state);

            while (TEMPLATE(T, is_square)(z, ctx))
                TEMPLATE(T, rand)(z, state, ctx);

            flint_rand_clear(state);
        }

        TEMPLATE(T, ctx_order)(ord, ctx);
        fmpz_sub_ui(ord, ord, 1);
        S = fmpz_val2(ord);
        fmpz_tdiv_q_2exp(Q, ord, S);
        fmpz_add_ui(Q2, Q, 1);
        fmpz_tdiv_q_2exp(Q2, Q2, 1);

        M = S;
        TEMPLATE(T, pow)(c, z, Q, ctx);
        TEMPLATE(T, pow)(t, op, Q, ctx);
        TEMPLATE(T, pow)(rop, op, Q2, ctx);

        while (1)
        {
            if (TEMPLATE(T, is_zero)(t, ctx))
            {
                TEMPLATE(T, zero)(rop, ctx);
                break;
            }

            if (TEMPLATE(T, is_one)(t, ctx))
                break;

            i = 1;
            TEMPLATE(T, sqr)(temp, t, ctx);

            while (i < M && !TEMPLATE(T, is_one)(temp, ctx))
            {
                TEMPLATE(T, sqr)(temp, temp, ctx);
                i++;
            }

            if (i == M)
            {
                res = 0;
                break;
            }

            TEMPLATE(T, set)(b, c, ctx);

            for (j = 0; j < M - i - 1; j++)
                TEMPLATE(T, sqr)(b, b, ctx);

            M = i;
            TEMPLATE(T, sqr)(c, b, ctx);
            TEMPLATE(T, mul)(t, t, c, ctx);
            TEMPLATE(T, mul)(rop, rop, b, ctx);
        }

        fmpz_clear(Q2);
        fmpz_clear(Q);
        fmpz_clear(ord);

        TEMPLATE(T, clear)(temp, ctx);
        TEMPLATE(T, clear)(b, ctx);
        TEMPLATE(T, clear)(t, ctx);
        TEMPLATE(T, clear)(c, ctx);
        TEMPLATE(T, clear)(z, ctx);
    }

    return res;
}

#endif
