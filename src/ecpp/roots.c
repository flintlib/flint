/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_vec.h"
#include "gr.h"
#include "gr_poly.h"
#include "mpn_mod.h"
#include "ecpp/impl.h"

/*
    Find one root mod N (a probable prime) of a polynomial that is known to
    split into distinct linear factors. Uses the quadratic formula in degree
    2 and random equal-degree splitting (x + a)^((N-1)/2) otherwise.
    Returns 1 on success, 0 on failure.
*/

static int
_quadratic_root(fmpz_t r, const fmpz_t c0, const fmpz_t c1, const fmpz_t c2,
    const fmpz_t N)
{
    fmpz_t d, t;
    ecpp_sqrt_ctx_t sq;
    int ok;

    fmpz_init(d);
    fmpz_init(t);

    /* d = c1^2 - 4 c0 c2, r = (-c1 + sqrt(d)) / (2 c2) */
    fmpz_mul(d, c1, c1);
    fmpz_mul(t, c0, c2);
    fmpz_submul_ui(d, t, 4);
    fmpz_mod(d, d, N);

    ok = ecpp_sqrt_ctx_init(sq, N);
    if (ok)
        ok = (ecpp_sqrt_fmpz(t, d, sq) == 1);
    ecpp_sqrt_ctx_clear(sq);

    if (ok)
    {
        fmpz_sub(t, t, c1);
        fmpz_mul_2exp(d, c2, 1);
        ok = fmpz_invmod(d, d, N);
        if (ok)
        {
            fmpz_mul(t, t, d);
            fmpz_mod(r, t, N);
        }
    }

    fmpz_clear(d);
    fmpz_clear(t);
    return ok;
}

/*
    Root of the depressed cubic y^3 + p y + q (known to split) by
    Cardano's formula. Returns 0 if the method does not apply (then the
    caller falls back to splitting).
*/
static int
_cardano(fmpz_t y, const fmpz_t p, const fmpz_t q, const fmpz_t N)
{
    fmpz_t s, t, A, u, u1, zero, r;
    ecpp_grp_struct G;
    ecpp_sqrt_ctx_t sq;
    ulong N3 = fmpz_fdiv_ui(N, 3);
    int ok = 0;

    fmpz_init(s); fmpz_init(t); fmpz_init(A); fmpz_init(u); fmpz_init(u1);
    fmpz_init(zero); fmpz_init(r);

    G.N = N;
    G.s = NULL;
    G.torus = 0;

    /* the cube roots below cost O(v^2) for v = v_3(N -+ 1); except for
       the bijective case, leave large v to splitting */
    if (ecpp_grp_valuation(N, 3, N3 == 2) > ECPP_ROOT_MAX_VAL &&
        !(N3 == 2 && fmpz_is_zero(p)))
        goto cleanup;

    /* A = -q/2, s = q^2/4 + p^3/27 */
    fmpz_add_ui(t, N, 1);
    fmpz_fdiv_q_2exp(t, t, 1);
    fmpz_mul(A, q, t);
    fmpz_neg(A, A);
    fmpz_mod(A, A, N);
    fmpz_mul(s, A, A);
    fmpz_powm_ui(t, p, 3, N);
    fmpz_set_ui(r, 27);
    if (!fmpz_invmod(r, r, N))
        goto cleanup;
    fmpz_mul(t, t, r);
    fmpz_add(s, s, t);
    fmpz_mod(s, s, N);

    if (fmpz_is_zero(p))
    {
        /* y^3 = -q = 2A */
        fmpz_mul_2exp(A, A, 1);
        fmpz_mod(A, A, N);
        if (N3 == 2)
        {
            /* cubing is bijective, inverse exponent (2N - 1)/3 */
            fmpz_mul_2exp(t, N, 1);
            fmpz_sub_ui(t, t, 1);
            fmpz_divexact_ui(t, t, 3);
            fmpz_powm(y, A, t, N);
            ok = 1;
        }
        else
        {
            ok = ecpp_grp_root(y, u1, A, zero, 3, NULL, NULL, &G);
        }
        goto cleanup;
    }

    if (N3 == 1)
    {
        /* s is a square in F_N; u^3 = A + sqrt(s), y = u - p/(3u) */
        ok = ecpp_sqrt_ctx_init(sq, N);
        if (ok)
            ok = (ecpp_sqrt_fmpz(r, s, sq) == 1);
        ecpp_sqrt_ctx_clear(sq);
        if (!ok)
            goto cleanup;
        fmpz_add(t, A, r);
        fmpz_mod(t, t, N);
        if (fmpz_is_zero(t))
        {
            fmpz_sub(t, A, r);
            fmpz_mod(t, t, N);
        }
        ok = ecpp_grp_root(u, u1, t, zero, 3, NULL, NULL, &G);
        if (!ok)
            goto cleanup;
        /* y = u - p / (3u) */
        fmpz_mul_ui(t, u, 3);
        ok = fmpz_invmod(t, t, N);
        if (!ok)
            goto cleanup;
        fmpz_mul(t, t, p);
        fmpz_sub(y, u, t);
        fmpz_mod(y, y, N);
    }
    else
    {
        /*
            N = 2 mod 3: s is a nonsquare; in F_N(w), w^2 = s, a cube root u
            of alpha = A + w has norm -p/3, so y = u + conj(u) = 2 Re(u).
        */
        fmpz_one(t);
        ok = ecpp_fq2_root(u, u1, A, t, 3, NULL, NULL, s, N);
        if (ok)
        {
            fmpz_mul_2exp(y, u, 1);
            fmpz_mod(y, y, N);
        }
    }

cleanup:
    fmpz_clear(s); fmpz_clear(t); fmpz_clear(A); fmpz_clear(u); fmpz_clear(u1);
    fmpz_clear(zero); fmpz_clear(r);
    return ok;
}

/* root of a monic cubic x^3 + c2 x^2 + c1 x + c0 by Cardano; 0 if n/a */
static int
_cubic_root(fmpz_t r, const fmpz * c, const fmpz_t N)
{
    fmpz_t a3, p, q, t, y, i3;
    int ok;

    fmpz_init(a3); fmpz_init(p); fmpz_init(q); fmpz_init(t); fmpz_init(y); fmpz_init(i3);

    /* x = y - c2/3 */
    fmpz_set_ui(i3, 3);
    fmpz_invmod(i3, i3, N);
    fmpz_mul(a3, c + 2, i3);
    fmpz_mod(a3, a3, N);
    /* p = c1 - c2^2/3 = c1 - c2 a3 */
    fmpz_mul(p, c + 2, a3);
    fmpz_sub(p, c + 1, p);
    fmpz_mod(p, p, N);
    /* q = 2 a3^3 - c1 a3 + c0 */
    fmpz_powm_ui(q, a3, 3, N);
    fmpz_mul_2exp(q, q, 1);
    fmpz_submul(q, c + 1, a3);
    fmpz_add(q, q, c + 0);
    fmpz_mod(q, q, N);

    ok = _cardano(y, p, q, N);
    if (ok)
    {
        fmpz_sub(r, y, a3);
        fmpz_mod(r, r, N);
        /* verify */
        fmpz_add(t, r, c + 2);
        fmpz_mul(t, t, r);
        fmpz_add(t, t, c + 1);
        fmpz_mul(t, t, r);
        fmpz_add(t, t, c + 0);
        fmpz_mod(t, t, N);
        ok = fmpz_is_zero(t);
    }

    fmpz_clear(a3); fmpz_clear(p); fmpz_clear(q); fmpz_clear(t); fmpz_clear(y); fmpz_clear(i3);
    return ok;
}

/*
    Random equal-degree splitting: for random a, gcd((x + a)^((N-1)/2) - 1, f)
    contains each root r of f independently with probability about 1/2
    (when r + a is a nonzero square). We continue with the smaller factor
    until a linear or quadratic factor remains. The power is computed as
    x^((N-1)/2) modulo the shifted polynomial f(x - a), which makes the
    multiplications in the exponentiation shifts.

    The arithmetic is done with gr_poly over mpn_mod (fmpz_mod for moduli
    larger than MPN_MOD_MAX_LIMBS limbs). Since N is only a probable prime,
    the context pretends to be a field: if an inversion meets a zero divisor,
    the operations fail with an error code and we give up.
*/
static int
_split_root(fmpz_t r, const fmpz * poly, slong len, const fmpz_t N,
    flint_rand_t state)
{
    gr_ctx_t ctx;
    gr_poly_t f, g, h;
    gr_poly_preinv_t P;
    gr_ptr c;
    fmpz_t a, e;
    slong i, iter, sz;
    int status = GR_SUCCESS, ok = 0;

    if (fmpz_size(N) > MPN_MOD_MAX_LIMBS || gr_ctx_init_mpn_mod(ctx, N) != GR_SUCCESS)
        gr_ctx_init_fmpz_mod(ctx, N);
    status |= gr_ctx_set_is_pretend_field(ctx, T_TRUE);
    sz = ctx->sizeof_elem;

    gr_poly_init(f, ctx);
    gr_poly_init(g, ctx);
    gr_poly_init(h, ctx);
    c = gr_heap_init(ctx);
    fmpz_init(a);
    fmpz_init(e);

    gr_poly_fit_length(f, len, ctx);
    for (i = 0; i < len; i++)
        status |= gr_set_fmpz(GR_ENTRY(f->coeffs, i, sz), poly + i, ctx);
    _gr_poly_set_length(f, len, ctx);
    _gr_poly_normalise(f, ctx);
    status |= gr_poly_make_monic(f, f, ctx);

    fmpz_sub_ui(e, N, 1);
    fmpz_fdiv_q_2exp(e, e, 1);

    for (iter = 0; iter < 200 && f->length > 3 && status == GR_SUCCESS; iter++)
    {
        /* h = f(x - a) */
        fmpz_randm(a, state, N);
        status |= gr_set_fmpz(c, a, ctx);
        status |= gr_neg(c, c, ctx);
        status |= gr_poly_taylor_shift(h, f, c, ctx);

        /* g = gcd(x^e - 1, h)(x + a) */
        gr_poly_preinv_init(P, ctx);
        status |= gr_poly_preinv_set(P, h, ctx);
        status |= gr_poly_preinv_powmod_x_fmpz(g, e, P, ctx);
        gr_poly_preinv_clear(P, ctx);
        status |= gr_poly_sub_ui(g, g, 1, ctx);
        status |= gr_poly_gcd(g, g, h, ctx);
        status |= gr_neg(c, c, ctx);
        status |= gr_poly_taylor_shift(g, g, c, ctx);

        if (status == GR_SUCCESS && g->length > 1 && g->length < f->length)
        {
            status |= gr_poly_divexact(h, f, g, ctx);
            if (g->length <= h->length)
                gr_poly_swap(f, g, ctx);
            else
                gr_poly_swap(f, h, ctx);
            status |= gr_poly_make_monic(f, f, ctx);
        }
    }

    if (status == GR_SUCCESS && (f->length == 2 || f->length == 3))
    {
        fmpz * v = _fmpz_vec_init(3);

        for (i = 0; i < f->length; i++)
            status |= gr_get_fmpz(v + i, GR_ENTRY(f->coeffs, i, sz), ctx);

        if (status == GR_SUCCESS)
        {
            if (f->length == 2)
            {
                /* f is monic */
                fmpz_neg(r, v);
                fmpz_mod(r, r, N);
                ok = 1;
            }
            else
            {
                ok = _quadratic_root(r, v, v + 1, v + 2, N);
            }
        }

        _fmpz_vec_clear(v, 3);
    }

    gr_heap_clear(c, ctx);
    gr_poly_clear(f, ctx);
    gr_poly_clear(g, ctx);
    gr_poly_clear(h, ctx);
    gr_ctx_clear(ctx);
    fmpz_clear(a);
    fmpz_clear(e);
    return ok;
}

int
ecpp_poly_find_root(fmpz_t r, const fmpz * poly, slong len, const fmpz_t N,
    flint_rand_t state)
{
    int ok;

    while (len > 0 && fmpz_divisible(poly + len - 1, N))
        len--;

    if (len <= 1)
        return 0;

    if (len == 2)
    {
        fmpz_t t;
        fmpz_init(t);
        ok = fmpz_invmod(t, poly + 1, N);
        if (ok)
        {
            fmpz_mul(t, t, poly);
            fmpz_neg(t, t);
            fmpz_mod(r, t, N);
        }
        fmpz_clear(t);
        return ok;
    }

    if (len == 3)
        return _quadratic_root(r, poly, poly + 1, poly + 2, N);

    if (len == 4)
    {
        fmpz c[3];
        fmpz_t li;
        slong i;
        int done;

        fmpz_init(li);
        for (i = 0; i < 3; i++)
            fmpz_init(c + i);
        done = fmpz_invmod(li, poly + 3, N);
        if (done)
        {
            for (i = 0; i < 3; i++)
            {
                fmpz_mul(c + i, poly + i, li);
                fmpz_mod(c + i, c + i, N);
            }
            done = _cubic_root(r, c, N);
        }
        for (i = 0; i < 3; i++)
            fmpz_clear(c + i);
        fmpz_clear(li);
        if (done)
            return 1;
        if (ecpp_verbose >= 4)
            flint_printf("ecpp: Cardano failed (N mod 27 = %wu)\n", fmpz_fdiv_ui(N, 27));
    }

    return _split_root(r, poly, len, N, state);
}
