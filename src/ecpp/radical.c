/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "mpn_extras.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "ecpp/impl.h"

/*
    l-th roots modulo a probable prime N, for a prime l.

    Elements of F_(N^2) = F_N(w), w^2 = s (s a nonresidue), are pairs
    (x0, x1) meaning x0 + x1 w. We use two cyclic groups: F_N^* (of order
    M = N - 1, with x1 = 0) and the norm one torus T (of order M = N + 1).
    In a cyclic group of order M = l^e m with l prime to m, an l-th root
    of A is found as follows (Adleman-Manders-Miller): with l k = 1 + j m,
    A = (A^k)^l b^-j where b = A^m lies in the l-Sylow subgroup and is an
    l-th power there; writing b = g^L with g = z^m for a non-l-th power z
    (Pohlig-Hellman), c = g^(L/l) satisfies c^l = b and u = A^k c^-j is an
    l-th root of A. If e = 1, then b = 1 and u = A^k.

    In F_(N^2) with l | N + 1 (so that l does not divide N - 1), an l-th
    root of A is obtained from the l-th root c of the norm n = A^(N+1) in
    F_N (unique) and an l-th root beta of B = A^(N-1) = conj(A) / A in T
    as u = A (beta / c)^((l-1)/2).
*/

void
ecpp_fq2_mul(fmpz_t r0, fmpz_t r1, const fmpz_t x0, const fmpz_t x1,
    const fmpz_t y0, const fmpz_t y1, const fmpz_t s, const fmpz_t N)
{
    fmpz_t a, b;
    fmpz_init(a);
    fmpz_init(b);
    fmpz_mul(a, x1, y1);
    fmpz_mod(a, a, N);
    fmpz_mul(a, a, s);
    fmpz_addmul(a, x0, y0);
    fmpz_mul(b, x0, y1);
    fmpz_addmul(b, x1, y0);
    fmpz_mod(r0, a, N);
    fmpz_mod(r1, b, N);
    fmpz_clear(a);
    fmpz_clear(b);
}

/* x^e in F_(N^2), e >= 0, binary */
void
ecpp_fq2_pow(fmpz_t r0, fmpz_t r1, const fmpz_t x0, const fmpz_t x1,
    const fmpz_t e, const fmpz_t s, const fmpz_t N)
{
    fmpz_t b0, b1;
    slong i;

    if (fmpz_is_zero(e))
    {
        fmpz_one(r0);
        fmpz_zero(r1);
        return;
    }

    fmpz_init_set(b0, x0);
    fmpz_init_set(b1, x1);
    for (i = fmpz_bits(e) - 2; i >= 0; i--)
    {
        ecpp_fq2_mul(b0, b1, b0, b1, b0, b1, s, N);
        if (fmpz_tstbit(e, i))
            ecpp_fq2_mul(b0, b1, b0, b1, x0, x1, s, N);
    }
    fmpz_swap(r0, b0);
    fmpz_swap(r1, b1);
    fmpz_clear(b0);
    fmpz_clear(b1);
}

/*
    x^e in the torus (x0^2 - s x1^2 = 1), in the ecpp_fp representation, with a
    sliding window; squarings use (x0 + x1 w)^2 = (2 x0^2 - 1) + 2 x0 x1 w.
*/
static void
_torus_pow(fmpz_t r0, fmpz_t r1, const fmpz_t x0, const fmpz_t x1,
    const fmpz_t e, const fmpz_t s, const fmpz_t N)
{
    ecpp_fp_ctx_t ctx;
    slong n, bits, i, j, k, w, tsize;
    nn_ptr tab, a, b, t, u, ms, sx1, one;
    ulong v;
    int started = 0;

    if (fmpz_is_zero(e))
    {
        fmpz_one(r0);
        fmpz_zero(r1);
        return;
    }

    ecpp_fp_ctx_init(ctx, N);
    n = ctx->n;
    bits = fmpz_bits(e);
    w = (bits < 64) ? 2 : (bits < 512) ? 3 : (bits < 2048) ? 4 : 5;
    tsize = WORD(1) << (w - 1);

    tab = flint_malloc((2 * tsize + 8) * n * sizeof(ulong));
    a = tab + 2 * tsize * n;
    b = a + n;
    t = b + n;
    u = t + n;
    ms = u + n;
    sx1 = ms + n;
    one = ctx->one;

    /* tab[i] = x^(2i+1) as (re, im) */
    ecpp_fp_set_fmpz(tab, x0, ctx);
    ecpp_fp_set_fmpz(tab + n, x1, ctx);
    ecpp_fp_set_fmpz(ms, s, ctx);

    /* x^2 into (a, b) */
    ecpp_fp_sqr(t, tab, ctx);
    ecpp_fp_dbl(t, t, ctx);
    ecpp_fp_sub(a, t, one, ctx);
    ecpp_fp_mul(b, tab, tab + n, ctx);
    ecpp_fp_dbl(b, b, ctx);
    ecpp_fp_mul(sx1, ms, b, ctx);  /* s * Im(x^2) */
    for (i = 1; i < tsize; i++)
    {
        nn_ptr p = tab + 2 * (i - 1) * n, q = tab + 2 * i * n;
        /* q = p * x^2 = (p0 a + p1 s b, p0 b + p1 a) */
        ecpp_fp_mul(t, p, a, ctx);
        ecpp_fp_mul(u, p + n, sx1, ctx);
        ecpp_fp_add(q, t, u, ctx);
        ecpp_fp_mul(t, p, b, ctx);
        ecpp_fp_mul(u, p + n, a, ctx);
        ecpp_fp_add(q + n, t, u, ctx);
    }

    /* precompute s * Im(tab[i]) in place of nothing: use sx1 per multiply */
    i = bits - 1;
    while (i >= 0)
    {
        if (!fmpz_tstbit(e, i))
        {
            /* square (a, b) */
            ecpp_fp_mul(t, a, b, ctx);
            ecpp_fp_dbl(b, t, ctx);
            ecpp_fp_sqr(t, a, ctx);
            ecpp_fp_dbl(t, t, ctx);
            ecpp_fp_sub(a, t, one, ctx);
            i--;
        }
        else
        {
            nn_ptr p;

            j = FLINT_MAX(i - w + 1, 0);
            while (!fmpz_tstbit(e, j))
                j++;
            v = 0;
            for (k = i; k >= j; k--)
                v = 2 * v + fmpz_tstbit(e, k);
            p = tab + 2 * (v / 2) * n;

            if (!started)
            {
                flint_mpn_copyi(a, p, n);
                flint_mpn_copyi(b, p + n, n);
                started = 1;
            }
            else
            {
                for (k = i; k >= j; k--)
                {
                    ecpp_fp_mul(t, a, b, ctx);
                    ecpp_fp_dbl(b, t, ctx);
                    ecpp_fp_sqr(t, a, ctx);
                    ecpp_fp_dbl(t, t, ctx);
                    ecpp_fp_sub(a, t, one, ctx);
                }
                /* (a, b) *= (p0, p1): (a p0 + s b p1, a p1 + b p0) */
                ecpp_fp_mul(sx1, ms, p + n, ctx);
                ecpp_fp_mul(t, a, p, ctx);
                ecpp_fp_mul(u, b, sx1, ctx);
                ecpp_fp_mul(sx1, a, p + n, ctx);
                ecpp_fp_add(a, t, u, ctx);
                ecpp_fp_mul(t, b, p, ctx);
                ecpp_fp_add(b, t, sx1, ctx);
            }
            i = j - 1;
        }
    }

    ecpp_fp_get_fmpz(r0, a, ctx);
    ecpp_fp_get_fmpz(r1, b, ctx);
    flint_free(tab);
    ecpp_fp_ctx_clear(ctx);
}

/* Group operations ***********************************************************/

static void
_grp_order(fmpz_t M, const ecpp_grp_struct * G)
{
    if (G->torus)
        fmpz_add_ui(M, G->N, 1);
    else
        fmpz_sub_ui(M, G->N, 1);
}

static void
_grp_mul(fmpz_t r0, fmpz_t r1, const fmpz_t x0, const fmpz_t x1,
    const fmpz_t y0, const fmpz_t y1, const ecpp_grp_struct * G)
{
    if (G->torus)
        ecpp_fq2_mul(r0, r1, x0, x1, y0, y1, G->s, G->N);
    else
    {
        fmpz_mul(r0, x0, y0);
        fmpz_mod(r0, r0, G->N);
        fmpz_zero(r1);
    }
}

static void
_grp_pow(fmpz_t r0, fmpz_t r1, const fmpz_t x0, const fmpz_t x1,
    const fmpz_t e, const ecpp_grp_struct * G)
{
    if (G->torus)
        _torus_pow(r0, r1, x0, x1, e, G->s, G->N);
    else
    {
        fmpz_powm(r0, x0, e, G->N);
        fmpz_zero(r1);
    }
}

static void
_grp_pow_ui(fmpz_t r0, fmpz_t r1, const fmpz_t x0, const fmpz_t x1,
    ulong e, const ecpp_grp_struct * G)
{
    fmpz_t t;
    fmpz_init_set_ui(t, e);
    _grp_pow(r0, r1, x0, x1, t, G);
    fmpz_clear(t);
}

/* returns 0 if x is not invertible */
static int
_grp_inv(fmpz_t r0, fmpz_t r1, const fmpz_t x0, const fmpz_t x1, const ecpp_grp_struct * G)
{
    if (G->torus)
    {
        fmpz_set(r0, x0);
        fmpz_neg(r1, x1);
        fmpz_mod(r1, r1, G->N);
        return 1;
    }
    else
    {
        fmpz_zero(r1);
        return fmpz_invmod(r0, x0, G->N);
    }
}

static int
_grp_is_one(const fmpz_t x0, const fmpz_t x1)
{
    return fmpz_is_one(x0) && fmpz_is_zero(x1);
}

/*
    Find an element z which is not an l-th power, and return g = z^m, a
    generator of the l-Sylow subgroup (of order l^e, M = l^e m), and the
    primitive l-th root of unity h = g^(l^(e-1)). Requires l | M. Returns 0
    on failure.
*/
int
ecpp_grp_nonpower(fmpz_t g0, fmpz_t g1, fmpz_t h0, fmpz_t h1, ulong l,
    const ecpp_grp_struct * G)
{
    fmpz_t M, z0, z1, a, t;
    ulong i;
    slong e, r;
    int ok = 0;

    fmpz_init(M);
    fmpz_init(z0);
    fmpz_init(z1);
    fmpz_init(a);
    fmpz_init(t);
    _grp_order(M, G);
    e = 0;
    while (fmpz_divisible_si(M, l))
    {
        fmpz_divexact_ui(M, M, l);
        e++;
    }
    if (e == 0)
        goto cleanup;

    for (i = 2; i < 2000 && !ok; i++)
    {
        if (!G->torus)
        {
            fmpz_set_ui(z0, i);
            fmpz_zero(z1);
        }
        else
        {
            /* (i - w) / (i + w) = (i - w)^2 / (i^2 - s) */
            fmpz_set_ui(a, i);
            fmpz_mul(t, a, a);
            fmpz_sub(t, t, G->s);
            fmpz_mod(t, t, G->N);
            if (!fmpz_invmod(t, t, G->N))
                continue;
            fmpz_mul(z0, a, a);
            fmpz_add(z0, z0, G->s);
            fmpz_mul(z0, z0, t);
            fmpz_mod(z0, z0, G->N);
            fmpz_mul_ui(z1, t, 2 * i);
            fmpz_neg(z1, z1);
            fmpz_mod(z1, z1, G->N);
        }

        _grp_pow(g0, g1, z0, z1, M, G);
        fmpz_set(h0, g0);
        fmpz_set(h1, g1);
        for (r = 0; r < e - 1; r++)
            _grp_pow_ui(h0, h1, h0, h1, l, G);

        if (!_grp_is_one(h0, h1))
        {
            /* h must have order l; this fails only if N is composite */
            _grp_pow_ui(a, t, h0, h1, l, G);
            ok = _grp_is_one(a, t) ? 1 : -1;
        }
    }

cleanup:
    fmpz_clear(M);
    fmpz_clear(z0);
    fmpz_clear(z1);
    fmpz_clear(a);
    fmpz_clear(t);
    return ok == 1;
}

/*
    u^l = A in the group, l prime dividing M. If g0 is NULL, a generator of
    the l-Sylow subgroup is computed when needed (ecpp_grp_nonpower).
    Returns 0 if A is not an l-th power (or on failure).
*/
int
ecpp_grp_root(fmpz_t u0, fmpz_t u1, const fmpz_t A0, const fmpz_t A1,
    ulong l, const fmpz_t g0in, const fmpz_t g1in, const ecpp_grp_struct * G)
{
    fmpz_t M, m, k, j, le, x0, x1, t0, t1, b0, b1, g0, g1, c0, c1, L, li, ex;
    fmpz * hp;
    slong e, i, r;
    ulong d;
    int ok = 0;

    fmpz_init(M); fmpz_init(m); fmpz_init(k); fmpz_init(j); fmpz_init(le);
    fmpz_init(x0); fmpz_init(x1); fmpz_init(t0); fmpz_init(t1); fmpz_init(b0);
    fmpz_init(b1); fmpz_init(g0); fmpz_init(g1); fmpz_init(c0); fmpz_init(c1);
    fmpz_init(L); fmpz_init(li); fmpz_init(ex);
    hp = _fmpz_vec_init(2 * l);

    _grp_order(M, G);
    if (!fmpz_divisible_si(M, l))
        goto cleanup;

    fmpz_set(m, M);
    e = 0;
    fmpz_one(le);
    while (fmpz_divisible_si(m, l))
    {
        fmpz_divexact_ui(m, m, l);
        fmpz_mul_ui(le, le, l);
        e++;
    }

    /* k = 1/l mod m, j = (l k - 1) / m */
    fmpz_set_ui(li, l);
    if (fmpz_is_one(m))
        fmpz_zero(k);
    else if (!fmpz_invmod(k, li, m))
        goto cleanup;
    fmpz_mul_ui(j, k, l);
    fmpz_sub_ui(j, j, 1);
    fmpz_divexact(j, j, m);

    _grp_pow(x0, x1, A0, A1, k, G);

    /* t = x^l / A = b^j */
    _grp_pow_ui(t0, t1, x0, x1, l, G);
    if (!_grp_inv(b0, b1, A0, A1, G))
        goto cleanup;
    _grp_mul(t0, t1, t0, t1, b0, b1, G);

    if (e == 1)
    {
        if (!_grp_is_one(t0, t1))
            goto cleanup;
        fmpz_swap(u0, x0);
        fmpz_swap(u1, x1);
        ok = 1;
        goto cleanup;
    }

    /* b = (b^j)^(1/j mod l^e) */
    fmpz_mod(ex, j, le);
    if (!fmpz_invmod(ex, ex, le))
        goto cleanup;
    _grp_pow(b0, b1, t0, t1, ex, G);

    /* generator g of the l-Sylow subgroup, h = g^(l^(e-1)) of order l */
    if (g0in == NULL)
    {
        if (!ecpp_grp_nonpower(g0, g1, t0, t1, l, G))
            goto cleanup;
    }
    else
    {
        fmpz_set(g0, g0in);
        fmpz_set(g1, g1in);
    }

    fmpz_divexact_ui(ex, le, l);
    _grp_pow(hp + 2, hp + 3, g0, g1, ex, G);
    fmpz_one(hp + 0);
    fmpz_zero(hp + 1);
    for (d = 2; d < l; d++)
        _grp_mul(hp + 2 * d, hp + 2 * d + 1, hp + 2 * (d - 1), hp + 2 * (d - 1) + 1, hp + 2, hp + 3, G);

    /* Pohlig-Hellman: L = log_g(b), base l digits */
    fmpz_zero(L);
    fmpz_one(ex);   /* l^i */
    for (i = 0; i < e; i++)
    {
        fmpz_t p;
        fmpz_init(p);

        /* t = (b g^-L)^(l^(e-1-i)) */
        _grp_pow(t0, t1, g0, g1, L, G);
        _grp_inv(t0, t1, t0, t1, G);
        _grp_mul(t0, t1, t0, t1, b0, b1, G);
        fmpz_one(p);
        for (r = 0; r < e - 1 - i; r++)
            fmpz_mul_ui(p, p, l);
        _grp_pow(t0, t1, t0, t1, p, G);
        fmpz_clear(p);

        for (d = 0; d < l; d++)
            if (fmpz_equal(t0, hp + 2 * d) && fmpz_equal(t1, hp + 2 * d + 1))
                break;
        if (d == l)
            goto cleanup;
        fmpz_addmul_ui(L, ex, d);
        fmpz_mul_ui(ex, ex, l);
    }

    if (!fmpz_divisible_si(L, l))
        goto cleanup;

    /* u = x c^-j with c = g^(L/l) */
    fmpz_divexact_ui(L, L, l);
    fmpz_mul(L, L, j);
    fmpz_neg(L, L);
    fmpz_mod(L, L, le);
    _grp_pow(c0, c1, g0, g1, L, G);
    _grp_mul(u0, u1, x0, x1, c0, c1, G);
    ok = 1;

cleanup:
    if (ok)
    {
        /* verify */
        _grp_pow_ui(t0, t1, u0, u1, l, G);
        ok = fmpz_equal(t0, A0) && fmpz_equal(t1, A1);
    }

    fmpz_clear(M); fmpz_clear(m); fmpz_clear(k); fmpz_clear(j); fmpz_clear(le);
    fmpz_clear(x0); fmpz_clear(x1); fmpz_clear(t0); fmpz_clear(t1); fmpz_clear(b0);
    fmpz_clear(b1); fmpz_clear(g0); fmpz_clear(g1); fmpz_clear(c0); fmpz_clear(c1);
    fmpz_clear(L); fmpz_clear(li); fmpz_clear(ex);
    _fmpz_vec_clear(hp, 2 * l);
    return ok;
}

/*
    u^l = A in F_N(w) (A0, A1 reduced mod N), for l | N + 1, l odd.
    If g0 is not NULL, it generates the l-Sylow subgroup of the torus.
    Returns 0 if A is not an l-th power.
*/
int
ecpp_fq2_root(fmpz_t u0, fmpz_t u1, const fmpz_t A0, const fmpz_t A1, ulong l,
    const fmpz_t g0, const fmpz_t g1, const fmpz_t s, const fmpz_t N)
{
    ecpp_grp_struct T;
    fmpz_t n, ni, c, k, B0, B1, b0, b1, t0, t1;
    int ok = 0;

    fmpz_init(n); fmpz_init(ni); fmpz_init(c); fmpz_init(k); fmpz_init(B0);
    fmpz_init(B1); fmpz_init(b0); fmpz_init(b1); fmpz_init(t0); fmpz_init(t1);

    T.N = N;
    T.s = s;
    T.torus = 1;

    /* n = A0^2 - s A1^2 */
    fmpz_mul(n, A0, A0);
    fmpz_mul(t0, A1, A1);
    fmpz_submul(n, t0, s);
    fmpz_mod(n, n, N);
    if (!fmpz_invmod(ni, n, N))
        goto cleanup;

    /* c = n^(1/l mod N-1) */
    fmpz_sub_ui(t0, N, 1);
    fmpz_set_ui(k, l);
    if (!fmpz_invmod(k, k, t0))
        goto cleanup;
    fmpz_powm(c, n, k, N);

    /* B = conj(A)^2 / n */
    fmpz_neg(t1, A1);
    ecpp_fq2_mul(B0, B1, A0, t1, A0, t1, s, N);
    fmpz_mul(B0, B0, ni);
    fmpz_mod(B0, B0, N);
    fmpz_mul(B1, B1, ni);
    fmpz_mod(B1, B1, N);

    if (!ecpp_grp_root(b0, b1, B0, B1, l, g0, g1, &T))
        goto cleanup;

    /* u = A (beta / c)^((l - 1) / 2) */
    if (!fmpz_invmod(t0, c, N))
        goto cleanup;
    fmpz_mul(b0, b0, t0);
    fmpz_mod(b0, b0, N);
    fmpz_mul(b1, b1, t0);
    fmpz_mod(b1, b1, N);
    fmpz_set_ui(k, (l - 1) / 2);
    ecpp_fq2_pow(t0, t1, b0, b1, k, s, N);
    ecpp_fq2_mul(u0, u1, A0, A1, t0, t1, s, N);

    /* verify */
    fmpz_set_ui(k, l);
    ecpp_fq2_pow(t0, t1, u0, u1, k, s, N);
    ok = fmpz_equal(t0, A0) && fmpz_equal(t1, A1);

cleanup:
    fmpz_clear(n); fmpz_clear(ni); fmpz_clear(c); fmpz_clear(k); fmpz_clear(B0);
    fmpz_clear(B1); fmpz_clear(b0); fmpz_clear(b1); fmpz_clear(t0); fmpz_clear(t1);
    return ok;
}

/* a nonresidue mod N (small), 0 on failure */
int
ecpp_nonresidue(fmpz_t s, const fmpz_t N)
{
    ulong a;
    for (a = 2; a < 10000; a++)
    {
        int j;
        fmpz_set_ui(s, a);
        j = fmpz_jacobi(s, N);
        if (j == -1)
            return 1;
        if (j == 0)
            return 0;
    }
    return 0;
}

slong
ecpp_grp_valuation(const fmpz_t N, ulong l, int torus)
{
    fmpz_t t;
    slong v = 0;

    fmpz_init(t);
    if (torus)
        fmpz_add_ui(t, N, 1);
    else
        fmpz_sub_ui(t, N, 1);
    while (v <= ECPP_ROOT_MAX_VAL && fmpz_divisible_ui(t, l))
    {
        fmpz_divexact_ui(t, t, l);
        v++;
    }
    fmpz_clear(t);
    return v;
}
