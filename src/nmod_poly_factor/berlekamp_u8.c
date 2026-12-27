/*
    Copyright (C) 2026 Fredrik Johansson
    Copyright (C) 2026 Xuda Ye
    Copyright (C) 2026 Zhihan Zhang

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Berlekamp's algorithm over GF(p) for very small p (p <= 13), with the
    Berlekamp matrix stored one entry per byte.

    The rows x^(p i) mod f are built by shifting the previous row by p
    places and folding in the p top coefficients with tabulated multiples
    of x^(n + k) mod f (one reduction per row, as p + 1 summands below p
    fit in a byte for p <= 13).

    The left kernel of Q - I is obtained from an LU decomposition
    P (Q - I) = L U without transposing: y (Q - I) = 0 iff w = y P^T
    satisfies w L = 0, so with L = [L1; L2] (L1 square unit lower
    triangular) the kernel is spanned by the rows of [-L2 L1^(-1) | I] P.
    The LU follows nmod_mat_lu_recursive, with the Schur complement
    updates done by _nmod_mat_mul_u8 and the panels factored after
    transposition so that every elimination step is a long byte vector
    operation. Only L2 L1^(-1) (nullity x rank) is solved for.

    The factors are separated by gcds with g - a, a in GF(p), for random
    elements g of the Berlekamp subalgebra, until their number equals the
    nullity.
*/

#include <stdint.h>
#include <string.h>
#include <stdlib.h>
#include "flint.h"
#include "ulong_extras.h"
#include "nmod.h"
#include "nmod_vec.h"
#include "nmod_poly.h"
#include "nmod_mat.h"
#include "nmod_poly_factor.h"

#define U8_LU_BASE 64
#define U8_TRSM_BASE 32

typedef struct
{
    ulong p;
    nmod_t mod;
    uint8_t inv[16];
} u8ctx;

/* x < 16 p  ->  x mod p */
static inline uint8_t
_red16(uint8_t x, uint8_t p8, uint8_t p4, uint8_t p2, uint8_t p1)
{
    uint8_t y;
    y = x - p8; x = (y < x) ? y : x;
    y = x - p4; x = (y < x) ? y : x;
    y = x - p2; x = (y < x) ? y : x;
    y = x - p1; x = (y < x) ? y : x;
    return x;
}

/* dst += c * src mod p, entries canonical */
static void
_u8_addmul(uint8_t * dst, const uint8_t * src, slong len, uint8_t c, uint8_t p)
{
    slong j;
    const uint8_t p8 = 8 * p, p4 = 4 * p, p2 = 2 * p, p1 = p;
    if (c == 0)
        return;
    for (j = 0; j < len; j++)
        dst[j] = _red16(dst[j] + c * src[j], p8, p4, p2, p1);
}

/* dst -= src mod p */
static void
_u8_sub(uint8_t * dst, const uint8_t * src, slong len, uint8_t p)
{
    slong j;
    for (j = 0; j < len; j++)
    {
        uint8_t x = dst[j] + p - src[j];
        uint8_t y = x - p;
        dst[j] = (y < x) ? y : x;
    }
}

/* dst = c * dst mod p */
static void
_u8_scale(uint8_t * dst, slong len, uint8_t c, uint8_t p)
{
    slong j;
    const uint8_t p8 = 8 * p, p4 = 4 * p, p2 = 2 * p, p1 = p;
    for (j = 0; j < len; j++)
        dst[j] = _red16(c * dst[j], p8, p4, p2, p1);
}

/* C (m x n) -= A (m x k) * B (k x n) */
static void
_u8_submul(uint8_t * C, slong Cs, const uint8_t * A, slong As,
           const uint8_t * B, slong Bs, slong m, slong k, slong n, const u8ctx * ctx)
{
    uint8_t * T;
    slong i;

    if (m <= 0 || n <= 0 || k <= 0)
        return;

    T = flint_malloc(m * n);
    _nmod_mat_mul_u8(T, n, A, As, B, Bs, m, k, n, ctx->mod);
    for (i = 0; i < m; i++)
        _u8_sub(C + i * Cs, T + i * n, n, ctx->p);
    flint_free(T);
}

/* classical LU of the m x n window, as nmod_mat_lu_classical; the panel
   is transposed so that every elimination step is a long vector operation */
static slong
_u8_lu_classical(slong * P, uint8_t * A, slong s, slong m, slong n, const u8ctx * ctx)
{
    slong i, c, rank = 0, row = 0, col = 0;
    const uint8_t p = ctx->p;
    uint8_t * C, * e;

    for (i = 0; i < m; i++)
        P[i] = i;

    if (m <= 0 || n <= 0)
        return 0;

    C = flint_malloc(n * m + m);
    e = C + n * m;
    for (i = 0; i < m; i++)
        for (c = 0; c < n; c++)
            C[c * m + i] = A[i * s + c];

    while (row < m && col < n)
    {
        uint8_t * cc = C + col * m;
        uint8_t d;

        if (cc[row] == 0)
        {
            for (i = row + 1; i < m; i++)
                if (cc[i] != 0)
                    break;
            if (i == m)
            {
                col++;
                continue;
            }
            for (c = 0; c < n; c++)
            {
                uint8_t x = C[c * m + row];
                C[c * m + row] = C[c * m + i];
                C[c * m + i] = x;
            }
            {
                slong t = P[row]; P[row] = P[i]; P[i] = t;
            }
        }

        rank++;
        d = ctx->inv[cc[row]];

        /* multipliers e_i = a_i,col / pivot for the rows below */
        memcpy(e + row + 1, cc + row + 1, m - row - 1);
        _u8_scale(e + row + 1, m - row - 1, d, p);

        for (c = col + 1; c < n; c++)
        {
            uint8_t u = C[c * m + row];
            if (u != 0)
                _u8_addmul(C + c * m + row + 1, e + row + 1, m - row - 1, p - u, p);
        }

        memset(cc + row + 1, 0, m - row - 1);
        memcpy(C + (rank - 1) * m + row + 1, e + row + 1, m - row - 1);

        row++;
        col++;
    }

    for (i = 0; i < m; i++)
        for (c = 0; c < n; c++)
            A[i * s + c] = C[c * m + i];

    flint_free(C);
    return rank;
}

/* permute rows [off, off + num) of the column window [c0, c0 + nc) by P;
   only the rows that move are copied */
static void
_u8_apply_perm(slong * AP, uint8_t * A, slong s, const slong * P,
               slong num, slong off, slong nc, slong c0)
{
    uint8_t * T;
    slong * Q, * mv;
    slong i, k, nmv = 0;

    if (num == 0)
        return;

    mv = flint_malloc(num * sizeof(slong));
    for (i = 0; i < num; i++)
        if (P[i] != i)
            mv[nmv++] = i;

    if (nmv == 0)
    {
        flint_free(mv);
        return;
    }

    if (nc > 0)
    {
        T = flint_malloc(nmv * nc);
        for (k = 0; k < nmv; k++)
            memcpy(T + k * nc, A + (P[mv[k]] + off) * s + c0, nc);
        for (k = 0; k < nmv; k++)
            memcpy(A + (mv[k] + off) * s + c0, T + k * nc, nc);
        flint_free(T);
    }

    Q = flint_malloc(nmv * sizeof(slong));
    for (k = 0; k < nmv; k++)
        Q[k] = AP[P[mv[k]] + off];
    for (k = 0; k < nmv; k++)
        AP[mv[k] + off] = Q[k];
    flint_free(Q);
    flint_free(mv);
}

/* B (r x c) <- L^{-1} B, L unit lower triangular r x r */
static void
_u8_solve_tril_unit(const uint8_t * L, slong Ls, uint8_t * B, slong Bs,
                    slong r, slong c, const u8ctx * ctx)
{
    if (r <= U8_TRSM_BASE)
    {
        slong i, j;
        for (i = 1; i < r; i++)
            for (j = 0; j < i; j++)
            {
                uint8_t l = L[i * Ls + j];
                if (l != 0)
                    _u8_addmul(B + i * Bs, B + j * Bs, c, ctx->p - l, ctx->p);
            }
    }
    else
    {
        slong r1 = r / 2;
        _u8_solve_tril_unit(L, Ls, B, Bs, r1, c, ctx);
        _u8_submul(B + r1 * Bs, Bs, L + r1 * Ls, Ls, B, Bs, r - r1, r1, c, ctx);
        _u8_solve_tril_unit(L + r1 * Ls + r1, Ls, B + r1 * Bs, Bs, r - r1, c, ctx);
    }
}

/* LU of the m x n window, as nmod_mat_lu_recursive (rank_check = 0) */
static slong
_u8_lu(slong * P, uint8_t * A, slong s, slong m, slong n, const u8ctx * ctx)
{
    slong i, j, r1, r2, n1;
    slong * P1;

    if (m <= 1 || n <= U8_LU_BASE)
        return _u8_lu_classical(P, A, s, m, n, ctx);

    n1 = n / 2;
    for (i = 0; i < m; i++)
        P[i] = i;

    P1 = flint_malloc(m * sizeof(slong));
    r1 = _u8_lu(P1, A, s, m, n1, ctx);

    if (r1 != 0)
        _u8_apply_perm(P, A, s, P1, m, 0, n - n1, n1);

    /* A01 = L00^{-1} A01, A11 -= A10 A01 */
    if (r1 != 0)
    {
        _u8_solve_tril_unit(A, s, A + n1, s, r1, n - n1, ctx);
        _u8_submul(A + r1 * s + n1, s, A + r1 * s, s, A + n1, s,
                   m - r1, r1, n - n1, ctx);
    }

    r2 = _u8_lu(P1, A + r1 * s + n1, s, m - r1, n - n1, ctx);

    _u8_apply_perm(P, A, s, P1, m - r1, r1, n1, 0);

    /* compress L */
    if (r1 != n1)
    {
        for (i = 0; i < m - r1; i++)
        {
            uint8_t * row = A + (r1 + i) * s;
            for (j = 0; j < FLINT_MIN(i, r2); j++)
            {
                row[r1 + j] = row[n1 + j];
                row[n1 + j] = 0;
            }
        }
    }

    flint_free(P1);
    return r1 + r2;
}

/* rows x^(p i) mod f, i = 0..n-1; f monic of degree n */
/* rows x^(p i) mod f for i = i0, ..., i0 + cnt - 1 (row i at Q + (i - i0) s),
   where p (i0 - 1) < n so that x^(p (i0 - 1)) needs no reduction */
static void
_u8_berlekamp_rows(uint8_t * Q, slong s, const nmod_poly_t f, const u8ctx * ctx,
                   slong i0, slong cnt)
{
    const slong n = f->length - 1;
    const slong p = ctx->p;
    const uint8_t pp = p;
    const uint8_t p8 = 8 * p, p4 = 4 * p, p2 = 2 * p, p1 = p;
    uint8_t * R, * T, * cur, * start;
    slong i, j, k, c;

    if (n < 1 || cnt < 1)
        return;

    /* R_k = x^(n + k) mod f, k < p; T[k][c] = c R_k */
    R = flint_malloc(p * n);
    T = flint_malloc(p * p * n);
    for (j = 0; j < n; j++)
        R[j] = (f->coeffs[j] == 0) ? 0 : p - f->coeffs[j];
    for (k = 1; k < p; k++)
    {
        uint8_t * a = R + (k - 1) * n, * b = R + k * n;
        uint8_t top = a[n - 1];
        b[0] = 0;
        for (j = 1; j < n; j++)
            b[j] = a[j - 1];
        _u8_addmul(b, R, n, top, pp);
    }
    for (k = 0; k < p; k++)
        for (c = 0; c < p; c++)
            for (j = 0; j < n; j++)
                T[(k * p + c) * n + j] = (c * R[k * n + j]) % p;

    start = flint_calloc(n, 1);
    start[p * (i0 - 1)] = 1;

    for (i = 0; i < cnt; i++)
    {
        const uint8_t * prev = (i == 0) ? start : Q + (i - 1) * s;
        cur = Q + i * s;

        /* x^p prev: shift by p, fold the top p coefficients */
        if (p < n)
        {
            memset(cur, 0, p);
            memcpy(cur + p, prev, n - p);
            for (k = 0; k < p; k++)
            {
                const uint8_t * t = T + (k * p + prev[n - p + k]) * n;
                for (j = 0; j < n; j++)
                    cur[j] += t[j];
            }
        }
        else
        {
            /* p >= n: fold every coefficient of prev */
            memset(cur, 0, n);
            for (k = 0; k < n; k++)
            {
                /* prev[k] x^(k + p) = prev[k] x^(n + (k + p - n)) */
                slong e = k + p - n;
                if (e < 0)
                    cur[k + p] += prev[k];
                else
                {
                    /* x^(n + e) mod f for e < p: build by repeated shifts
                       when p >= n (rare, tiny degrees) */
                    nmod_poly_t xe, r;
                    nmod_poly_init_mod(xe, ctx->mod);
                    nmod_poly_init_mod(r, ctx->mod);
                    nmod_poly_set_coeff_ui(xe, n + e, 1);
                    nmod_poly_rem(r, xe, f);
                    for (j = 0; j < r->length; j++)
                        cur[j] = _red16(cur[j] + ((prev[k] * r->coeffs[j]) % p), p8, p4, p2, p1);
                    nmod_poly_clear(xe);
                    nmod_poly_clear(r);
                }
            }
        }
        for (j = 0; j < n; j++)
            cur[j] = _red16(cur[j], p8, p4, p2, p1);
    }

    flint_free(R);
    flint_free(T);
    flint_free(start);
}

/*
    Reduce a row modulo the span of the rows x^(pj) - x^j (1 <= j <= low):
    sum the coordinates along each chain j, pj, p^2 j, ... into its smallest
    element, then keep the chain representatives 0 and k (p not dividing k).
    The chain sums go level by level (the targets of one level are read by
    the next only), so each level is a plain strided loop.
*/
static inline void
_u8_compress_row_const(uint8_t * restrict y, uint8_t * restrict tmp, slong n,
                       slong low, const slong p, const slong * reps)
{
    slong hi = low, lo, k, w, nc = n - low;

    while (hi >= 1)
    {
        lo = hi / p;
        for (k = lo + 1; k <= hi; k++)
        {
            uint8_t x = y[k] + y[p * k];
            y[k] = (x >= p) ? x - p : x;
        }
        hi = lo;
    }

    if (p == 2)
    {
        tmp[0] = y[0];
        for (w = 1; w < nc; w++)
            tmp[w] = y[2 * w - 1];
    }
    else
    {
        for (w = 0; w < nc; w++)
            tmp[w] = y[reps[w]];
    }
    memcpy(y, tmp, nc);
}

/* X (r x k) <- X L^{-1}, L unit lower triangular k x k */
static void
_u8_solve_right_tril_unit(uint8_t * X, slong Xs, const uint8_t * L, slong Ls,
                          slong r, slong k, const u8ctx * ctx)
{
    if (k <= U8_TRSM_BASE)
    {
        /* work on the transpose: rows of length r */
        uint8_t * T = flint_malloc(k * r + 1);
        slong i, j, t;
        for (i = 0; i < r; i++)
            for (j = 0; j < k; j++)
                T[j * r + i] = X[i * Xs + j];
        for (j = k - 1; j >= 0; j--)
            for (t = j + 1; t < k; t++)
            {
                uint8_t l = L[t * Ls + j];
                if (l != 0)
                    _u8_addmul(T + j * r, T + t * r, r, ctx->p - l, ctx->p);
            }
        for (i = 0; i < r; i++)
            for (j = 0; j < k; j++)
                X[i * Xs + j] = T[j * r + i];
        flint_free(T);
    }
    else
    {
        slong h = k / 2;
        /* [X1 X2] [A 0; C D] = [B1 B2] */
        _u8_solve_right_tril_unit(X + h, Xs, L + h * Ls + h, Ls, r, k - h, ctx);
        _u8_submul(X, Xs, X + h, Xs, L + h * Ls, Ls, r, k - h, h, ctx);
        _u8_solve_right_tril_unit(X, Xs, L, Ls, r, h, ctx);
    }
}

/*
    Left kernel of the n x nc byte matrix A (destroyed): with P A = L U,
    y A = 0 iff w = y P^T satisfies w L = 0, i.e. w = [-L2 L1^{-1} | I].
    Returns the nullity r and r x n rows in *Kout.
*/
static slong
_u8_left_kernel(uint8_t ** Kout, uint8_t * A, slong s, slong n, slong nc,
                const u8ctx * ctx)
{
    slong * P;
    slong rk, r, i, j;
    uint8_t * X, * K;

    P = flint_malloc(n * sizeof(slong));
    rk = _u8_lu(P, A, s, n, nc, ctx);
    r = n - rk;

    /* X = L2 (rows rk..n-1, columns 0..rk-1) */
    X = flint_malloc(r * rk + 1);
    for (i = 0; i < r; i++)
        memcpy(X + i * rk, A + (rk + i) * s, rk);

    if (r > 0 && rk > 0)
        _u8_solve_right_tril_unit(X, rk, A, s, r, rk, ctx);

    K = flint_calloc(r * n + 1, 1);
    for (i = 0; i < r; i++)
    {
        uint8_t * y = K + i * n;
        for (j = 0; j < rk; j++)
        {
            uint8_t x = X[i * rk + j];
            y[P[j]] = (x == 0) ? 0 : ctx->p - x;
        }
        y[P[rk + i]] = 1;
    }

    flint_free(P);
    flint_free(X);
    *Kout = K;
    return r;
}

/*
    Compression (as in the Prism implementation of Ye and Zhang):
    g = sum v_i x^i satisfies g^p = g mod f. For 1 <= j <= low = (n - 1)/p
    the row of Q - I is x^(pj) - x^j, without reduction, and these rows are
    independent. Modulo their span (which identifies the coordinates along
    each chain j, pj, p^2 j, ...) only the rows i > low remain: an m x c
    system with m = n - 1 - low, c = n - low. A kernel vector w of that
    system gives g_high = sum w_i x^(low + 1 + i), and the low coefficients
    follow by back substitution along the chains from u = g_high^p - g_high.
    The constants (row 0) add one dimension, so the number of irreducible
    factors of f is one more than the nullity of the compressed system.

    Sets up ctx, allocates and fills the compressed m x c system with row
    stride *s_out; f is monic squarefree of degree n >= 2.
*/
static uint8_t *
_u8_compressed_system(slong * s_out, slong * low_out, slong * m_out,
                      slong * nc_out, u8ctx * ctx, const nmod_poly_t f)
{
    const slong n = f->length - 1;
    uint8_t * Q;
    slong i, s, low, m, nc;

    ctx->p = f->mod.n;
    ctx->mod = f->mod;
    ctx->inv[0] = 0;
    for (i = 1; i < (slong) ctx->p; i++)
        ctx->inv[i] = n_invmod(i, ctx->p);

    /* row stride: avoid large powers of two (cache aliasing) */
    s = ((n + 63) / 64) * 64;
    if (s % 512 == 0)
        s += 64;

    low = (n - 1) / (slong) ctx->p;
    m = n - 1 - low;
    nc = n - low;

    Q = flint_malloc(m * s + 1);
    _u8_berlekamp_rows(Q, s, f, ctx, low + 1, m);

    {
        uint8_t * tmp = flint_malloc(n);
        slong * reps = flint_malloc(nc * sizeof(slong));
        slong k, w = 0;

        for (k = 0; k < n; k++)
            if (k == 0 || k % ctx->p != 0)
                reps[w++] = k;

        for (i = 0; i < m; i++)
        {
            uint8_t * y = Q + i * s;
            y[low + 1 + i] = (y[low + 1 + i] == 0) ? (uint8_t) (ctx->p - 1) : (uint8_t) (y[low + 1 + i] - 1);
            if (ctx->p == 2)
                _u8_compress_row_const(y, tmp, n, low, 2, reps);
            else if (ctx->p == 3)
                _u8_compress_row_const(y, tmp, n, low, 3, reps);
            else
                _u8_compress_row_const(y, tmp, n, low, ctx->p, reps);
        }

        flint_free(tmp);
        flint_free(reps);
    }

    *s_out = s;
    *low_out = low;
    *m_out = m;
    *nc_out = nc;
    return Q;
}

/* f monic squarefree of degree >= 2: append its irreducible factors */
static slong
_berlekamp_u8_matrix(nmod_poly_factor_t res, const nmod_poly_t f,
                     flint_rand_t state)
{
    const slong n = f->length - 1;
    u8ctx ctx;
    uint8_t * Q, * K, * T;
    slong i, j, r, s, num, low, m, nc, nk;
    nmod_poly_struct * fac;
    nmod_poly_t * basis;

    Q = _u8_compressed_system(&s, &low, &m, &nc, &ctx, f);

    nk = _u8_left_kernel(&K, Q, s, m, nc, &ctx);
    r = nk + 1;

    if (r == 1)
    {
        nmod_poly_factor_insert(res, f, 1);
        flint_free(K);
        flint_free(Q);
        return 1;
    }

    /* g_high^p mod f for every kernel vector: K times the rows again */
    _u8_berlekamp_rows(Q, s, f, &ctx, low + 1, m);
    T = flint_malloc(nk * n + 1);
    _nmod_mat_mul_u8(T, n, K, m, Q, s, nk, m, n, ctx.mod);
    flint_free(Q);

    basis = flint_malloc(nk * sizeof(nmod_poly_t));
    num = 0;
    {
        uint8_t * g = flint_malloc(n);
        uint8_t * t = flint_malloc(n);
        const uint8_t p = ctx.p;

        for (i = 0; i < nk; i++)
        {
            slong k;

            memset(g, 0, n);
            memcpy(g + low + 1, K + i * m, m);

            /* t = -(g_high^p - g_high) */
            for (k = 0; k < n; k++)
            {
                uint8_t x = T[i * n + k] + p - g[k];
                x = (x >= p) ? x - p : x;
                t[k] = (x == 0) ? 0 : p - x;
            }

            /* sum_{j <= low} v_j (x^(pj) - x^j) = t, from the top of each
               chain: v_(k/p) = t_k + [k <= low] v_k */
            for (k = n - 1; k >= (slong) p; k--)
            {
                if (k % p == 0)
                {
                    uint8_t x = t[k] + ((k <= low) ? g[k] : 0);
                    g[k / p] = (x >= p) ? x - p : x;
                }
            }

            for (j = n - 1; j >= 0; j--)
                if (g[j] != 0)
                    break;
            if (j <= 0)
                continue;

            nmod_poly_init_mod(basis[num], f->mod);
            nmod_poly_fit_length(basis[num], j + 1);
            for (k = 0; k <= j; k++)
                basis[num]->coeffs[k] = g[k];
            _nmod_poly_set_length(basis[num], j + 1);
            num++;
        }

        flint_free(g);
        flint_free(t);
    }
    flint_free(K);
    flint_free(T);

    /* split by random elements of the Berlekamp subalgebra */
    {
        slong nfac = 1, nnew, cap = n + 1, rounds = 0;
        nmod_poly_struct * nf;
        nmod_poly_t g, gm, d, q, rem, t;

        fac = flint_malloc(cap * sizeof(nmod_poly_struct));
        nf = flint_malloc(cap * sizeof(nmod_poly_struct));
        nmod_poly_init_mod(fac + 0, f->mod);
        nmod_poly_set(fac + 0, f);
        nmod_poly_init_mod(g, f->mod);
        nmod_poly_init_mod(gm, f->mod);
        nmod_poly_init_mod(d, f->mod);
        nmod_poly_init_mod(q, f->mod);
        nmod_poly_init_mod(rem, f->mod);
        nmod_poly_init_mod(t, f->mod);

        /* a random element separates two given factors with probability
           1 - 1/p, so a few dozen rounds always suffice; the cap only
           guards against an inconsistent kernel */
        while (nfac < r && rounds++ < 64 + 4 * (slong) FLINT_BIT_COUNT(r))
        {
            nmod_poly_zero(g);
            for (i = 0; i < num; i++)
            {
                ulong c = n_randint(state, ctx.p);
                if (c != 0)
                {
                    nmod_poly_scalar_mul_nmod(t, basis[i], c);
                    nmod_poly_add(g, g, t);
                }
            }

            nnew = 0;
            for (i = 0; i < nfac; i++)
            {
                ulong a;
                if (fac[i].length <= 2 || nfac - i + nnew >= r)
                {
                    /* linear, or every remaining factor is irreducible */
                    nf[nnew++] = fac[i];
                    continue;
                }
                nmod_poly_rem(gm, g, fac + i);
                nmod_poly_swap(rem, fac + i);
                nmod_poly_clear(fac + i);
                for (a = 0; a + 1 < ctx.p && rem->length > 1; a++)
                {
                    nmod_poly_sub_ui(q, gm, a);
                    nmod_poly_gcd(d, rem, q);
                    if (d->length <= 1)
                        continue;
                    if (d->length == rem->length)
                        break;
                    nmod_poly_init_mod(nf + nnew, f->mod);
                    nmod_poly_swap(nf + nnew, d);
                    nnew++;
                    nmod_poly_div(q, rem, nf + nnew - 1);
                    nmod_poly_swap(rem, q);
                    nmod_poly_rem(gm, gm, rem);
                }
                if (rem->length > 1)
                {
                    nmod_poly_init_mod(nf + nnew, f->mod);
                    nmod_poly_swap(nf + nnew, rem);
                    nnew++;
                }
            }
            {
                nmod_poly_struct * tmp = fac; fac = nf; nf = tmp;
            }
            nfac = nnew;
        }

        nmod_poly_clear(g); nmod_poly_clear(gm); nmod_poly_clear(d);
        nmod_poly_clear(q); nmod_poly_clear(rem); nmod_poly_clear(t);

        if (nfac == r)
        {
            for (i = 0; i < nfac; i++)
            {
                nmod_poly_make_monic(fac + i, fac + i);
                nmod_poly_factor_insert(res, fac + i, 1);
            }
        }
        else
        {
            /* not reached in practice: fall back to DDF and EDF */
            nmod_poly_factor_t D, E;
            slong * dd = flint_malloc((n + 1) * sizeof(slong));
            nmod_poly_factor_init(D);
            nmod_poly_factor_distinct_deg(D, f, &dd);
            r = 0;
            for (i = 0; i < D->num; i++)
            {
                nmod_poly_factor_init(E);
                nmod_poly_factor_equal_deg(E, D->p + i, dd[i]);
                nmod_poly_factor_concat(res, E);
                r += E->num;
                nmod_poly_factor_clear(E);
            }
            nmod_poly_factor_clear(D);
            flint_free(dd);
        }
        for (i = 0; i < nfac; i++)
            nmod_poly_clear(fac + i);
        flint_free(nf);
        flint_free(fac);
    }

    for (i = 0; i < num; i++)
        nmod_poly_clear(basis[i]);
    flint_free(basis);
    return r;
}

/* factors of degree <= 2, and of degree <= this if many small factors
   have been found, are separated by gcds with x^(p^d) - x first (the DDF
   of an input with many small factors stops early, whereas the random
   splitting below would need many gcds) */
#define BERLEKAMP_U8_PEEL 8

static void
_emit(nmod_poly_factor_t res, slong ** degs, slong * alloc,
      const nmod_poly_t g, slong d)
{
    if (res->num >= *alloc)
    {
        *alloc = FLINT_MAX(2 * (*alloc), res->num + 1);
        *degs = flint_realloc(*degs, *alloc * sizeof(slong));
    }
    (*degs)[res->num] = d;
    nmod_poly_factor_insert(res, g, 1);
}

slong
_nmod_poly_factor_berlekamp_u8_ddf(nmod_poly_factor_t res, slong ** degs,
                       const nmod_poly_t f, flint_rand_t state)
{
    nmod_poly_t g, h, x, t, finv, rem;
    slong d, n = f->length - 1, alloc, num = 0;
    const ulong p = f->mod.n;
    int changed = 1;

    if (p > NMOD_POLY_FACTOR_BERLEKAMP_U8_MAX_P || n < 1)
        return 0;

    res->num = 0;
    alloc = n + 1;
    *degs = flint_realloc(*degs, alloc * sizeof(slong));

    nmod_poly_init_mod(g, f->mod);
    nmod_poly_init_mod(h, f->mod);
    nmod_poly_init_mod(x, f->mod);
    nmod_poly_init_mod(t, f->mod);
    nmod_poly_init_mod(finv, f->mod);
    nmod_poly_init_mod(rem, f->mod);
    nmod_poly_set(rem, f);
    nmod_poly_set_coeff_ui(x, 1, 1);

    /* small degrees: gcd(rem, x^(p^d) - x) */
    for (d = 1; d <= BERLEKAMP_U8_PEEL; d++)
    {
        slong m = rem->length - 1;

        if (m < 2 * d || (d > 2 && num < 4))
            break;

        if (changed)
        {
            nmod_poly_reverse(finv, rem, rem->length);
            nmod_poly_inv_series(finv, finv, rem->length);
            changed = 0;
        }

        if (d == 1)
            nmod_poly_powmod_x_ui_preinv(h, p, rem, finv);
        else
            nmod_poly_powmod_ui_binexp_preinv(h, h, p, rem, finv);

        nmod_poly_sub(t, h, x);
        nmod_poly_gcd(g, rem, t);

        if (g->length > 1)
        {
            _emit(res, degs, &alloc, g, d);
            num += (g->length - 1) / d;
            nmod_poly_div(rem, rem, g);
            nmod_poly_rem(h, h, rem);
            changed = 1;
        }
    }

    if (rem->length > 1)
    {
        slong m = rem->length - 1;

        if (m < 2 * d)
        {
            /* no factor of degree < d left: irreducible */
            _emit(res, degs, &alloc, rem, m);
            num++;
        }
        else if (_nmod_poly_factor_berlekamp_u8_is_fast(p, m))
        {
            nmod_poly_factor_t F;
            slong i;
            nmod_poly_factor_init(F);
            _berlekamp_u8_matrix(F, rem, state);
            for (i = 0; i < F->num; i++)
                _emit(res, degs, &alloc, F->p + i, F->p[i].length - 1);
            num += F->num;
            nmod_poly_factor_clear(F);
        }
        else
        {
            nmod_poly_factor_t F;
            slong i, * dd;
            nmod_poly_factor_init(F);
            dd = flint_malloc((m + 1) * sizeof(slong));
            nmod_poly_factor_distinct_deg(F, rem, &dd);
            for (i = 0; i < F->num; i++)
            {
                _emit(res, degs, &alloc, F->p + i, dd[i]);
                num += (F->p[i].length - 1) / dd[i];
            }
            flint_free(dd);
            nmod_poly_factor_clear(F);
        }
    }

    nmod_poly_clear(g); nmod_poly_clear(h); nmod_poly_clear(x);
    nmod_poly_clear(t); nmod_poly_clear(finv); nmod_poly_clear(rem);
    return num;
}

slong
_nmod_poly_factor_berlekamp_u8(nmod_poly_factor_t res, const nmod_poly_t f,
                               flint_rand_t state)
{
    nmod_poly_factor_t D;
    slong * degs = NULL;
    slong i, num;

    if (f->mod.n > NMOD_POLY_FACTOR_BERLEKAMP_U8_MAX_P || f->length < 2)
        return 0;

    nmod_poly_factor_init(D);
    num = _nmod_poly_factor_berlekamp_u8_ddf(D, &degs, f, state);

    for (i = 0; i < D->num; i++)
    {
        if (D->p[i].length - 1 == degs[i])
            nmod_poly_factor_insert(res, D->p + i, 1);
        else
        {
            nmod_poly_factor_t E;
            nmod_poly_factor_init(E);
            nmod_poly_factor_equal_deg(E, D->p + i, degs[i]);
            nmod_poly_factor_concat(res, E);
            nmod_poly_factor_clear(E);
        }
    }

    flint_free(degs);
    nmod_poly_factor_clear(D);
    return num;
}

int
_nmod_poly_is_irreducible_berlekamp_u8(const nmod_poly_t f)
{
    nmod_poly_t v;
    u8ctx ctx;
    uint8_t * Q;
    slong * P;
    slong s, low, m, nc, rank;
    int res;

    if (f->length <= 2)
        return 1;

    if (f->mod.n > NMOD_POLY_FACTOR_BERLEKAMP_U8_MAX_P)
        flint_throw(FLINT_ERROR, "_nmod_poly_is_irreducible_berlekamp_u8: p too large\n");

    nmod_poly_init_mod(v, f->mod);
    nmod_poly_make_monic(v, f);

    Q = _u8_compressed_system(&s, &low, &m, &nc, &ctx, v);
    P = flint_malloc(m * sizeof(slong));
    rank = _u8_lu(P, Q, s, m, nc, &ctx);

    /* the number of irreducible factors is 1 + (m - rank) */
    res = (rank == m);

    flint_free(P);
    flint_free(Q);
    nmod_poly_clear(v);
    return res;
}
