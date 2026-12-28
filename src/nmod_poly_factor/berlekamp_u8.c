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
    Berlekamp's algorithm over GF(p) for small p (p <= 127), with the
    Berlekamp matrix stored one entry per byte.

    The rows x^(p i) mod f are built by shifting the previous row by p
    places and folding in the p top coefficients with tabulated multiples
    of x^(n + k) mod f. For p <= 13, p + 1 summands below p fit in a byte
    and one reduction per row suffices; for 13 < p <= 127 the products
    c b mod p come from two tables indexed by the nibbles of b (pshufb on
    x86) and every addition is reduced.

    The left kernel of Q - I is obtained from an LU decomposition
    P (Q - I) = L U without transposing: y (Q - I) = 0 iff w = y P^T
    satisfies w L = 0, so with L = [L1; L2] (L1 square unit lower
    triangular) the kernel is spanned by the rows of [-L2 L1^(-1) | I] P.
    The LU follows nmod_mat_lu_recursive, with the Schur complement
    updates done by _nmod_mat_mul_u8 and the panels factored after
    transposition so that every elimination step is a long byte vector
    operation. Only L2 L1^(-1) (nullity x rank) is solved for.

    The factors are separated, for random elements g of the Berlekamp
    subalgebra, by gcds with g - a, a in GF(p) (p <= 13), or by
    gcd(g^((p-1)/2) - 1) with a random constant added to g (p > 13), until
    their number equals the nullity.

    The distinct-degree factorisation (_nmod_poly_factor_berlekamp_u8_ddf)
    first separates the factors of small degree with the byte DDF below,
    which applies the Frobenius map by the same row matrix.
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
    int wide;               /* 13 < p <= 127: table arithmetic */
    uint8_t inv[128];
    uint8_t lo[128][32];    /* wide: lo[c][k] = c k mod p (k < 16), twice */
    uint8_t hi[128][32];    /* wide: hi[c][k] = 16 c k mod p */
} u8ctx;

#define U8_WIDE_MAX_P NMOD_POLY_FACTOR_BERLEKAMP_U8_WIDE_MAX_P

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

#if defined(__AVX2__)
#include <immintrin.h>
#endif

/* c b mod p for 13 < p <= 127 by two nibble tables */
static inline uint8_t
_u8w_mul(const u8ctx * ctx, uint8_t c, uint8_t b)
{
    uint8_t x = ctx->lo[c][b & 15] + ctx->hi[c][b >> 4];
    return (x >= ctx->p) ? x - ctx->p : x;
}

/* dst = dst + c src (add = 1) or dst = c dst (add = 0), mod p, wide */
static void
_u8w_op(uint8_t * dst, const uint8_t * src, slong len, uint8_t c, const u8ctx * ctx, int add)
{
    slong j = 0;
    const uint8_t p = ctx->p;
#if defined(__AVX2__)
    {
        __m256i L = _mm256_loadu_si256((const __m256i *) ctx->lo[c]);
        __m256i H = _mm256_loadu_si256((const __m256i *) ctx->hi[c]);
        __m256i P = _mm256_set1_epi8(p);
        __m256i F = _mm256_set1_epi8(15);
        for ( ; j + 32 <= len; j += 32)
        {
            __m256i B = _mm256_loadu_si256((const __m256i *) ((add ? src : dst) + j));
            __m256i Bl = _mm256_and_si256(B, F);
            __m256i Bh = _mm256_and_si256(_mm256_srli_epi16(B, 4), F);
            __m256i X = _mm256_add_epi8(_mm256_shuffle_epi8(L, Bl), _mm256_shuffle_epi8(H, Bh));
            X = _mm256_min_epu8(X, _mm256_sub_epi8(X, P));
            if (add)
            {
                X = _mm256_add_epi8(X, _mm256_loadu_si256((const __m256i *) (dst + j)));
                X = _mm256_min_epu8(X, _mm256_sub_epi8(X, P));
            }
            _mm256_storeu_si256((__m256i *) (dst + j), X);
        }
    }
#endif
    for ( ; j < len; j++)
    {
        uint8_t x = _u8w_mul(ctx, c, add ? src[j] : dst[j]);
        if (add)
        {
            x += dst[j];
            x = (x >= p) ? x - p : x;
        }
        dst[j] = x;
    }
}

/* dst += sum_{t < nt} c[t] src[t] mod p, wide, nt <= 4 (one pass over dst) */
static void
_u8w_addmul_multi(uint8_t * dst, const uint8_t * const * src, const uint8_t * c,
                  slong nt, slong len, const u8ctx * ctx)
{
    slong j = 0, t;
    const uint8_t p = ctx->p;
#if defined(__AVX2__)
    {
        __m256i L[4], H[4];
        __m256i P = _mm256_set1_epi8(p);
        __m256i F = _mm256_set1_epi8(15);
        for (t = 0; t < nt; t++)
        {
            L[t] = _mm256_loadu_si256((const __m256i *) ctx->lo[c[t]]);
            H[t] = _mm256_loadu_si256((const __m256i *) ctx->hi[c[t]]);
        }
        for ( ; j + 32 <= len; j += 32)
        {
            __m256i X = _mm256_loadu_si256((const __m256i *) (dst + j));
            for (t = 0; t < nt; t++)
            {
                __m256i B = _mm256_loadu_si256((const __m256i *) (src[t] + j));
                __m256i Bl = _mm256_and_si256(B, F);
                __m256i Bh = _mm256_and_si256(_mm256_srli_epi16(B, 4), F);
                __m256i Y = _mm256_add_epi8(_mm256_shuffle_epi8(L[t], Bl), _mm256_shuffle_epi8(H[t], Bh));
                Y = _mm256_min_epu8(Y, _mm256_sub_epi8(Y, P));
                X = _mm256_add_epi8(X, Y);
                X = _mm256_min_epu8(X, _mm256_sub_epi8(X, P));
            }
            _mm256_storeu_si256((__m256i *) (dst + j), X);
        }
    }
#endif
    for ( ; j < len; j++)
    {
        uint8_t x = dst[j];
        for (t = 0; t < nt; t++)
        {
            x += _u8w_mul(ctx, c[t], src[t][j]);
            x = (x >= p) ? x - p : x;
        }
        dst[j] = x;
    }
}

/* dst += c * src mod p, entries canonical */
static void
_u8_addmul(uint8_t * dst, const uint8_t * src, slong len, uint8_t c, const u8ctx * ctx)
{
    slong j;
    const uint8_t p = ctx->p;
    const uint8_t p8 = 8 * p, p4 = 4 * p, p2 = 2 * p, p1 = p;
    if (c == 0)
        return;
    if (ctx->wide)
    {
        _u8w_op(dst, src, len, c, ctx, 1);
        return;
    }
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
_u8_scale(uint8_t * dst, slong len, uint8_t c, const u8ctx * ctx)
{
    slong j;
    const uint8_t p = ctx->p;
    const uint8_t p8 = 8 * p, p4 = 4 * p, p2 = 2 * p, p1 = p;
    if (ctx->wide)
    {
        _u8w_op(dst, NULL, len, c, ctx, 0);
        return;
    }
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
        _u8_scale(e + row + 1, m - row - 1, d, ctx);

        for (c = col + 1; c < n; c++)
        {
            uint8_t u = C[c * m + row];
            if (u != 0)
                _u8_addmul(C + c * m + row + 1, e + row + 1, m - row - 1, p - u, ctx);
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
                    _u8_addmul(B + i * Bs, B + j * Bs, c, ctx->p - l, ctx);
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

/*
    Rank of the m x n window by row reduction (destroys A). Each pivot row
    is normalised and its multiples 0, u, 2u, ..., (p - 1) u are tabulated,
    so that eliminating below the pivot costs one byte addition and one
    conditional subtraction per entry (no multiplications). For small
    matrices this beats the recursive LU, whose base case multiplies and
    reduces each entry.
*/
/* y += t mod p on len bytes, entries canonical (vectorises: the unsigned
   minimum of x and x - p) */
static void
_u8_add_mod(uint8_t * restrict y, const uint8_t * restrict t, slong len, uint8_t p)
{
    slong j;
    for (j = 0; j < len; j++)
    {
        uint8_t x = y[j] + t[j];
        uint8_t z = x - p;
        y[j] = (z < x) ? z : x;
    }
}

static void
_u8_add_mod3(uint8_t * restrict r, const uint8_t * restrict a, const uint8_t * restrict b, slong len, uint8_t p)
{
    slong j;
    for (j = 0; j < len; j++)
    {
        uint8_t x = a[j] + b[j];
        uint8_t z = x - p;
        r[j] = (z < x) ? z : x;
    }
}

static slong
_u8_rank_rows(uint8_t * A, slong s, slong m, slong n, const u8ctx * ctx)
{
    const uint8_t p = ctx->p;
    slong rank = 0, col, i, j, k, w;
    uint8_t * tab, * tmp;
    uint8_t mt[256];

    if (m <= 0 || n <= 0)
        return 0;

    /* full 32-byte vectors: work on the column window [col & ~31, w) with
       w = n rounded up to 32 (<= s); entries left of col vanish in all
       rows below the current rank, entries at n and beyond are padding */
    w = ((n + 31) / 32) * 32;
    FLINT_ASSERT(w <= s);
    tab = flint_malloc(p * w + w);
    tmp = tab + p * w;

    /* products a b mod p for a, b < 16 (p <= 13; padding entries may be
       any byte, the mask keeps the lookup in range) */
    {
        slong a, b;
        for (a = 0; a < 16; a++)
            for (b = 0; b < 16; b++)
                mt[16 * a + b] = (uint8_t) ((a * b) % p);
    }

    for (col = 0; col < n && rank < m; col++)
    {
        uint8_t * r, inv;
        slong ca = col & ~WORD(31), L = w - ca;

        for (i = rank; i < m; i++)
            if (A[i * s + col] != 0)
                break;
        if (i == m)
            continue;
        if (i != rank)
        {
            memcpy(tmp, A + i * s + ca, L);
            memcpy(A + i * s + ca, A + rank * s + ca, L);
            memcpy(A + rank * s + ca, tmp, L);
        }

        r = A + rank * s;
        inv = ctx->inv[r[col]];

        /* tab[k] = k * (inv * r) on the window */
        {
            uint8_t * t1 = tab + w;
            const uint8_t * mi = mt + 16 * inv;
            memset(tab, 0, L);
            for (j = 0; j < L; j++)
                t1[j] = mi[r[ca + j] & 15];
            for (k = 2; k < p; k++)
                _u8_add_mod3(tab + k * w, tab + (k - 1) * w, t1, L, p);
        }

        for (i = rank + 1; i < m; i++)
        {
            uint8_t * y = A + i * s + ca;
            uint8_t c = A[i * s + col];
            if (c != 0)
                _u8_add_mod(y, tab + (p - c) * w, L, p);
        }

        rank++;
    }

    flint_free(tab);
    return rank;
}

#define U8_RANK_ROWS_MAX 160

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

    if (ctx->wide && p >= n)
    {
        /* tiny degrees: x^(p i) mod f by polynomial arithmetic */
        nmod_poly_t xp, r;
        nmod_poly_init_mod(xp, ctx->mod);
        nmod_poly_init_mod(r, ctx->mod);
        nmod_poly_set_coeff_ui(xp, 1, 1);
        nmod_poly_powmod_ui_binexp(xp, xp, p, f);
        nmod_poly_set_coeff_ui(r, 0, 1);
        for (i = 0; i < i0 - 1; i++)
            nmod_poly_mulmod(r, r, xp, f);
        for (i = 0; i < cnt; i++)
        {
            nmod_poly_mulmod(r, r, xp, f);
            cur = Q + i * s;
            memset(cur, 0, n);
            for (j = 0; j < r->length; j++)
                cur[j] = r->coeffs[j];
        }
        nmod_poly_clear(xp);
        nmod_poly_clear(r);
        return;
    }

    if (ctx->wide)
    {
        /* R_e = x^(n + e) mod f, e < p; row i = x^p row (i - 1), folding
           the top coefficients by table products (requires p < n) */
        uint8_t * Rw = flint_calloc(p * n + 1, 1);
        for (j = 0; j < n; j++)
            Rw[j] = (f->coeffs[j] == 0) ? 0 : p - f->coeffs[j];
        for (k = 1; k < p; k++)
        {
            uint8_t * a = Rw + (k - 1) * n, * b = Rw + k * n;
            uint8_t top = a[n - 1];
            for (j = 1; j < n; j++)
                b[j] = a[j - 1];
            _u8_addmul(b, Rw, n, top, ctx);
        }
        start = flint_calloc(n, 1);
        start[p * (i0 - 1)] = 1;
        for (i = 0; i < cnt; i++)
        {
            const uint8_t * prev = (i == 0) ? start : Q + (i - 1) * s;
            cur = Q + i * s;
            const uint8_t * srcs[4];
            uint8_t cs[4];
            slong nt = 0;
            memset(cur, 0, p);
            memcpy(cur + p, prev, n - p);
            for (k = 0; k < p; k++)
            {
                if (prev[n - p + k] == 0)
                    continue;
                srcs[nt] = Rw + k * n;
                cs[nt] = prev[n - p + k];
                if (++nt == 4)
                {
                    _u8w_addmul_multi(cur, srcs, cs, nt, n, ctx);
                    nt = 0;
                }
            }
            if (nt > 0)
                _u8w_addmul_multi(cur, srcs, cs, nt, n, ctx);
        }
        flint_free(Rw);
        flint_free(start);
        return;
    }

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
        _u8_addmul(b, R, n, top, ctx);
    }
    /* T[k][c] = T[k][c - 1] + R_k, without divisions */
    for (k = 0; k < p; k++)
    {
        uint8_t * t0 = T + (k * p) * n;
        memset(t0, 0, n);
        for (c = 1; c < p; c++)
        {
            const uint8_t * a = T + (k * p + c - 1) * n;
            const uint8_t * b = R + k * n;
            uint8_t * t = T + (k * p + c) * n;
            for (j = 0; j < n; j++)
            {
                uint8_t x = a[j] + b[j];
                t[j] = (x >= pp) ? x - pp : x;
            }
        }
    }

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
                    _u8_addmul(T + j * r, T + t * r, r, ctx->p - l, ctx);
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
_u8_compressed_system_rows(uint8_t ** rows_out, slong * s_out, slong * low_out, slong * m_out,
                      slong * nc_out, u8ctx * ctx, const nmod_poly_t f)
{
    const slong n = f->length - 1;
    uint8_t * Q;
    slong i, s, low, m, nc;

    ctx->p = f->mod.n;
    ctx->mod = f->mod;
    ctx->wide = (ctx->p > 13);
    ctx->inv[0] = 0;
    for (i = 1; i < (slong) ctx->p; i++)
        ctx->inv[i] = n_invmod(i, ctx->p);
    if (ctx->wide)
    {
        slong a, k;
        for (a = 0; a < (slong) ctx->p; a++)
        {
            uint8_t x = 0, y = 0, a16 = (16 * a) % ctx->p;
            for (k = 0; k < 16; k++)
            {
                ctx->lo[a][k] = ctx->lo[a][k + 16] = x;
                ctx->hi[a][k] = ctx->hi[a][k + 16] = y;
                x += a; x = (x >= ctx->p) ? x - ctx->p : x;
                y += a16; y = (y >= ctx->p) ? y - ctx->p : y;
            }
        }
    }

    /* row stride: avoid large powers of two (cache aliasing) */
    s = ((n + 63) / 64) * 64;
    if (s % 512 == 0)
        s += 64;

    low = (n - 1) / (slong) ctx->p;
    m = n - 1 - low;
    nc = n - low;

    Q = flint_calloc(m * s + 1, 1);
    _u8_berlekamp_rows(Q, s, f, ctx, low + 1, m);
    if (rows_out != NULL)
    {
        /* a copy of the plain rows for the caller */
        *rows_out = flint_malloc(m * s + 1);
        memcpy(*rows_out, Q, m * s + 1);
    }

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

static uint8_t *
_u8_compressed_system(slong * s_out, slong * low_out, slong * m_out,
                      slong * nc_out, u8ctx * ctx, const nmod_poly_t f)
{
    return _u8_compressed_system_rows(NULL, s_out, low_out, m_out, nc_out, ctx, f);
}

/* f monic squarefree of degree >= 2: append its irreducible factors */
static slong
_berlekamp_u8_matrix(nmod_poly_factor_t res, const nmod_poly_t f,
                     flint_rand_t state)
{
    const slong n = f->length - 1;
    u8ctx ctx;
    uint8_t * Q, * K, * T, * Q2 = NULL;
    slong i, j, r, s, num, low, m, nc, nk;
    nmod_poly_struct * fac;
    nmod_poly_t * basis;

    /* the rows are needed again below; for larger p they are expensive
       enough to keep a copy */
    Q = _u8_compressed_system_rows((f->mod.n > 13) ? &Q2 : NULL, &s, &low, &m, &nc, &ctx, f);

    nk = _u8_left_kernel(&K, Q, s, m, nc, &ctx);
    r = nk + 1;

    if (r == 1)
    {
        nmod_poly_factor_insert(res, f, 1);
        flint_free(K);
        flint_free(Q);
        flint_free(Q2);
        return 1;
    }

    /* g_high^p mod f for every kernel vector: K times the rows again */
    if (Q2 != NULL)
    {
        flint_free(Q);
        Q = Q2;
        Q2 = NULL;
    }
    else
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
        while (nfac < r && rounds++ < (ctx.wide ? 128 : 64) + 4 * (slong) FLINT_BIT_COUNT(r))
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
            /* the basis omits the constants: without a random constant,
               g could be (y, -y) on two factors, which g^((p-1)/2) never
               separates for p = 1 mod 4 */
            if (ctx.wide)
                nmod_poly_add_ui(g, g, n_randint(state, ctx.p));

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
                if (ctx.wide)
                {
                    /* the components of g are in GF(p): g^((p-1)/2) is
                       0 or +-1 on each, and gcd(rem, g^((p-1)/2) - 1)
                       separates two factors with probability about 1/2 */
                    if (gm->length > 1)
                    {
                        nmod_poly_powmod_ui_binexp(q, gm, (ctx.p - 1) / 2, rem);
                        nmod_poly_sub_ui(q, q, 1);
                        nmod_poly_gcd(d, rem, q);
                        if (d->length > 1 && d->length < rem->length)
                        {
                            nmod_poly_init_mod(nf + nnew, f->mod);
                            nmod_poly_swap(nf + nnew, d);
                            nnew++;
                            nmod_poly_div(q, rem, nf + nnew - 1);
                            nmod_poly_swap(rem, q);
                        }
                    }
                    a = ctx.p;      /* skip the loop below */
                }
                else
                    a = 0;
                for ( ; a + 1 < ctx.p && rem->length > 1; a++)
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

/*
    The byte DDF first separates the factors of degree <= this (p <= 3) or
    <= 2.5 times this (p > 3), at about a quarter of the cost of the matrix
    (measured), and three times as far once four factors are found:
    inputs with many factors of small degree, typical of structured
    polynomials, then need no matrix, and the matrix of the cofactor is
    smaller. If the cofactor is too small for the matrix, the byte DDF
    continues to the end. This is the distinct-degree factorisation of the
    prime choice in fmpz_poly_factor, where structured inputs are common.
    The complete factorisation (_nmod_poly_factor_berlekamp_u8, used by
    nmod_poly_factor) peels as before only to degree 2, or 8 once four
    factors are found: on random inputs the longer peel costs more than it
    saves (p = 2, n = 4096: 20 -> 33 ms).
*/
#define BERLEKAMP_U8_PEEL 10

static void
_u8d_ddf(nmod_poly_factor_t res, slong * const * degs, const nmod_poly_t f, slong kmax,
         nmod_poly_t rem, slong kpeel, slong kmany);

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

static slong
_berlekamp_u8_ddf(nmod_poly_factor_t res, slong ** degs,
                  const nmod_poly_t f, flint_rand_t state, slong kpeel, slong kmany)
{
    nmod_poly_t rem;
    slong i, n = f->length - 1, alloc, num = 0;
    const ulong p = f->mod.n;

    if (p > U8_WIDE_MAX_P || n < 1)
        return 0;

    res->num = 0;
    alloc = n + 1;
    *degs = flint_realloc(*degs, alloc * sizeof(slong));

    nmod_poly_init_mod(rem, f->mod);

    _u8d_ddf(res, degs, f, WORD_MAX, rem, kpeel, kmany);
    for (i = 0; i < res->num; i++)
        num += (res->p[i].length - 1) / (*degs)[i];

    /* the cofactor (no factor of degree <= d) by the matrix */
    if (rem->length > 1)
    {
        nmod_poly_factor_t F;
        nmod_poly_factor_init(F);
        _berlekamp_u8_matrix(F, rem, state);
        for (i = 0; i < F->num; i++)
            _emit(res, degs, &alloc, F->p + i, F->p[i].length - 1);
        num += F->num;
        nmod_poly_factor_clear(F);
    }

    nmod_poly_clear(rem);
    return num;
}

slong
_nmod_poly_factor_berlekamp_u8_ddf(nmod_poly_factor_t res, slong ** degs,
                       const nmod_poly_t f, flint_rand_t state)
{
    slong d = (f->mod.n <= 3) ? BERLEKAMP_U8_PEEL : (5 * BERLEKAMP_U8_PEEL) / 2;
    return _berlekamp_u8_ddf(res, degs, f, state, d, 3 * d);
}

slong
_nmod_poly_factor_berlekamp_u8(nmod_poly_factor_t res, const nmod_poly_t f,
                               flint_rand_t state)
{
    nmod_poly_factor_t D;
    slong * degs = NULL;
    slong i, num;

    if (f->mod.n > U8_WIDE_MAX_P || f->length < 2)
        return 0;

    nmod_poly_factor_init(D);
    num = _berlekamp_u8_ddf(D, &degs, f, state, 2, 8);

    for (i = 0; i < D->num; i++)
    {
        if (D->p[i].length - 1 == degs[i])
            nmod_poly_factor_insert(res, D->p + i, 1);
        else
        {
            /* a product of factors of equal degree (from the byte DDF):
               byte EDF (faster here than the matrix, measured) */
            nmod_poly_factor_t E;
            nmod_poly_factor_init(E);
            if (D->p[i].length <= 4097)
                _nmod_poly_factor_equal_deg_u8_small(E, D->p + i, degs[i], state);
            else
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

    if (f->mod.n > U8_WIDE_MAX_P)
        flint_throw(FLINT_ERROR, "_nmod_poly_is_irreducible_berlekamp_u8: p too large\n");

    nmod_poly_init_mod(v, f->mod);
    nmod_poly_make_monic(v, f);

    Q = _u8_compressed_system(&s, &low, &m, &nc, &ctx, v);
    P = flint_malloc(m * sizeof(slong));
    if (m <= U8_RANK_ROWS_MAX && !ctx.wide)
        rank = _u8_rank_rows(Q, s, m, nc, &ctx);
    else
        rank = _u8_lu(P, Q, s, m, nc, &ctx);

    /* the number of irreducible factors is 1 + (m - rank) */
    res = (rank == m);

    flint_free(P);
    flint_free(Q);
    nmod_poly_clear(v);
    return res;
}

/*
    Distinct-degree factorisation in bytes, p <= 127, for small degrees,
    and as the first stage of the Berlekamp DDF above.

    The rows x^(p i) mod f (i < n) are the matrix of the Frobenius map on
    F_p[x]/f, so x^(p^(k+1)) = sum_i c_i x^(p i) for x^(p^k) = sum c_i x^i:
    one byte vector-matrix product per degree instead of a modular
    exponentiation. The gcds with the cofactor g are computed in bytes too.

    Everything is built on one primitive, r <- r + c b mod p over 32-byte
    blocks, with c b mod p by table lookup (pshufb on x86). Buffers have
    32 bytes of zero padding beyond every polynomial's length, so blocks
    never need a tail.
*/


/* p < 128: c b mod p = lo[c][b & 15] + hi[c][b >> 4] mod p (b < 128);
   for p <= 16 the hi table is zero and one lookup suffices */
#define U8D_MAX_P 127

typedef struct
{
    uint8_t p;
    uint8_t one_table;
    uint8_t inv[128];
    uint8_t lo[128][32];   /* lo[c][k] = c k mod p, twice for 256-bit lookup */
    uint8_t hi[128][32];   /* hi[c][k] = 16 c k mod p */
}
u8dctx;

static void
u8dctx_init(u8dctx * c, ulong p)
{
    slong a, k;
    if (p > U8D_MAX_P)
        flint_throw(FLINT_ERROR, "byte DDF / EDF: p > %d\n", U8D_MAX_P);
    c->p = p;
    c->one_table = (p <= 16);
    c->inv[0] = 0;
    c->inv[1] = 1;
    for (a = 2; a < (slong) p; a++)     /* inv(a) = -(p / a) inv(p % a) */
        c->inv[a] = (p - ((p / a) * c->inv[p % a]) % p) % p;
    for (a = 0; a < (slong) p; a++)
    {
        uint8_t x = 0, y = 0, a16 = (16 * a) % p;
        for (k = 0; k < 16; k++)
        {
            c->lo[a][k] = c->lo[a][k + 16] = x;
            c->hi[a][k] = c->hi[a][k + 16] = y;
            x += a; x = (x >= p) ? x - p : x;
            y += a16; y = (y >= p) ? y - p : y;
        }
    }
}

static inline uint8_t
U8D_MUL(const u8dctx * ctx, uint8_t a, uint8_t b)
{
    uint8_t x = ctx->lo[a][b & 15] + ctx->hi[a][b >> 4];
    return (x >= ctx->p) ? x - ctx->p : x;
}

/* r[j] <- r[j] + c b[j] mod p for j < round32(len); entries < p */
static inline void
_u8d_axpy(uint8_t * r, uint8_t c, const uint8_t * b, slong len, const u8dctx * ctx)
{
    slong j;
#if defined(__AVX2__)
    __m256i L = _mm256_loadu_si256((const __m256i *) ctx->lo[c]);
    __m256i P = _mm256_set1_epi8(ctx->p);
    if (ctx->one_table)
    {
        for (j = 0; j < len; j += 32)
        {
            __m256i B = _mm256_loadu_si256((const __m256i *) (b + j));
            __m256i R = _mm256_loadu_si256((const __m256i *) (r + j));
            __m256i X = _mm256_add_epi8(R, _mm256_shuffle_epi8(L, B));
            X = _mm256_min_epu8(X, _mm256_sub_epi8(X, P));
            _mm256_storeu_si256((__m256i *) (r + j), X);
        }
    }
    else
    {
        __m256i H = _mm256_loadu_si256((const __m256i *) ctx->hi[c]);
        __m256i F = _mm256_set1_epi8(15);
        for (j = 0; j < len; j += 32)
        {
            __m256i B = _mm256_loadu_si256((const __m256i *) (b + j));
            __m256i R = _mm256_loadu_si256((const __m256i *) (r + j));
            __m256i Bl = _mm256_and_si256(B, F);
            __m256i Bh = _mm256_and_si256(_mm256_srli_epi16(B, 4), F);
            __m256i X = _mm256_add_epi8(R, _mm256_shuffle_epi8(L, Bl));
            X = _mm256_min_epu8(X, _mm256_sub_epi8(X, P));
            X = _mm256_add_epi8(X, _mm256_shuffle_epi8(H, Bh));
            X = _mm256_min_epu8(X, _mm256_sub_epi8(X, P));
            _mm256_storeu_si256((__m256i *) (r + j), X);
        }
    }
#else
    const uint8_t p = ctx->p;
    slong n = ((len + 31) / 32) * 32;
    for (j = 0; j < n; j++)
    {
        uint8_t x = r[j] + U8D_MUL(ctx, c, b[j]);
        r[j] = (x >= p) ? x - p : x;
    }
#endif
}

/* rows x^(p i) mod f, i < n, at Q + i s (zero-padded to s, s % 32 == 0);
   f monic. Row i = x^p row (i - 1): coefficients k with k + p >= n fold
   in R_e = x^(n + e) mod f, e < p. */
static void
_u8d_frob_rows(uint8_t * Q, slong s, const nmod_poly_t f, const u8dctx * ctx)
{
    const slong n = f->length - 1;
    const slong p = ctx->p;
    slong i, j, k, ne = FLINT_MIN(p, n);
    uint8_t * R;

    /* R_e for e < p; only e = k + p - n with k < n occur, e < p */
    R = flint_calloc(p * s + 32, 1);
    for (j = 0; j < n; j++)
        R[j] = (f->coeffs[j] == 0) ? 0 : p - f->coeffs[j];
    for (k = 1; k < p; k++)
    {
        const uint8_t * a = R + (k - 1) * s;
        uint8_t * b = R + k * s;
        uint8_t top = a[n - 1];
        for (j = 1; j < n; j++)
            b[j] = a[j - 1];
        if (top != 0)
            _u8d_axpy(b, top, R, n, ctx);
    }

    memset(Q, 0, n * s);
    Q[0] = 1;
    for (i = 1; i < n; i++)
    {
        const uint8_t * prev = Q + (i - 1) * s;
        uint8_t * cur = Q + i * s;
        for (k = 0; k + p < n; k++)
            cur[k + p] = prev[k];
        for (k = n - ne; k < n; k++)
            if (prev[k] != 0)
                _u8d_axpy(cur, prev[k], R + (k + p - n) * s, n, ctx);
    }

    flint_free(R);
}

static inline slong
_u8d_normalise(const uint8_t * a, slong len)
{
    while (len > 0 && a[len - 1] == 0)
        len--;
    return len;
}

/* a <- a mod b, lb >= 1; a stays zero beyond its new length */
static slong
_u8d_rem(uint8_t * a, slong la, const uint8_t * b, slong lb, const u8dctx * ctx)
{
    const uint8_t p = ctx->p;
    uint8_t binv = ctx->inv[b[lb - 1]];
    slong i;

    if (la < lb)
        return la;

    for (i = la - 1; i >= lb - 1; i--)
    {
        uint8_t c = a[i];
        if (c != 0)
            _u8d_axpy(a + i - (lb - 1), U8D_MUL(ctx, p - c, binv), b, lb, ctx);
    }
    return _u8d_normalise(a, lb - 1);
}

/* a <- c a */
static void
_u8d_scale(uint8_t * a, slong len, uint8_t c, const u8dctx * ctx)
{
    slong j;
    for (j = 0; j < len; j++)
        a[j] = U8D_MUL(ctx, c, a[j]);
}

/* g <- monic gcd(a, b); a, b destroyed (zero-padded buffers of equal capacity) */
static slong
_u8d_gcd(uint8_t * g, uint8_t * a, slong la, uint8_t * b, slong lb, slong cap, const u8dctx * ctx)
{
    la = _u8d_normalise(a, la);
    lb = _u8d_normalise(b, lb);

    while (lb > 0)
    {
        uint8_t * t;
        slong lt;
        la = _u8d_rem(a, la, b, lb, ctx);
        t = a; a = b; b = t;
        lt = la; la = lb; lb = lt;
    }

    memset(g, 0, cap);
    if (la > 0)
    {
        memcpy(g, a, la);
        _u8d_scale(g, la, ctx->inv[g[la - 1]], ctx);
    }
    return la;
}

/* q <- a / d exactly (d monic); a destroyed; q zero beyond its length */
static slong
_u8d_divexact_monic(uint8_t * q, uint8_t * a, slong la, const uint8_t * d, slong ld,
                     slong cap, const u8dctx * ctx)
{
    const uint8_t p = ctx->p;
    slong i, lq = la - ld + 1;

    memset(q, 0, cap);
    for (i = la - 1; i >= ld - 1; i--)
    {
        uint8_t c = a[i];
        q[i - (ld - 1)] = c;
        if (c != 0)
            _u8d_axpy(a + i - (ld - 1), p - c, d, ld, ctx);
    }
    return lq;
}

static void
_u8d_get_nmod_poly(nmod_poly_t r, const uint8_t * a, slong len)
{
    slong j;
    nmod_poly_fit_length(r, len);
    for (j = 0; j < len; j++)
        r->coeffs[j] = a[j];
    _nmod_poly_set_length(r, len);
    _nmod_poly_normalise(r);
}

void
_nmod_poly_factor_distinct_deg_u8_small(nmod_poly_factor_t res, slong * const * degs,
                                         const nmod_poly_t f)
{
    _u8d_ddf(res, degs, f, WORD_MAX, NULL, 0, 0);
}

/* the factors of degree <= kmax only (products per degree);
   the cofactor is not included */
void
_nmod_poly_factor_distinct_deg_u8_partial(nmod_poly_factor_t res, slong * const * degs,
                                         const nmod_poly_t f, slong kmax)
{
    _u8d_ddf(res, degs, f, kmax, NULL, 0, 0);
}

/* with rem != NULL: after kpeel degrees, stop if the byte Berlekamp is fast
   for the cofactor, which is then returned in rem (else rem = 1) */
static void
_u8d_ddf(nmod_poly_factor_t res, slong * const * degs, const nmod_poly_t f, slong kmax,
         nmod_poly_t rem, slong kpeel, slong kmany)
{
    const slong n = f->length - 1;
    const ulong p = f->mod.n;
    u8dctx dc;
    uint8_t * Q, * buf, * g, * h, * u, * v, * d, * w;
    slong s, cap, i, j, k, lg, num = 0, nfound, kfew;
    nmod_poly_t t;

    res->num = 0;
    if (n < 1)
        return;

    u8dctx_init(&dc, p);

    s = ((n + 31) / 32) * 32;
    cap = s + 64;           /* >= n + 1 + 32 */
    Q = flint_calloc(n * s + 32, 1);
    buf = flint_calloc(6 * cap, 1);
    g = buf; h = g + cap; u = h + cap; v = u + cap; d = v + cap; w = d + cap;
    nmod_poly_init_mod(t, f->mod);

    _u8d_frob_rows(Q, s, f, &dc);

    for (j = 0; j <= n; j++)
        g[j] = (uint8_t) f->coeffs[j];
    lg = n + 1;

    /* h = x mod f */
    if (n > 1)
        h[1] = 1;
    else
        h[0] = (uint8_t) ((p - f->coeffs[0]) % p);

    if (rem != NULL)
        nmod_poly_one(rem);

    /* four or more factors found suggest more of moderate degree
       (structured inputs), so peel to kmany (three times as far in the
       prime choice: T3 mod 7, 7^7 42^56: 76 -> 22 ms) */
    nfound = 0;
    kfew = 4;

    for (k = 1; 2 * k <= lg - 1 && k <= kmax; k++)
    {
        slong lu, ld;

        if (rem != NULL && k > (nfound >= kfew ? kmany : kpeel) &&
            _nmod_poly_factor_berlekamp_u8_is_fast(p, lg - 1))
        {
            _u8d_get_nmod_poly(rem, g, lg);
            lg = 1;
            break;
        }

        /* h <- h(x^p) = sum h_i Q_i */
        memset(w, 0, cap);
        for (i = 0; i < n; i++)
            if (h[i] != 0)
                _u8d_axpy(w, h[i], Q + i * s, n, &dc);
        memcpy(h, w, cap);

        /* u = h - x mod g; d = gcd(u, g) */
        memcpy(u, h, cap);
        if (n > 1)
            u[1] = (u[1] == 0) ? (uint8_t) (p - 1) : u[1] - 1;
        lu = _u8d_rem(u, _u8d_normalise(u, n), g, lg, &dc);
        memcpy(v, g, cap);
        ld = _u8d_gcd(d, u, lu, v, lg, cap, &dc);

        if (ld > 1)
        {
            _u8d_get_nmod_poly(t, d, ld);
            nmod_poly_factor_insert(res, t, 1);
            (*degs)[num++] = k;
            nfound += (ld - 1) / k;
            memcpy(v, g, cap);
            lg = _u8d_divexact_monic(g, v, lg, d, ld, cap, &dc);
        }
    }

    if (lg > 1 && (kmax == WORD_MAX || lg - 1 <= kmax))
    {
        _u8d_get_nmod_poly(t, g, lg);
        nmod_poly_factor_insert(res, t, 1);
        (*degs)[num++] = lg - 1;
    }

    nmod_poly_clear(t);
    flint_free(buf);
    flint_free(Q);
}

/* squarefree test by a byte gcd(f, f'), p <= 127 */
int
_nmod_poly_is_squarefree_u8_small(const nmod_poly_t f)
{
    const slong n = f->length - 1;
    const ulong p = f->mod.n;
    u8dctx dc;
    uint8_t * buf, * a, * b, * g;
    slong cap, j, la, lb, lg;

    u8dctx_init(&dc, p);
    if (n < 2)
        return 1;

    cap = ((n + 1 + 31) / 32) * 32 + 64;
    buf = flint_calloc(3 * cap, 1);
    a = buf; b = a + cap; g = b + cap;
    for (j = 0; j <= n; j++)
        a[j] = (uint8_t) f->coeffs[j];
    for (j = 1; j <= n; j++)
        b[j - 1] = (uint8_t) n_mulmod2(f->coeffs[j], j % p, p);
    la = n + 1;
    lb = _u8d_normalise(b, n);
    if (lb == 0)
    {
        flint_free(buf);
        return 0;
    }
    lg = _u8d_gcd(g, a, la, b, lb, cap, &dc);
    flint_free(buf);
    return lg == 1;
}

/*
    Equal-degree splitting for p <= 127 in bytes. For g a product of
    irreducibles of degree d and random a, the trace
    T = a + a^p + ... + a^(p^(d-1)) mod g is constant modulo each factor
    (the trace from F_(p^d) to F_p), so the gcds of T - c with g, c in F_p,
    split g into up to p groups at once. The powers a^(p^i) are byte
    vector-matrix products with the Frobenius rows of g.
*/

static void
_u8d_poly_from_bytes(nmod_poly_t r, const uint8_t * a, slong len)
{
    _u8d_get_nmod_poly(r, a, len);
}

static void
_u8d_edf_rec(nmod_poly_factor_t res, const nmod_poly_t g, slong d,
             flint_rand_t state, const u8dctx * dc)
{
    const slong m = g->length - 1;
    const uint8_t p = dc->p;
    slong s, cap, i, j, attempt;
    uint8_t * Q, * buf, * cur, * nxt, * T, * G, * u, * v, * h;
    nmod_poly_t t;
    nmod_poly_struct * groups;
    slong ngroups = 0;

    if (m <= d)
    {
        if (m > 0)
            nmod_poly_factor_insert(res, g, 1);
        return;
    }

    s = ((m + 31) / 32) * 32;
    cap = s + 64;
    Q = flint_calloc(m * s + 32, 1);
    buf = flint_calloc(8 * cap, 1);
    cur = buf; nxt = cur + cap; T = nxt + cap; G = T + cap; u = G + cap;
    v = u + cap; h = v + cap;
    groups = flint_malloc(sizeof(nmod_poly_struct) * p);
    nmod_poly_init_mod(t, g->mod);

    _u8d_frob_rows(Q, s, g, dc);

    for (attempt = 0; ngroups < 2; attempt++)
    {
        slong lG, c;

        for (j = 0; j < ngroups; j++)
            nmod_poly_clear(groups + j);
        ngroups = 0;

        memset(cur, 0, cap);
        memset(T, 0, cap);
        for (j = 0; j < m; j++)
            cur[j] = n_randint(state, p);

        for (i = 0; i < d; i++)
        {
            _u8d_axpy(T, 1, cur, m, dc);
            if (i + 1 < d)
            {
                memset(nxt, 0, cap);
                for (j = 0; j < m; j++)
                    if (cur[j] != 0)
                        _u8d_axpy(nxt, cur[j], Q + j * s, m, dc);
                memcpy(cur, nxt, cap);
            }
        }

        memset(G, 0, cap);
        for (j = 0; j <= m; j++)
            G[j] = (uint8_t) g->coeffs[j];
        lG = m + 1;

        for (c = 0; c < p && lG > 1; c++)
        {
            slong lu, ld;
            memcpy(u, T, cap);
            u[0] = (u[0] >= c) ? u[0] - c : u[0] + p - c;
            lu = _u8d_normalise(u, m);
            lu = _u8d_rem(u, lu, G, lG, dc);
            memcpy(v, G, cap);
            ld = _u8d_gcd(h, u, lu, v, lG, cap, dc);

            if (ld == lG && ngroups == 0)
                break;          /* everything in one group: retry */

            if (ld > 1)
            {
                nmod_poly_init_mod(groups + ngroups, g->mod);
                _u8d_poly_from_bytes(groups + ngroups, h, ld);
                ngroups++;
                if (ld == lG)
                {
                    lG = 1;
                    break;
                }
                memcpy(v, G, cap);
                lG = _u8d_divexact_monic(G, v, lG, h, ld, cap, dc);
            }
        }

        if (ngroups == 1)
        {
            /* cannot happen: the first group is everything only when
               there is a single group, which breaks above */
            nmod_poly_clear(groups + 0);
            ngroups = 0;
        }
    }

    flint_free(Q);
    flint_free(buf);
    nmod_poly_clear(t);

    for (j = 0; j < ngroups; j++)
    {
        _u8d_edf_rec(res, groups + j, d, state, dc);
        nmod_poly_clear(groups + j);
    }
    flint_free(groups);
}

void
_nmod_poly_factor_equal_deg_u8_small(nmod_poly_factor_t res, const nmod_poly_t g,
                                     slong d, flint_rand_t state)
{
    u8dctx dc;
    u8dctx_init(&dc, g->mod.n);
    _u8d_edf_rec(res, g, d, state, &dc);
}
