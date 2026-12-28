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
    Knapsack recombination with one lattice reduction in machine words.

    Let g_1, ..., g_r be the monic p-adic factors of f lifted modulo P. For a
    coefficient index t, the values v_i = [x^t] f g_i'/g_i mod P are additive:
    for a true factor G = prod_{i in S} g_i the sum over S is the integer
    [x^t] f G'/G, bounded by the CLD bound B_t. Rounding v_i 2^s / P to an
    integer modulo 2^s therefore gives residues whose sum over S is at most
    floor(|S|/2) in absolute value modulo 2^s whenever P >= 2^(s+2) B_t.

    A column of s bits is cut into slices of at most KN_WIDTH = 44 bits:
    slice j holds round(x / 2^(W j)) mod 2^W. Each slice sum over a true block S is again at
    most floor(|S|/2) (the extra rounding is absorbed since 2^(W j) > r for
    j > 0). All lattice entries then fit in a machine word: the basis is
    reduced with a floating-point Gram-Schmidt system and integer row
    operations modulo 2^64. Nothing computed in floating point is trusted.

    The word-size reduction, the slicing and the certificate follow the
    Prism implementation of Ye and Zhang ("Factoring integer polynomials by
    random projections", 2026).

    Certificate: every row of the reduced basis Y is checked to lie in the
    lattice. An approximate inverse
    Gram-Schmidt transform, rounded to an integral lower triangular matrix T
    with power-of-two diagonal 2^b_i, gives U = T Y; weighted Gershgorin
    bounds on the exact Gram matrix U U^t give U U^t >= diag(D_i), so that
    the i-th Gram-Schmidt length of Y is at least D_i / 2^(2 b_i). Hadamard's
    inequality shows |det Y| < 2 det(L), so Y is a basis. A lattice vector of
    squared norm <= bound is then a combination of the rows before "take".

    The indicator vector of every true block with at most r/2 local factors
    has squared norm <= bound. Two leaves in different true blocks lie in
    at least one block with at most r/2 leaves (at most one block is
    larger), whose indicator is an integer combination of the certified
    rows; so some certified row separates them. The classes of leaves
    agreeing on all certified rows thus refine the true partition: they are
    never coarser. They may be finer (spurious short vectors); the caller
    recombines the class products.

    The implementation needs 64-bit words and a 128-bit integer type; on
    other configurations the functions return 0 (no information) and the
    caller falls back to van Hoeij's algorithm.
*/

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "longlong.h"
#include "ulong_extras.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "fmpz_poly.h"
#include "fmpz_poly_factor.h"

#if FLINT_BITS == 64

#define KN_MAX_DIM 256

typedef struct
{
    slong r, K, m;
    int w;
    const int * W;          /* modulus bits of each slice column */
    const ulong * A;        /* r x K slice values in [0, 2^W_c) */
    ulong ** B;             /* basis rows (unsigned wraparound) */
    double ** mu;           /* Gram-Schmidt coefficients */
    double * nrm;           /* squared Gram-Schmidt norms */
    ulong * Bmem;
    double * mumem;
    slong swaps;
    int fresh;
} kn_struct;

static void
kn_init(kn_struct * L, const ulong * A, const int * W, slong r, slong K, int w)
{
    slong m = r + K, i, c;

    L->r = r; L->K = K; L->m = m; L->w = w; L->W = W; L->A = A;
    L->Bmem = flint_calloc(m * m, sizeof(ulong));
    L->mumem = flint_calloc(m * m, sizeof(double));
    L->B = flint_malloc(m * sizeof(ulong *));
    L->mu = flint_malloc(m * sizeof(double *));
    L->nrm = flint_malloc(m * sizeof(double));
    L->swaps = 0;
    L->fresh = 1;

    for (i = 0; i < m; i++)
    {
        L->B[i] = L->Bmem + i * m;
        L->mu[i] = L->mumem + i * m;
    }

    /* the pure moduli first, then the rows (2^w e_i, a_i): this basis has
       an explicit Gram-Schmidt system */
    for (c = 0; c < K; c++)
    {
        L->B[c][r + c] = UWORD(1) << W[c];
        L->nrm[c] = ldexp(1.0, 2 * W[c]);
    }

    for (i = 0; i < r; i++)
    {
        slong row = K + i;

        L->B[row][i] = UWORD(1) << w;
        L->nrm[row] = ldexp(1.0, 2 * w);

        for (c = 0; c < K; c++)
        {
            slong x = (slong) A[i * K + c];

            if (x >= (WORD(1) << (W[c] - 1)))
                x -= (WORD(1) << W[c]);

            L->B[row][r + c] = (ulong) x;
            L->mu[row][c] = ldexp((double) x, -W[c]);
        }
    }
}

static void
kn_clear(kn_struct * L)
{
    flint_free(L->Bmem);
    flint_free(L->mumem);
    flint_free(L->B);
    flint_free(L->mu);
    flint_free(L->nrm);
}

/* size reduce row i by row j; 0 if the coefficient cannot be represented */
static int
kn_shorten(kn_struct * L, slong i, slong j)
{
    double z = L->mu[i][j], t;
    double * mi = L->mu[i];
    const double * mj = L->mu[j];
    ulong * bi = L->B[i];
    const ulong * bj = L->B[j];
    ulong c;
    slong a, m = L->m;

    if (fabs(z) <= 0.51)
        return 1;

    if (!(fabs(z) < 0x1p52))
        return 0;

    t = nearbyint(z);
    c = (ulong) (slong) t;

    for (a = 0; a < j; a++)
        mi[a] -= t * mj[a];
    mi[j] -= t;

    if (c == 1)
        for (a = 0; a < m; a++)
            bi[a] -= bj[a];
    else if (c == UWORD_MAX)
        for (a = 0; a < m; a++)
            bi[a] += bj[a];
    else
        for (a = 0; a < m; a++)
            bi[a] -= c * bj[a];

    return 1;
}

/*
    LLL with a floating Gram-Schmidt system updated on swaps. On the first
    call the rows (2^w e_i, a_i) not yet reached only have components in the
    modulus directions inside the active prefix, so their projections are
    kept implicitly ("pending") and computed when the row is reached.
*/
static int
kn_reduce(kn_struct * L, double delta)
{
    const slong m = L->m, k = L->K;
    const int lazy = L->fresh;
    double * pending = NULL;
    double * row = NULL;
    slong reached, i, j, h, a;
    int ok = 1;

    L->fresh = 0;
    reached = lazy ? k : m;

    if (lazy)
    {
        pending = flint_calloc(m * k, sizeof(double));
        row = flint_malloc(k * sizeof(double));
        for (j = 0; j < k; j++)
            pending[j * k + j] = 1.0;
    }

    i = 1;
    while (i < m)
    {
        double mij, b;

        if (i == reached)
        {
            for (a = 0; a < k; a++)
                row[a] = L->mu[i][a];
            for (a = 0; a < i; a++)
            {
                const double * pa = pending + a * k;
                double s = 0.0;
                for (h = 0; h < k; h++)
                    s += row[h] * pa[h];
                L->mu[i][a] = s;
            }
            reached++;
        }

        j = i - 1;
        if (!kn_shorten(L, i, j))
        {
            ok = 0;
            break;
        }

        mij = L->mu[i][j];
        b = L->nrm[i] + mij * mij * L->nrm[j];
        if (!(b > 0 && isfinite(b)))
        {
            ok = 0;
            break;
        }

        if (b < delta * L->nrm[j])
        {
            double c, d;
            ulong * tb;
            double * tm;

            if (++L->swaps > 24 * m * m)
            {
                ok = 0;
                break;
            }

            c = L->nrm[j] / b;
            d = mij * c;
            L->nrm[i] *= c;
            L->nrm[j] = b;

            /* swapping the row pointers swaps mu[.][l] for l < j; the
               entries beyond are rewritten or unused */
            tb = L->B[i]; L->B[i] = L->B[j]; L->B[j] = tb;
            tm = L->mu[i]; L->mu[i] = L->mu[j]; L->mu[j] = tm;
            L->mu[i][j] = d;

            for (h = i + 1; h < reached; h++)
            {
                double * mh = L->mu[h];
                double e = mh[j] - mij * mh[i];
                mh[j] = mh[i] + d * e;
                mh[i] = e;
            }

            if (reached < m)
            {
                double * f = pending + j * k;
                double * g = pending + i * k;
                for (h = 0; h < k; h++)
                {
                    double e = f[h] - mij * g[h];
                    f[h] = g[h] + d * e;
                    g[h] = e;
                }
            }

            if (i > 1)
                i--;
        }
        else
        {
            for (h = i - 2; h >= 0; h--)
            {
                if (!kn_shorten(L, i, h))
                {
                    ok = 0;
                    break;
                }
            }
            if (!ok)
                break;
            i++;
        }
    }

    flint_free(pending);
    flint_free(row);
    return ok;
}

/* every row is in the lattice (exact, modulo 2^64 arithmetic suffices) */
static int
kn_member(const kn_struct * L)
{
    const slong m = L->m, r = L->r, K = L->K;
    const ulong low = (UWORD(1) << L->w) - 1;
    slong i, j, c;

    for (i = 0; i < m; i++)
    {
        const ulong * b = L->B[i];

        for (j = 0; j < r; j++)
            if (b[j] & low)
                return 0;

        for (c = 0; c < K; c++)
        {
            ulong mask = (UWORD(1) << (L->W[c] + L->w)) - 1;
            ulong z = 0 - (b[r + c] << L->w);

            for (j = 0; j < r; j++)
                z += b[j] * L->A[j * K + c];

            if (z & mask)
                return 0;
        }
    }

    return 1;
}

#define KN_PREC 41

/* two-word unsigned integers (hi, lo) for the certificate */

/* (h, l) <= (H, L) */
#define KN_LE2(h, l, H, L) ((h) < (H) || ((h) == (H) && (l) <= (L)))

/* (h, l) * 2^s, saturating at 2^128 - 1 */
static void
kn_shl_sat(ulong * rh, ulong * rl, ulong h, ulong l, int s)
{
    if (s == 0)
    {
        *rh = h; *rl = l;
    }
    else if (s >= 128)
    {
        *rh = *rl = ((h | l) != 0) ? UWORD_MAX : 0;
    }
    else if (s >= 64)
    {
        if (h != 0 || (s > 64 && (l >> (128 - s)) != 0))
            *rh = *rl = UWORD_MAX;
        else
        {
            *rh = l << (s - 64); *rl = 0;
        }
    }
    else if ((h >> (64 - s)) != 0)
    {
        *rh = *rl = UWORD_MAX;
    }
    else
    {
        *rh = (h << s) | (l >> (64 - s)); *rl = l << s;
    }
}

/* ceil((h, l) / 2^s) */
static void
kn_shr_ceil(ulong * rh, ulong * rl, ulong h, ulong l, int s)
{
    ulong qh, ql, rem;

    if (s == 0)
    {
        *rh = h; *rl = l;
        return;
    }
    else if (s >= 128)
    {
        *rh = 0; *rl = ((h | l) != 0);
        return;
    }
    else if (s >= 64)
    {
        qh = 0;
        ql = (s == 64) ? h : h >> (s - 64);
        rem = l | ((s == 64) ? 0 : (h << (128 - s)));
    }
    else
    {
        qh = h >> s;
        ql = (l >> s) | (h << (64 - s));
        rem = l << (64 - s);
    }

    add_ssaaaa(qh, ql, qh, ql, 0, (ulong) (rem != 0));
    *rh = qh; *rl = ql;
}

/*
    Return the number of leading rows that may contain short vectors (a
    certified "take"), or a negative value on failure.
*/
static slong
kn_verify(kn_struct * L, ulong bound)
{
    const slong m = L->m, K = L->K;
    double * T, * q;
    slong * Y, * U, * integral, * v;
    int * bits;
    ulong * Dh, * Dl;
    int * scale;
    slong i, j, a, take = 0, sumbits = 0, detbits, ybits, tlog;
    fmpz_t product, diag;
    slong res = 0;

    if (!kn_member(L))
        return -1;

    T = flint_calloc(m * m, sizeof(double));
    q = flint_malloc(m * m * sizeof(double));
    Y = flint_malloc(m * m * sizeof(slong));
    U = flint_malloc(m * m * sizeof(slong));
    integral = flint_calloc(m * m, sizeof(slong));
    v = flint_malloc(m * sizeof(slong));
    bits = flint_malloc(m * sizeof(int));
    scale = flint_malloc(m * sizeof(int));
    Dh = flint_malloc(m * sizeof(ulong));
    Dl = flint_malloc(m * sizeof(ulong));
    fmpz_init(product);
    fmpz_init(diag);

    /* the entries of Y (at most 2^ybits) and of the integral transformation
       (at most 2^tlog) are balanced so that each product sum stays below
       2^61 for m <= 256 */
    {
        ulong maxabs = 0;
        for (i = 0; i < m; i++)
            for (j = 0; j < m; j++)
            {
                slong x = (slong) L->B[i][j];
                ulong ax = (x < 0) ? -(ulong) x : (ulong) x;
                maxabs = FLINT_MAX(maxabs, ax);
            }
        ybits = FLINT_BIT_COUNT(maxabs);
        tlog = 61 - 8 - ybits;
        /* entries too large for a certificate: only refresh the
           Gram-Schmidt data (for a second reduction) */
        if (tlog < 16)
            res = -2;
        tlog = FLINT_MIN(tlog, 30);
    }

    /* guess a triangular transformation by orthogonalising over R; this
       also refreshes the working Gram-Schmidt data */
    for (i = 0; i < m; i++)
    {
        double * qi = q + i * m, * Ti = T + i * m;
        double peak = 1.0, coeff = 1.0, nr;

        Ti[i] = 1.0;
        for (j = 0; j < m; j++)
        {
            slong x = (slong) L->B[i][j];
            qi[j] = (double) x;
            Y[i * m + j] = x;
        }

        for (j = 0; j < i; j++)
        {
            const double * qj = q + j * m, * Tj = T + j * m;
            double c = 0.0;

            for (a = 0; a < m; a++)
                c += qi[a] * qj[a];
            c /= L->nrm[j];
            L->mu[i][j] = c;
            for (a = 0; a < m; a++)
                qi[a] -= c * qj[a];
            for (a = 0; a <= j; a++)
                Ti[a] -= c * Tj[a];
        }

        nr = 0.0;
        for (a = 0; a < m; a++)
            nr += qi[a] * qi[a];
        L->nrm[i] = nr;
        if (!(nr > 1e-8 && isfinite(nr)))
        {
            res = -9;
            goto cleanup;
        }

        for (a = 0; a < m; a++)
            peak = FLINT_MAX(peak, fabs(qi[a]));
        for (a = 0; a <= i; a++)
            coeff = FLINT_MAX(coeff, fabs(Ti[a]));

        {
            int b1 = KN_PREC - 1 - ilogb(peak);
            int b2 = tlog - 1 - ilogb(coeff);
            int b = FLINT_MIN(b1, b2);
            bits[i] = FLINT_MAX(0, FLINT_MIN(b, tlog - 1));
        }
    }

    if (res != 0)
        goto cleanup;

    /* integral U = T Y with |U_ij| < 2^KN_PREC */
    for (i = 0; i < m; i++)
    {
        while (1)
        {
            slong Q = WORD(1) << bits[i];
            int big = 0;

            for (a = 0; a < m; a++)
                v[a] = 0;

            for (j = 0; j <= i; j++)
            {
                double g = nearbyint(T[i * m + j] * (double) Q);
                slong t;
                const slong * Yj = Y + j * m;

                if (!(fabs(g) <= ldexp(1.0, tlog)))
                {
                    res = -3;
                    goto cleanup;
                }

                t = (j == i) ? Q : (slong) g;
                integral[i * m + j] = t;
                if (t != 0)
                    for (a = 0; a < m; a++)
                        v[a] += t * Yj[a];
            }

            for (a = 0; a < m; a++)
                if (v[a] >= (WORD(1) << KN_PREC) || v[a] <= -(WORD(1) << KN_PREC))
                    big = 1;

            if (big)
            {
                if (bits[i] == 0)
                {
                    res = -4;
                    goto cleanup;
                }
                bits[i]--;
                continue;
            }

            for (a = 0; a < m; a++)
                U[i * m + a] = v[a];
            break;
        }
    }

    /* U U^t >= diag(D) by weighted Gershgorin; weights 2^(-scale_i) */
    fmpz_one(product);
    for (i = 0; i < m; i++)
    {
        const slong * Ui = U + i * m;
        ulong dh = 0, dl = 0, ph, pl;

        for (a = 0; a < m; a++)
        {
            smul_ppmm(ph, pl, Ui[a], Ui[a]);
            add_ssaaaa(dh, dl, dh, dl, ph, pl);
        }

        Dh[i] = dh;
        Dl[i] = dl;
        if ((dh | dl) == 0)
        {
            res = -5;
            goto cleanup;
        }

        fmpz_set_uiui(diag, dh, dl);
        scale[i] = (fmpz_bits(diag) - 1) / 2;
        fmpz_mul(product, product, diag);

        for (j = 0; j < i; j++)
        {
            const slong * Uj = U + j * m;
            ulong bh = 0, bl = 0, xh, xl, yh, yl;
            int sh;

            for (a = 0; a < m; a++)
            {
                smul_ppmm(ph, pl, Ui[a], Uj[a]);
                add_ssaaaa(bh, bl, bh, bl, ph, pl);
            }

            /* |b|; the sums are far below 2^127 in absolute value */
            if ((slong) bh < 0)
                sub_ddmmss(bh, bl, 0, 0, bh, bl);

            sh = scale[i] - scale[j];
            /* x = |b| * 2^sh rounded up, y = |b| * 2^-sh rounded up */
            if (sh >= 0)
            {
                kn_shl_sat(&xh, &xl, bh, bl, sh);
                kn_shr_ceil(&yh, &yl, bh, bl, sh);
            }
            else
            {
                kn_shl_sat(&yh, &yl, bh, bl, -sh);
                kn_shr_ceil(&xh, &xl, bh, bl, -sh);
            }

            if (KN_LE2(Dh[i], Dl[i], xh, xl) || KN_LE2(Dh[j], Dl[j], yh, yl))
            {
                res = -6;
                goto cleanup;
            }

            sub_ddmmss(Dh[i], Dl[i], Dh[i], Dl[i], xh, xl);
            sub_ddmmss(Dh[j], Dl[j], Dh[j], Dl[j], yh, yl);
        }
    }

    /* index of the row span in the lattice is < 2, hence 1 */
    for (i = 0; i < m; i++)
        sumbits += bits[i];
    detbits = L->r * L->w;
    for (j = 0; j < K; j++)
        detbits += L->W[j];
    if ((slong) fmpz_bits(product) > 2 * (sumbits + detbits) + 2)
    {
        res = -7;
        goto cleanup;
    }

    for (i = 0; i < m; i++)
    {
        ulong th, tl;
        kn_shl_sat(&th, &tl, 0, bound, 2 * bits[i]);
        if (KN_LE2(Dh[i], Dl[i], th, tl))
            take = i + 1;
    }

    res = take;

cleanup:
    flint_free(T); flint_free(q); flint_free(Y); flint_free(U);
    flint_free(integral); flint_free(v); flint_free(bits); flint_free(scale);
    flint_free(Dh); flint_free(Dl);
    fmpz_clear(product);
    fmpz_clear(diag);
    return res;
}

/* classes of leaves agreeing on the first take rows; returns their number */
static slong
kn_classes(slong * cls, const kn_struct * L, slong take)
{
    const slong r = L->r;
    ulong * h = flint_malloc(r * sizeof(ulong));
    slong * rep = flint_malloc(r * sizeof(slong));
    slong i, j, c, nc = 0;

    for (j = 0; j < r; j++)
    {
        ulong x = UWORD(0x9e3779b97f4a7c15);
        for (i = 0; i < take; i++)
            x = (x ^ L->B[i][j]) * UWORD(0x100000001b3) + (x >> 29);
        h[j] = x;
    }

    for (j = 0; j < r; j++)
    {
        for (c = 0; c < nc; c++)
        {
            slong k = rep[c];
            if (h[k] != h[j])
                continue;
            for (i = 0; i < take; i++)
                if (L->B[i][k] != L->B[i][j])
                    break;
            if (i == take)
                break;
        }

        if (c == nc)
            rep[nc++] = j;
        cls[j] = c;
    }

    flint_free(h);
    flint_free(rep);
    return nc;
}

/*
    Word-size knapsack on prepared slices: r leaves, K slice columns with
    moduli 2^W[c]. Returns the number of classes (written to cls), or 0 on
    failure.
*/
slong
_fmpz_poly_factor_knapsack_word(slong * cls, const ulong * A, const int * W,
                                slong r, slong K, int w, double delta)
{
    kn_struct L;
    slong len = r / 2, take = -8, nc = 0;
    ulong bound;
    int ok, pass;

    if (r < 2 || r + K > KN_MAX_DIM || K < 1)
        return 0;

    bound = ((ulong) len << (2 * w)) + (ulong) K * (ulong) (len / 2) * (ulong) (len / 2);

    kn_init(&L, A, W, r, K, w);

    ok = kn_reduce(&L, delta);
    for (pass = 0; ok && pass < 2; pass++)
    {
        take = kn_verify(&L, bound);
        if (pass || (take >= 0 && take < r / 2) || take == -1 || take == -9)
            break;
        /* the verification refreshed the Gram-Schmidt data: reduce again
           more strongly before a second (independent) verification */
        ok = kn_reduce(&L, FLINT_MAX(0.96, delta));
        if (!ok)
            take = -8;
    }

    if (take >= 0)
        nc = kn_classes(cls, &L, take);

    kn_clear(&L);
    return nc;
}

/*
    Columns from the logarithmic derivatives of the lifted leaves g (monic,
    with product equal to f / lc(f) modulo P).

    Candidates are the coefficients of f g'/g at both ends (excluding the
    top one, which only encodes the degree). With b_c the bit size of the
    CLD bound of candidate c, it gives s_c = bits(P) - 3 - b_c usable bits.
    The CLD bounds grow towards the middle, so the candidates are merged
    from both ends in order of increasing bound, computing bounds only as
    far as they can be useful. Candidates whose values are small for every
    leaf (e.g. half of them when f and all local factors are even, or a
    coefficient only depending on the degrees) carry no information and are
    dropped.
*/

#define KN_WIDTH 44
#define KN_MAX_COLS 32          /* candidates at each end */
#define KN_MIN_SBITS 20

/*
    Bits of information, weight w and LLL parameter delta by the number of
    leaves (the tuning used by Prism for its word-size reduction). Beyond
    r log2 r bits for the subset-sum structure, the r^2/64 term and the
    offsets cover the geometric decay of the Gram-Schmidt profile of an LLL
    reduced basis, which must leave all non-factor directions longer than
    the factor indicators.
*/
static void
kn_params(slong * want, int * w, double * delta, slong r)
{
    slong off;

    if (r < 68)
    {
        *w = 4; *delta = 0.82; off = 48;
    }
    else if (r < 97)
    {
        *w = 5; *delta = 0.86; off = 105;
    }
    else if (r < 105)
    {
        *w = 6; *delta = 0.90; off = 168;
    }
    else if (r < 115)
    {
        *w = 7; *delta = 0.935; off = 300 + 8 * (r - 105);
    }
    else
    {
        *w = 7; *delta = r <= 128 ? 0.952 : 0.96;
        off = 475 + 14 * (r - 115) + 6 * FLINT_MAX(0, r - 128);
    }

    *want = r * FLINT_BIT_COUNT(r - 1) + (r * r + 63) / 64 + off;
}

typedef struct
{
    slong idx;      /* coefficient index in f g'/g */
    slong b;        /* bits of its CLD bound */
    int hi;
    int zero;       /* small (no information) for all leaves */
}
kn_cand_struct;

typedef struct
{
    kn_cand_struct * c;
    slong num;
    slong nlo, nhi, maxlo, maxhi;
    slong blo, bhi;     /* bits of the next bound at each end, -1: unknown */
    const fmpz_poly_struct * f;
    slong n;
}
kn_cands_struct;

static void
kn_cands_init(kn_cands_struct * S, const fmpz_poly_t f)
{
    S->f = f;
    S->n = fmpz_poly_degree(f);
    S->maxlo = FLINT_MIN(KN_MAX_COLS, (S->n - 1) / 2);
    S->maxhi = FLINT_MIN(KN_MAX_COLS, S->n - 1 - S->maxlo);
    S->c = flint_malloc(FLINT_MAX(S->maxlo + S->maxhi, 1) * sizeof(kn_cand_struct));
    S->num = S->nlo = S->nhi = 0;
    S->blo = S->bhi = -1;
}

static void
kn_cands_clear(kn_cands_struct * S)
{
    flint_free(S->c);
}

static int
kn_cands_exhausted(const kn_cands_struct * S)
{
    return S->nlo >= S->maxlo && S->nhi >= S->maxhi;
}

/* add candidates while the cheapest remaining one gives at least
   KN_MIN_SBITS bits at precision limit */
static void
kn_cands_extend(kn_cands_struct * S, slong limit)
{
    fmpz_t b;

    fmpz_init(b);
    while (!kn_cands_exhausted(S))
    {
        int uselo;
        slong bb;

        if (S->blo < 0 && S->nlo < S->maxlo)
        {
            fmpz_poly_CLD_bound(b, S->f, S->nlo);
            S->blo = fmpz_bits(b);
        }
        if (S->bhi < 0 && S->nhi < S->maxhi)
        {
            fmpz_poly_CLD_bound(b, S->f, S->n - 2 - S->nhi);
            S->bhi = fmpz_bits(b);
        }

        uselo = S->nlo < S->maxlo && (S->nhi >= S->maxhi || S->blo <= S->bhi);
        bb = uselo ? S->blo : S->bhi;
        if (bb + 3 + KN_MIN_SBITS > limit)
            break;

        S->c[S->num].b = bb;
        S->c[S->num].zero = 0;
        S->c[S->num].hi = !uselo;
        if (uselo)
        {
            S->c[S->num].idx = S->nlo++;
            S->blo = -1;
        }
        else
        {
            S->c[S->num].idx = S->n - 2 - S->nhi++;
            S->bhi = -1;
        }
        S->num++;
    }
    fmpz_clear(b);
}

/* bits per column (no cap: few columns with many bits give the best
   lattices) */
static slong
kn_col_bits(const kn_cand_struct * c, slong pbits)
{
    return pbits - 3 - c->b;
}

/* number k of leading candidates reaching want bits at precision pbits,
   or 0 */
static slong
kn_count_at(const kn_cands_struct * S, slong want, slong pbits)
{
    slong c, k = 0, got = 0;

    for (c = 0; c < S->num && got < want; c++)
    {
        slong sc;
        if (S->c[c].zero)
            continue;
        sc = kn_col_bits(S->c + c, pbits);
        if (sc < KN_MIN_SBITS)
            continue;
        got += sc;
        k = c + 1;
    }

    return got >= want ? k : 0;
}

/* smallest precision (bits) at which the candidates reach want bits, or 0 */
static slong
kn_best_bits(kn_cands_struct * S, slong want, slong pbits)
{
    slong limit = pbits, it, best = 0;

    for (it = 0; it < 16; it++)
    {
        slong c, lo = 0, hi = 0;

        kn_cands_extend(S, limit);

        for (c = 0; c < S->num; c++)
            if (!S->c[c].zero)
                hi = FLINT_MAX(hi, S->c[c].b);
        hi += want + 3 + KN_MIN_SBITS;

        if (S->num == 0 || kn_count_at(S, want, hi) == 0)
        {
            if (kn_cands_exhausted(S))
                return 0;
            limit = 2 * limit + want;
            continue;
        }

        while (hi - lo > 1)
        {
            slong mid = lo + (hi - lo) / 2;
            if (kn_count_at(S, want, mid))
                hi = mid;
            else
                lo = mid;
        }
        best = hi;

        /* candidates beyond the current limit might still lower it */
        if (best <= limit || kn_cands_exhausted(S))
            break;
        limit = best;
    }

    return best;
}

/* coefficients 0..nl-1 (lo) and n-nh..n-1 (hi) of f g'/g modulo P */
static void
kn_cld_values(fmpz * lo, slong nl, fmpz * hi, slong nh, const fmpz_poly_t f,
              const fmpz_poly_t g, const fmpz_t P)
{
    fmpz_poly_t gd, gcld, temp, trunc_f, trunc_g;

    fmpz_poly_init(gd);
    fmpz_poly_init(gcld);
    fmpz_poly_init(temp);

    if (nl > 0)
    {
        slong zeroes = 0;
        while (fmpz_is_zero(g->coeffs + zeroes))
            zeroes++;

        fmpz_poly_attach_truncate(trunc_g, g, nl + zeroes + 1);
        fmpz_poly_derivative(gd, trunc_g);
        fmpz_poly_mullow(gcld, f, gd, nl + zeroes);
        fmpz_poly_divlow_smodp(lo, gcld, trunc_g, P, nl);
    }

    if (nh > 0)
    {
        slong len = g->length - nh - 1;

        fmpz_poly_attach_shift(trunc_f, f, f->length - nh);
        if (len < 0)
        {
            fmpz_poly_shift_left(temp, g, -len);
            fmpz_poly_derivative(gd, temp);
            fmpz_poly_mulhigh_n(gcld, trunc_f, gd, nh);
            fmpz_poly_divhigh_smodp(hi, gcld, temp, P, nh);
        }
        else
        {
            fmpz_poly_attach_shift(trunc_g, g, len);
            fmpz_poly_derivative(gd, trunc_g);
            fmpz_poly_mulhigh_n(gcld, trunc_f, gd, nh);
            fmpz_poly_divhigh_smodp(hi, gcld, trunc_g, P, nh);
        }
    }

    fmpz_poly_clear(gd);
    fmpz_poly_clear(gcld);
    fmpz_poly_clear(temp);
}

/*
    Values of the candidates c < k with flag sel[c] for all leaves (into
    vals, r x num); mark the candidates which are small for every leaf.
    Returns the number of newly marked candidates.
*/
static slong
kn_values(fmpz * vals, kn_cands_struct * S, const int * sel, slong k,
          const fmpz_poly_struct * g, slong r, const fmpz_t P)
{
    const slong n = S->n, num = S->num;
    slong c, i, nl = 0, nh = 0, zeros = 0;
    fmpz * lo, * hi;
    int * big;

    for (c = 0; c < k; c++)
    {
        if (!sel[c])
            continue;
        if (!S->c[c].hi)
            nl = FLINT_MAX(nl, S->c[c].idx + 1);
        else
            nh = FLINT_MAX(nh, n - S->c[c].idx);
    }

    lo = _fmpz_vec_init(nl + 1);
    hi = _fmpz_vec_init(nh + 1);
    big = flint_calloc(k + 1, sizeof(int));

    for (i = 0; i < r; i++)
    {
        kn_cld_values(lo, nl, hi, nh, S->f, g + i, P);
        for (c = 0; c < k; c++)
        {
            fmpz * v;
            if (!sel[c])
                continue;
            v = !S->c[c].hi ? lo + S->c[c].idx : hi + (S->c[c].idx - (n - nh));
            fmpz_set(vals + i * num + c, v);
            /* random values have about bits(P) bits */
            if ((slong) fmpz_bits(v) > S->c[c].b + 10)
                big[c] = 1;
        }
    }

    for (c = 0; c < k; c++)
        if (sel[c] && !big[c])
        {
            S->c[c].zero = 1;
            zeros++;
        }

    _fmpz_vec_clear(lo, nl + 1);
    _fmpz_vec_clear(hi, nh + 1);
    flint_free(big);
    return zeros;
}

/*
    Round the columns (values vals[i * stride + c], c < ncol, with CLD
    bounds below 2^colb[c]) to s_c <= bits(P) - 3 - colb[c] bits, at most
    want bits in all, cut them into slices and run the word-size reduction.
*/
static slong
kn_slice_reduce(slong * cls, const fmpz * vals, slong stride, slong ncol,
                const slong * colb, slong r, const fmpz_t P, slong want,
                int kw, double kdelta)
{
    const slong Pbits = fmpz_bits(P) - 1;
    slong c, i, j, K = 0, got = 0, nc;
    slong * sb = flint_calloc(ncol, sizeof(slong));
    slong * kc = flint_calloc(ncol, sizeof(slong));
    int * Wc = flint_calloc(ncol, sizeof(int));
    ulong * A;
    int * W;
    fmpz_t t, half, b;

    for (c = 0; c < ncol && got < want; c++)
    {
        slong sc = Pbits - 3 - colb[c];
        if (sc < KN_MIN_SBITS)
            continue;
        sc = FLINT_MIN(sc, FLINT_MAX(want - got, KN_MIN_SBITS));
        kc[c] = (sc + KN_WIDTH - 1) / KN_WIDTH;
        Wc[c] = sc / kc[c];
        sb[c] = kc[c] * Wc[c];
        got += sb[c];
        K += kc[c];
    }

    /* (got may fall a few bits short of want through the slice widths) */
    if (got < want - want / 8 || K == 0 || r + K > KN_MAX_DIM)
    {
        flint_free(sb); flint_free(kc); flint_free(Wc);
        return 0;
    }

    fmpz_init(t);
    fmpz_init(half);
    fmpz_init(b);
    fmpz_fdiv_q_2exp(half, P, 1);
    A = flint_malloc(r * K * sizeof(ulong));
    W = flint_malloc(K * sizeof(int));

    for (i = 0; i < r; i++)
    {
        for (c = 0, j = 0; c < ncol; c++)
        {
            slong e;
            if (kc[c] == 0)
                continue;

            /* x = round(v 2^s / P) mod 2^s */
            fmpz_mul_2exp(t, vals + i * stride + c, sb[c]);
            fmpz_add(t, t, half);
            fmpz_fdiv_q(t, t, P);
            fmpz_fdiv_r_2exp(b, t, sb[c]);

            /* slice e: round(x / 2^(W e)) mod 2^W */
            for (e = 0; e < kc[c]; e++, j++)
            {
                slong shift = Wc[c] * e;

                if (shift == 0)
                    fmpz_fdiv_r_2exp(t, b, Wc[c]);
                else
                {
                    fmpz_fdiv_q_2exp(t, b, shift - 1);
                    fmpz_add_ui(t, t, 1);
                    fmpz_fdiv_q_2exp(t, t, 1);
                    fmpz_fdiv_r_2exp(t, t, Wc[c]);
                }

                A[i * K + j] = fmpz_get_ui(t);
                W[j] = Wc[c];
            }
        }
    }

    nc = _fmpz_poly_factor_knapsack_word(cls, A, W, r, K, kw, kdelta);

    flint_free(A);
    flint_free(W);
    flint_free(sb); flint_free(kc); flint_free(Wc);
    fmpz_clear(t);
    fmpz_clear(half);
    fmpz_clear(b);
    return nc;
}

/* separate columns, one for each of the cheapest candidates */
static slong
_knapsack_classes(slong * cls, kn_cands_struct * S,
                  const fmpz_poly_struct * g, slong r, const fmpz_t P,
                  slong want_bits, int kw, double kdelta, slong * need_bits)
{
    const slong Pbits = fmpz_bits(P) - 1;    /* 2^Pbits <= P */
    slong i, c, k, nc = 0, rounds = 0, num, ncol;
    int checked = 0;
    int * sel = NULL;
    fmpz * vals = NULL;

    *need_bits = 0;

    while (1)
    {
        kn_cands_extend(S, Pbits);
        num = S->num;
        k = kn_count_at(S, want_bits, Pbits);

        /* vals is NULL here */
        flint_free(sel);
        sel = flint_calloc(num + 1, sizeof(int));

        if (k == 0)
        {
            /* before asking for more precision, find the candidates which
               vanish (detectable at the current precision) */
            if (!checked)
            {
                slong cnt = 0;
                checked = 1;
                for (c = 0; c < num && cnt < 16; c++)
                    if (!S->c[c].zero && S->c[c].b + 24 < Pbits)
                    {
                        sel[c] = 1;
                        cnt++;
                    }
                if (cnt > 0)
                {
                    vals = _fmpz_vec_init(r * num);
                    i = kn_values(vals, S, sel, num, g, r, P);
                    _fmpz_vec_clear(vals, r * num);
                    vals = NULL;
                    if (i > 0)
                        continue;
                }
            }

            {
                slong best = kn_best_bits(S, want_bits, Pbits);
                /* a little slack for columns which turn out to vanish */
                *need_bits = (best != 0 && best + 8 > Pbits) ? best + 8 : 0;
            }
            goto cleanup;
        }

        for (c = 0; c < k; c++)
            sel[c] = !S->c[c].zero && kn_col_bits(S->c + c, Pbits) >= KN_MIN_SBITS;

        vals = _fmpz_vec_init(r * num);
        if (kn_values(vals, S, sel, k, g, r, P) == 0)
            break;

        _fmpz_vec_clear(vals, r * num);
        vals = NULL;

        /* many vanishing columns: either the leaves are (close to) true
           factors already, or the columns are structurally degenerate;
           leave this to other methods */
        if (++rounds >= 2)
            goto cleanup;
    }

    /* compact the selected columns */
    {
        slong * colb = flint_malloc(k * sizeof(slong));
        ncol = 0;
        for (c = 0; c < k; c++)
        {
            if (!sel[c])
                continue;
            for (i = 0; i < r; i++)
                fmpz_swap(vals + i * num + ncol, vals + i * num + c);
            colb[ncol++] = S->c[c].b;
        }
        nc = kn_slice_reduce(cls, vals, num, ncol, colb, r, P, want_bits, kw, kdelta);
        flint_free(colb);
    }

cleanup:
    if (vals != NULL)
        _fmpz_vec_clear(vals, r * S->num);
    flint_free(sel);
    return nc;
}

/*
    Mixed columns: each column is a random combination, with multipliers
    below 2^16, of up to KN_MIX coefficients (all candidates which fit the
    precision). The first few power sums of the roots can satisfy
    structural relations on special inputs (compositions, abelian Galois
    groups) that random combinations of many coefficients do not. The
    bound of a mixture is the same combination of the CLD bounds.
*/
#define KN_MIX 32

static slong
_knapsack_classes_mixed(slong * cls, kn_cands_struct * S,
                  const fmpz_poly_struct * g, slong r, const fmpz_t P,
                  slong want_bits, int kw, double kdelta)
{
    const slong Pbits = fmpz_bits(P) - 1;
    slong c, i, j, J = 0, num, ncol, nc = 0, colbits;
    int * sel;
    slong * idx;
    fmpz * vals, * mix;
    slong * colb;
    fmpz_t bnd, x;
    flint_rand_t state;

    kn_cands_extend(S, Pbits);
    num = S->num;
    sel = flint_calloc(num + 1, sizeof(int));
    idx = flint_malloc((num + 1) * sizeof(slong));

    /* candidates leaving room for the multipliers */
    for (c = 0; c < num && J < KN_MIX; c++)
        if (!S->c[c].zero && S->c[c].b + 3 + KN_MIN_SBITS + 22 <= Pbits)
        {
            sel[c] = 1;
            idx[J++] = c;
        }

    if (J < 2)
    {
        flint_free(sel);
        flint_free(idx);
        return 0;
    }

    vals = _fmpz_vec_init(r * num);
    kn_values(vals, S, sel, num, g, r, P);

    /* drop vanishing ones */
    for (i = 0, j = 0; i < J; i++)
        if (!S->c[idx[i]].zero)
            idx[j++] = idx[i];
    J = j;
    if (J < 2)
    {
        _fmpz_vec_clear(vals, r * num);
        flint_free(sel);
        flint_free(idx);
        return 0;
    }

    fmpz_init(bnd);
    fmpz_init(x);
    flint_rand_init(state);

    /* bound bits of one mixture (the same for all columns) */
    fmpz_zero(bnd);
    for (i = 0; i < J; i++)
    {
        fmpz_one(x);
        fmpz_mul_2exp(x, x, S->c[idx[i]].b + 16);
        fmpz_add(bnd, bnd, x);
    }
    colbits = fmpz_bits(bnd);

    ncol = (want_bits + (Pbits - 3 - colbits) - 1) / FLINT_MAX(Pbits - 3 - colbits, 1);
    ncol = FLINT_MAX(ncol, 1);
    if (Pbits - 3 - colbits < KN_MIN_SBITS || ncol > 64)
        goto cleanup;

    mix = _fmpz_vec_init(r * ncol);
    colb = flint_malloc(ncol * sizeof(slong));
    for (c = 0; c < ncol; c++)
    {
        ulong u[KN_MIX];
        for (i = 0; i < J; i++)
            u[i] = 1 + n_randint(state, 65535);
        for (j = 0; j < r; j++)
        {
            fmpz_zero(x);
            for (i = 0; i < J; i++)
                fmpz_addmul_ui(x, vals + j * num + idx[i], u[i]);
            fmpz_smod(mix + j * ncol + c, x, P);
        }
        colb[c] = colbits;
    }

    nc = kn_slice_reduce(cls, mix, ncol, ncol, colb, r, P, want_bits, kw, kdelta);

    _fmpz_vec_clear(mix, r * ncol);
    flint_free(colb);

cleanup:
    _fmpz_vec_clear(vals, r * num);
    flint_free(sel);
    flint_free(idx);
    fmpz_clear(bnd);
    fmpz_clear(x);
    flint_rand_clear(state);
    return nc;
}

/*
    The bit budget leaves a thin margin between the factor indicators and
    the end of the Gram-Schmidt profile; when the certificate cannot show
    any separation, retry once with a quarter more bits. If that fails too,
    or the certificate fails (large entries in the reduced basis, pointing
    to structural relations between the columns), retry with mixed
    columns.
*/
slong
_fmpz_poly_factor_knapsack_classes(slong * cls, const fmpz_poly_t f,
                    const fmpz_poly_struct * g, slong r, const fmpz_t P,
                    slong * need_bits)
{
    kn_cands_struct S;
    slong nc, want;
    int w;
    double delta;

    *need_bits = 0;

    /* the CLD bounds need f(0) != 0 (the factor x is removed beforehand) */
    if (fmpz_poly_degree(f) < 3 || r < 2 || fmpz_is_zero(f->coeffs + 0))
        return 0;

    kn_params(&want, &w, &delta, r);
    kn_cands_init(&S, f);

    nc = _knapsack_classes(cls, &S, g, r, P, want, w, delta, need_bits);

    if (nc == r && r >= 48)
        nc = _knapsack_classes(cls, &S, g, r, P, want + want / 4 + 32, w,
                               delta, need_bits);

    if ((nc == 0 || nc == r) && *need_bits == 0)
        nc = _knapsack_classes_mixed(cls, &S, g, r, P, want, w, delta);

    kn_cands_clear(&S);
    return nc;
}

#else

slong
_fmpz_poly_factor_knapsack_word(slong * cls, const ulong * A, const int * W,
                                slong r, slong K, int w, double delta)
{
    return 0;
}

slong
_fmpz_poly_factor_knapsack_classes(slong * cls, const fmpz_poly_t f,
                    const fmpz_poly_struct * g, slong r, const fmpz_t P,
                    slong * need_bits)
{
    *need_bits = 0;
    return 0;
}

#endif
