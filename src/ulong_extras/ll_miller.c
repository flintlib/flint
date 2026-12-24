/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "longlong.h"
#include "mpn_extras.h"
#include "ulong_extras.h"
#include "ll_mont2.h"
#include "ll_miller.h"

#if N_LL_MILLER_HAVE_IFMA
#include <immintrin.h>
#endif

#define N_LL_M52 UWORD(0xFFFFFFFFFFFFF)

void
_n_ll_miller_pow2_mod(nn_ptr r, slong e, nn_srcptr n, slong nlimbs)
{
    ulong num[10], quot[10];
    slong len = e / FLINT_BITS + 1, i;

    FLINT_ASSERT(n[nlimbs - 1] != 0 && len <= 9);
    for (i = 0; i < len; i++)
        num[i] = 0;
    num[len - 1] = UWORD(1) << (e % FLINT_BITS);
    if (len < nlimbs)                        /* 2^e < n */
    {
        for (i = 0; i < nlimbs; i++)
            r[i] = (i < len) ? num[i] : 0;
        return;
    }
    flint_mpn_tdiv_qr(quot, r, num, len, n, nlimbs);
}

slong
_n_ll_miller_bases(const ulong ** bases, nn_srcptr n, slong nlimbs)
{
    const ulong * primes;
    double L;
    ulong bound, lo, hi;
    slong nb;

    /* ln n from the top two limbs (relative error ~2^-52, far inside the
       margin below); summing all limbs would overflow above 1024 bits */
    L = ldexp((double) n[nlimbs - 1], FLINT_BITS) + (double) n[nlimbs - 2];
    L = log(L) + (nlimbs - 2) * FLINT_BITS * 0.6931471805599453;
    bound = (ulong) (L * L * (1.0 + 1e-10)) + 1;
    n_prime_pi_bounds(&lo, &hi, bound);
    primes = n_primes_arr_readonly(hi + 2);
    for (nb = 0; primes[nb] <= bound; nb++)
        ;
    *bases = primes;
    return nb;
}

void
_n_ll_miller_init_mpn(n_ll_miller_struct * P, nn_srcptr n, slong nlimbs,
                      const ulong * bases, slong nb)
{
    slong bits, i, tl, s, sl, sb;
    int first = 1, pend = 0;
    ulong * t = P->t;

    FLINT_ASSERT(nlimbs >= 2 && nlimbs <= N_LL_MILLER_MAXLIMBS);
    FLINT_ASSERT(n[nlimbs - 1] != 0 && (n[0] & 1));

    for (i = 0; i < nlimbs; i++)
        P->n[i] = t[i] = n[i];
    P->nlimbs = nlimbs;
    P->bases = bases;
    P->nb = nb;

    /* n - 1 = 2^s t with t odd (n odd, n > 1) */
    t[0] -= 1;
    for (sl = 0; t[sl] == 0; sl++)
        ;
    sb = flint_ctz(t[sl]);
    s = sl * FLINT_BITS + sb;
    tl = nlimbs - sl;
    for (i = 0; i < tl; i++)
        t[i] = t[i + sl];
    for (i = tl; i < nlimbs; i++)
        t[i] = 0;
    if (sb != 0)
        mpn_rshift(t, t, tl, sb);
    while (tl > 1 && t[tl - 1] == 0)
        tl--;
    P->s = s;

    bits = (tl - 1) * FLINT_BITS + FLINT_BIT_COUNT(t[tl - 1]);

#define TBIT(k) ((t[(k) / FLINT_BITS] >> ((k) % FLINT_BITS)) & 1)

    /* left-to-right sliding window of width N_LL_MILLER_WINDOW */
    P->nsteps = 0;
    i = bits - 1;
    while (i >= 0)
    {
        slong j, k;
        int d;

        if (!TBIT(i))
        {
            pend++;
            i--;
            continue;
        }
        j = FLINT_MAX(i - N_LL_MILLER_WINDOW + 1, 0);
        while (!TBIT(j))
            j++;
        for (d = 0, k = i; k >= j; k--)
            d = 2 * d + (int) TBIT(k);
        if (first)
        {
            P->d0 = d;
            first = 0;
            pend = 0;
        }
        else
        {
            pend += i - j + 1;
            P->sq[P->nsteps] = pend;
            P->dig[P->nsteps] = d;
            P->nsteps++;
            pend = 0;
        }
        i = j - 1;
    }
    if (pend)
    {
        P->sq[P->nsteps] = pend;
        P->dig[P->nsteps] = 0;
        P->nsteps++;
    }
#undef TBIT
}

void
_n_ll_miller_init(n_ll_miller_struct * P, ulong nhi, ulong nlo,
                  const ulong * bases, slong nb)
{
    ulong n[2];
    n[0] = nlo;
    n[1] = nhi;
    _n_ll_miller_init_mpn(P, n, 2, bases, nb);
}

/* Portable kernel ***********************************************************/

/*
   Montgomery reduction of {p3,p2,p1,p0} without the final subtraction, for
   n < B^2/4 and an input below 4n^2: the result is below 2n (lazy).
*/
#define LL_REDC_2_LAZY(r1, r0, p3, p2, p1, p0, n1, n0, np)                  \
    do {                                                                    \
        ulong __T3 = (p3), __T2 = (p2), __T1 = (p1), __T0 = (p0);           \
        ulong __m, __h, __l, __cy;                                          \
                                                                            \
        __m = __T0 * (np);                                                  \
        umul_ppmm(__h, __l, __m, (n0));                                     \
        add_ssaaaa(__cy, __T0, 0, __T0, __h, __l);                          \
        umul_ppmm(__h, __l, __m, (n1));                                     \
        add_ssaaaa(__h, __l, __h, __l, 0, __cy);                            \
        add_sssaaaaaa(__T3, __T2, __T1, __T3, __T2, __T1, 0, __h, __l);     \
                                                                            \
        __m = __T1 * (np);                                                  \
        umul_ppmm(__h, __l, __m, (n0));                                     \
        add_ssaaaa(__cy, __T1, 0, __T1, __h, __l);                          \
        umul_ppmm(__h, __l, __m, (n1));                                     \
        add_ssaaaa(__h, __l, __h, __l, 0, __cy);                            \
        add_ssaaaa(__T3, __T2, __T3, __T2, __h, __l);                       \
                                                                            \
        (r1) = __T3;                                                        \
        (r0) = __T2;                                                        \
    } while (0)

#define LL_MULMOD_LAZY(r1, r0, a1, a0, b1, b0, n1, n0, np)                  \
    do {                                                                    \
        ulong __q3, __q2, __q1, __q0;                                       \
        FLINT_MPN_MUL_2X2(__q3, __q2, __q1, __q0, a1, a0, b1, b0);          \
        LL_REDC_2_LAZY(r1, r0, __q3, __q2, __q1, __q0, n1, n0, np);         \
    } while (0)

#define LL_SQRMOD_LAZY(r1, r0, a1, a0, n1, n0, np)                          \
    do {                                                                    \
        ulong __q3, __q2, __q1, __q0;                                       \
        FLINT_MPN_SQR_2X2(__q3, __q2, __q1, __q0, a1, a0);                  \
        LL_REDC_2_LAZY(r1, r0, __q3, __q2, __q1, __q0, n1, n0, np);         \
    } while (0)

/* two bases at a time; lazy residues in [0, 2n) when n < B^2/4, canonical
   residues (with the branching LL_MULMOD of ll_mont2.h) otherwise */
#define SC_K 2

#define SC_KERNEL(NAME, MUL, SQR, LAZY)                                       \
static ulong                                                                  \
NAME(const n_ll_miller_struct * P, const ll_mont_t M, const ulong * b)        \
{                                                                             \
    ulong x[SC_K][2], T[N_LL_MILLER_TAB][SC_K][2], sq[SC_K][2];               \
    ulong n1 = M->n1, n0 = M->n0, np = M->np, mone[2], ok = 0;                \
    int k, i, j;                                                              \
                                                                              \
    sub_ddmmss(mone[1], mone[0], n1, n0, M->one[1], M->one[0]);              \
    for (k = 0; k < SC_K; k++)                                                \
        MUL(T[0][k][1], T[0][k][0], 0, b[k], M->R2[1], M->R2[0], n1, n0, np); \
    for (k = 0; k < SC_K; k++)                                                \
        SQR(sq[k][1], sq[k][0], T[0][k][1], T[0][k][0], n1, n0, np);          \
    for (i = 1; i < N_LL_MILLER_TAB; i++)                                     \
        for (k = 0; k < SC_K; k++)                                            \
            MUL(T[i][k][1], T[i][k][0], T[i - 1][k][1], T[i - 1][k][0],       \
                sq[k][1], sq[k][0], n1, n0, np);                              \
                                                                              \
    for (k = 0; k < SC_K; k++)                                                \
    {                                                                         \
        x[k][0] = T[P->d0 >> 1][k][0];                                        \
        x[k][1] = T[P->d0 >> 1][k][1];                                        \
    }                                                                         \
    for (i = 0; i < P->nsteps; i++)                                           \
    {                                                                         \
        for (j = 0; j < P->sq[i]; j++)                                        \
            for (k = 0; k < SC_K; k++)                                        \
                SQR(x[k][1], x[k][0], x[k][1], x[k][0], n1, n0, np);          \
        if (P->dig[i])                                                        \
            for (k = 0; k < SC_K; k++)                                        \
                MUL(x[k][1], x[k][0], x[k][1], x[k][0],                       \
                    T[P->dig[i] >> 1][k][1], T[P->dig[i] >> 1][k][0],         \
                    n1, n0, np);                                              \
    }                                                                         \
                                                                              \
    for (j = 0; ; j++)                                                        \
    {                                                                         \
        for (k = 0; k < SC_K; k++)                                            \
        {                                                                     \
            if (LAZY && (x[k][1] > n1 || (x[k][1] == n1 && x[k][0] >= n0)))   \
                sub_ddmmss(x[k][1], x[k][0], x[k][1], x[k][0], n1, n0);       \
            if (x[k][0] == mone[0] && x[k][1] == mone[1])                     \
                ok |= UWORD(1) << k;                                          \
            if (j == 0 && x[k][0] == M->one[0] && x[k][1] == M->one[1])       \
                ok |= UWORD(1) << k;                                          \
        }                                                                     \
        if (j + 1 >= P->s || ok == (UWORD(1) << SC_K) - 1)                    \
            break;                                                            \
        for (k = 0; k < SC_K; k++)                                            \
            SQR(x[k][1], x[k][0], x[k][1], x[k][0], n1, n0, np);              \
    }                                                                         \
    return ok;                                                                \
}

SC_KERNEL(_n_ll_miller_sc_lazy, LL_MULMOD_LAZY, LL_SQRMOD_LAZY, 1)
SC_KERNEL(_n_ll_miller_sc_canon, LL_MULMOD, LL_SQRMOD, 0)

int
_n_ll_miller_scalar(const n_ll_miller_struct * P)
{
    ll_mont_t M;
    ulong buf[SC_K], pass;
    int lazy = (P->n[1] >> (FLINT_BITS - 2)) == 0;    /* n < B^2 / 4 */
    slong i, j;

    ll_mont_init(M, P->n[1], P->n[0]);
    for (i = 0; i < P->nb; i += SC_K)
    {
        for (j = 0; j < SC_K; j++)
            buf[j] = P->bases[FLINT_MIN(i + j, P->nb - 1)];
        pass = lazy ? _n_ll_miller_sc_lazy(P, M, buf) : _n_ll_miller_sc_canon(P, M, buf);
        if (pass != (UWORD(1) << SC_K) - 1)
            return 0;
    }
    return 1;
}

/* AVX-512 IFMA kernels *******************************************************/

#if N_LL_MILLER_HAVE_IFMA
#include "thread_support.h"

#define NL 2
#define G 4
#define FN(x) _n_ll_miller_ifma2_##x
#include "ll_miller_ifma_impl.h"
#undef NL
#undef G
#undef FN

#define NL 2
#define G 2
#define FN(x) _n_ll_miller_ifma2s_##x
#include "ll_miller_ifma_impl.h"
#undef NL
#undef G
#undef FN

#define NL 3
#define G 4
#define FN(x) _n_ll_miller_ifma3_##x
#include "ll_miller_ifma_impl.h"
#undef NL
#undef G
#undef FN

#define NL 4
#define G 4
#define FN(x) _n_ll_miller_ifma4_##x
#include "ll_miller_ifma_impl.h"
#undef NL
#undef G
#undef FN

#define NL 5
#define G 4
#define FN(x) _n_ll_miller_ifma5_##x
#include "ll_miller_ifma_impl.h"
#undef NL
#undef G
#undef FN

int
_n_ll_miller_ifma(const n_ll_miller_struct * P, int nl, slong threads)
{
    slong bits = (P->nlimbs - 1) * FLINT_BITS + FLINT_BIT_COUNT(P->n[P->nlimbs - 1]);

    /* lazy Montgomery needs 4n < 2^(52 NL) */
    if (nl == 0)
        nl = (bits <= 102) ? 2 : (bits <= 154) ? 3 : (bits <= 206) ? 4 : 5;
    FLINT_ASSERT(bits <= 52 * nl - 2);

    switch (nl)
    {
        case 2: return _n_ll_miller_ifma2_miller(P, threads);
        case 3: return _n_ll_miller_ifma3_miller(P, threads);
        case 4: return _n_ll_miller_ifma4_miller(P, threads);
        default: return _n_ll_miller_ifma5_miller(P, threads);
    }
}

int
_n_ll_miller_ifma2s(const n_ll_miller_struct * P)
{
    FLINT_ASSERT(P->nlimbs == 2 && (P->n[1] >> 38) == 0);
    return _n_ll_miller_ifma2s_miller(P, 1);
}
#endif
