/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
   AVX-512 IFMA kernel template, included from ll_miller.c with NL (2 to 5
   limbs of 52 bits), G (vectors of 8 bases interleaved) and FN(x) defined.

   Montgomery arithmetic with R = 2^(52 NL) and 4n < R (n < 2^102, 2^154,
   2^206, 2^258 for NL = 2, 3, 4, 5).  Residues are kept lazily in [0, 2n):
   for a, b < 2n, (ab + mn)/R < (4n^2 + Rn)/R < 2n.  Products accumulate in
   unnormalized 64-bit lanes (vpmadd52luq/huq add 52-bit halves), so no carry
   propagation is needed until the end of each reduction.
*/

#define LO_(acc, a, b) _mm512_madd52lo_epu64(acc, a, b)
#define HI_(acc, a, b) _mm512_madd52hi_epu64(acc, a, b)

typedef struct { __m512i n[NL], ninv, mask, one[NL], mone[NL], r2[NL]; } FN(ctx);

FLINT_FORCE_INLINE void
FN(redc)(__m512i r[NL], __m512i t[2 * NL], const FN(ctx) * C)
{
    const __m512i z = _mm512_setzero_si512();
    int i, j;
    for (i = 0; i < NL; i++)
    {
        __m512i m = LO_(z, t[i], C->ninv);
        for (j = 0; j < NL; j++)
        {
            t[i + j] = LO_(t[i + j], m, C->n[j]);
            t[i + j + 1] = HI_(t[i + j + 1], m, C->n[j]);
        }
        t[i + 1] = _mm512_add_epi64(t[i + 1], _mm512_srli_epi64(t[i], 52));
    }
    for (j = NL; j < 2 * NL - 1; j++)
    {
        r[j - NL] = _mm512_and_si512(t[j], C->mask);
        t[j + 1] = _mm512_add_epi64(t[j + 1], _mm512_srli_epi64(t[j], 52));
    }
    r[NL - 1] = t[2 * NL - 1];
}

FLINT_FORCE_INLINE void
FN(mul)(__m512i r[][NL], __m512i a[][NL], __m512i b[][NL], const FN(ctx) * C)
{
    const __m512i z = _mm512_setzero_si512();
    __m512i t[G][2 * NL];
    int g, i, j;
    for (g = 0; g < G; g++)
    {
        for (i = 0; i < 2 * NL; i++)
            t[g][i] = z;
        for (i = 0; i < NL; i++)
            for (j = 0; j < NL; j++)
            {
                t[g][i + j] = LO_(t[g][i + j], a[g][i], b[g][j]);
                t[g][i + j + 1] = HI_(t[g][i + j + 1], a[g][i], b[g][j]);
            }
    }
    for (g = 0; g < G; g++)
        FN(redc)(r[g], t[g], C);
}

FLINT_FORCE_INLINE void
FN(sqr)(__m512i r[][NL], __m512i a[][NL], const FN(ctx) * C)
{
    const __m512i z = _mm512_setzero_si512();
    __m512i t[G][2 * NL];
    int g, i, j;
    for (g = 0; g < G; g++)
    {
        for (i = 0; i < 2 * NL; i++)
            t[g][i] = z;
        for (i = 0; i < NL; i++)
            for (j = i + 1; j < NL; j++)
            {
                t[g][i + j] = LO_(t[g][i + j], a[g][i], a[g][j]);
                t[g][i + j + 1] = HI_(t[g][i + j + 1], a[g][i], a[g][j]);
            }
        for (i = 1; i < 2 * NL; i++)
            t[g][i] = _mm512_add_epi64(t[g][i], t[g][i]);
        for (i = 0; i < NL; i++)
        {
            t[g][2 * i] = LO_(t[g][2 * i], a[g][i], a[g][i]);
            t[g][2 * i + 1] = HI_(t[g][2 * i + 1], a[g][i], a[g][i]);
        }
    }
    for (g = 0; g < G; g++)
        FN(redc)(r[g], t[g], C);
}

/* [0, 2n) -> [0, n) */
FLINT_FORCE_INLINE void
FN(canon)(__m512i x[NL], const FN(ctx) * C)
{
    __m512i d[NL], bw = _mm512_setzero_si512();
    __mmask8 k;
    int j;
    for (j = 0; j < NL; j++)
    {
        d[j] = _mm512_sub_epi64(_mm512_sub_epi64(x[j], C->n[j]), bw);
        bw = _mm512_srli_epi64(d[j], 63);
        if (j < NL - 1)
            d[j] = _mm512_and_si512(d[j], C->mask);
    }
    k = _mm512_cmpge_epi64_mask(d[NL - 1], _mm512_setzero_si512());
    for (j = 0; j < NL; j++)
        x[j] = _mm512_mask_mov_epi64(x[j], k, d[j]);
}

FLINT_FORCE_INLINE __mmask8
FN(eq)(__m512i x[NL], const __m512i y[NL])
{
    __mmask8 k = 0xFF;
    int j;
    for (j = 0; j < NL; j++)
        k &= _mm512_cmpeq_epi64_mask(x[j], y[j]);
    return k;
}

/* broadcast the 52-bit limbs of the nlimbs-limb integer x */
static void
FN(set)(__m512i v[NL], const ulong * x, slong nlimbs)
{
    ulong xx[N_LL_MILLER_MAXLIMBS + 1];
    slong j;
    for (j = 0; j <= N_LL_MILLER_MAXLIMBS; j++)
        xx[j] = (j < nlimbs) ? x[j] : 0;
    for (j = 0; j < NL; j++)
    {
        slong k = (52 * j) / FLINT_BITS, o = (52 * j) % FLINT_BITS;
        ulong l = xx[k] >> o;
        if (o > FLINT_BITS - 52)
            l |= xx[k + 1] << (FLINT_BITS - o);
        v[j] = _mm512_set1_epi64((long long) (l & N_LL_M52));
    }
}

static void
FN(setup)(FN(ctx) * C, const n_ll_miller_struct * P)
{
    ulong rm[N_LL_MILLER_MAXLIMBS], r2[N_LL_MILLER_MAXLIMBS], mone[N_LL_MILLER_MAXLIMBS];
    slong nl = P->nlimbs;
    _n_ll_miller_pow2_mod(rm, 52 * NL, P->n, nl);
    _n_ll_miller_pow2_mod(r2, 2 * 52 * NL, P->n, nl);
    mpn_sub_n(mone, P->n, rm, nl);
    FN(set)(C->n, P->n, nl);
    FN(set)(C->one, rm, nl);
    FN(set)(C->mone, mone, nl);
    FN(set)(C->r2, r2, nl);
    C->ninv = _mm512_set1_epi64((long long) ((-n_binvert(P->n[0])) & N_LL_M52));
    C->mask = _mm512_set1_epi64((long long) N_LL_M52);
}

/* 8 G bases at b; returns the bit mask of the bases that pass */
static ulong
FN(group)(const n_ll_miller_struct * P, const FN(ctx) * C, const ulong * b)
{
    __m512i x[G][NL], T[N_LL_MILLER_TAB][G][NL], sq[G][NL], c[G][NL];
    __mmask8 ok[G];
    ulong pass = 0;
    int g, k, j, all;

    for (g = 0; g < G; g++)
    {
        x[g][0] = _mm512_loadu_si512((const void *) (b + 8 * g));
        for (j = 1; j < NL; j++)
            x[g][j] = _mm512_setzero_si512();
        for (j = 0; j < NL; j++)
            c[g][j] = C->r2[j];
    }

    /* odd powers b, b^3, ..., b^(2^w - 1) in Montgomery form */
    FN(mul)(T[0], x, c, C);
    FN(sqr)(sq, T[0], C);
    for (k = 1; k < N_LL_MILLER_TAB; k++)
        FN(mul)(T[k], T[k - 1], sq, C);

    for (g = 0; g < G; g++)
        for (j = 0; j < NL; j++)
            x[g][j] = T[P->d0 >> 1][g][j];
    for (k = 0; k < P->nsteps; k++)
    {
        for (j = 0; j < P->sq[k]; j++)
            FN(sqr)(x, x, C);
        if (P->dig[k])
            FN(mul)(x, x, T[P->dig[k] >> 1], C);
    }

    for (g = 0; g < G; g++)
    {
        FN(canon)(x[g], C);
        ok[g] = FN(eq)(x[g], C->one) | FN(eq)(x[g], C->mone);
    }
    for (j = 1; j < P->s; j++)
    {
        for (all = 1, g = 0; g < G; g++)
            all &= (ok[g] == 0xFF);
        if (all)
            break;
        FN(sqr)(x, x, C);
        for (g = 0; g < G; g++)
        {
            FN(canon)(x[g], C);
            ok[g] |= FN(eq)(x[g], C->mone);
        }
    }
    for (g = 0; g < G; g++)
        pass |= ((ulong) ok[g]) << (8 * g);
    return pass;
}

/* does the group of bases starting at index i pass? */
static int
FN(group_ok)(const n_ll_miller_struct * P, const FN(ctx) * C, slong i)
{
    ulong buf[8 * G];
    const ulong full = (G == 8) ? ~UWORD(0) : (UWORD(1) << (8 * G)) - 1;
    slong j;
    for (j = 0; j < 8 * G; j++)              /* pad with the last base */
        buf[j] = P->bases[FLINT_MIN(i + j, P->nb - 1)];
    return FN(group)(P, C, buf) == full;
}

typedef struct
{
    const n_ll_miller_struct * P;
    const FN(ctx) * C;
    unsigned char * ok;
}
FN(work_t);

static void
FN(worker)(slong i, void * arg)
{
    FN(work_t) * w = (FN(work_t) *) arg;
    w->ok[i] = FN(group_ok)(w->P, w->C, i * 8 * G);
}

static int
FN(miller)(const n_ll_miller_struct * P, slong threads)
{
    FN(ctx) C;
    slong i, ngroups = (P->nb + 8 * G - 1) / (8 * G);
    int result = 1;

    FN(setup)(&C, P);

    if (threads <= 1 || ngroups <= 1)
    {
        for (i = 0; i < ngroups; i++)
            if (!FN(group_ok)(P, &C, i * 8 * G))
                return 0;
    }
    else
    {
        /* every group is tested (the caller has done a base-2 test, so
           early exits matter little); each writes its own status */
        FN(work_t) w;
        unsigned char * ok = flint_malloc(ngroups);
        w.P = P;
        w.C = &C;
        w.ok = ok;
        flint_parallel_do(FN(worker), &w, ngroups, threads, FLINT_PARALLEL_STRIDED);
        for (i = 0; i < ngroups; i++)
            result &= ok[i];
        flint_free(ok);
    }
    return result;
}

#undef LO_
#undef HI_
