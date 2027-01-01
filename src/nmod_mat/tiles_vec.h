/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_MAT_TILES_VEC_H
#define NMOD_MAT_TILES_VEC_H

/*
    The arithmetic of the register tiles, shared by the matrix products
    (mul_tiles.c, which describes its kinds) and the triangular solves
    (solve_tri_tiles.c): sums of products a b modulo n in vector registers, for
    a prepared operand a (multiplied by R, in digits), then one reduction per
    sum, which divides it by R modulo n. This is for b < n and for sums of at
    most k products, where k is given to _nmod_mat_tiles_ctx_init, with a fold
    (or carry) after each K->F products.
*/

#include "nmod.h"
#include "nmod_mat.h"
#include "nmod_mat/impl.h"

#if NMOD_MAT_HAVE_TILES

#include "nmod_mat/mul_u64_vec.h"
#include "nmod_mat/mul_fp_vec.h"
#if NMOD_MAT_HAVE_MUL_U52
# include "nmod_poly/impl_ifma.h"
#endif

/* words of a prepared entry of A: its digits (two of those of D3 share a
   word on NEON) */
#if VMU_VL == 2
# define TILES_D3_WORDS 2
#else
# define TILES_D3_WORDS 3
#endif
#define TILES_WORDS(kind) \
    ((kind) == NMOD_MAT_TILES_D3 ? TILES_D3_WORDS \
     : (kind) == NMOD_MAT_TILES_D2 || (kind) == NMOD_MAT_TILES_I64 ? 2 : 1)

/* most csub steps in a reduction */
#define TILES_NC 5

/* the loops over the rows and vectors of a tile must be unrolled for its
   accumulators to be in registers */
#if defined(__clang__)
# define TILES_UNROLL _Pragma("clang loop unroll(full)")
#elif defined(__GNUC__)
# define TILES_UNROLL _Pragma("GCC unroll 8")
#else
# define TILES_UNROLL
#endif

typedef struct
{
    vmu_t n, n1, mask;          /* n, its high digit, mask of a digit */
    vmu_t cs[TILES_NC];            /* multiples of n for the final csubs */
    vmu_t fs[TILES_NC];            /* multiples of 2^32 n for the folds */
    vmu_t s, s32;               /* D2: bits of a digit, 32 - s */
    vmu_op ninv, on, on0, on1;  /* +-1/n modulo R, n and its digits */
    fpv fn, fninv, fc0, fshift; /* FP */
    slong F;                    /* products between two folds */
    int nc, nf;                 /* used entries of cs, fs */
    int more;                   /* D2, U52: one more step of REDC */
    int kind;
    int e;                      /* n = 2^e np with np odd (not for FP) */
    vmu_t np, em;               /* np, 2^e - 1 */
    vmu_op onp, onp1;           /* np and np >> 32 */
    vmu_t h;                    /* S32: floor(n / 2) */
    ulong hh;                   /* S32: see tiles_s32_red */
}
tiles_ctx_struct;

/* whether kind is available, and suitable for n */
int _nmod_mat_tiles_kind_suits(int kind, ulong n);

/* the context for sums of at most k products; returns the constant that
   multiplies the entries of A (not for FP: these are only centred) */
ulong _nmod_mat_tiles_ctx_init(tiles_ctx_struct * K, slong k, int kind,
                               nmod_t mod);

/* D3, D2, I64: the digits of t[0], ..., t[N - 1]; t may be the last N words
   of at. Other kinds: nothing to do, t = at */
FLINT_FORCE_INLINE void
tiles_split(ulong * at, const ulong * t, slong N, int kind, ulong n)
{
    slong i;

    if (kind == NMOD_MAT_TILES_D3)
    {
        const ulong mask = (UWORD(1) << 21) - 1;

        for (i = 0; i < N; i++)
        {
            const ulong x = t[i];
#if VMU_VL == 2
            at[2 * i] = (x & mask) | ((x << 11) & (mask << 32));
            at[2 * i + 1] = x >> 42;
#else
            at[3 * i] = x & mask;
            at[3 * i + 1] = (x >> 21) & mask;
            at[3 * i + 2] = x >> 42;
#endif
        }
    }
    else if (kind == NMOD_MAT_TILES_D2 || kind == NMOD_MAT_TILES_I64)
    {
        const int s = (kind == NMOD_MAT_TILES_I64)
                        ? 52 : (FLINT_BIT_COUNT(n) + 1) / 2;

        for (i = 0; i < N; i++)
        {
            const ulong x = t[i];
            at[2 * i] = x & ((UWORD(1) << s) - 1);
            at[2 * i + 1] = x >> s;
        }
    }
}

/* doubles in [2^52, 2^53) have the integer x - 2^52 in their low bits */
#define TILES_MAGIC52 UWORD(0x4330000000000000)
#if VMU_VL == 8
# define TILES_TO_FPV(x) _mm512_castsi512_pd(x)
# define TILES_TO_VMU(x) _mm512_castpd_si512(x)
# define TILES_CADD(x, y) _mm512_min_epu64(x, _mm512_add_epi64(x, y))
#elif VMU_VL == 4
# define TILES_TO_FPV(x) _mm256_castsi256_pd(x)
# define TILES_TO_VMU(x) _mm256_castpd_si256(x)
# define TILES_CADD(x, y) _mm256_castpd_si256(_mm256_blendv_pd( \
    TILES_TO_FPV(x), TILES_TO_FPV(_mm256_add_epi64(x, y)), TILES_TO_FPV(x)))
#else
# define TILES_TO_FPV(x) vreinterpretq_f64_u64(x)
# define TILES_TO_VMU(x) vreinterpretq_u64_f64(x)
# define TILES_CADD(x, y) vaddq_u64(x, vandq_u64(y, \
    vreinterpretq_u64_s64(vshrq_n_s64(vreinterpretq_s64_u64(x), 63))))
#endif

/* x + y - n if this is nonnegative, else x + y, for x, y < n < 2^64 */
FLINT_FORCE_INLINE vmu_t
tiles_addmod(vmu_t x, vmu_t y, vmu_t n)
{
    const vmu_t z = vmu_sub(n, y), w = vmu_sub(x, z);
#if VMU_VL == 8
    return _mm512_mask_add_epi64(w, _mm512_cmplt_epu64_mask(x, z), w, n);
#elif VMU_VL == 4
    const vmu_t s = vmu_set1(UWORD(1) << 63);
    return vmu_add(w, vmu_and(n, _mm256_cmpgt_epi64(_mm256_xor_si256(z, s),
                                                    _mm256_xor_si256(x, s))));
#else
    return vmu_add(w, vmu_and(n, vcltq_u64(x, z)));
#endif
}

/* one word *******************************************************************/

/*
    s = sum of a b < 2^64; csubs (on the high halves of the lanes, the
    subtracted multiples of 2^32 n having zero low halves) have brought it
    below 2^32 n, then with m = s / n mod 2^32, s - m n is divisible by 2^32
    and (s - m n) / 2^32 is in (-n, n): its low 32 bits are enough to correct
    it as n < 2^31. The argument even is K->e != 0, to be tested outside of the
    loops on the entries of a tile: compilers do not always move the test.
*/
FLINT_FORCE_INLINE vmu_t
tiles_u32_red(vmu_t s, const tiles_ctx_struct * K, int even)
{
    vmu_op m = vmu_mullo(vmu_narrow(s), K->ninv);
    vmu_t x = vmu_srli(vmu_sub(s, vmu_mul(m, K->on)), 32);
    x = vmu_min32(x, vmu_add32(x, K->n));
    if (even)
    {
        m = vmu_mullo(vmu_narrow(vmu_sub(s, x)), K->ninv);
        m = vmu_narrow(vmu_and(vmu_op_widen(m), K->em));
        x = vmu_mla(x, m, K->on);
        x = vmu_min32(x, vmu_sub32(x, K->n));
    }
    return x;
}

/* one word, signed products **************************************************/

#if VMU_VL == 8
# define TILES_BLEND_HI(x, y) _mm512_mask_blend_epi32(0xAAAA, x, y)
#elif VMU_VL == 4
# define TILES_BLEND_HI(x, y) _mm256_blend_epi32(x, y, 0xAA)
#else
# define TILES_BLEND_HI(x, y) vbslq_u64(vdupq_n_u64(0xFFFFFFFF), x, y)
#endif

/*
    With a centred, |a| <= h = floor(n / 2) < 2^31, and x = b - h, the products
    satisfy |a x| <= h^2 < 2^62. Their sum is 2^32 H + (s - 2^63), with s kept
    as an unsigned word: from s in [2^63, 2^63 + 2^32), there is room for F =
    floor((2^63 - 2^32) / h^2) >= 2 products. A fold moves the high half of s
    to H, which adds 2^31 too much to H, as does the use of the high half of s
    in the reduction.
*/
FLINT_FORCE_INLINE vmu_t
tiles_s32_mla(vmu_t s, vmu_t x, vmu_t a)
{
#if VMU_VL == 8
    return vmu_add(s, _mm512_mul_epi32(x, a));
#elif VMU_VL == 4
    return vmu_add(s, _mm256_mul_epi32(x, a));
#else
    return vreinterpretq_u64_s64(vmlal_s32(vreinterpretq_s64_u64(s),
                vreinterpret_s32_u32(vmovn_u64(x)),
                vreinterpret_s32_u32(vmovn_u64(a))));
#endif
}

FLINT_FORCE_INLINE void
tiles_s32_fold(vmu_t * s, vmu_t * H)
{
    *H = vmu_add(*H, vmu_srli(*s, 32));
    *s = TILES_BLEND_HI(*s, vmu_set1(UWORD(1) << 63));
}

/*
    The sum T of at most k products a b, for s starting from 2^63 + u, where u
    in [0, n) is h sum(a) modulo n, and H from hh - 2^31 f for f folds, where
    hh = Z n - 2^31 and Z = floor(k / 4) + 2: this makes the first quotient
    x = (T - m n) / 2^32 + Z n positive, since |T| <= k n^2 / 4 + n, and it is
    at most 2 Z n. The low halves of T and m n are equal, only the high ones
    are subtracted; the same in the second step, whose result is in
    (-n, 2 Z]. The argument even is as for tiles_u32_red.
*/
FLINT_FORCE_INLINE vmu_t
tiles_s32_red(vmu_t s, vmu_t H, const tiles_ctx_struct * K, int even)
{
    vmu_op m = vmu_mullo(vmu_narrow(s), K->ninv);
    vmu_t x = vmu_add(H, vmu_srli(s, 32));
    x = vmu_sub(x, vmu_srli(vmu_mul(m, K->onp), 32));
    m = vmu_mullo(vmu_narrow(x), K->ninv);
    x = vmu_sub(vmu_srli(x, 32), vmu_srli(vmu_mul(m, K->onp), 32));
    x = TILES_CADD(x, K->n);
    if (even)
    {
        m = vmu_mullo(vmu_narrow(vmu_sub(s, x)), K->ninv);
        m = vmu_narrow(vmu_and(vmu_op_widen(m), K->em));
        x = vmu_csub(vmu_mla(x, m, K->onp), K->n);
    }
    return x;
}

/* two digits *****************************************************************/

/*
    b = b1 2^s + b0, a the same: L, M, H accumulate a0 b0, a0 b1 + a1 b0,
    a1 b1. Every F products, the bits of L and M beyond s go to the next one,
    and those of H beyond 32 to Hh.
*/
FLINT_FORCE_INLINE void
tiles_d2_carry(vmu_t * L, vmu_t * M, vmu_t * H, vmu_t * Hh,
               const tiles_ctx_struct * K)
{
    *M = vmu_add(*M, vmu_srlv(*L, K->s));
    *L = vmu_and(*L, K->mask);
    *H = vmu_add(*H, vmu_srlv(*M, K->s));
    *M = vmu_and(*M, K->mask);
    *Hh = vmu_add(*Hh, vmu_srli(*H, 32));
    *H = vmu_and(*H, vmu_set1(UWORD(0xFFFFFFFF)));
}

/* each step adds the multiple m n of n that clears the low digit; csubs by
   K->cs must follow, then, for even n, tiles_d2_even with the low bits
   W = L + 2^s M of the sum */
FLINT_FORCE_INLINE vmu_t
tiles_d2_red(vmu_t L, vmu_t M, vmu_t H, vmu_t Hh, const tiles_ctx_struct * K)
{
    /* ninv = -1 / n mod 2^s */
    vmu_op m;
    vmu_t x;

    m = vmu_narrow(vmu_and(vmu_op_widen(
                vmu_mullo(vmu_narrow(L), K->ninv)), K->mask));
    x = vmu_srlv(vmu_mla(L, m, K->on0), K->s);
    x = vmu_mla(vmu_add(M, x), m, K->on1);

    m = vmu_narrow(vmu_and(vmu_op_widen(
                vmu_mullo(vmu_narrow(x), K->ninv)), K->mask));
    x = vmu_srlv(vmu_mla(x, m, K->on0), K->s);
    x = vmu_mla(vmu_add(H, x), m, K->on1);

    if (K->more)
    {
        m = vmu_narrow(vmu_and(vmu_op_widen(
                    vmu_mullo(vmu_narrow(x), K->ninv)), K->mask));
        x = vmu_srlv(vmu_mla(x, m, K->on0), K->s);
        x = vmu_mla(vmu_add(x, vmu_sllv(Hh, K->s32)), m, K->on1);
    }

    return x;
}

FLINT_FORCE_INLINE vmu_t
tiles_d2_even(vmu_t x, vmu_t W, const tiles_ctx_struct * K)
{
    vmu_op m = vmu_mullo(vmu_narrow(vmu_sub(x, W)), K->ninv);
    m = vmu_narrow(vmu_and(vmu_op_widen(m), K->em));
    x = vmu_add(vmu_mla(x, m, K->onp), vmu_slli(vmu_mul(m, K->onp1), 32));
    return vmu_csub(x, K->n);
}

/* three digits by two halves *************************************************/

#if !NMOD_MAT_HAVE_MUL_U52

/* x - y if this is nonnegative, else x - y + n, for x < 2^63 and x, y < n
   < 2^64 */
FLINT_FORCE_INLINE vmu_t
tiles_submod(vmu_t x, vmu_t y, vmu_t n)
{
    const vmu_t w = vmu_sub(x, y);
#if VMU_VL == 8
    return _mm512_mask_add_epi64(w, _mm512_cmplt_epu64_mask(x, y), w, n);
#elif VMU_VL == 4
    /* x < 2^63: the borrow is the high bit of y | w */
    return TILES_TO_VMU(_mm256_blendv_pd(TILES_TO_FPV(w),
                                         TILES_TO_FPV(vmu_add(w, n)),
                                         TILES_TO_FPV(vmu_or(y, w))));
#else
    return vmu_add(w, vmu_and(n, vcltq_u64(x, y)));
#endif
}

/*
    s0[i] += x a_i, s1[i] += xh a_i for the digits a_0, a_1, a_2 at p (on
    NEON, in the 32-bit lanes of a), x and xh being the halves of b.
*/
#if VMU_VL == 2
# define TILES_D3_MLA(s0, s1, x, xh, a) \
do { \
    s0[0] = vmlal_laneq_u32(s0[0], x, a, 0); \
    s0[1] = vmlal_laneq_u32(s0[1], x, a, 1); \
    s0[2] = vmlal_laneq_u32(s0[2], x, a, 2); \
    s1[0] = vmlal_laneq_u32(s1[0], xh, a, 0); \
    s1[1] = vmlal_laneq_u32(s1[1], xh, a, 1); \
    s1[2] = vmlal_laneq_u32(s1[2], xh, a, 2); \
} while (0)
# define TILES_D3_A(p) vreinterpretq_u32_u64(vmu_loadu(p))
typedef uint32x4_t tiles_d3_a;
#else
# if defined(__GNUC__)
/* the digit is broadcast in the same asm block as its two products: GCC
   otherwise loads the digits of all the rows first, and spills accumulators */
#  if VMU_VL == 8
#   define TILES_D3_REG "v"
#  else
#   define TILES_D3_REG "x"
#  endif
FLINT_FORCE_INLINE void
tiles_d3_mla2(vmu_t * s0, vmu_t * s1, vmu_t x, vmu_t xh, const ulong * p)
{
    vmu_t a, u;
    __asm__ ("vpbroadcastq %[p], %[a]\n\t"
             "vpmuludq %[a], %[x], %[u]\n\t"
             "vpaddq %[u], %[s0], %[s0]\n\t"
             "vpmuludq %[a], %[xh], %[u]\n\t"
             "vpaddq %[u], %[s1], %[s1]"
             : [s0] "+" TILES_D3_REG (*s0), [s1] "+" TILES_D3_REG (*s1),
               [a] "=&" TILES_D3_REG (a), [u] "=&" TILES_D3_REG (u)
             : [p] "m" (*p), [x] TILES_D3_REG (x), [xh] TILES_D3_REG (xh));
}
# else
FLINT_FORCE_INLINE void
tiles_d3_mla2(vmu_t * s0, vmu_t * s1, vmu_t x, vmu_t xh, const ulong * p)
{
    const vmu_t a = vmu_set1(*p);
    *s0 = vmu_mla(*s0, x, a);
    *s1 = vmu_mla(*s1, xh, a);
}
# endif
# define TILES_D3_MLA(s0, s1, x, xh, a) \
do { \
    tiles_d3_mla2(&s0[0], &s1[0], x, xh, a); \
    tiles_d3_mla2(&s0[1], &s1[1], x, xh, a + 1); \
    tiles_d3_mla2(&s0[2], &s1[2], x, xh, a + 2); \
} while (0)
# define TILES_D3_A(p) (p)
typedef const ulong * tiles_d3_a;
#endif

/*
    With a = a0 + 2^21 a1 + 2^42 a2 and b = b0 + 2^32 b1, L[i] and H[i]
    accumulate a_i b0 and a_i b1, below 2^62 for k <= 256: the sum T is

        (L[0] + 2^32 H[0]) + 2^21 (L[1] + 2^32 H[1]) + 2^42 (L[2] + 2^32 H[2]).

    Twice, a multiple of n that clears the low 21 bits is added, and the
    quotient by 2^21 of the first pair goes to the next one. In the last
    step, L[2] and m n0 have the same low 32 bits for m = L[2] / n mod 2^32
    and n = n0 + 2^32 n1, so that the last pair minus m n, divided by 2^32,
    is x - y with

        x = H[2] + floor(L[2] / 2^32),    y = m n1 + floor(m n0 / 2^32).

    Here y < n, and x < k n^2 / 2^74 + n / 2^31 < n, x < 2^63.
*/
FLINT_FORCE_INLINE vmu_t
tiles_d3_red(const vmu_t * L, const vmu_t * H, const tiles_ctx_struct * K)
{
    vmu_t lo = L[0], hi = H[0], x, y;
    vmu_op m;
    int i;

    /* the low 32 bits of the sum */
    const vmu_t W = vmu_add(lo, vmu_slli(L[1], 21));

    /* ninv = 1 / n, on = -1 / n mod 2^32 */
    TILES_UNROLL for (i = 1; i < 3; i++)
    {
        m = vmu_narrow(vmu_and(vmu_op_widen(
                            vmu_mullo(vmu_narrow(lo), K->on)), K->mask));
        lo = vmu_mla(lo, m, K->on0);
        hi = vmu_mla(hi, m, K->on1);
        lo = vmu_add(vmu_add(L[i], vmu_srli(lo, 21)),
                     vmu_slli(vmu_and(hi, K->mask), 11));
        hi = vmu_add(H[i], vmu_srli(hi, 21));
    }

    m = vmu_mullo(vmu_narrow(lo), K->ninv);
    x = vmu_add(hi, vmu_srli(lo, 32));
    y = vmu_mla(vmu_srli(vmu_mul(m, K->on0), 32), m, K->on1);
    x = tiles_submod(x, y, K->n);

    if (K->e)
    {
        m = vmu_mullo(vmu_narrow(vmu_sub(W, x)), K->ninv);
        m = vmu_narrow(vmu_and(vmu_op_widen(m), K->em));
        y = vmu_add(vmu_mul(m, K->on0), vmu_slli(vmu_mul(m, K->on1), 32));
        x = tiles_addmod(x, y, K->n);
    }

    return x;
}

#endif

/* double precision ***********************************************************/

/*
    With a balanced to |a| <= n / 2 and x = b - h for h = floor(n / 2), the
    products satisfy |a x| <= n^2 / 4. Let 2^e be the unit in the last place
    of S, which starts from C0 = 3 2^(e + 51): as long as the sum of the |a
    x| is below 2^(e + 51), S stays in the binade of C0, and S + a x, fused,
    adds a multiple H of 2^e with |a x - H| <= 2^(e - 1). The difference S -
    S' = -H of the old and new values is exact, and so is the fused a x - H,
    which goes to L. The sum of the products is (S - C0) + L.

    Each F products (at most 2^(53 - bits of n)) and at the end, S - C0 is reduced
    into L, then L to (-0.51 n, 0.51 n) or so. The missing h sum(a) is a
    constant for each row of A, from which L starts.
*/

/* b - h, for the integer b */
FLINT_FORCE_INLINE fpv
tiles_fp_shift(vmu_t b, const tiles_ctx_struct * K)
{
    /* fshift = 2^52 + h */
    return fpv_sub(TILES_TO_FPV(vmu_add(b, vmu_set1(TILES_MAGIC52))),
                   K->fshift);
}

FLINT_FORCE_INLINE void
tiles_fp_mla(fpv * S, fpv * L, fpv a, fpv x)
{
    const fpv y = fpv_fmadd(a, x, *S);
    *L = fpv_add(*L, fpv_fmadd(a, x, fpv_sub(*S, y)));
    *S = y;
}

FLINT_FORCE_INLINE void
tiles_fp_fold(fpv * S, fpv * L, const tiles_ctx_struct * K)
{
    fpv x = fpv_sub(*S, K->fc0);
    x = fpv_add(*L, fpv_reduce_pm1n(x, K->fn, K->fninv));
    *L = fpv_reduce_pm1n(x, K->fn, K->fninv);
    *S = K->fc0;
}

/* after a fold, |L| < 0.51 n: to integers, with n added to the negative
   ones */
FLINT_FORCE_INLINE vmu_t
tiles_fp_red(fpv L, const tiles_ctx_struct * K)
{
    const fpv magic = fpv_set1(FPV_RND_MAGIC);
    const vmu_t x = vmu_sub(TILES_TO_VMU(fpv_add(L, magic)),
                            TILES_TO_VMU(magic));
    return TILES_CADD(x, K->n);
}

#if NMOD_MAT_HAVE_MUL_U52

/* IFMA, 52 bits **************************************************************/

/* lo + 2^52 hi: with m = lo / n mod 2^52, x = hi + (lo >> 52) - (m n >> 52) is
   in (-n, k n^2 / 2^52]. When this exceeds 4 n, x + n gets a second step
   (R = 2^104), whose result is in (-n, n). csubs by K->cs must follow, then,
   for even n, tiles_u52_even */
FLINT_FORCE_INLINE vmu_t
tiles_u52_red(vmu_t lo, vmu_t hi, const tiles_ctx_struct * K)
{
    vmu_t m = IFMA_LO(vmu_zero(), lo, K->ninv);
    vmu_t x = vmu_add(hi, vmu_srli(lo, 52));
    x = vmu_sub(x, IFMA_HI(vmu_zero(), m, K->np));
    if (K->more)
    {
        x = vmu_add(x, K->n);
        m = IFMA_LO(vmu_zero(), x, K->ninv);
        x = vmu_sub(vmu_srli(x, 52), IFMA_HI(vmu_zero(), m, K->np));
    }
    return _mm512_min_epu64(x, vmu_add(x, K->n));
}

FLINT_FORCE_INLINE vmu_t
tiles_u52_even(vmu_t x, vmu_t lo, const tiles_ctx_struct * K)
{
    vmu_t m = IFMA_LO(vmu_zero(), vmu_sub(lo, x), K->ninv);
    x = IFMA_LO(x, vmu_and(m, K->em), K->np);
    return vmu_csub(x, K->n);
}

/* IFMA, 64 bits **************************************************************/

/* digits of 52 and 12 bits (the multiply-adds read the low 52 bits of their
   operands: x stands for its low digit) */
FLINT_FORCE_INLINE void
tiles_i64_mla(vmu_t * L, vmu_t * M, vmu_t * H, vmu_t x, vmu_t x1, vmu_t a0,
              vmu_t a1)
{
    *L = IFMA_LO(*L, x, a0);
    *M = IFMA_LO(IFMA_LO(IFMA_HI(*M, x, a0), x, a1), x1, a0);
    *H = IFMA_LO(IFMA_HI(IFMA_HI(*H, x, a1), x1, a0), x1, a1);
}

/* two steps of REDC, sum below n + 2^40 */
FLINT_FORCE_INLINE vmu_t
tiles_i64_red(vmu_t L, vmu_t M, vmu_t H, const tiles_ctx_struct * K)
{
    /* ninv = -1 / n mod 2^52 */
    const vmu_t z = vmu_zero();
    vmu_t m, x, y;

    m = IFMA_LO(z, L, K->ninv);
    x = vmu_srli(IFMA_LO(L, m, K->np), 52);
    x = vmu_add(x, IFMA_LO(IFMA_HI(M, m, K->np), m, K->n1));
    y = IFMA_HI(H, m, K->n1);

    m = IFMA_LO(z, x, K->ninv);
    x = vmu_srli(IFMA_LO(x, m, K->np), 52);
    x = vmu_add(x, IFMA_LO(IFMA_HI(y, m, K->np), m, K->n1));
    y = vmu_slli(IFMA_HI(z, m, K->n1), 52);
    x = vmu_add(x, y);

    /* the sum may pass 2^64 by less than n + 2^40 when n is close to it */
    x = _mm512_mask_sub_epi64(x, _mm512_cmplt_epu64_mask(x, y)
                                  | _mm512_cmpge_epu64_mask(x, K->n), x, K->n);
    if (K->e)
    {
        m = vmu_and(IFMA_LO(z, vmu_sub(x, L), K->ninv), K->em);
        y = vmu_add(IFMA_LO(z, m, K->np),
                    vmu_slli(IFMA_LO(IFMA_HI(z, m, K->np), m, K->n1), 52));
        x = tiles_addmod(x, y, K->n);
    }

    return x;
}

#endif

#endif /* NMOD_MAT_HAVE_TILES */

#endif
