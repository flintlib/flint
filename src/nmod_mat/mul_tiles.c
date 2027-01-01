/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Matrix products A B, C + A B or C - A B over Z/nZ by register tiles that
    read B in place (or from a plain copy), with a single reduction per
    entry at the end, in vector registers.

    For a small inner dimension k, the other routines of nmod_mat_mul spend
    most of their time outside of the k products per entry: in the packing of
    the operands and, above all, in the reduction of the accumulated sums, by
    scalar code or with conversions to double precision. Here this is a
    Montgomery reduction (REDC): the entries of A are first multiplied by a
    power R of 2 modulo n (m k entries, with _nmod_vec_scalar_mul_nmod), and
    the sum of products is divided by R modulo n, which takes two to six
    multiplications and a conditional subtraction or more.

    The sums are accumulated in one of these ways, with the number of vector
    operations per product, then for the reduction of one vector (odd n):

    - U32, n < 2^31: a 32 x 32 -> 64-bit product and an addition, R = 2^32
      (2; 6 and more). When k (n - 1)^2 >= 2^64, conditional subtractions
      of multiples of 2^32 n keep the sums below 2^64, every 2 rows of B at
      31 bits, 12 rows at 30 bits.
    - LO26, with AVX512-IFMA, n < 2^26: the same with one vpmadd52luq,
      whose low part is the whole product (1; 6 and more).
    - U52, with AVX512-IFMA, n < 2^52: the sums of the low and of the high
      52 bits of the products, R = 2^52 (2; 7 and more).
    - FP, with a vector FMA, n < 2^50: the sums of the high and of the low
      parts of the products in double precision, both exact (4; 12). No REDC
      there: the parity of n does not matter.
    - D2, 2^32 < n < 2^61: digits of at most 31 bits, 4 products and
      additions in three accumulators, R = 2^(2s) or 2^(3s) for digits of s
      bits (8; 15 to 25).
    - D3, without AVX512-IFMA, 2^32 < n < 2^64: a in three digits of 21, 21
      and 22 bits, b in two halves of 32 bits, 6 products and additions in
      six accumulators, R = 2^74 (12, or 6 on NEON; 36).
    - I64, with AVX512-IFMA, n < 2^64: digits of 52 and 12 bits, 7
      multiply-adds in three accumulators, R = 2^104 (7; 15).

    Even n = 2^e n', with n' odd. A is multiplied by the constant that is R
    modulo n' and 1 modulo 2^e, so that the accumulated sum T is R times the
    result modulo n', and the result itself modulo 2^e. REDC modulo n' gives t
    with t = T / R modulo n', and the result is

        t + n' (((T - t) / n') mod 2^e),

    congruent to t modulo n' and to T modulo 2^e, up to one subtraction of n.
    This only uses the low bits of T, for about 6 more operations per vector
    of the output, and none per product. For these to be computed with a
    single product, D2 and D3 refuse the multiples of 2^32, and I64 those of
    2^52.

    This is single-threaded.
*/

#include <string.h>
#include "double_extras.h"
#include "nmod.h"
#include "nmod_vec.h"
#include "nmod_mat.h"
#include "nmod_mat/impl.h"

#if NMOD_MAT_HAVE_TILES

#include "nmod_mat/mul_u64_vec.h"
#include "nmod_mat/mul_fp_vec.h"
#if NMOD_MAT_HAVE_MUL_U52
# include "nmod_poly/impl_ifma.h"
#endif

/* rows of a tile */
#define TILES_R 4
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
/* rows of a tile for each kind: two rows of D3 take 12 of the 16 registers
   of AVX2 */
#define TILES_ROWS_MAX(kind) \
    ((kind) == NMOD_MAT_TILES_D3 && VMU_VL == 4 ? 2 : TILES_R)
/* most csub steps in a reduction */
#define TILES_NC 5
/* rows of B per call of the tiles (more go by chunks) */
#define TILES_K 256
/* A is prepared by blocks of about this many words, at least TILES_R rows */
#define TILES_BUF 512
/* the largest space for the prepared entries of A */
#define TILES_AT_LEN ((VMU_VL == 8 && !NMOD_MAT_HAVE_MUL_U52 ? 3 : 2) \
                      * TILES_R * TILES_K)
/* words of a block of columns of B, and its least number of columns: when
   read in place, and when copied */
#define TILES_BLOCK 3072
#define TILES_BLOCK_COLS 384
#define TILES_BLOCK_COPY 32768
#define TILES_BLOCK_COPY_COLS (12 * VMU_VL)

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
    slong F;                    /* rows between two folds */
    int nc, nf;                 /* used entries of cs, fs */
    int more;                   /* D2, U52: one more step of REDC */
    int kind;
    int e;                      /* n = 2^e np with np odd (not for FP) */
    vmu_t np, em;               /* np, 2^e - 1 */
    vmu_op onp, onp1;           /* np and np >> 32 */
}
tiles_ctx_struct;

/*
    A tile: the rows t < r of the outputs d (and of c, to be added, unless
    NULL), nv vectors of columns from column j, the last one with wl
    columns. The prepared entry of A of row t and index l is the word(s)
    from at[w (t k + l)], w = 1, 2 or 3; aux is only used by FP. r and nv
    are constants at each call site.
*/
#define TILES_ARGS ulong * const * d, const ulong * const * c, \
    const ulong * at, const double * aux, const ulong * b, slong stride, \
    slong k, slong j, slong wl, const tiles_ctx_struct * K, const int r, \
    const int nv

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

/*
    Whether a whole vector at p goes past the end of a page. A masked load or
    store whose masked-out lanes are in a page that the process has not used
    yet (or only read, for a store) is right, but takes 30 to 160 ns instead
    of less than 1 (Zen 4 and Sapphire Rapids), at each access since it does
    not make the page present. This happens for the last rows of a matrix at
    the end of its block of memory, and for a matrix just allocated. NEON has
    no masked accesses, and 256-bit masked stores are not used below.
*/
#if VMU_VL == 2
# define TILES_PAGE_CROSS(p) 0
#else
# define TILES_PAGE_CROSS(p) \
    ((((ulong) (p)) & 4095) > 4096 - VMU_VL * sizeof(ulong))
#endif

/* the vector v < nv from p, the last one with wl entries */
FLINT_FORCE_INLINE vmu_t
tiles_load(const ulong * p, int v, int nv, slong wl)
{
    if (v < nv - 1 || wl == VMU_VL)
        return vmu_loadu(p + VMU_VL * v);
    return vmu_loadu_mask(p + VMU_VL * v, vmu_mask(wl));
}

/* the same for the matrix C added to the product, whose rows may end at the
   end of a page (for B, see tiles_mul) */
FLINT_FORCE_INLINE vmu_t
tiles_load_c(const ulong * p, int v, int nv, slong wl)
{
    if (v == nv - 1 && wl != VMU_VL && TILES_PAGE_CROSS(p + VMU_VL * v))
    {
        ulong t[VMU_VL] = {0};
        slong i;
        for (i = 0; i < wl; i++)
            t[i] = p[VMU_VL * v + i];
        return vmu_loadu(t);
    }
    return tiles_load(p, v, nv, wl);
}

/* c + x (c NULL: x) to d, both canonical */
FLINT_FORCE_INLINE void
tiles_store(ulong * d, const ulong * c, vmu_t x, int v, int nv, slong wl,
            vmu_t n)
{
    if (c != NULL)
        x = vmu_csub(vmu_add(x, tiles_load_c(c, v, nv, wl)), n);

    if (v < nv - 1 || wl == VMU_VL)
        vmu_storeu(d + VMU_VL * v, x);
#if VMU_VL == 8
    else if (!TILES_PAGE_CROSS(d + VMU_VL * v))
        _mm512_mask_storeu_epi64((void *) (d + VMU_VL * v), vmu_mask(wl), x);
#endif
    else
    {
        ulong t[VMU_VL];
        slong i;
        vmu_storeu(t, x);
        for (i = 0; i < wl; i++)
            d[VMU_VL * v + i] = t[i];
    }
}

#define TILES_FOR(t, v) \
    TILES_UNROLL for (t = 0; t < r; t++) TILES_UNROLL for (v = 0; v < nv; v++)
#define TILES_STORE(x) tiles_store(d[t] + j, (c == NULL) ? NULL : c[t] + j, \
                                   x, v, nv, wl, K->n)

/* one-word products **********************************************************/

#define TILES_MLA_U32(s, x, y) vmu_mla(s, x, y)
#if NMOD_MAT_HAVE_MUL_U52
# define TILES_MLA_LO26(s, x, y) IFMA_LO(s, x, y)
#endif

/*
    s = sum of a b < 2^64; the csubs (on the high halves of the lanes, the
    subtracted multiples of 2^32 n having zero low halves) bring it below
    2^32 n, then with m = s / n mod 2^32, s - m n is divisible by 2^32 and
    (s - m n) / 2^32 is in (-n, n): its low 32 bits are enough to correct it
    as n < 2^31.
*/
#define TILES_ONE_WORD_TILE(NAME, MLA) \
FLINT_FORCE_INLINE void \
NAME(TILES_ARGS) \
{ \
    vmu_t s[TILES_R][8]; \
    slong l, l2; \
    int t, v, i; \
    (void) aux; \
    \
    TILES_FOR(t, v) \
        s[t][v] = vmu_zero(); \
    \
    for (l = 0; l < k; ) \
    { \
        l2 = FLINT_MIN(k, l + K->F); \
        do \
        { \
            vmu_op a[TILES_R], x; \
            TILES_UNROLL for (t = 0; t < r; t++) \
                a[t] = vmu_op_load1(at + t * k + l); \
            TILES_UNROLL for (v = 0; v < nv; v++) \
            { \
                x = vmu_narrow(tiles_load(b + l * stride + j, v, nv, wl)); \
                TILES_UNROLL for (t = 0; t < r; t++) \
                    s[t][v] = MLA(s[t][v], x, a[t]); \
            } \
        } \
        while (++l < l2); \
        \
        for (i = 0; i < K->nf; i++) \
            TILES_FOR(t, v) \
                s[t][v] = vmu_min32(s[t][v], vmu_sub32(s[t][v], K->fs[i])); \
    } \
    \
    TILES_FOR(t, v) \
    { \
        vmu_op m = vmu_mullo(vmu_narrow(s[t][v]), K->ninv); \
        vmu_t x = vmu_srli(vmu_sub(s[t][v], vmu_mul(m, K->on)), 32); \
        x = vmu_min32(x, vmu_add32(x, K->n)); \
        if (K->e) \
        { \
            m = vmu_mullo(vmu_narrow(vmu_sub(s[t][v], x)), K->ninv); \
            m = vmu_narrow(vmu_and(vmu_op_widen(m), K->em)); \
            x = vmu_mla(x, m, K->on); \
            x = vmu_min32(x, vmu_sub32(x, K->n)); \
        } \
        TILES_STORE(x); \
    } \
}

TILES_ONE_WORD_TILE(tiles_u32_tile, TILES_MLA_U32)
#if NMOD_MAT_HAVE_MUL_U52
TILES_ONE_WORD_TILE(tiles_lo26_tile, TILES_MLA_LO26)
#endif

/* two digits *****************************************************************/

/*
    b = b1 2^s + b0, a the same: L, M, H accumulate a0 b0, a0 b1 + a1 b0,
    a1 b1. Every F rows, the bits of L and M beyond s go to the next one, and
    those of H beyond 32 to Hh. At the end each step adds the multiple m n
    of n that clears the low digit.
*/
FLINT_FORCE_INLINE void
tiles_d2_tile(TILES_ARGS)
{
    vmu_t L[TILES_R][4], M[TILES_R][4], H[TILES_R][4], Hh[TILES_R][4];
    vmu_t W[TILES_R][4];
    slong l, l2;
    int t, v, i;
    (void) aux;

    TILES_FOR(t, v)
        L[t][v] = M[t][v] = H[t][v] = Hh[t][v] = vmu_zero();

    for (l = 0; l < k; )
    {
        l2 = FLINT_MIN(k, l + K->F);
        do
        {
            vmu_op a0[TILES_R], a1[TILES_R], x0, x1;
            TILES_UNROLL for (t = 0; t < r; t++)
            {
                a0[t] = vmu_op_load1(at + 2 * (t * k + l));
                a1[t] = vmu_op_load1(at + 2 * (t * k + l) + 1);
            }
            TILES_UNROLL for (v = 0; v < nv; v++)
            {
                vmu_t x = tiles_load(b + l * stride + j, v, nv, wl);
                x1 = vmu_narrow(vmu_srlv(x, K->s));
                x0 = vmu_narrow(vmu_and(x, K->mask));
                TILES_UNROLL for (t = 0; t < r; t++)
                {
                    L[t][v] = vmu_mla(L[t][v], x0, a0[t]);
                    M[t][v] = vmu_mla(vmu_mla(M[t][v], x0, a1[t]), x1, a0[t]);
                    H[t][v] = vmu_mla(H[t][v], x1, a1[t]);
                }
            }
        }
        while (++l < l2);

        if (l < k)
            TILES_FOR(t, v)
            {
                M[t][v] = vmu_add(M[t][v], vmu_srlv(L[t][v], K->s));
                L[t][v] = vmu_and(L[t][v], K->mask);
                H[t][v] = vmu_add(H[t][v], vmu_srlv(M[t][v], K->s));
                M[t][v] = vmu_and(M[t][v], K->mask);
                Hh[t][v] = vmu_add(Hh[t][v], vmu_srli(H[t][v], 32));
                H[t][v] = vmu_and(H[t][v], vmu_set1(UWORD(0xFFFFFFFF)));
            }
    }

    TILES_FOR(t, v)
    {
        /* ninv = -1 / n mod 2^s */
        vmu_op m;
        vmu_t x;

        /* the low bits of the sum */
        if (K->e)
            W[t][v] = vmu_add(L[t][v], vmu_sllv(M[t][v], K->s));

        m = vmu_narrow(vmu_and(vmu_op_widen(
                    vmu_mullo(vmu_narrow(L[t][v]), K->ninv)), K->mask));
        x = vmu_srlv(vmu_mla(L[t][v], m, K->on0), K->s);
        x = vmu_mla(vmu_add(M[t][v], x), m, K->on1);

        m = vmu_narrow(vmu_and(vmu_op_widen(
                    vmu_mullo(vmu_narrow(x), K->ninv)), K->mask));
        x = vmu_srlv(vmu_mla(x, m, K->on0), K->s);
        x = vmu_mla(vmu_add(H[t][v], x), m, K->on1);

        if (K->more)
        {
            m = vmu_narrow(vmu_and(vmu_op_widen(
                        vmu_mullo(vmu_narrow(x), K->ninv)), K->mask));
            x = vmu_srlv(vmu_mla(x, m, K->on0), K->s);
            x = vmu_mla(vmu_add(x, vmu_sllv(Hh[t][v], K->s32)), m, K->on1);
        }

        L[t][v] = x;
    }

    for (i = 0; i < K->nc; i++)
        TILES_FOR(t, v)
            L[t][v] = vmu_csub(L[t][v], K->cs[i]);

    if (K->e)
        TILES_FOR(t, v)
        {
            vmu_op m = vmu_mullo(vmu_narrow(vmu_sub(L[t][v], W[t][v])), K->ninv);
            m = vmu_narrow(vmu_and(vmu_op_widen(m), K->em));
            L[t][v] = vmu_add(vmu_mla(L[t][v], m, K->onp),
                              vmu_slli(vmu_mul(m, K->onp1), 32));
            L[t][v] = vmu_csub(L[t][v], K->n);
        }

    TILES_FOR(t, v)
        TILES_STORE(L[t][v]);
}

/* three digits by two halves *************************************************/

#if !NMOD_MAT_HAVE_MUL_U52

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

/* one row of B; the mask of the last vector is only used (and kept in a
   register) if it is partial */
#define TILES_D3_ROW(LOAD) \
{ \
    vmu_op x[4], xh[4]; \
    TILES_UNROLL for (v = 0; v < nv; v++) \
    { \
        const vmu_t y = LOAD; \
        x[v] = vmu_narrow(y); \
        xh[v] = vmu_narrow_hi(y); \
    } \
    TILES_UNROLL for (t = 0; t < r; t++) \
    { \
        const tiles_d3_a a = TILES_D3_A(at + TILES_D3_WORDS * (t * k + l)); \
        TILES_UNROLL for (v = 0; v < nv; v++) \
            TILES_D3_MLA(L[t][v], H[t][v], x[v], xh[v], a); \
    } \
}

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
FLINT_FORCE_INLINE void
tiles_d3_tile(TILES_ARGS)
{
    vmu_t L[TILES_R][4][3], H[TILES_R][4][3];
    slong l;
    int t, v, i;
    (void) aux;

    TILES_FOR(t, v)
        TILES_UNROLL for (i = 0; i < 3; i++)
            L[t][v][i] = H[t][v][i] = vmu_zero();

    if (wl == VMU_VL)
        for (l = 0; l < k; l++)
            TILES_D3_ROW(vmu_loadu(b + l * stride + j + VMU_VL * v))
    else
        for (l = 0; l < k; l++)
            TILES_D3_ROW(tiles_load(b + l * stride + j, v, nv, wl))

    TILES_FOR(t, v)
    {
        vmu_t lo = L[t][v][0], hi = H[t][v][0], x, y;
        vmu_op m;

        /* the low 32 bits of the sum */
        const vmu_t W = vmu_add(lo, vmu_slli(L[t][v][1], 21));

        /* ninv = 1 / n, on = -1 / n mod 2^32 */
        TILES_UNROLL for (i = 1; i < 3; i++)
        {
            m = vmu_narrow(vmu_and(vmu_op_widen(
                                vmu_mullo(vmu_narrow(lo), K->on)), K->mask));
            lo = vmu_mla(lo, m, K->on0);
            hi = vmu_mla(hi, m, K->on1);
            lo = vmu_add(vmu_add(L[t][v][i], vmu_srli(lo, 21)),
                         vmu_slli(vmu_and(hi, K->mask), 11));
            hi = vmu_add(H[t][v][i], vmu_srli(hi, 21));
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
        if (c != NULL)
            x = tiles_addmod(x, tiles_load_c(c[t] + j, v, nv, wl), K->n);
        tiles_store(d[t] + j, NULL, x, v, nv, wl, K->n);
    }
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

    Each F rows (at most 2^(53 - bits of n)) and at the end, S - C0 is reduced
    into L, then L to (-0.51 n, 0.51 n) or so. The missing h sum(a) is a
    constant for each row of A, from which L starts (aux).
*/
FLINT_FORCE_INLINE void
tiles_fp_tile(TILES_ARGS)
{
    fpv S[TILES_R][4], L[TILES_R][4];
    slong l, l2;
    int t, v;

    TILES_FOR(t, v)
    {
        S[t][v] = K->fc0;
        L[t][v] = fpv_set1(aux[t]);
    }

    for (l = 0; l < k; )
    {
        l2 = FLINT_MIN(k, l + K->F);
        do
        {
            fpv a[TILES_R], x, y;
            TILES_UNROLL for (t = 0; t < r; t++)
                a[t] = fpv_set1(((const double *) at)[t * k + l]);
            TILES_UNROLL for (v = 0; v < nv; v++)
            {
                x = TILES_TO_FPV(vmu_add(tiles_load(b + l * stride + j, v, nv,
                                                    wl),
                                         vmu_set1(TILES_MAGIC52)));
                x = fpv_sub(x, K->fshift);      /* 2^52 + h */
                TILES_UNROLL for (t = 0; t < r; t++)
                {
                    y = fpv_fmadd(a[t], x, S[t][v]);
                    L[t][v] = fpv_add(L[t][v],
                                fpv_fmadd(a[t], x, fpv_sub(S[t][v], y)));
                    S[t][v] = y;
                }
            }
        }
        while (++l < l2);

        TILES_FOR(t, v)
        {
            fpv x = fpv_sub(S[t][v], K->fc0);
            x = fpv_add(L[t][v], fpv_reduce_pm1n(x, K->fn, K->fninv));
            L[t][v] = fpv_reduce_pm1n(x, K->fn, K->fninv);
            S[t][v] = K->fc0;
        }
    }

    TILES_FOR(t, v)
    {
        /* |L| < 0.51 n: to integers, with n added to the negative ones */
        const fpv magic = fpv_set1(FPV_RND_MAGIC);
        const vmu_t x = vmu_sub(TILES_TO_VMU(fpv_add(L[t][v], magic)),
                                TILES_TO_VMU(magic));
        TILES_STORE(TILES_CADD(x, K->n));
    }
}

#if NMOD_MAT_HAVE_MUL_U52

/* IFMA, 52 bits **************************************************************/

/* lo + 2^52 hi: with m = lo / n mod 2^52, x = hi + (lo >> 52) - (m n >> 52) is
   in (-n, k n^2 / 2^52]. When this exceeds 4 n, x + n gets a second step
   (R = 2^104), whose result is in (-n, n). */
FLINT_FORCE_INLINE void
tiles_u52_tile(TILES_ARGS)
{
    vmu_t lo[TILES_R][8], hi[TILES_R][8];         /* hi: then the low bits */
    slong l;
    int t, v, i;
    (void) aux;

    TILES_FOR(t, v)
        lo[t][v] = hi[t][v] = vmu_zero();

    for (l = 0; l < k; l++)
    {
        vmu_t a[TILES_R], x;
        TILES_UNROLL for (t = 0; t < r; t++)
            a[t] = vmu_set1(at[t * k + l]);
        TILES_UNROLL for (v = 0; v < nv; v++)
        {
            x = tiles_load(b + l * stride + j, v, nv, wl);
            TILES_UNROLL for (t = 0; t < r; t++)
            {
                lo[t][v] = IFMA_LO(lo[t][v], x, a[t]);
                hi[t][v] = IFMA_HI(hi[t][v], x, a[t]);
            }
        }
    }

    TILES_FOR(t, v)
    {
        vmu_t m = IFMA_LO(vmu_zero(), lo[t][v], K->ninv);
        vmu_t x = vmu_add(hi[t][v], vmu_srli(lo[t][v], 52));
        x = vmu_sub(x, IFMA_HI(vmu_zero(), m, K->np));
        hi[t][v] = lo[t][v];
        if (K->more)
        {
            x = vmu_add(x, K->n);
            m = IFMA_LO(vmu_zero(), x, K->ninv);
            x = vmu_sub(vmu_srli(x, 52), IFMA_HI(vmu_zero(), m, K->np));
        }
        lo[t][v] = _mm512_min_epu64(x, vmu_add(x, K->n));
    }

    for (i = 0; i < K->nc; i++)
        TILES_FOR(t, v)
            lo[t][v] = vmu_csub(lo[t][v], K->cs[i]);

    if (K->e)
        TILES_FOR(t, v)
        {
            vmu_t m = IFMA_LO(vmu_zero(), vmu_sub(hi[t][v], lo[t][v]), K->ninv);
            lo[t][v] = IFMA_LO(lo[t][v], vmu_and(m, K->em), K->np);
            lo[t][v] = vmu_csub(lo[t][v], K->n);
        }

    TILES_FOR(t, v)
        TILES_STORE(lo[t][v]);
}

/* IFMA, 64 bits: digits of 52 and 12 bits (the multiply-adds read the low 52
   bits of their operands), two steps of REDC, sum below n + 2^40 */
FLINT_FORCE_INLINE void
tiles_i64_tile(TILES_ARGS)
{
    vmu_t L[TILES_R][8], M[TILES_R][8], H[TILES_R][8];
    slong l;
    int t, v;
    (void) aux;

    TILES_FOR(t, v)
        L[t][v] = M[t][v] = H[t][v] = vmu_zero();

    for (l = 0; l < k; l++)
    {
        vmu_t a0[TILES_R], a1[TILES_R];
        TILES_UNROLL for (t = 0; t < r; t++)
        {
            a0[t] = vmu_set1(at[2 * (t * k + l)]);
            a1[t] = vmu_set1(at[2 * (t * k + l) + 1]);
        }
        TILES_UNROLL for (v = 0; v < nv; v++)
        {
            const vmu_t x = tiles_load(b + l * stride + j, v, nv, wl);
            const vmu_t x1 = vmu_srli(x, 52);
            TILES_UNROLL for (t = 0; t < r; t++)
            {
                L[t][v] = IFMA_LO(L[t][v], x, a0[t]);
                M[t][v] = IFMA_LO(IFMA_LO(IFMA_HI(M[t][v], x, a0[t]),
                                          x, a1[t]), x1, a0[t]);
                H[t][v] = IFMA_LO(IFMA_HI(IFMA_HI(H[t][v], x, a1[t]),
                                          x1, a0[t]), x1, a1[t]);
            }
        }
    }

    TILES_FOR(t, v)
    {
        /* ninv = -1 / n mod 2^52 */
        const vmu_t z = vmu_zero();
        vmu_t m, x, y;

        m = IFMA_LO(z, L[t][v], K->ninv);
        x = vmu_srli(IFMA_LO(L[t][v], m, K->np), 52);
        x = vmu_add(x, IFMA_LO(IFMA_HI(M[t][v], m, K->np), m, K->n1));
        y = IFMA_HI(H[t][v], m, K->n1);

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
            /* x + np m - n, with n added back if negative */
            m = vmu_and(IFMA_LO(z, vmu_sub(x, L[t][v]), K->ninv), K->em);
            y = vmu_add(IFMA_LO(z, m, K->np),
                        vmu_slli(IFMA_LO(IFMA_HI(z, m, K->np), m, K->n1), 52));
            y = vmu_sub(K->n, y);
            m = vmu_sub(x, y);
            x = _mm512_mask_add_epi64(m, _mm512_cmplt_epu64_mask(x, y), m, K->n);
        }
        if (c == NULL)
            TILES_STORE(x);
        else
        {
            /* the sum with c could pass 2^64: x - (n - c) */
            y = vmu_sub(K->n, tiles_load_c(c[t] + j, v, nv, wl));
            m = vmu_sub(x, y);
            x = _mm512_mask_add_epi64(m, _mm512_cmplt_epu64_mask(x, y), m, K->n);
            tiles_store(d[t] + j, NULL, x, v, nv, wl, K->n);
        }
    }
}

#endif

/* the columns j0 <= j < j1 for r rows of A ***********************************/

typedef void (* tiles_rows_f)(ulong * const *, const ulong * const *,
        const ulong *, const double *, const ulong *, slong, slong, slong,
        slong, const tiles_ctx_struct *);

#define TILES_CASE(TILE, R, V) \
    case V: \
        TILE(d, c, at, aux, b, stride, k, j, w - VMU_VL * ((V) - 1), K, \
             R, V); \
        break;
#define TILES_CASES_1(T, R) TILES_CASE(T, R, 1)
#define TILES_CASES_2(T, R) TILES_CASES_1(T, R) TILES_CASE(T, R, 2)
#define TILES_CASES_3(T, R) TILES_CASES_2(T, R) TILES_CASE(T, R, 3)
#define TILES_CASES_4(T, R) TILES_CASES_3(T, R) TILES_CASE(T, R, 4)
#define TILES_CASES_5(T, R) TILES_CASES_4(T, R) TILES_CASE(T, R, 5)
#define TILES_CASES_6(T, R) TILES_CASES_5(T, R) TILES_CASE(T, R, 6)
#define TILES_CASES_8(T, R) \
    TILES_CASES_6(T, R) TILES_CASE(T, R, 7) TILES_CASE(T, R, 8)

/* r rows by tiles of at most vmax vectors, the last two balanced */
#define TILES_ROWS(NAME, TILE, R, VMAX) \
static void \
NAME##R(ulong * const * d, const ulong * const * c, const ulong * at, \
        const double * aux, const ulong * b, slong stride, slong k, slong j0, \
        slong j1, const tiles_ctx_struct * K) \
{ \
    slong j, w, v; \
    for (j = j0; j < j1; j += w) \
    { \
        v = (j1 - j + VMU_VL - 1) / VMU_VL; \
        if (v > VMAX) \
            v = (v < 2 * VMAX) ? (v + 1) / 2 : VMAX; \
        w = FLINT_MIN(j1 - j, VMU_VL * v); \
        switch (v) \
        { \
            TILES_CASES_##VMAX(TILE, R) \
            default: FLINT_UNREACHABLE; \
        } \
    } \
}

#define TILES_KIND(NAME, TILE, V1, V2, V3, V4) \
    TILES_ROWS(NAME, TILE, 1, V1) TILES_ROWS(NAME, TILE, 2, V2) \
    TILES_ROWS(NAME, TILE, 3, V3) TILES_ROWS(NAME, TILE, 4, V4) \
    static const tiles_rows_f NAME[TILES_R] = \
        {NAME##1, NAME##2, NAME##3, NAME##4};

/* vectors of columns per tile for 1, 2, 3, 4 rows */
#if VMU_VL == 8
TILES_KIND(tiles_u32_rows, tiles_u32_tile, 8, 8, 6, 6)
TILES_KIND(tiles_fp_rows, tiles_fp_tile, 4, 4, 4, 3)
TILES_KIND(tiles_d2_rows, tiles_d2_tile, 4, 4, 3, 2)
#elif VMU_VL == 4
TILES_KIND(tiles_u32_rows, tiles_u32_tile, 8, 4, 2, 2)
TILES_KIND(tiles_fp_rows, tiles_fp_tile, 4, 2, 1, 1)
TILES_KIND(tiles_d2_rows, tiles_d2_tile, 3, 1, 1, 1)
#else
TILES_KIND(tiles_u32_rows, tiles_u32_tile, 8, 8, 6, 5)
TILES_KIND(tiles_fp_rows, tiles_fp_tile, 4, 4, 3, 2)
TILES_KIND(tiles_d2_rows, tiles_d2_tile, 4, 4, 2, 2)
#endif
#if !NMOD_MAT_HAVE_MUL_U52
# if VMU_VL == 8
TILES_KIND(tiles_d3_rows, tiles_d3_tile, 4, 2, 1, 1)
# elif VMU_VL == 4
TILES_ROWS(tiles_d3_rows, tiles_d3_tile, 1, 2)
TILES_ROWS(tiles_d3_rows, tiles_d3_tile, 2, 1)
static const tiles_rows_f tiles_d3_rows[TILES_ROWS_MAX(NMOD_MAT_TILES_D3)]
    = {tiles_d3_rows1, tiles_d3_rows2};
# else
TILES_KIND(tiles_d3_rows, tiles_d3_tile, 4, 2, 1, 1)
# endif
#endif
#if NMOD_MAT_HAVE_MUL_U52
TILES_KIND(tiles_lo26_rows, tiles_lo26_tile, 8, 8, 6, 6)
TILES_KIND(tiles_u52_rows, tiles_u52_tile, 8, 6, 4, 3)
TILES_KIND(tiles_i64_rows, tiles_i64_tile, 6, 4, 2, 2)
#endif

/* parameters *****************************************************************/

/* the least e with x <= 2^e */
static int
tiles_clog2(ulong x)
{
    return (x <= 1) ? 0 : FLINT_BIT_COUNT(x - 1);
}

/* ceil(x y / 2^e), for a result below 2^64 */
static ulong
tiles_mul_ceil(ulong x, ulong y, int e)
{
    ulong hi, lo;

    umul_ppmm(hi, lo, x, y);
    add_ssaaaa(hi, lo, hi, lo, UWORD(0), (UWORD(1) << e) - 1);
    return (hi << (FLINT_BITS - e)) | (lo >> e);
}

/* whether kind can be used for n */
static int
tiles_kind_suits(int kind, ulong n)
{
    if (n < 2)
        return 0;

    switch (kind)
    {
        case NMOD_MAT_TILES_U32:
            return n < (UWORD(1) << 31);
        case NMOD_MAT_TILES_FP:
            return n < (UWORD(1) << 50);
        case NMOD_MAT_TILES_D2:
            return n > (UWORD(1) << 32) && n < (UWORD(1) << 61)
                && (n & UWORD(0xFFFFFFFF)) != 0;
#if !NMOD_MAT_HAVE_MUL_U52
        case NMOD_MAT_TILES_D3:
            return n > (UWORD(1) << 32) && (n & UWORD(0xFFFFFFFF)) != 0;
#endif
#if NMOD_MAT_HAVE_MUL_U52
        case NMOD_MAT_TILES_LO26:
            return n < (UWORD(1) << 26);
        case NMOD_MAT_TILES_U52:
            return n < (UWORD(1) << 52);
        case NMOD_MAT_TILES_I64:
            return (n & ((UWORD(1) << 52) - 1)) != 0;
#endif
        default:
            return 0;
    }
}

int
_nmod_mat_mul_tiles_kind(slong k, ulong n)
{
    int kind;

    if (n < 2 || k < 1)
        return 0;

#if NMOD_MAT_HAVE_MUL_U52
    if (n < (UWORD(1) << 26))
        kind = NMOD_MAT_TILES_LO26;
    else if (n < (UWORD(1) << 52))
        kind = (FLINT_BIT_COUNT(n) <= FLINT_NMOD_MAT_MUL_TILES_U32_MAX_BITS
                && k >= 5) ? NMOD_MAT_TILES_U32 : NMOD_MAT_TILES_U52;
    else
        kind = NMOD_MAT_TILES_I64;
#else
    if (n < (UWORD(1) << 31))
        kind = NMOD_MAT_TILES_U32;
    else if (n < (UWORD(1) << 50))
        kind = NMOD_MAT_TILES_FP;
    else if (n < (k < 32 ? UWORD(1) << 61 : UWORD(1) << 60))
        kind = NMOD_MAT_TILES_D2;
    else
        kind = NMOD_MAT_TILES_D3;
#endif

    return tiles_kind_suits(kind, n) ? kind : 0;
}

/*
    The shapes for which the tiles are used. The alternatives are the other
    routes of nmod_mat_mul (packed kernels, rows path, few-columns path,
    classical code) or, if acc is nonzero, those of nmod_mat_addmul, which
    need a temporary matrix for most shapes.

    Fitted on timings of all these routes on Zen 4 and Ice Lake SP (each with
    IFMA and with AVX2 code), Meteor Lake, Cascade Lake and Apple M4: m = 1 to
    256, k = 2 to 512, n = 2 to 4096, squares up to 1024, odd moduli of 20 to
    64 bits. The bounds were then checked for odd and even moduli against
    nmod_mat_mul without tiles, on the same machines. The route is within 3%
    of the best one on average on each machine. For D3 (62 to 64 bits), the
    conditions keep the shapes where it took, on average, 0.57 to 0.75 of the
    time of the classical code and of the rows path on x86 without IFMA, and
    0.73 on Apple M4 (63 and 64 bits; at 62, only for k >= 17 and larger m
    and n, where it took 0.9 on average), with about 1% of the
    timings above 1.1 at most. At 61 bits, D3 takes 0.96 (AVX2) and 0.84
    (AVX-512) of the time of D2 on average on Cascade Lake for k = 32 to 127;
    a first version was slower than D2 for k <= 8 on all machines (1.07 to 2
    times). The tiles lose

    - to the dot products of the few-columns path and of the classical code,
      and to the rows path by blocks, for few columns and large k
      (tiles_too_long). From 8 columns this depends on the modulus: without
      IFMA they took 0.51 to 0.84 of the time of these routes on average at
      20, 26, 40 and 50 bits (k = 128 to 1024), but there was no gain at 31
      bits (0.94 to 1.04, up to 1.46);
    - to the rows path, with few rows (tiles_few_rows), when B is out of the
      caches;
    - to the packed kernels when m k is large, where the sums of the tiles
      take more operations per product: folds of the one-word sums, sooner
      for the last bits below 2^31, two words or two doubles (tiles_too_large);
    - when the output has few entries (tiles_too_small): the setup is not paid
      for. The unit is the vector with IFMA, whose alternatives have the
      same speed for 1 to 8 columns, and the entry otherwise.
*/
static int
tiles_too_long(slong m, slong k, slong n, int bits)
{
    if (n >= 24 || k <= 8 * n)
        return 0;

    if (!NMOD_MAT_HAVE_MUL_U52 && m > 1 && n >= 8)
    {
        /* on x86, the rows path takes over for whole vectors of columns */
        if (bits <= 26)
            return NMOD_MAT_HAVE_VECMAT_NEON ? k > 64 * n
                       : (k > 32 * n && n % VMU_VL == 0);
        if (bits > 32 && bits <= 50)
            return 0;
    }

    return 1;
}

/*
    For a B with e = k n entries, out of the caches: the rows path is used up
    to this number of rows of A, and the tiles copy B from the next one. The
    rows path reads B once; in place, the tiles read it once per tile of rows,
    which took up to 5 times as long as the rows path. The time of the tiles
    with copies over that of the rows path was, on average, on Meteor Lake,
    Cascade Lake, and Zen 4 and Ice Lake SP (AVX2 code; IFMA code where
    indicated):

        up to 31 bits, e >= 2^20:             1.0 to 1.5 for 8 rows
                                              0.8 to 1.2 for 11 rows
        up to 52 bits, IFMA, e >= 2^20:       1.1 to 1.4 for 8 rows
        33 to 61 bits, e >= 2^17:             0.85 to 0.93 for 5 rows
        62 to 64 bits (D3), e >= 2^17:        0.8 to 0.96 for 4 rows
*/
static int
tiles_few_rows(slong e, int bits)
{
    if (NMOD_MAT_HAVE_MUL_U52)
        return bits <= 52 ? NMOD_MAT_MUL_ROWS_MAX : 4;
    if (bits > 61)
        return 3;
    if (bits > 31)
        return 4;
    return e >= (WORD(1) << 18) ? NMOD_MAT_MUL_ROWS_MAX : 5;
}

static int
tiles_too_large(slong m, slong k, slong n, int bits)
{
    slong mk;

#if !NMOD_MAT_HAVE_VECMAT_NEON
    /* for k <= 32, the tiles took 0.3 to 0.6 of the time of the rows path on
       average, whatever the size of B */
    if (m <= tiles_few_rows(k * n, bits) && k > 32
            && k * n >= (WORD(1) << (NMOD_MAT_HAVE_MUL_U52 ? 20
                                     : bits <= 61 ? 17 : 16)))
        return 1;
#endif

    if (m < 12 || n < 24)
        return 0;

#if NMOD_MAT_HAVE_VECMAT_NEON
    /* against the dot products of the classical code, which keep their speed
       for the largest k: on Apple M4, from 53 to 62 bits, the tiles took on
       average 0.89 to 0.98 of its time for k = 17 to 128, about the same time
       for k = 200 to 256, 1.1 to 1.2 for k >= 400. At 63 and 64 bits they
       took less than 0.9 for all k */
    if (bits > 52)
        return bits <= 62 && k > 200;
#endif

#if NMOD_MAT_HAVE_MUL_U52
    /* only where one-word sums are the faster ones: then the u32 kernel,
       which computes the same ones, is fast as well */
    if (FLINT_NMOD_MAT_MUL_TILES_U32_MAX_BITS == 0 || bits <= 26 || bits > 31)
        return 0;
#else
    /* for a B out of the caches, the packed kernels need more rows. For the
       products below, the tiles took 0.77 to 0.89 of their time on average
       up to 26 bits, and 0.83 to 0.96 at 31 bits, depending on the processor
       (14 to 50 rows, m k > mk) */
    if (k * n >= (WORD(1) << 17)
            && m < (bits <= 26 ? 64
                    : bits <= 31 && !NMOD_MAT_HAVE_VECMAT_NEON ? 24 : 12))
        return 0;
#endif

    if (bits <= 26)
        mk = 8192;
    else if (bits <= 30 && !NMOD_MAT_HAVE_MUL_U52)
        mk = 4096;
    else if (bits <= 31)
        mk = 1024;
    else if (bits == 32)
        mk = 512;
    else if (bits <= 50)
        mk = NMOD_MAT_HAVE_VECMAT_NEON ? 32768 : WORD_MAX;
    else if (bits <= 52)
        mk = 4096;
    else
        mk = WORD_MAX;

    return m * k > mk;
}

static int
tiles_too_small(slong m, slong k, slong n, int bits, int acc)
{
#if !NMOD_MAT_HAVE_MUL_U52
    /* D3 only, against the classical code and the rows path; one row was not
       measured. On x86, the limits on k keep out losses of 5 to 20% with
       AVX2 code */
    if (bits > 61)
    {
        if (NMOD_MAT_HAVE_VECMAT_NEON)
            return m == 1 || n < (acc ? 16 : 12)
                || (bits == 62 && (m < 12 || n < 24 || k < 17));
        return m == 1 || n < 8 || (m == 2 && n < 12)
                || (n < 64 && k > (n < 24 ? 2 * n - 8 : 4 * n));
    }
#endif

    if (acc)
    {
        if (n < ((bits > 50 || NMOD_MAT_HAVE_VECMAT_NEON) ? 4 : 3)
                || m * n < (bits > 50 ? 16 : 12))
            return 1;
        if (NMOD_MAT_HAVE_MUL_U52 || bits <= 31)
            return 0;
        return k > ((bits <= 50) ? 4 * n
                    : NMOD_MAT_HAVE_VECMAT_NEON ? n : 2 * n);
    }

#if NMOD_MAT_HAVE_MUL_U52

    const slong v = m * ((n + 7) / 8);

    if (bits <= 26)
        return v < 32;
    if (bits <= 50)
        return v < 6;
    if (bits <= 52)
        return v < 8;
    return v < 4 || n < 3 || m * n < 24 || (m == 1 && k < 3);

#else

    const int v512 = NMOD_MAT_HAVE_VECMAT_512;
    const int neon = NMOD_MAT_HAVE_VECMAT_NEON;

    /* one row: against nmod_mat_nmod_vec_mul, which has less setup */
    if (m == 1)
    {
        if (!neon && bits <= 50 && k < 8 && k * n < 400)
            return 1;
        if (bits <= 31)
            return neon ? (n < 6 || k < 4) : (k * n < 120);
        if (bits <= 50)
        {
            if (k < 4 || n < (neon ? 12 : 6))
                return 1;
            if (neon)
                return k * n < 96;
            if (v512)
                return n < 20 && k < 16;
            return (n < 10 && k < 20) || (bits == 32 && k > 4 * n);
        }
        if (neon || v512)
            return n < 27 || (n < 64 && 2 * k > 3 * n);
        return n < 27 || (n < 512 && 2 * k > n);
    }

    if (bits <= 31)
        return m * n < 12 || (!neon && m <= 4 && (k < 4 || k * n < 48));

    if (bits <= 50)
        return m * n < 12 || n < (v512 ? 3 : 4)
                || k < (neon ? 2 : v512 ? 4 : n < 10 ? 8 : 5)
                || (m <= 4 && n < 64 && k < (neon ? 4 : 8));

    if (neon)
        return m * n < 24 || n < 4 || (k > n && n < 32);
    return m * n < 24 || n < 3 || k > 2 * n;

#endif
}

int
_nmod_mat_mul_tiles_route(slong m, slong k, slong n, ulong modn, int acc)
{
    const slong copy_min = FLINT_NMOD_MAT_MUL_TILES_COPY_MIN_ENTRIES;
    const int bits = FLINT_BIT_COUNT(modn);

    if (k < 2 || n < 2 || tiles_too_long(m, k, n, bits)
            || tiles_too_large(m, k, n, bits)
            || tiles_too_small(m, k, n, bits, acc))
        return 0;

    /* copies of B: the more rows, the better they share their cost (for
       k = 16 to 32, they took longer than B in place up to 20 rows) */
    if (copy_min > 0 && m > tiles_few_rows(k * n, bits)
            && k > (m >= 32 ? 15 : 32)
            && 8 * (k * n) >= copy_min * (m >= 32 ? 1 : m >= 12 ? 8
                                          : NMOD_MAT_HAVE_MUL_U52 ? 32 : 16))
        return 2;

    return 1;
}

/* returns the power R of 2 modulo n that multiplies A (except for FP) */
static ulong
tiles_ctx_init0(tiles_ctx_struct * K, slong k, int kind, nmod_t mod)
{
    const ulong n = mod.n;
    const int bits = FLINT_BIT_COUNT(n);
    const int ev = (kind == NMOD_MAT_TILES_FP) ? 0 : flint_ctz(n);
    const ulong np = n >> ev;
    const ulong ninv = (np & 1) ? n_binvert(np) : 0;
    ulong R;
    int i;

    K->kind = kind;
    K->F = k;
    K->nc = K->nf = 0;
    K->n = vmu_set1(n);
    K->e = ev;
    K->np = vmu_set1(np);
    K->em = vmu_set1((UWORD(1) << ev) - 1);
    K->onp = vmu_op_set1((uint32_t) np);
    K->onp1 = vmu_op_set1(np >> 32);

    if (kind == NMOD_MAT_TILES_U32 || kind == NMOD_MAT_TILES_LO26)
    {
        const ulong P = (n - 1) * (n - 1), N = n << 32;
        ulong hi, lo;

        umul_ppmm(hi, lo, P, (ulong) k);
        if (hi != 0)
        {
            K->F = (slong) ((UWORD_MAX - N) / P);
            lo = N + K->F * P;
        }

        /* from lo at most to below N */
        while (lo >> K->nf >= N)
            K->nf++;
        FLINT_ASSERT(K->nf <= TILES_NC);
        for (i = 0; i < K->nf; i++)
            K->fs[i] = vmu_set1(N << (K->nf - 1 - i));

        K->ninv = vmu_op_set1((uint32_t) ninv);
        K->on = vmu_op_set1(np);

        NMOD_RED(R, UWORD(1) << 32, mod);
        return R;
    }

    if (kind == NMOD_MAT_TILES_FP)
    {
        const int lgF = FLINT_MIN(53 - bits, 10);
        const int e = 2 * bits - 53 + lgF;

        K->F = WORD(1) << lgF;
        K->fc0 = fpv_set1(d_mul_2exp_inrange(3.0, e + 51));
        K->fn = fpv_set1((double) n);
        K->fninv = fpv_set1(1.0 / (double) n);
        K->fshift = fpv_set1((double) ((UWORD(1) << 52) + n / 2));

        return 0;
    }

    if (kind == NMOD_MAT_TILES_D2)
    {
        const int s = (bits + 1) / 2;
        const ulong mask = (UWORD(1) << s) - 1;
        const ulong l1 = (UWORD(1) << (bits - s)) - 1;
        const ulong P = FLINT_MAX(mask * mask, 2 * mask * l1);
        /* the last sums get two more products of digits and carries */
        const ulong room = UWORD_MAX - mask * mask - mask * l1
                     - (UWORD(1) << 32) - (UWORD(2) << (FLINT_BITS - s));
        ulong c;

        K->F = (slong) FLINT_MIN(room / P, (ulong) k);
        FLINT_ASSERT(K->F >= 1);

        /* with R = 2^(2s), the result is below (1 + c) n */
        c = tiles_mul_ceil(k, n, 2 * s);
        K->more = (k > K->F || c > 3);
        K->nc = K->more ? 1 : tiles_clog2(1 + c);
        for (i = 0; i < K->nc; i++)
            K->cs[i] = vmu_set1(n << (K->nc - 1 - i));

        K->mask = vmu_set1(mask);
        K->s = vmu_set1(s);
        K->s32 = vmu_set1(32 - s);
        K->ninv = vmu_op_set1((uint32_t) (-ninv));
        K->on0 = vmu_op_set1(np & mask);
        K->on1 = vmu_op_set1(np >> s);

        NMOD_RED(R, UWORD(1) << (2 * s), mod);
        if (K->more)
        {
            NMOD_RED(c, UWORD(1) << s, mod);
            R = nmod_mul(R, c, mod);
        }
        return R;
    }

#if !NMOD_MAT_HAVE_MUL_U52
    if (kind == NMOD_MAT_TILES_D3)
    {
        K->mask = vmu_set1((UWORD(1) << 21) - 1);
        K->ninv = vmu_op_set1((uint32_t) ninv);
        K->on = vmu_op_set1((uint32_t) (-ninv));
        K->on0 = K->onp;
        K->on1 = K->onp1;

        NMOD_RED(R, UWORD(1) << 37, mod);
        return nmod_mul(R, R, mod);
    }
#endif

#if NMOD_MAT_HAVE_MUL_U52
    if (kind == NMOD_MAT_TILES_U52)
    {
        const ulong c = tiles_mul_ceil(k, n, 52);

        K->more = (c > 4);
        K->nc = K->more ? 0 : tiles_clog2(c);
        FLINT_ASSERT(K->nc <= TILES_NC);
        for (i = 0; i < K->nc; i++)
            K->cs[i] = vmu_set1(n << (K->nc - 1 - i));
        K->ninv = vmu_set1(ninv);

        NMOD_RED(R, UWORD(1) << 52, mod);
        return K->more ? nmod_mul(R, R, mod) : R;
    }

    if (kind == NMOD_MAT_TILES_I64)
    {
        K->ninv = vmu_set1(-ninv);
        K->n1 = vmu_set1(np >> 52);

        NMOD_RED(R, UWORD(1) << 52, mod);
        return nmod_mul(R, R, mod);
    }
#endif

    FLINT_UNREACHABLE;
}

/* the constant that multiplies A: R, and for even n = 2^e np, the constant
   that is R modulo np and 1 modulo 2^e */
static ulong
tiles_ctx_init(tiles_ctx_struct * K, slong k, int kind, nmod_t mod)
{
    ulong R = tiles_ctx_init0(K, k, kind, mod);

    if (K->e)
    {
        const ulong np = mod.n >> K->e;
        R %= np;
        R += np * (((1 - R) * n_binvert(np)) & ((UWORD(1) << K->e) - 1));
    }

    return R;
}

/* the prepared entries of m rows of A */
static void
tiles_prepare(ulong * at, double * aux, const ulong * A, slong stride, slong m,
              slong k, ulong R, int neg, const tiles_ctx_struct * K, nmod_t mod)
{
    const ulong n = mod.n;
    const slong N = m * k;
    slong i, l;

    if (K->kind == NMOD_MAT_TILES_FP)
    {
        double * ad = (double *) at;

        for (i = 0; i < m; i++)
        {
            ulong x, u = 0;

            for (l = 0; l < k; l++)
            {
                x = A[i * stride + l];
                if (neg)
                    x = nmod_neg(x, mod);
                u += x;
                ad[i * k + l] = (double) (slong)
                                    (x - (n & FLINT_SIGN_EXT(n / 2 - x)));
            }

            NMOD_RED(u, u, mod);
            u = nmod_mul(u, n / 2, mod);
            aux[i] = (double) (slong) (u - (n & FLINT_SIGN_EXT(n / 2 - u)));
        }
        return;
    }

    /* several words per entry: first in the last N words of the space */
    ulong * t = at + (TILES_WORDS(K->kind) - 1) * N;

    if (stride != k && m > 1)
    {
        for (i = 0; i < m; i++)
            for (l = 0; l < k; l++)
                t[i * k + l] = A[i * stride + l];
        A = t;
    }
    _nmod_vec_scalar_mul_nmod(t, A, N, R, mod);

    if (K->kind == NMOD_MAT_TILES_D3)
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
    else if (t != at)
    {
        const int s = (K->kind == NMOD_MAT_TILES_I64)
                        ? 52 : (FLINT_BIT_COUNT(n) + 1) / 2;

        for (i = 0; i < N; i++)
        {
            const ulong x = t[i];
            at[2 * i] = x & ((UWORD(1) << s) - 1);
            at[2 * i + 1] = x >> s;
        }
    }
}

/* k <= TILES_K rows of B, at b */
static void
tiles_mul(ulong * D, slong dstride, const ulong * C, slong cstride,
          const ulong * A, slong astride, slong m, slong k,
          const ulong * B, slong bstride, slong n, nmod_t mod, int neg,
          int kind, int copy, const tiles_rows_f * rows)
{
    /* words per prepared entry, rows per block, columns per block (with no
       division for small shapes) */
    const slong w = TILES_WORDS(kind), rm = TILES_ROWS_MAX(kind);
    const slong mb = (m <= rm || 2 * rm * w * k > TILES_BUF) ? rm
                         : TILES_BUF / (rm * w * k) * rm;
    slong nb;
    /* few columns, B ending just before the end of a page: see
       TILES_PAGE_CROSS */
    if (n <= 4 * VMU_VL && n % VMU_VL != 0
            && TILES_PAGE_CROSS(B + (k - 1) * bstride + n - n % VMU_VL))
        copy = 1;
    nb = copy
        ? FLINT_MAX(TILES_BLOCK_COPY_COLS,
                    TILES_BLOCK_COPY / (6 * VMU_VL * k) * (6 * VMU_VL))
        : (n < 2 * TILES_BLOCK_COLS) ? TILES_BLOCK_COLS
        : FLINT_MAX(TILES_BLOCK_COLS,
                    TILES_BLOCK / (6 * VMU_VL * k) * (6 * VMU_VL));
    ulong at[TILES_AT_LEN], R, * P = NULL;
    double aux[TILES_BUF];
    slong i, i0, i1, j, j0, j1, r, l;
    tiles_ctx_struct K;

    R = tiles_ctx_init(&K, k, kind, mod);
    if (neg)
        R = nmod_neg(R, mod);

    if (copy)
        P = flint_aligned_alloc(64, k * sizeof(ulong)
                                    * ((FLINT_MIN(n, 2 * nb) + 7) & ~(slong) 7));

    for (j0 = 0; j0 < n; j0 = j1)
    {
        /* the columns of b are those of B from j0 */
        const ulong * b = B + j0;
        slong stride = bstride;

        /* read in place: A is prepared once, for all the blocks */
        j1 = (!copy || n - j0 < 2 * nb) ? n : j0 + nb;

        if (copy)
        {
            stride = (j1 - j0 + 7) & ~(slong) 7;
            for (l = 0; l < k; l++)
                memcpy(P + l * stride, b + l * bstride,
                       (j1 - j0) * sizeof(ulong));
            b = P;
        }

        for (i0 = 0; i0 < m; i0 = i1)
        {
            i1 = FLINT_MIN(m, i0 + mb);
            tiles_prepare(at, aux, A + i0 * astride, astride, i1 - i0, k, R,
                          neg, &K, mod);

            for (j = 0; j < j1 - j0; j += l)
            {
                l = j1 - j0 - j;
                if (!copy && l >= 2 * nb)
                    l = nb;

                for (i = i0; i < i1; i += r)
                {
                    ulong * d[TILES_R];
                    const ulong * c[TILES_R];
                    slong t;

                    r = FLINT_MIN(rm, i1 - i);
                    for (t = 0; t < r; t++)
                    {
                        d[t] = D + (i + t) * dstride + j0;
                        if (C != NULL)
                            c[t] = C + (i + t) * cstride + j0;
                    }

                    rows[r - 1](d, (C == NULL) ? NULL : c,
                                at + w * (i - i0) * k, aux + (i - i0),
                                b, stride, k, j, j + l, &K);
                }
            }
        }
    }

    flint_aligned_free(P);
}

int
_nmod_mat_mul_tiles(ulong * D, slong dstride, const ulong * C, slong cstride,
                    const ulong * A, slong astride, slong m, slong k,
                    const nmod_mat_t B, int neg, int kind, int copy)
{
    const tiles_rows_f * rows;
    slong l, kl;

    if (k < 1 || !tiles_kind_suits(kind, B->mod.n))
        return 0;

    switch (kind)
    {
        case NMOD_MAT_TILES_U32: rows = tiles_u32_rows; break;
        case NMOD_MAT_TILES_FP: rows = tiles_fp_rows; break;
        case NMOD_MAT_TILES_D2: rows = tiles_d2_rows; break;
#if !NMOD_MAT_HAVE_MUL_U52
        case NMOD_MAT_TILES_D3: rows = tiles_d3_rows; break;
#endif
#if NMOD_MAT_HAVE_MUL_U52
        case NMOD_MAT_TILES_LO26: rows = tiles_lo26_rows; break;
        case NMOD_MAT_TILES_U52: rows = tiles_u52_rows; break;
        case NMOD_MAT_TILES_I64: rows = tiles_i64_rows; break;
#endif
        default: return 0;
    }

    if (m <= 0 || B->c <= 0)
        return 1;

    for (l = 0; l < k; l += kl)
    {
        kl = FLINT_MIN(TILES_K, k - l);
        tiles_mul(D, dstride, C, cstride, A + l, astride, m, kl,
                  nmod_mat_entry_ptr(B, l, 0), B->stride, B->c, B->mod, neg,
                  kind, copy, rows);
        C = D;
        cstride = dstride;
    }

    return 1;
}

#else

int
_nmod_mat_mul_tiles_kind(slong FLINT_UNUSED(k), ulong FLINT_UNUSED(n))
{
    return 0;
}

int
_nmod_mat_mul_tiles_route(slong FLINT_UNUSED(m), slong FLINT_UNUSED(k),
                          slong FLINT_UNUSED(n), ulong FLINT_UNUSED(modn),
                          int FLINT_UNUSED(acc))
{
    return 0;
}

int
_nmod_mat_mul_tiles(ulong * FLINT_UNUSED(D), slong FLINT_UNUSED(dstride),
                    const ulong * FLINT_UNUSED(C), slong FLINT_UNUSED(cstride),
                    const ulong * FLINT_UNUSED(A), slong FLINT_UNUSED(astride),
                    slong FLINT_UNUSED(m), slong FLINT_UNUSED(k),
                    const nmod_mat_t FLINT_UNUSED(B), int FLINT_UNUSED(neg),
                    int FLINT_UNUSED(kind), int FLINT_UNUSED(copy))
{
    return 0;
}

#endif
