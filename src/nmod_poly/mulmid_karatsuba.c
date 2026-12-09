/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <stdint.h>
#include <string.h>
#include "longlong.h"
#include "mpn_extras.h"
#include "nmod.h"
#include "nmod_vec.h"
#include "nmod_poly.h"
#include "impl.h"

/* nmod_poly is built with -funroll-loops, which implies -frename-registers
   in gcc: gcc then reschedules the leaves of the one-word products, which
   run slower */
#if defined(__GNUC__) && !defined(__clang__)
# pragma GCC optimize ("no-rename-registers")
#endif

/*
    Karatsuba with AVX2 or NEON, and AVX512-IFMA (see impl.h for when it is
    used): coefficients nlo to nhi - 1 of the product, for any window.

    Windows. Full and low products (nlo = 0) are full products of the
    operands truncated to nhi. Other windows are middle products, computed
    by the transposed Karatsuba (see _mid_rec).

    Blocks. The block length is the shorter length (min(len2, m) for a
    middle product of m outputs) padded to a multiple of 16 (32 for IFMA's
    code). A product cuts the longer operand into blocks; a middle product
    cuts its outputs, or with few outputs the shorter operand, into blocks.
    A short last block is computed with shorter blocks over the other
    dimension when that is cheaper (_split_last_block). The recursion
    halves the number of blocks of 16, an odd number b into ceil(b/2) and
    floor(b/2).

    Leaves (16 x 16 coefficients). A product leaf broadcasts one
    coefficient of b and multiplies it by windows of 4 coefficients of a,
    into 8 accumulators that hold the 31 output coefficients; the windows
    that leave the block read zeros, as the operands of products are copied
    into blocks of 16 with 4 zeros on each side ("gapped"). A middle-product
    leaf has 4 accumulators. Nodes of 32 coefficients combine their three
    leaves in registers. With NEON the leaves multiply by lane instead, and
    the operands are stored as 32-bit words (see kara_op).

    Arithmetic, by engine (the choice of the engine is described at
    _kara_engine). In one word, all sums and products are taken modulo
    2^64 without reduction (vec4n_mul, vec4n_mul_signed for the middle
    products, whose operands are signed; with NEON, products by lane), and
    each output coefficient is reduced once at the end. With reduced upper
    levels, the same code runs on the longest blocks where it is exact, and
    the levels above add modulo n (see _mul_rec_red); with NEON, the lowest
    products may split an operand into 16-bit limbs. The doubles reduce as
    they go (see fp50_ctx). IFMA's code works on blocks of 32 coefficients
    in 52-bit planes (see ifk_ctx). All but IFMA's code use
    machine_vectors.h.
*/

#if NMOD_POLY_HAVE_KARATSUBA

#include "machine_vectors.h"

#define KARA_ALIGN64(p) ((void *) (((uintptr_t) (p) + 63) & ~(uintptr_t) 63))

/* x[0..3] + y[0..3] and x[0..3] - y[0..3] in one word */
FLINT_FORCE_INLINE vec4n
_sum4(const ulong * x, const ulong * y)
{
    return vec4n_add(vec4n_load_unaligned(x), vec4n_load_unaligned(y));
}

FLINT_FORCE_INLINE vec4n
_diff4(const ulong * x, const ulong * y)
{
    return vec4n_sub(vec4n_load_unaligned(x), vec4n_load_unaligned(y));
}

/*
    The operands of the one-word engine and of its reduced levels: at every
    level they are below 2^32 (sums below n 2^d <= 2^32, the reduced ones
    below n < 2^32), or within 2^31 in absolute value for the differences
    of middle products, and the leaves read only their low 32 bits. With
    NEON they are stored as 32-bit words, so that their sums take four
    lanes of a vector and the leaves load them without packing them; on
    x86 as words (vpmuludq takes the low half of a 64-bit lane). The
    outputs are words in both. vop: four operands.
*/
#if defined(__aarch64__)

#define KARA_PACKED 1
typedef uint32_t kara_op;
typedef uint32x4_t vop;

#define vop_load_aligned(p) vld1q_u32(p)
#define vop_load_unaligned(p) vld1q_u32(p)
#define vop_store_aligned(p, x) vst1q_u32(p, x)
#define vop_store_unaligned(p, x) vst1q_u32(p, x)
#define vop_zero() vdupq_n_u32(0)
#define vop_set_n(n) vdupq_n_u32((uint32_t) (n))
#define vop_add(x, y) vaddq_u32(x, y)
#define vop_sub(x, y) vsubq_u32(x, y)
#define vop_bit_and(x, y) vandq_u32(x, y)
#define vop_shift_right16(x) vshrq_n_u32(x, 16)

/* a[0 .. 3] (words below 2^32) to 32-bit lanes */
FLINT_FORCE_INLINE uint32x4_t
_neon_pack4(const ulong * a)
{
    return vuzp1q_u32(vreinterpretq_u32_u64(vld1q_u64((const uint64_t *) a)),
                      vreinterpretq_u32_u64(vld1q_u64((const uint64_t *) a + 2)));
}

#define vop_load_words(p) _neon_pack4(p)

/* (a + b) % n for n <= 2^31: a + b < 2^32 */
FLINT_FORCE_INLINE vop
vop_addmod_31(vop a, vop b, vop n)
{
    vop s = vaddq_u32(a, b);
    return vminq_u32(s, vsubq_u32(s, n));
}

/* (a + b) % n for n < 2^32: a + b - n where a + b carries */
FLINT_FORCE_INLINE vop
vop_addmod_limited(vop a, vop b, vop n)
{
    vop s = vaddq_u32(a, b), t = vsubq_u32(s, n);
    return vbslq_u32(vcltq_u32(s, a), t, vminq_u32(s, t));
}

#else

#define KARA_PACKED 0
typedef ulong kara_op;
typedef vec4n vop;

#define vop_load_aligned vec4n_load_aligned
#define vop_load_unaligned vec4n_load_unaligned
#define vop_store_aligned vec4n_store_aligned
#define vop_store_unaligned vec4n_store_unaligned
#define vop_zero vec4n_zero
#define vop_set_n vec4n_set_n
#define vop_add vec4n_add
#define vop_sub vec4n_sub
#define vop_addmod_31 vec4n_addmod_31
#define vop_addmod_limited vec4n_addmod_limited
#define vop_load_words vec4n_load_unaligned

#endif

/* operands in a buffer of words */
#define KOP(p) ((kara_op *) (p))

/* x[0..3] + y[0..3] and x[0..3] - y[0..3] on operands */
FLINT_FORCE_INLINE vop
_opsum4(const kara_op * x, const kara_op * y)
{
    return vop_add(vop_load_unaligned(x), vop_load_unaligned(y));
}

FLINT_FORCE_INLINE vop
_opdiff4(const kara_op * x, const kara_op * y)
{
    return vop_sub(vop_load_unaligned(x), vop_load_unaligned(y));
}

/* without this, gcc computes all the products of a leaf first and spills
   them, or keeps the loaded windows in stack temporaries */
#if defined(__GNUC__) && defined(__aarch64__)
/* a vec4n is a pair of 128-bit registers there */
# define KARA_BARRIER4(a0, a1, a2, a3) \
    __asm__ volatile("" : "+w"(a0.e1), "+w"(a0.e2), "+w"(a1.e1), "+w"(a1.e2), \
                          "+w"(a2.e1), "+w"(a2.e2), "+w"(a3.e1), "+w"(a3.e2) \
                     : : "memory")
#elif defined(__GNUC__)
# define KARA_BARRIER4(a0, a1, a2, a3) \
    __asm__ volatile("" : "+x"(a0), "+x"(a1), "+x"(a2), "+x"(a3) : : "memory")
#else
# define KARA_BARRIER4(a0, a1, a2, a3)
#endif

/* blocks of 16 coefficients of an operand of a product, at a stride of 24,
   with 4 zeros before and after each block */
#define KARA_GS 24
#define KARA_GLEN(n) (KARA_GS * ((n) / 16) + 8)
#define KARA_PAD16(n) (((n) + 15) & ~WORD(15))

/*
    A product cuts the longer operand into blocks of n = PAD16(len2)
    coefficients, and a middle product cuts its outputs (or the shorter
    operand) into blocks of n: a last block of r < n coefficients costs as
    much as a full one. Whether to compute it instead with blocks of
    PAD16(r) over the other dimension, of length l, which costs
    ceil(l / PAD16(r)) recursions of size PAD16(r) instead of one of size n
    (counted in leaves).
*/
static int
_split_last_block(slong r, slong n, slong l)
{
    slong rp = KARA_PAD16(r);

    if (r <= 0 || rp >= n)
        return 0;
    return ((l + rp - 1) / rp) * _nmod_poly_karatsuba_leaves(rp / 16)
        < _nmod_poly_karatsuba_leaves(n / 16);
}

/* ---- one word, products ------------------------------------------------ */

#if defined(__aarch64__)

/*
    NEON: the operands of a leaf, 32-bit words (kara_op), are loaded as
    32-bit lanes and multiplied by lane (umlal, smlal by element), so that
    no window is loaded per product. Product leaf: the pairs (a[2p], a[2p + 1]) for
    the even rows j of b, (a[2p - 1], a[2p]) for the odd ones (a shifted by
    one lane), 136 multiply-accumulates for 256 products; middle-product
    leaf: the same two layouts of a[0 .. 30], 128.
*/

/* acc += pair p of V[0 .. 3] (two lanes each) times lane L of B */
#define NEON_PAIR_U(acc, V, p, B, L) \
    acc = ((p) & 1) ? vmlal_high_laneq_u32(acc, V[(p) / 2], B, L) \
                    : vmlal_laneq_u32(acc, vget_low_u32(V[(p) / 2]), B, L)

#define NEON_ROW_EVEN(j) \
    { \
        const int jh = (j) / 2; \
        NEON_PAIR_U(c[jh + 0], A, 0, B[(j) / 4], (j) % 4); \
        NEON_PAIR_U(c[jh + 1], A, 1, B[(j) / 4], (j) % 4); \
        NEON_PAIR_U(c[jh + 2], A, 2, B[(j) / 4], (j) % 4); \
        NEON_PAIR_U(c[jh + 3], A, 3, B[(j) / 4], (j) % 4); \
        NEON_PAIR_U(c[jh + 4], A, 4, B[(j) / 4], (j) % 4); \
        NEON_PAIR_U(c[jh + 5], A, 5, B[(j) / 4], (j) % 4); \
        NEON_PAIR_U(c[jh + 6], A, 6, B[(j) / 4], (j) % 4); \
        NEON_PAIR_U(c[jh + 7], A, 7, B[(j) / 4], (j) % 4); \
    }

#define NEON_ROW_ODD(j) \
    { \
        const int jh = ((j) - 1) / 2; \
        NEON_PAIR_U(c[jh + 0], S, 0, B[(j) / 4], (j) % 4); \
        NEON_PAIR_U(c[jh + 1], S, 1, B[(j) / 4], (j) % 4); \
        NEON_PAIR_U(c[jh + 2], S, 2, B[(j) / 4], (j) % 4); \
        NEON_PAIR_U(c[jh + 3], S, 3, B[(j) / 4], (j) % 4); \
        NEON_PAIR_U(c[jh + 4], S, 4, B[(j) / 4], (j) % 4); \
        NEON_PAIR_U(c[jh + 5], S, 5, B[(j) / 4], (j) % 4); \
        NEON_PAIR_U(c[jh + 6], S, 6, B[(j) / 4], (j) % 4); \
        NEON_PAIR_U(c[jh + 7], S, 7, B[(j) / 4], (j) % 4); \
        NEON_PAIR_U(c[jh + 8], S, 8, B[(j) / 4], (j) % 4); \
    }

/* acc[t] = coefficients 4t to 4t + 3 of a[0..15] b[0..15], for t < 8 */
FLINT_FORCE_INLINE void
_leaf_mul_acc(vec4n * acc, const kara_op * a, const kara_op * b)
{
    const uint32x4_t Z = vdupq_n_u32(0);
    uint32x4_t A[4], S[5], B[4];
    uint64x2_t c[16];
    int t;

    for (t = 0; t < 4; t++)
    {
        A[t] = vld1q_u32(a + 4 * t);
        B[t] = vld1q_u32(b + 4 * t);
    }
    S[0] = vextq_u32(Z, A[0], 3);
    S[1] = vextq_u32(A[0], A[1], 3);
    S[2] = vextq_u32(A[1], A[2], 3);
    S[3] = vextq_u32(A[2], A[3], 3);
    S[4] = vextq_u32(A[3], Z, 3);
    for (t = 0; t < 16; t++)
        c[t] = vdupq_n_u64(0);

    NEON_ROW_EVEN(0) NEON_ROW_ODD(1) NEON_ROW_EVEN(2) NEON_ROW_ODD(3)
    NEON_ROW_EVEN(4) NEON_ROW_ODD(5) NEON_ROW_EVEN(6) NEON_ROW_ODD(7)
    NEON_ROW_EVEN(8) NEON_ROW_ODD(9) NEON_ROW_EVEN(10) NEON_ROW_ODD(11)
    NEON_ROW_EVEN(12) NEON_ROW_ODD(13) NEON_ROW_EVEN(14) NEON_ROW_ODD(15)

    for (t = 0; t < 8; t++)
    {
        acc[t].e1 = c[2 * t];
        acc[t].e2 = c[2 * t + 1];
    }
}

#else

/* acc[t] = coefficients 4t to 4t + 3 of a[0..15] b[0..15], for t < 8; a is
   a block of a gapped operand */
#define KARA_MUL_T(t, j, acc) \
    if (4 * (t) - (j) >= -3 && 4 * (t) - (j) <= 15) \
        acc = vec4n_add(acc, \
                vec4n_mul(vec4n_load_unaligned(a + 4 * (t) - (j)), bj));

#define KARA_MUL_J(j) \
    { \
        const vec4n bj = vec4n_set_n(b[j]); \
        KARA_MUL_T(0, j, a0) KARA_MUL_T(1, j, a1) \
        KARA_MUL_T(2, j, a2) KARA_MUL_T(3, j, a3) \
        KARA_MUL_T(4, j, a4) KARA_MUL_T(5, j, a5) \
        KARA_MUL_T(6, j, a6) KARA_MUL_T(7, j, a7) \
        KARA_BARRIER4(a0, a1, a2, a3); \
        KARA_BARRIER4(a4, a5, a6, a7); \
    }

FLINT_FORCE_INLINE void
_leaf_mul_acc(vec4n * acc, const kara_op * a, const kara_op * b)
{
    vec4n a0, a1, a2, a3, a4, a5, a6, a7;

    a0 = a1 = a2 = a3 = a4 = a5 = a6 = a7 = vec4n_zero();

    KARA_MUL_J(0) KARA_MUL_J(1) KARA_MUL_J(2) KARA_MUL_J(3)
    KARA_MUL_J(4) KARA_MUL_J(5) KARA_MUL_J(6) KARA_MUL_J(7)
    KARA_MUL_J(8) KARA_MUL_J(9) KARA_MUL_J(10) KARA_MUL_J(11)
    KARA_MUL_J(12) KARA_MUL_J(13) KARA_MUL_J(14) KARA_MUL_J(15)

    acc[0] = a0; acc[1] = a1; acc[2] = a2; acc[3] = a3;
    acc[4] = a4; acc[5] = a5; acc[6] = a6; acc[7] = a7;
}

#endif

/* c[0..31] = a[0..15] b[0..15] (c[31] = 0), c 32-byte aligned; the stores
   are written out: as a loop, gcc may turn them into a copy of acc, with
   512-bit moves where it tunes for 512-bit vectors (znver4,
   sapphirerapids), which then wait for the 256-bit stores of acc */
FLINT_FORCE_INLINE void
_leaf_mul(ulong * c, const kara_op * a, const kara_op * b)
{
    vec4n acc[8];

    _leaf_mul_acc(acc, a, b);
    vec4n_store_aligned(c, acc[0]);
    vec4n_store_aligned(c + 4, acc[1]);
    vec4n_store_aligned(c + 8, acc[2]);
    vec4n_store_aligned(c + 12, acc[3]);
    vec4n_store_aligned(c + 16, acc[4]);
    vec4n_store_aligned(c + 20, acc[5]);
    vec4n_store_aligned(c + 24, acc[6]);
    vec4n_store_aligned(c + 28, acc[7]);
}

/* gapped block s = x + y (x, y blocks of gapped operands) */
FLINT_FORCE_INLINE void
_gap_add16(kara_op * s, const kara_op * x, const kara_op * y)
{
    const vop z = vop_zero();

    vop_store_aligned(s - 4, z);
    vop_store_aligned(s, _opsum4(x, y));
    vop_store_aligned(s + 4, _opsum4(x + 4, y + 4));
    vop_store_aligned(s + 8, _opsum4(x + 8, y + 8));
    vop_store_aligned(s + 12, _opsum4(x + 12, y + 12));
    vop_store_aligned(s + 16, z);
}

FLINT_FORCE_INLINE void
_gap_copy16(kara_op * s, const kara_op * x)
{
    const vop z = vop_zero();

    vop_store_aligned(s - 4, z);
    vop_store_aligned(s, vop_load_aligned(x));
    vop_store_aligned(s + 4, vop_load_aligned(x + 4));
    vop_store_aligned(s + 8, vop_load_aligned(x + 8));
    vop_store_aligned(s + 12, vop_load_aligned(x + 12));
    vop_store_aligned(s + 16, z);
}

/* c[0..63] = a b for 32 coefficients, a and b gapped; the third product
   is combined in registers */
static void
_node32_mul(ulong * c, const kara_op * a, const kara_op * b)
{
    ulong buf[64 + 8];
    kara_op * sa = (kara_op *) KARA_ALIGN64(buf) + 4;
    kara_op * sb = sa + KARA_GS;
    vec4n p[8];
    int j;

    /* sums first, so that their stores have retired when the leaf reads
       windows across them */
    _gap_add16(sa, a, a + KARA_GS);
    _gap_add16(sb, b, b + KARA_GS);
    _leaf_mul(c, a, b);
    _leaf_mul(c + 32, a + KARA_GS, b + KARA_GS);
    _leaf_mul_acc(p, sa, sb);

    for (j = 0; j < 4; j++)
    {
        vec4n u = vec4n_load_aligned(c + 4 * j);
        vec4n x = vec4n_load_aligned(c + 16 + 4 * j);
        vec4n y = vec4n_load_aligned(c + 32 + 4 * j);
        vec4n v = vec4n_load_aligned(c + 48 + 4 * j);

        vec4n_store_aligned(c + 16 + 4 * j,
                vec4n_sub(vec4n_add(x, p[j]), vec4n_add(u, y)));
        vec4n_store_aligned(c + 32 + 4 * j,
                vec4n_sub(vec4n_add(y, p[j + 4]), vec4n_add(x, v)));
    }
}

static slong
_mul_rec_scratch(slong n)
{
    slong s = 0, h;

    while (n > 32)
    {
        h = 16 * ((n / 16 + 1) / 2);
        s += 2 * KARA_GLEN(h) + 2 * h;
        n = h;
    }

    return s;
}

/* gapped copy of x (len coefficients, zero-padded to n, a multiple of 16)
   at g, 32-byte aligned, as operands; returns the address of block 0 */
static kara_op *
_gap(kara_op * g, const ulong * x, slong len, slong n)
{
    const vop z = vop_zero();
    kara_op * g0 = g + 4, * blk;
    slong k, j;

    for (k = 0; k < n / 16; k++)
    {
        blk = g0 + KARA_GS * k;
        vop_store_aligned(blk - 4, z);
        if (16 * k + 16 <= len)
        {
            const ulong * xk = x + 16 * k;
            vop_store_aligned(blk, vop_load_words(xk));
            vop_store_aligned(blk + 4, vop_load_words(xk + 4));
            vop_store_aligned(blk + 8, vop_load_words(xk + 8));
            vop_store_aligned(blk + 12, vop_load_words(xk + 12));
        }
        else
        {
            for (j = 0; j < 16; j++)
                blk[j] = (16 * k + j < len) ? x[16 * k + j] : 0;
        }
        vop_store_aligned(blk + 16, z);
    }

    return g0;
}

/* c[h + i] += p1[i] - P0[i] - P2[i], both halves in one pass, for
   P0 = c[0 .. 2h - 1] and P2 = c[2h .. 2h + 2l - 1] (its high half stops at
   e = 2l - h) */
FLINT_FORCE_INLINE void
_mul_combine(ulong * c, const ulong * p1, slong h, slong l)
{
    slong i, e = 2 * l - h;

    for (i = 0; i < h; i += 4)
    {
        vec4n u = vec4n_load_aligned(c + i);
        vec4n x = vec4n_load_aligned(c + h + i);
        vec4n y = vec4n_load_aligned(c + 2 * h + i);
        vec4n v = (i < e) ? vec4n_load_aligned(c + 3 * h + i) : vec4n_zero();
        vec4n q0 = vec4n_load_aligned(p1 + i);
        vec4n q1 = vec4n_load_aligned(p1 + h + i);

        vec4n_store_aligned(c + h + i,
                            vec4n_sub(vec4n_add(x, q0), vec4n_add(u, y)));
        vec4n_store_aligned(c + 2 * h + i,
                            vec4n_sub(vec4n_add(y, q1), vec4n_add(x, v)));
    }
}

/* gapped block s = x + y mod n, x and y in [0, n), n <= 2^31, or any n
   if lim */
FLINT_FORCE_INLINE void
_gap_add16_red(kara_op * s, const kara_op * x, const kara_op * y, vop N,
               int lim)
{
    const vop z = vop_zero();
    int i;

    vop_store_aligned(s - 4, z);
    for (i = 0; i < 16; i += 4)
    {
        vop u = vop_load_aligned(x + i), v = vop_load_aligned(y + i);

        vop_store_aligned(s + i, lim ? vop_addmod_limited(u, v, N)
                                     : vop_addmod_31(u, v, N));
    }
    vop_store_aligned(s + 16, z);
}

static void _mul_rec(ulong * c, const kara_op * a, const kara_op * b,
                     slong n, ulong * scr);
static void _mul_rec_red(ulong * c, const kara_op * a, const kara_op * b,
                         slong n, ulong * scr, const nmod_t * mod);

/* one level of _mul_rec (red = 0) or of _mul_rec_red (red = 1, the sums
   reduced modulo n, see below): with m = n / 16 blocks, h = 16 ceil(m/2)
   and l = n - h, c = P0 + x^h (P1 - P0 - P2) + x^2h P2 for P0 = a0 b0,
   P2 = a1 b1 and P1 = (a0 + a1)(b0 + b1), the sums gapped in scr */
FLINT_FORCE_INLINE void
_mul_level(ulong * c, const kara_op * a, const kara_op * b, slong n,
           ulong * scr, const nmod_t * mod, int red)
{
    slong m = n / 16, hb = (m + 1) / 2, lb = m - hb, h = 16 * hb, l = 16 * lb;
    kara_op * sa = (kara_op *) scr + 4;
    kara_op * sb = (kara_op *) scr + KARA_GLEN(h) + 4;
    ulong * p1 = scr + 2 * KARA_GLEN(h), * rest = p1 + 2 * h;
    vop N = red ? vop_set_n(mod->n) : vop_zero();
    int lim = NMOD_POLY_HAVE_KARATSUBA_LIMBS && red
              && mod->n > (UWORD(1) << 31);
    slong k;

    for (k = 0; k < hb; k++)
    {
        if (k < lb && red)
        {
            _gap_add16_red(sa + KARA_GS * k, a + KARA_GS * k,
                           a + KARA_GS * (k + hb), N, lim);
            _gap_add16_red(sb + KARA_GS * k, b + KARA_GS * k,
                           b + KARA_GS * (k + hb), N, lim);
        }
        else if (k < lb)
        {
            _gap_add16(sa + KARA_GS * k, a + KARA_GS * k,
                       a + KARA_GS * (k + hb));
            _gap_add16(sb + KARA_GS * k, b + KARA_GS * k,
                       b + KARA_GS * (k + hb));
        }
        else
        {
            _gap_copy16(sa + KARA_GS * k, a + KARA_GS * k);
            _gap_copy16(sb + KARA_GS * k, b + KARA_GS * k);
        }
    }

    if (red)
    {
        _mul_rec_red(c, a, b, h, rest, mod);
        _mul_rec_red(c + 2 * h, a + KARA_GS * hb, b + KARA_GS * hb, l, rest,
                     mod);
        _mul_rec_red(p1, sa, sb, h, rest, mod);
    }
    else
    {
        _mul_rec(c, a, b, h, rest);
        _mul_rec(c + 2 * h, a + KARA_GS * hb, b + KARA_GS * hb, l, rest);
        _mul_rec(p1, sa, sb, h, rest);
    }

    _mul_combine(c, p1, h, l);
}

/* c[0 .. 2n - 1] = a b (c[2n - 1] = 0), n a multiple of 16, a and b
   gapped, c and scr 32-byte aligned */
static void
_mul_rec(ulong * c, const kara_op * a, const kara_op * b, slong n,
         ulong * scr)
{
    if (n == 16)
        _leaf_mul(c, a, b);
    else if (n == 32)
        _node32_mul(c, a, b);
    else
        _mul_level(c, a, b, n, scr, NULL, 0);
}

/*
    The reduced upper levels: beyond the lengths where one word is exact,
    for n <= 2^30 (where it is exact for one leaf). The products of the
    lengths where it is exact (the nodes) are computed as above, their
    outputs reduced lazily to [0, 2n) (_nmod_vec_reduce_lazy); above them,
    the operand sums are reduced modulo n and the combinations are those of
    the exact code, on signed words in two's complement: after k levels
    above the nodes they stay below 2^(31 + 2k) in absolute value (four
    terms per level), that is below 2^25 N^2 for blocks of N coefficients.
    Middle products go the same way (_mid_rec_red), each level adding two
    terms and the rows of leaves of odd splits. The entry takes the reduced
    levels for at most 2^17 coefficients in the shorter operand
    (_kara_reduced_ok): then an output, the sum of at most 3 blocks for a
    product, or of len2 / N + 2 for a middle product by blocks of N
    outputs, stays below 2^61, and a multiple of n of at least 2^62 added
    makes it nonnegative for the final reduction (_kara_reduce_signed).

    With NEON (NMOD_POLY_HAVE_KARATSUBA_LIMBS), they go on for n < 2^32
    (products) and n < 2^31 (middle products, whose leaves multiply signed
    32-bit lanes), with nodes on 16-bit limbs of the second operand:
    a b = a b0 + 2^16 a b1 for b = b0 + 2^16 b1, each product exact in one
    word as long as the sums of a stay below 2^32 (2^31) (_limb_node_ok):
    nodes of 32 coefficients for products with n <= 2^31, of 16 otherwise.
    Their outputs, below 2n < 2^33, grow as above, and the entry takes
    these levels for at most 2^14 coefficients.
*/

/* as _mul_rec_scratch, the splits going down to 16 (32 may be split), and
   with limbs room for a node of at most 32 */
static slong
_mul_rec_red_scratch(slong n)
{
    slong s = NMOD_POLY_HAVE_KARATSUBA_LIMBS ? 2 * KARA_GLEN(32) + 64 : 0, h;

    while (n > 16)
    {
        h = 16 * ((n / 16 + 1) / 2);
        s += 2 * KARA_GLEN(h) + 2 * h;
        n = h;
    }

    return s;
}

#if NMOD_POLY_HAVE_KARATSUBA_LIMBS

/* whether a node of len <= 32 coefficients on 16-bit limbs is exact: the
   sums of a below 2^32 (2^31 for middle products), as in
   _nmod_poly_karatsuba_one_word; the outputs stay below 2^53 */
FLINT_FORCE_INLINE int
_limb_node_ok(ulong n, slong len, int mid)
{
    slong d = FLINT_BIT_COUNT((len + 15) / 16 - 1);

    return n <= ((UWORD(1) << (mid ? 31 : 32)) >> d);
}

/* the node of a product (b gapped): a b = a b0 + 2^16 a b1, both exact,
   reduced lazily */
static void
_mul_node_limbs(ulong * c, const kara_op * a, const kara_op * b, slong n,
                ulong * scr, const nmod_t * mod)
{
    slong G = KARA_GLEN(n), i;
    kara_op * b0 = (kara_op *) scr, * b1 = b0 + G;
    ulong * t = scr + 2 * G;
    const kara_op * bg = b - 4;
    const vop M16 = vop_set_n(0xffff);

    FLINT_ASSERT(n <= 32);

    for (i = 0; i < G; i += 4)
    {
        vop x = vop_load_aligned(bg + i);

        vop_store_aligned(b0 + i, vop_bit_and(x, M16));
        vop_store_aligned(b1 + i, vop_shift_right16(x));
    }
    _mul_rec(c, a, b0 + 4, n, NULL);
    _mul_rec(t, a, b1 + 4, n, NULL);
    _nmod_vec_reduce_lazy(c, c, 2 * n, *mod);
    _nmod_vec_reduce_lazy(t, t, 2 * n, *mod);
    for (i = 0; i < 2 * n; i += 4)
        vec4n_store_aligned(c + i, vec4n_add(vec4n_load_aligned(c + i),
                vec4n_bit_shift_left(vec4n_load_aligned(t + i), 16)));
    _nmod_vec_reduce_lazy(c, c, 2 * n, *mod);
}

#endif

/* as _mul_rec, operands in [0, n), outputs congruent to a b modulo n,
   signed (see above) */
static void
_mul_rec_red(ulong * c, const kara_op * a, const kara_op * b, slong n,
             ulong * scr, const nmod_t * mod)
{
    if (_nmod_poly_karatsuba_one_word(mod->n, n, n, 0))
    {
        _mul_rec(c, a, b, n, scr);
        _nmod_vec_reduce_lazy(c, c, 2 * n, *mod);
    }
#if NMOD_POLY_HAVE_KARATSUBA_LIMBS
    else if (mod->n > (UWORD(1) << 30) && _limb_node_ok(mod->n, n, 0))
        _mul_node_limbs(c, a, b, n, scr, mod);
#endif
    else
        _mul_level(c, a, b, n, scr, mod, 1);
}

/* whether the entry takes the reduced levels (see above) for a shorter
   operand of len2 coefficients */
FLINT_FORCE_INLINE int
_kara_reduced_ok(ulong n, slong len2, int mid)
{
    if (n <= (UWORD(1) << 30))
        return len2 <= (WORD(1) << 17);

    return NMOD_POLY_HAVE_KARATSUBA_LIMBS && n < (UWORD(1) << (mid ? 31 : 32))
        && len2 <= (WORD(1) << 14);
}

/* the signed outputs of the reduced levels to [0, n): a multiple of n of at
   least 2^62 added, then the reduction */
static void
_kara_reduce_signed(nn_ptr res, ulong * c, slong len, const nmod_t * mod)
{
    ulong K = ((UWORD(1) << 62) / mod->n + 1) * mod->n;
    slong i;

    for (i = 0; i < len; i++)
        c[i] += K;
    _nmod_vec_reduce(res, c, len, *mod);
}

/* out[0 .. len1 + len2 - 2] = a b, exact one-word values (mod NULL) or
   those of the reduced levels (see below), for len1 >= len2 >= 1; out
   32-byte aligned, with room for len1 + 2 PAD16(len2) words */
static void
_mul_raw(ulong * out, const ulong * a, slong len1, const ulong * b, slong len2,
         const nmod_t * mod)
{
    slong n = KARA_PAD16(len2), k0, i;
    ulong * w, * ga, * gb, * p, * scr;
    kara_op * pa, * pb;
    TMP_INIT;

    /* the bound of the reduced levels relies on the cap of the entry */
    FLINT_ASSERT(mod == NULL || _kara_reduced_ok(mod->n, len2, 0));

    TMP_START;
    w = KARA_ALIGN64(TMP_ALLOC((2 * KARA_GLEN(n) + 2 * n + 8
                                + (mod ? _mul_rec_red_scratch(n)
                                       : _mul_rec_scratch(n)))
                               * sizeof(ulong)));
    ga = w;
    gb = ga + KARA_GLEN(n);
    p = gb + KARA_GLEN(n);
    scr = p + 2 * n;

    pb = _gap((kara_op *) gb, b, len2, n);
    pa = _gap((kara_op *) ga, a, FLINT_MIN(n, len1), n);
    if (mod)
        _mul_rec_red(out, pa, pb, n, scr, mod);
    else
        _mul_rec(out, pa, pb, n, scr);

    for (k0 = n; k0 < len1; k0 += n)
    {
        pa = _gap((kara_op *) ga, a + k0, FLINT_MIN(n, len1 - k0), n);
        if (mod)
            _mul_rec_red(p, pa, pb, n, scr, mod);
        else
            _mul_rec(p, pa, pb, n, scr);

        /* the first n overlap the previous block, whose last word is 0;
           the whole block is written, its last word 0 too */
        for (i = 0; i < n; i += 4)
            vec4n_store_aligned(out + k0 + i, _sum4(out + k0 + i, p + i));
        for ( ; i < 2 * n; i += 4)
            vec4n_store_aligned(out + k0 + i, vec4n_load_aligned(p + i));
    }

    TMP_END;
}

/* ---- one word, middle products (transposed Karatsuba) ------------------ */

/* MP(a, b) for n coefficients: r[k] = sum_{i < n} a[k + n - 1 - i] b[i] for
   k < n, a having 2n - 1 coefficients */

#if defined(__aarch64__)

#define NEON_PAIR_S(acc, V, p, B, L) \
    acc = ((p) & 1) ? vmlal_high_laneq_s32(acc, V[(p) / 2], B, L) \
                    : vmlal_laneq_s32(acc, vget_low_s32(V[(p) / 2]), B, L)

/* outputs 2t, 2t + 1 take a[15 - i + 2t], a[16 - i + 2t]: pair
   (15 - i) / 2 + t of P for odd i, pair (16 - i) / 2 + t of S for even i */
#define NEON_MID_I(i) \
    { \
        const int q0 = ((i) & 1) ? (15 - (i)) / 2 : (16 - (i)) / 2; \
        if ((i) & 1) \
        { \
            NEON_PAIR_S(r[0], P, q0 + 0, B[(i) / 4], (i) % 4); \
            NEON_PAIR_S(r[1], P, q0 + 1, B[(i) / 4], (i) % 4); \
            NEON_PAIR_S(r[2], P, q0 + 2, B[(i) / 4], (i) % 4); \
            NEON_PAIR_S(r[3], P, q0 + 3, B[(i) / 4], (i) % 4); \
            NEON_PAIR_S(r[4], P, q0 + 4, B[(i) / 4], (i) % 4); \
            NEON_PAIR_S(r[5], P, q0 + 5, B[(i) / 4], (i) % 4); \
            NEON_PAIR_S(r[6], P, q0 + 6, B[(i) / 4], (i) % 4); \
            NEON_PAIR_S(r[7], P, q0 + 7, B[(i) / 4], (i) % 4); \
        } \
        else \
        { \
            NEON_PAIR_S(r[0], S, q0 + 0, B[(i) / 4], (i) % 4); \
            NEON_PAIR_S(r[1], S, q0 + 1, B[(i) / 4], (i) % 4); \
            NEON_PAIR_S(r[2], S, q0 + 2, B[(i) / 4], (i) % 4); \
            NEON_PAIR_S(r[3], S, q0 + 3, B[(i) / 4], (i) % 4); \
            NEON_PAIR_S(r[4], S, q0 + 4, B[(i) / 4], (i) % 4); \
            NEON_PAIR_S(r[5], S, q0 + 5, B[(i) / 4], (i) % 4); \
            NEON_PAIR_S(r[6], S, q0 + 6, B[(i) / 4], (i) % 4); \
            NEON_PAIR_S(r[7], S, q0 + 7, B[(i) / 4], (i) % 4); \
        } \
    }

/* acc[t] += coefficients 4t to 4t + 3 of MP(a, b) for 16 coefficients,
   t < 4; the operands are signed, below 2^31 in absolute value, in two's
   complement: 32-bit words (kara_op), or words read in place where aw
   (for a) or bw (for b) is set, narrowed as they are loaded (constant at
   each call) */
FLINT_FORCE_INLINE void
_leaf_mid_acc_gen(vec4n * acc, const void * a, const void * b, int aw,
                  int bw)
{
    const int32_t * as = (const int32_t *) a;
    const ulong * a64 = (const ulong *) a;
    int32x4_t P[8], S[8], B[4];
    int64x2_t r[8];
    int t;

    /* a[0 .. 30] in P (P[7] = (a28, a29, a30, 0)); S[k] = a[4k - 1 .. 4k + 2]
       (a[-1] = 0) */
    for (t = 0; t < 7; t++)
        P[t] = aw ? vreinterpretq_s32_u32(_neon_pack4(a64 + 4 * t))
                  : vld1q_s32(as + 4 * t);
    if (aw)
        P[7] = vreinterpretq_s32_u32(vuzp1q_u32(
                vreinterpretq_u32_u64(vld1q_u64((const uint64_t *) a64 + 28)),
                vreinterpretq_u32_u64(vsetq_lane_u64(a64[30], vdupq_n_u64(0), 0))));
    else
        P[7] = vcombine_s32(vld1_s32(as + 28),
                            vset_lane_s32(as[30], vdup_n_s32(0), 0));
    S[0] = vextq_s32(vdupq_n_s32(0), P[0], 3);
    for (t = 1; t < 8; t++)
        S[t] = vextq_s32(P[t - 1], P[t], 3);
    for (t = 0; t < 4; t++)
        B[t] = bw ? vreinterpretq_s32_u32(_neon_pack4((const ulong *) b + 4 * t))
                  : vld1q_s32((const int32_t *) b + 4 * t);
    for (t = 0; t < 4; t++)
    {
        r[2 * t] = vreinterpretq_s64_u64(acc[t].e1);
        r[2 * t + 1] = vreinterpretq_s64_u64(acc[t].e2);
    }

    NEON_MID_I(0) NEON_MID_I(1) NEON_MID_I(2) NEON_MID_I(3)
    NEON_MID_I(4) NEON_MID_I(5) NEON_MID_I(6) NEON_MID_I(7)
    NEON_MID_I(8) NEON_MID_I(9) NEON_MID_I(10) NEON_MID_I(11)
    NEON_MID_I(12) NEON_MID_I(13) NEON_MID_I(14) NEON_MID_I(15)

    for (t = 0; t < 4; t++)
    {
        acc[t].e1 = vreinterpretq_u64_s64(r[2 * t]);
        acc[t].e2 = vreinterpretq_u64_s64(r[2 * t + 1]);
    }
}

FLINT_FORCE_INLINE void
_leaf_mid_acc(vec4n * acc, const kara_op * a, const kara_op * b)
{
    _leaf_mid_acc_gen(acc, a, b, 0, 0);
}

#else

/* acc[t] += coefficients 4t to 4t + 3 of MP(a, b) for 16 coefficients,
   t < 4; the operands are signed, below 2^31 in absolute value, stored in
   words in two's complement (vec4n_mul_signed reads their low 32 bits) */
#define KARA_MID_TERM(k) vec4n_mul_signed(vec4n_load_unaligned(a + (k)), bi)

#define KARA_MID_I(i) \
    { \
        const vec4n bi = vec4n_set_n(b[i]); \
        a0 = vec4n_add(a0, KARA_MID_TERM(15 - (i))); \
        a1 = vec4n_add(a1, KARA_MID_TERM(19 - (i))); \
        a2 = vec4n_add(a2, KARA_MID_TERM(23 - (i))); \
        a3 = vec4n_add(a3, KARA_MID_TERM(27 - (i))); \
        KARA_BARRIER4(a0, a1, a2, a3); \
    }

FLINT_FORCE_INLINE void
_leaf_mid_acc(vec4n * acc, const kara_op * a, const kara_op * b)
{
    vec4n a0 = acc[0], a1 = acc[1], a2 = acc[2], a3 = acc[3];

    KARA_MID_I(0) KARA_MID_I(1) KARA_MID_I(2) KARA_MID_I(3)
    KARA_MID_I(4) KARA_MID_I(5) KARA_MID_I(6) KARA_MID_I(7)
    KARA_MID_I(8) KARA_MID_I(9) KARA_MID_I(10) KARA_MID_I(11)
    KARA_MID_I(12) KARA_MID_I(13) KARA_MID_I(14) KARA_MID_I(15)

    acc[0] = a0; acc[1] = a1; acc[2] = a2; acc[3] = a3;
}

#endif

FLINT_FORCE_INLINE void
_leaf_mid(ulong * r, const kara_op * a, const kara_op * b)
{
    vec4n acc[4];

    acc[0] = acc[1] = acc[2] = acc[3] = vec4n_zero();
    _leaf_mid_acc(acc, a, b);
    vec4n_store_unaligned(r, acc[0]);
    vec4n_store_unaligned(r + 4, acc[1]);
    vec4n_store_unaligned(r + 8, acc[2]);
    vec4n_store_unaligned(r + 12, acc[3]);
}

/* s[0..30] = x[0..30] + y[0..30], s 32-byte aligned */
FLINT_FORCE_INLINE void
_add31(kara_op * s, const kara_op * x, const kara_op * y)
{
    int i;

    for (i = 0; i < 28; i += 4)
        vop_store_aligned(s + i, _opsum4(x + i, y + i));
    s[28] = x[28] + y[28];
    s[29] = x[29] + y[29];
    s[30] = x[30] + y[30];
}

/* MP for 32 coefficients, the outer leaves starting from +- beta */
static void
_node32_mid(ulong * r, const kara_op * a, const kara_op * b)
{
    ulong buf[96 + 8];
    kara_op * db = (kara_op *) KARA_ALIGN64(buf), * s1 = db + 32;
    kara_op * s2 = db + 64;
    vec4n beta[4], acc[4];
    int t;

    for (t = 0; t < 16; t += 4)
        vop_store_aligned(db + t, _opdiff4(b + t, b + 16 + t));
    _add31(s1, a, a + 16);
    _add31(s2, a + 16, a + 32);

    beta[0] = beta[1] = beta[2] = beta[3] = vec4n_zero();
    _leaf_mid_acc(beta, a + 16, db);

    for (t = 0; t < 4; t++)
        acc[t] = beta[t];
    _leaf_mid_acc(acc, s1, b + 16);
    for (t = 0; t < 4; t++)
        vec4n_store_unaligned(r + 4 * t, acc[t]);

    for (t = 0; t < 4; t++)
        acc[t] = vec4n_sub(vec4n_zero(), beta[t]);
    _leaf_mid_acc(acc, s2, b);
    for (t = 0; t < 4; t++)
        vec4n_store_unaligned(r + 16 + 4 * t, acc[t]);
}

#if KARA_PACKED

/* MP(a, b) for 16 and 32 coefficients with a and b words read in place (a
   block of a middle product, as main): the leaves narrow them as they load
   them, instead of a packed copy */
static void
_leaf_mid_words(ulong * r, const ulong * a, const ulong * b)
{
    vec4n acc[4];

    acc[0] = acc[1] = acc[2] = acc[3] = vec4n_zero();
    _leaf_mid_acc_gen(acc, a, b, 1, 1);
    vec4n_store_unaligned(r, acc[0]);
    vec4n_store_unaligned(r + 4, acc[1]);
    vec4n_store_unaligned(r + 8, acc[2]);
    vec4n_store_unaligned(r + 12, acc[3]);
}

static void
_node32_mid_words(ulong * r, const ulong * a, const ulong * b)
{
    kara_op db[16], s1[32], s2[32];
    vec4n beta[4], acc[4];
    int t;

    for (t = 0; t < 16; t += 4)
        vop_store_unaligned(db + t, vop_sub(vop_load_words(b + t),
                                            vop_load_words(b + 16 + t)));
    for (t = 0; t < 28; t += 4)
    {
        vop x = vop_load_words(a + 16 + t);

        vop_store_unaligned(s1 + t, vop_add(vop_load_words(a + t), x));
        vop_store_unaligned(s2 + t, vop_add(x, vop_load_words(a + 32 + t)));
    }
    for ( ; t < 31; t++)
    {
        s1[t] = a[t] + a[16 + t];
        s2[t] = a[16 + t] + a[32 + t];
    }

    beta[0] = beta[1] = beta[2] = beta[3] = vec4n_zero();
    _leaf_mid_acc_gen(beta, a + 16, db, 1, 0);

    for (t = 0; t < 4; t++)
        acc[t] = beta[t];
    _leaf_mid_acc_gen(acc, s1, b + 16, 0, 1);
    for (t = 0; t < 4; t++)
        vec4n_store_unaligned(r + 4 * t, acc[t]);

    for (t = 0; t < 4; t++)
        acc[t] = vec4n_sub(vec4n_zero(), beta[t]);
    _leaf_mid_acc_gen(acc, s2, b, 0, 1);
    for (t = 0; t < 4; t++)
        vec4n_store_unaligned(r + 16 + 4 * t, acc[t]);
}

#endif

static slong
_mid_rec_scratch(slong n)
{
    slong s = 0, h;

    while (n > 32)
    {
        h = 16 * ((n / 16 + 1) / 2);
        s += 6 * h;
        n = h;
    }

    return s;
}

/* x[0 .. count - 1] = a[start .. start + count - 1], zero outside [0, len) */
static void
_gather_words(ulong * x, const ulong * a, slong len, slong start,
              slong count)
{
    slong lo = FLINT_MAX(start, 0), hi = FLINT_MIN(start + count, len);

    if (lo >= hi)
    {
        flint_mpn_zero(x, count);
        return;
    }

    if (lo > start)
        flint_mpn_zero(x, lo - start);
    flint_mpn_copyi(x + (lo - start), a + lo, hi - lo);
    if (hi - start < count)
        flint_mpn_zero(x + (hi - start), count - (hi - start));
}

/* the same as operands */
static void
_gather(kara_op * x, const ulong * a, slong len, slong start, slong count)
{
#if KARA_PACKED
    slong lo = FLINT_MAX(start, 0), hi = FLINT_MIN(start + count, len);
    slong i;

    if (lo >= hi)
    {
        for (i = 0; i < count; i++)
            x[i] = 0;
        return;
    }
    for (i = 0; i < lo - start; i++)
        x[i] = 0;
    for (i = hi - start; i < count; i++)
        x[i] = 0;
    x += lo - start;
    a += lo;
    for (i = 0; i + 4 <= hi - lo; i += 4)
        vop_store_unaligned(x + i, vop_load_words(a + i));
    for ( ; i < hi - lo; i++)
        x[i] = a[i];
#else
    _gather_words(x, a, len, start, count);
#endif
}

/* ---- doubles (n < 2^50) ------------------------------------------------ */

#if NMOD_POLY_HAVE_KARATSUBA_FP50

/*
    Doubles, with the arithmetic of machine_vectors.h. The inputs are
    residues in [0, n); the sums made by the recursion are reduced as
    v - n round(v/n) (fp50_red: at most n/2 + 2^-52 |v| in absolute value
    for |v| < 2^53, so within [-n/2 - 2, n/2 + 2]).

    A product w b is split exactly as h + l, with h = fl(w b) and
    l = fma(w, b, -h), and h is reduced at once as e = h - q n with
    q = round(w (b/n)): b/n is computed once per coefficient of b, so that
    q does not wait for h. For n < 2^50, |w b/n - q| <= 3/4 (q is rounded
    with the constant 3 2^51, in one fused operation) and
    |l| < n^2 2^-53 < n/8, so |e| < 7n/8.

    A leaf sums the e and the l of each output separately and reduces the
    e after their first 8 terms, so |E| < n/2 + 2 + 7n. Since the l of the
    last 8 terms cancel in E + L, |E + L| < n/2 + 2 + 8 (3n/4) + 8 (n/8),
    below 2^53; E + L is reduced once more at the end of the leaf.
*/
typedef struct
{
    vec4d P, PINV, C;
    double p, pinv;
}
fp50_ctx;

static void
fp50_init(fp50_ctx * c, ulong n)
{
    c->p = (double) n;
    c->pinv = 1.0 / c->p;
    c->P = vec4d_set_d(c->p);
    c->PINV = vec4d_set_d(c->pinv);
    c->C = vec4d_set_d(6755399441055744.0);     /* 3 2^51 */
}

/* v - n round(v/n), as vec4d_reduce_to_pm1n, but always rounding with the
   constant 3 2^51, as in the leaves (vec4d_reduce_to_pm1n uses vroundpd
   where FLINT_FFT_SMALL_ROUND_USE_NATIVE is set): 2 uops on every target,
   against 3 for mul and vroundpd on Intel; |v/n| <= 2^51 holds here */
FLINT_FORCE_INLINE vec4d
fp50_red(vec4d v, const fp50_ctx * c)
{
    vec4d q = vec4d_sub(vec4d_fmadd_fused(v, c->PINV, c->C), c->C);

    return vec4d_fnmadd_fused(q, c->P, v);
}

FLINT_FORCE_INLINE double
fp50_red1(double v, const fp50_ctx * c)
{
    const double C = 6755399441055744.0;    /* 3 2^51 */
    double q = vec1d_sub(vec1d_fmadd(v, c->pinv, C), C);

    return vec1d_fnmadd(q, c->p, v);
}

/* x[0..3] + y[0..3] and x[0..3] - y[0..3], reduced */
FLINT_FORCE_INLINE vec4d
fp50_sum4(const double * x, const double * y, const fp50_ctx * c)
{
    return fp50_red(vec4d_add(vec4d_load_unaligned(x),
                              vec4d_load_unaligned(y)), c);
}

FLINT_FORCE_INLINE vec4d
fp50_diff4(const double * x, const double * y, const fp50_ctx * c)
{
    return fp50_red(vec4d_sub(vec4d_load_unaligned(x),
                              vec4d_load_unaligned(y)), c);
}

#if defined(__GNUC__)
# define KARA_BARRIER8D(a0, a1, a2, a3, a4, a5, a6, a7) \
    __asm__ volatile("" : "+x"(a0), "+x"(a1), "+x"(a2), "+x"(a3), \
                          "+x"(a4), "+x"(a5), "+x"(a6), "+x"(a7) : : "memory")
#else
# define KARA_BARRIER8D(a0, a1, a2, a3, a4, a5, a6, a7)
#endif

/* one product w b into E (reduced part) and L (low part), bq = b/n; the
   three fused operations must be fused for the bounds above */
#define FP50_STEP(w, bj, bq, E, L) \
    do { \
        vec4d _h = vec4d_mul(w, bj); \
        vec4d _q = vec4d_sub(vec4d_fmadd_fused(w, bq, cx->C), cx->C); \
        vec4d _l = vec4d_fmsub_fused(w, bj, _h); \
        E = vec4d_add(E, vec4d_fnmadd_fused(_q, cx->P, _h)); \
        L = vec4d_add(L, _l); \
    } while (0)

/* product leaf, outputs 16 half to 16 half + 15 (half = 0, 1) into
   acc[0..3], reduced; a gapped */
#define FP50_MUL_T(t, j, E, L) \
    if (4 * (t) - (j) >= -3 && 4 * (t) - (j) <= 15) \
    { \
        vec4d _w = vec4d_load_unaligned(a + 4 * (t) - (j)); \
        FP50_STEP(_w, bj, bq, E, L); \
    }

#define FP50_MUL_J(j) \
    if ((j) < 8 || (j) < jn) \
    { \
        const vec4d bj = vec4d_set_d(b[j]); \
        const vec4d bq = vec4d_mul(bj, cx->PINV); \
        if (half == 0) \
        { \
            FP50_MUL_T(0, j, E0, L0) FP50_MUL_T(1, j, E1, L1) \
            FP50_MUL_T(2, j, E2, L2) FP50_MUL_T(3, j, E3, L3) \
        } \
        else \
        { \
            FP50_MUL_T(4, j, E0, L0) FP50_MUL_T(5, j, E1, L1) \
            FP50_MUL_T(6, j, E2, L2) FP50_MUL_T(7, j, E3, L3) \
        } \
        if ((j) == 7) \
        { \
            E0 = fp50_red(E0, cx); E1 = fp50_red(E1, cx); \
            E2 = fp50_red(E2, cx); E3 = fp50_red(E3, cx); \
        } \
        KARA_BARRIER8D(E0, E1, E2, E3, L0, L1, L2, L3); \
    }

/* the terms of b[0 .. jn - 1] only (jn >= 8) */
FLINT_FORCE_INLINE void
fp50_leaf_mul_half(vec4d * acc, const double * a, const double * b, int half,
                   slong jn, const fp50_ctx * cx)
{
    const vec4d z = vec4d_zero();
    vec4d E0 = z, E1 = z, E2 = z, E3 = z, L0 = z, L1 = z, L2 = z, L3 = z;

    FP50_MUL_J(0) FP50_MUL_J(1) FP50_MUL_J(2) FP50_MUL_J(3)
    FP50_MUL_J(4) FP50_MUL_J(5) FP50_MUL_J(6) FP50_MUL_J(7)
    FP50_MUL_J(8) FP50_MUL_J(9) FP50_MUL_J(10) FP50_MUL_J(11)
    FP50_MUL_J(12) FP50_MUL_J(13) FP50_MUL_J(14) FP50_MUL_J(15)

    acc[0] = fp50_red(vec4d_add(E0, L0), cx);
    acc[1] = fp50_red(vec4d_add(E1, L1), cx);
    acc[2] = fp50_red(vec4d_add(E2, L2), cx);
    acc[3] = fp50_red(vec4d_add(E3, L3), cx);
}

FLINT_FORCE_INLINE void
fp50_leaf_mul(double * c, const double * a, const double * b,
              const fp50_ctx * cx)
{
    vec4d acc[4];
    int t;

    fp50_leaf_mul_half(acc, a, b, 0, 16, cx);
    for (t = 0; t < 4; t++)
        vec4d_store_aligned(c + 4 * t, acc[t]);
    fp50_leaf_mul_half(acc, a, b, 1, 16, cx);
    for (t = 0; t < 4; t++)
        vec4d_store_aligned(c + 16 + 4 * t, acc[t]);
}

/* the leaf for b of jn <= 16 coefficients (shorter operands of at most 16
   coefficients): the rows from max(jn, 8) on are skipped, and outputs 16 to
   31 are zero unless high */
static void
fp50_leaf_mul_short(double * c, const double * a, const double * b, slong jn,
                    int high, const fp50_ctx * cx)
{
    vec4d acc[4];
    int t;

    fp50_leaf_mul_half(acc, a, b, 0, jn, cx);
    for (t = 0; t < 4; t++)
        vec4d_store_aligned(c + 4 * t, acc[t]);
    if (high)
        fp50_leaf_mul_half(acc, a, b, 1, jn, cx);
    else
        for (t = 0; t < 4; t++)
            acc[t] = vec4d_zero();
    for (t = 0; t < 4; t++)
        vec4d_store_aligned(c + 16 + 4 * t, acc[t]);
}

FLINT_FORCE_INLINE void
fp50_gap_add16(double * s, const double * x, const double * y,
               const fp50_ctx * cx)
{
    const vec4d z = vec4d_zero();
    int i;

    vec4d_store_aligned(s - 4, z);
    for (i = 0; i < 16; i += 4)
        vec4d_store_aligned(s + i, fp50_sum4(x + i, y + i, cx));
    vec4d_store_aligned(s + 16, z);
}

FLINT_FORCE_INLINE void
fp50_gap_copy16(double * s, const double * x)
{
    const vec4d z = vec4d_zero();
    int i;

    vec4d_store_aligned(s - 4, z);
    for (i = 0; i < 16; i += 4)
        vec4d_store_aligned(s + i, vec4d_load_aligned(x + i));
    vec4d_store_aligned(s + 16, z);
}

static slong
fp50_mul_rec_scratch(slong n)
{
    slong s = 0, h;

    while (n > 16)
    {
        h = 16 * ((n / 16 + 1) / 2);
        s += 2 * KARA_GLEN(h) + 2 * h;
        n = h;
    }

    return s;
}

/* c[0 .. 2n - 1] = a b, reduced; as _mul_rec */
static void
fp50_mul_rec(double * c, const double * a, const double * b, slong n,
             double * scr, const fp50_ctx * cx)
{
    slong m, hb, lb, h, l, i, k, e;
    double * sa, * sb, * p1, * rest;

    if (n == 16)
    {
        fp50_leaf_mul(c, a, b, cx);
        return;
    }

    m = n / 16;
    hb = (m + 1) / 2;
    lb = m - hb;
    h = 16 * hb;
    l = 16 * lb;
    sa = scr + 4;
    sb = scr + KARA_GLEN(h) + 4;
    p1 = scr + 2 * KARA_GLEN(h);
    rest = p1 + 2 * h;

    for (k = 0; k < hb; k++)
    {
        if (k < lb)
        {
            fp50_gap_add16(sa + KARA_GS * k, a + KARA_GS * k,
                           a + KARA_GS * (k + hb), cx);
            fp50_gap_add16(sb + KARA_GS * k, b + KARA_GS * k,
                           b + KARA_GS * (k + hb), cx);
        }
        else
        {
            fp50_gap_copy16(sa + KARA_GS * k, a + KARA_GS * k);
            fp50_gap_copy16(sb + KARA_GS * k, b + KARA_GS * k);
        }
    }

    fp50_mul_rec(c, a, b, h, rest, cx);
    fp50_mul_rec(c + 2 * h, a + KARA_GS * hb, b + KARA_GS * hb, l, rest, cx);
    fp50_mul_rec(p1, sa, sb, h, rest, cx);

    e = 2 * l - h;
    for (i = 0; i < h; i += 4)
    {
        vec4d u = vec4d_load_aligned(c + i);
        vec4d x = vec4d_load_aligned(c + h + i);
        vec4d y = vec4d_load_aligned(c + 2 * h + i);
        vec4d v = (i < e) ? vec4d_load_aligned(c + 3 * h + i) : vec4d_zero();
        vec4d q0 = vec4d_load_aligned(p1 + i);
        vec4d q1 = vec4d_load_aligned(p1 + h + i);

        vec4d_store_aligned(c + h + i, fp50_red(vec4d_sub(vec4d_add(x, q0),
                                                vec4d_add(u, y)), cx));
        vec4d_store_aligned(c + 2 * h + i, fp50_red(vec4d_sub(vec4d_add(y, q1),
                                                    vec4d_add(x, v)), cx));
    }
}

/* middle-product leaf: acc[t] += 4 outputs of MP(a, b) for 16 coefficients,
   then reduced; acc enters reduced */
#define FP50_MID_I(i) \
    { \
        const vec4d bi = vec4d_set_d(b[i]); \
        const vec4d bq = vec4d_mul(bi, cx->PINV); \
        vec4d w; \
        w = vec4d_load_unaligned(a + 15 - (i)); FP50_STEP(w, bi, bq, E0, L0); \
        w = vec4d_load_unaligned(a + 19 - (i)); FP50_STEP(w, bi, bq, E1, L1); \
        w = vec4d_load_unaligned(a + 23 - (i)); FP50_STEP(w, bi, bq, E2, L2); \
        w = vec4d_load_unaligned(a + 27 - (i)); FP50_STEP(w, bi, bq, E3, L3); \
        if ((i) == 7) \
        { \
            E0 = fp50_red(E0, cx); E1 = fp50_red(E1, cx); \
            E2 = fp50_red(E2, cx); E3 = fp50_red(E3, cx); \
        } \
        KARA_BARRIER8D(E0, E1, E2, E3, L0, L1, L2, L3); \
    }

FLINT_FORCE_INLINE void
fp50_leaf_mid_acc(vec4d * acc, const double * a, const double * b,
                  const fp50_ctx * cx)
{
    const vec4d z = vec4d_zero();
    vec4d E0 = acc[0], E1 = acc[1], E2 = acc[2], E3 = acc[3];
    vec4d L0 = z, L1 = z, L2 = z, L3 = z;

    FP50_MID_I(0) FP50_MID_I(1) FP50_MID_I(2) FP50_MID_I(3)
    FP50_MID_I(4) FP50_MID_I(5) FP50_MID_I(6) FP50_MID_I(7)
    FP50_MID_I(8) FP50_MID_I(9) FP50_MID_I(10) FP50_MID_I(11)
    FP50_MID_I(12) FP50_MID_I(13) FP50_MID_I(14) FP50_MID_I(15)

    acc[0] = fp50_red(vec4d_add(E0, L0), cx);
    acc[1] = fp50_red(vec4d_add(E1, L1), cx);
    acc[2] = fp50_red(vec4d_add(E2, L2), cx);
    acc[3] = fp50_red(vec4d_add(E3, L3), cx);
}

/* d = x + y reduced, len doubles, d aligned */
static void
fp50_add(double * d, const double * x, const double * y, slong len,
         const fp50_ctx * cx)
{
    slong i;

    for (i = 0; i + 4 <= len; i += 4)
        vec4d_store_aligned(d + i, fp50_sum4(x + i, y + i, cx));
    for ( ; i < len; i++)
        d[i] = fp50_red1(x[i] + y[i], cx);
}

/* d = x - y reduced, len a multiple of 4 (blocks of b), d aligned */
static void
fp50_sub(double * d, const double * x, const double * y, slong len,
         const fp50_ctx * cx)
{
    slong i;

    FLINT_ASSERT(len % 4 == 0);

    for (i = 0; i < len; i += 4)
        vec4d_store_aligned(d + i, fp50_diff4(x + i, y + i, cx));
}

static slong
fp50_mid_rec_scratch(slong n)
{
    slong s = 0, h;

    while (n > 16)
    {
        h = 16 * ((n / 16 + 1) / 2);
        s += 6 * h;
        n = h;
    }

    return s;
}

/* MP for 32 coefficients, reduced: the outer leaves start from +- beta;
   scr: 96 doubles */
static void
fp50_node32_mid(double * r, const double * a, const double * b, double * scr,
                const fp50_ctx * cx)
{
    double * s1 = scr, * s2 = scr + 32, * db = scr + 64;
    vec4d bt[4], acc[4];
    int t;

    fp50_sub(db, b, b + 16, 16, cx);
    fp50_add(s1, a, a + 16, 31, cx);
    fp50_add(s2, a + 16, a + 32, 31, cx);

    bt[0] = bt[1] = bt[2] = bt[3] = vec4d_zero();
    fp50_leaf_mid_acc(bt, a + 16, db, cx);
    for (t = 0; t < 4; t++)
        acc[t] = bt[t];
    fp50_leaf_mid_acc(acc, s1, b + 16, cx);
    for (t = 0; t < 4; t++)
        vec4d_store_unaligned(r + 4 * t, acc[t]);
    for (t = 0; t < 4; t++)
        acc[t] = vec4d_sub(vec4d_zero(), bt[t]);
    fp50_leaf_mid_acc(acc, s2, b, cx);
    for (t = 0; t < 4; t++)
        vec4d_store_unaligned(r + 16 + 4 * t, acc[t]);
}

/* words below 2^52 to doubles, and reduced doubles back to residues (the
   correction of the sign tests v < 0, so that -0.0 would give 0, not n) */
static void
fp50_to_double(double * d, nn_srcptr x, slong len)
{
    slong i;

    for (i = 0; i + 4 <= len; i += 4)
        vec4d_store_unaligned(d + i,
                vec4n_convert_limited_vec4d(vec4n_load_unaligned(x + i)));
    for ( ; i < len; i++)
        d[i] = (double) x[i];
}

static void
fp50_from_double(nn_ptr x, const double * d, slong len, const fp50_ctx * cx)
{
    const vec4d z = vec4d_zero();
    slong i;

    for (i = 0; i + 4 <= len; i += 4)
    {
        vec4d v = fp50_red(vec4d_load_unaligned(d + i), cx);
        v = vec4d_add(v, vec4d_bit_and(vec4d_cmp_lt(v, z), cx->P));
        vec4n_store_unaligned(x + i, vec4d_convert_limited_vec4n(v));
    }
    for ( ; i < len; i++)
    {
        double v = fp50_red1(d[i], cx);
        if (v < 0)
            v += cx->p;
        x[i] = (ulong) v;
    }
}

/* res[0 .. nout - 1] = the first nout coefficients of a b mod n, for
   len1 >= len2 >= 1 and nout <= len1 + len2 - 1 */
static void
fp50_mul(nn_ptr res, nn_srcptr a, slong len1, nn_srcptr b, slong len2,
         slong nout, const nmod_t * mod)
{
    fp50_ctx cx;
    slong n = KARA_PAD16(len2), k0, i;
    double * w, * ad, * bd, * ga, * gb, * p, * out, * scr, * pa, * pb;
    TMP_INIT;

    fp50_init(&cx, mod->n);

    TMP_START;
    w = KARA_ALIGN64(TMP_ALLOC((len1 + len2 + 2 * KARA_GLEN(n) + 4 * n
                                + KARA_PAD16(len1) + fp50_mul_rec_scratch(n)
                                + 32) * sizeof(double)));
    ga = w;
    gb = ga + KARA_GLEN(n);
    p = gb + KARA_GLEN(n);
    out = p + 2 * n;
    scr = out + KARA_PAD16(len1) + 2 * n;
    ad = scr + fp50_mul_rec_scratch(n);
    bd = ad + len1;

    fp50_to_double(ad, a, len1);
    fp50_to_double(bd, b, len2);

    pb = (double *) _gap((ulong *) gb, (const ulong *) bd, len2, n);
    for (k0 = 0; k0 < len1; k0 += n)
    {
        slong la = FLINT_MIN(n, len1 - k0);
        double * d = (k0 == 0) ? out : p;

        pa = (double *) _gap((ulong *) ga, (const ulong *) ad + k0, la, n);
        if (n == 16)
            fp50_leaf_mul_short(d, pa, pb, len2, la + len2 > 17, &cx);
        else
            fp50_mul_rec(d, pa, pb, n, scr, &cx);
        if (k0 != 0)
        {
            for (i = 0; i < n; i += 4)
                vec4d_store_unaligned(out + k0 + i,
                        vec4d_add(vec4d_load_unaligned(out + k0 + i),
                                  vec4d_load_aligned(p + i)));
            for ( ; i < 2 * n; i += 4)
                vec4d_store_unaligned(out + k0 + i, vec4d_load_aligned(p + i));
        }
    }

    fp50_from_double(res, out, nout, &cx);

    TMP_END;
}

#endif

/* ---- IFMA (n odd, 2^11 <= n < 2^52) ------------------------------------ */

#if NMOD_POLY_HAVE_IFMA

#include "impl_ifma.h"

/*
    With AVX512-IFMA, for n odd with 2^11 <= n < 2^52, the recursion works
    on blocks of 32 coefficients, split as in _mul_rec (h = 32 ceil(m/2)
    for m blocks), without gaps: the product leaf reads the edges of its
    blocks with masked loads. A value V = lo + 2^52 hi is kept in two
    planes of signed words, by vectors of 8 outputs: lo at c + 16 t and hi
    at c + 16 t + 8 for the outputs 8 t to 8 t + 7 (2 words per output).

    Leaves. A product leaf, 32 x 32 coefficients: for each shift s < 8,
    the vectors a[8v - s .. 8v - s + 7] (v <= 4, masked at both ends) times
    b[8u + s] (u < 4) go to the outputs of vector u + v, 156 products of
    vectors, 312 IFMA (lo and hi). A middle-product leaf, 32 outputs of 63
    by 32 coefficients: for each shift s < 8, the vectors
    a[31 - s + 8w ..] (-3 <= w <= 3) times b[8q + s] (q < 4) go to the
    outputs of vector q + w, 128 products of vectors, 256 IFMA. For
    n < 2^26 the operands of the leaves stay below 2^26, so that their
    products fit in 52 bits: the leaves run IFMA lo only, lo then holding
    sums below 2^57 (and hi zero).

    Sums. The operand sums are exact while they stay below 2^52 (2^26 for
    the leaves in lo only), else reduced modulo n (min(s, s - n)); the
    differences of the middle products are always reduced. The
    combinations run on both planes, lo renormalized to [0, 2^52) with its
    carry in hi.

    Bounds. With d levels above the leaves |V| < 32 4^d n^2, and two planes
    keep |hi| < 2^61 for the REDC while 64 4^d (n - 1)^2 < 2^113 (also for
    the sum of two overlapping blocks of an unbalanced product). Beyond,
    the outputs of the nodes, the longest blocks where this holds
    (_ifk_node), are reduced to [0, n) by REDC, and the levels above run on
    one plane as the reduced levels of one word: sums modulo n, the
    combinations on signed words. These stay below 2^60 for 4 levels (a
    level of the products at most quadruples them, one of the middle
    products doubles them and adds a residue for its row of leaves, whose
    sum _ifk_row_up keeps reduced); so the outputs of the levels on blocks
    of more than 8 nodes are reduced to [0, n) again (_kara_reduce_signed),
    and the blocks can be of any length.

    The operand b is multiplied by 2^104 mod n first, so that the REDC of
    the outputs (redc52_2_signed) or of the nodes gives the product modulo
    n.
*/

#define KARA_PAD32(n) (((n) + 31) & ~WORD(31))

typedef struct
{
    __m512i p;              /* n in each lane */
    slong node;             /* the longest blocks in two planes */
    int exact;              /* the operand sums exact within the nodes */
    int lo_only;            /* the leaves in IFMA lo only */
    redc52_consts rc;
    const nmod_t * mod;
}
ifk_ctx;

/* the nodes: 32 2^d for the largest d <= 15 with 64 4^d (n - 1)^2 < 2^113
   (at least 64 for n < 2^52) */
static slong
_ifk_node(ulong n)
{
    ulong hi, lo;
    slong bits;

    umul_ppmm(hi, lo, n - 1, n - 1);
    bits = (hi != 0) ? FLINT_BITS + FLINT_BIT_COUNT(hi) : FLINT_BIT_COUNT(lo);

    /* (n - 1)^2 < 2^bits <= 2^(107 - 2d) */
    return WORD(32) << FLINT_MIN((107 - bits) / 2, 15);
}

/* whether the IFMA code takes n: n odd, 2^11 <= n < 2^52
   (redc52_2_signed) */
static int
_kara_ifma_ok(ulong n)
{
    return (n & 1) && n >= (UWORD(1) << 11) && n < (UWORD(1) << 52);
}

/* for blocks of N coefficients */
static void
_ifk_init(ifk_ctx * C, slong N, const nmod_t * mod)
{
    slong d;

    C->p = _mm512_set1_epi64(mod->n);
    C->node = _ifk_node(mod->n);
    C->lo_only = (mod->n < (UWORD(1) << 26));
    /* the levels in two planes; (n - 1) 2^d < 2^54 by _ifk_node */
    d = FLINT_BIT_COUNT(FLINT_MIN(N, C->node) / 32 - 1);
    C->exact = (((mod->n - 1) << d) >> (C->lo_only ? 26 : 52)) == 0;
    redc52_consts_init(&C->rc, mod->n);
    C->mod = mod;
}

/* lo += the low 52 bits of the products x y, and hi += their high 52 bits
   unless lo_only */
#define IFK_FMA(lo, hi, x, y) \
    do { \
        (lo) = IFMA_LO((lo), (x), (y)); \
        if (!lo_only) \
            (hi) = IFMA_HI((hi), (x), (y)); \
    } while (0)

#define IFK_MUL_U(u, s) \
    do { \
        B = _mm512_set1_epi64(b[8 * (u) + (s)]); \
        IFK_FMA(lo[(u) + 0], hi[(u) + 0], A[0], B); \
        IFK_FMA(lo[(u) + 1], hi[(u) + 1], A[1], B); \
        IFK_FMA(lo[(u) + 2], hi[(u) + 2], A[2], B); \
        IFK_FMA(lo[(u) + 3], hi[(u) + 3], A[3], B); \
        if ((s) > 0) \
            IFK_FMA(lo[(u) + 4], hi[(u) + 4], A[4], B); \
    } while (0)

#define IFK_MUL_S(s) \
    do { \
        A[0] = _mm512_maskz_loadu_epi64((__mmask8) (0xff << (s)), a - (s)); \
        A[1] = _mm512_loadu_si512(a + 8 - (s)); \
        A[2] = _mm512_loadu_si512(a + 16 - (s)); \
        A[3] = _mm512_loadu_si512(a + 24 - (s)); \
        A[4] = _mm512_maskz_loadu_epi64((__mmask8) ((1 << (s)) - 1), \
                                        a + 32 - (s)); \
        IFK_MUL_U(0, s); \
        IFK_MUL_U(1, s); \
        IFK_MUL_U(2, s); \
        IFK_MUL_U(3, s); \
    } while (0)

/* the planes of c[0 .. 63] = a[0 .. 31] b[0 .. 31] (c[63] = 0); the masked
   loads start up to 7 words before a */
FLINT_FORCE_INLINE void
_ifk_leaf_mul(ulong * c, const ulong * a, const ulong * b, int lo_only)
{
    __m512i lo[8], hi[8], A[5], B;
    int t;

    for (t = 0; t < 8; t++)
        lo[t] = hi[t] = _mm512_setzero_si512();

    IFK_MUL_S(0); IFK_MUL_S(1); IFK_MUL_S(2); IFK_MUL_S(3);
    IFK_MUL_S(4); IFK_MUL_S(5); IFK_MUL_S(6); IFK_MUL_S(7);

    for (t = 0; t < 8; t++)
    {
        _mm512_store_si512(c + 16 * t, lo[t]);
        _mm512_store_si512(c + 16 * t + 8, hi[t]);
    }
}

static void
ifk_leaf_mul(ulong * c, const ulong * a, const ulong * b)
{
    _ifk_leaf_mul(c, a, b, 0);
}

static void
ifk_leaf_mul_lo(ulong * c, const ulong * a, const ulong * b)
{
    _ifk_leaf_mul(c, a, b, 1);
}

#define IFK_MID_Q(q, s) \
    do { \
        B = _mm512_set1_epi64(b[8 * (q) + (s)]); \
        IFK_FMA(lo[0], hi[0], W[3 - (q)], B); \
        IFK_FMA(lo[1], hi[1], W[4 - (q)], B); \
        IFK_FMA(lo[2], hi[2], W[5 - (q)], B); \
        IFK_FMA(lo[3], hi[3], W[6 - (q)], B); \
    } while (0)

#define IFK_MID_S(s) \
    do { \
        W[0] = _mm512_loadu_si512(a + 7 - (s)); \
        W[1] = _mm512_loadu_si512(a + 15 - (s)); \
        W[2] = _mm512_loadu_si512(a + 23 - (s)); \
        W[3] = _mm512_loadu_si512(a + 31 - (s)); \
        W[4] = _mm512_loadu_si512(a + 39 - (s)); \
        W[5] = _mm512_loadu_si512(a + 47 - (s)); \
        W[6] = _mm512_loadu_si512(a + 55 - (s)); \
        IFK_MID_Q(0, s); \
        IFK_MID_Q(1, s); \
        IFK_MID_Q(2, s); \
        IFK_MID_Q(3, s); \
    } while (0)

/* the planes of r[0 .. 31] = MP(a[0 .. 62], b[0 .. 31]), r[k] the sum of
   a[31 + k - i] b[i] for i < 32; the window loads are written out: as a
   loop, gcc makes them a copy to the stack by 256-bit moves for some
   targets (icelake, tigerlake), and the 512-bit loads that follow stall */
FLINT_FORCE_INLINE void
_ifk_leaf_mid(ulong * r, const ulong * a, const ulong * b, int lo_only)
{
    __m512i lo[4], hi[4], W[7], B;
    int t;

    for (t = 0; t < 4; t++)
        lo[t] = hi[t] = _mm512_setzero_si512();

    IFK_MID_S(0); IFK_MID_S(1); IFK_MID_S(2); IFK_MID_S(3);
    IFK_MID_S(4); IFK_MID_S(5); IFK_MID_S(6); IFK_MID_S(7);

    for (t = 0; t < 4; t++)
    {
        _mm512_store_si512(r + 16 * t, lo[t]);
        _mm512_store_si512(r + 16 * t + 8, hi[t]);
    }
}

static void
ifk_leaf_mid(ulong * r, const ulong * a, const ulong * b)
{
    _ifk_leaf_mid(r, a, b, 0);
}

static void
ifk_leaf_mid_lo(ulong * r, const ulong * a, const ulong * b)
{
    _ifk_leaf_mid(r, a, b, 1);
}

/* lo to [0, 2^52), its carry added to hi */
FLINT_FORCE_INLINE void
_ifk_renorm(__m512i * lo, __m512i * hi)
{
    *hi = _mm512_add_epi64(*hi, _mm512_srai_epi64(*lo, 52));
    *lo = _mm512_and_si512(*lo, _mm512_set1_epi64((UWORD(1) << 52) - 1));
}

/* res[i] for i < len: the REDC of the planes of w, w 64-byte aligned */
static void
_ifk_redc(nn_ptr res, const ulong * w, slong len, const ifk_ctx * C)
{
    slong i;

    for (i = 0; i < len; i += 8)
    {
        __m512i v = redc52_2_signed(_mm512_load_si512(w + 2 * i),
                                    _mm512_load_si512(w + 2 * i + 8), &C->rc);

        if (i + 8 <= len)
            _mm512_storeu_si512(res + i, v);
        else
            _mm512_mask_storeu_epi64(res + i,
                                     (__mmask8) ((1 << (len - i)) - 1), v);
    }
}

/* d[i] = x[i] + y[i] for i < len, reduced modulo n if red (x, y < n) */
FLINT_FORCE_INLINE void
_ifk_add(ulong * d, const ulong * x, const ulong * y, slong len,
         const ifk_ctx * C, int red)
{
    slong i;
    __m512i s;

    for (i = 0; i + 8 <= len; i += 8)
    {
        s = _mm512_add_epi64(_mm512_loadu_si512(x + i),
                             _mm512_loadu_si512(y + i));
        if (red)
            s = _mm512_min_epu64(s, _mm512_sub_epi64(s, C->p));
        _mm512_storeu_si512(d + i, s);
    }
    if (i < len)
    {
        __mmask8 k = (__mmask8) ((1 << (len - i)) - 1);

        s = _mm512_add_epi64(_mm512_maskz_loadu_epi64(k, x + i),
                             _mm512_maskz_loadu_epi64(k, y + i));
        if (red)
            s = _mm512_min_epu64(s, _mm512_sub_epi64(s, C->p));
        _mm512_mask_storeu_epi64(d + i, k, s);
    }
}

/* d[i] = x[i] - y[i] mod n for i < len, then d[i] = x[i] up to len2
   (multiples of 8; x, y < n) */
FLINT_FORCE_INLINE void
_ifk_sub(ulong * d, const ulong * x, const ulong * y, slong len, slong len2,
         const ifk_ctx * C)
{
    slong i;

    for (i = 0; i < len; i += 8)
    {
        __m512i t = _mm512_sub_epi64(_mm512_loadu_si512(x + i),
                                     _mm512_loadu_si512(y + i));

        _mm512_storeu_si512(d + i,
                            _mm512_min_epu64(t, _mm512_add_epi64(t, C->p)));
    }
    for ( ; i < len2; i += 8)
        _mm512_storeu_si512(d + i, _mm512_loadu_si512(x + i));
}

/* _mul_combine on the planes of c and p1 (see _ifk_mul_level), the
   outputs it writes renormalized */
FLINT_FORCE_INLINE void
_ifk_combine(ulong * c, const ulong * p1, slong h, slong l)
{
    slong i, e = 2 * l - h;

    for (i = 0; i < h; i += 8)
    {
        const ulong * pu = c + 2 * i, * px = c + 2 * h + 2 * i;
        const ulong * py = c + 4 * h + 2 * i, * pv = c + 6 * h + 2 * i;
        const ulong * q0 = p1 + 2 * i, * q1 = p1 + 2 * h + 2 * i;
        __m512i ul = _mm512_load_si512(pu), uh = _mm512_load_si512(pu + 8);
        __m512i xl = _mm512_load_si512(px), xh = _mm512_load_si512(px + 8);
        __m512i yl = _mm512_load_si512(py), yh = _mm512_load_si512(py + 8);
        __m512i vl = _mm512_setzero_si512(), vh = vl, rl, rh, sl, sh;

        if (i < e)
        {
            vl = _mm512_load_si512(pv);
            vh = _mm512_load_si512(pv + 8);
        }

        rl = _mm512_sub_epi64(_mm512_add_epi64(xl, _mm512_load_si512(q0)),
                              _mm512_add_epi64(ul, yl));
        rh = _mm512_sub_epi64(_mm512_add_epi64(xh, _mm512_load_si512(q0 + 8)),
                              _mm512_add_epi64(uh, yh));
        sl = _mm512_sub_epi64(_mm512_add_epi64(yl, _mm512_load_si512(q1)),
                              _mm512_add_epi64(xl, vl));
        sh = _mm512_sub_epi64(_mm512_add_epi64(yh, _mm512_load_si512(q1 + 8)),
                              _mm512_add_epi64(xh, vh));
        _ifk_renorm(&rl, &rh);
        _ifk_renorm(&sl, &sh);
        _mm512_store_si512(c + 2 * h + 2 * i, rl);
        _mm512_store_si512(c + 2 * h + 2 * i + 8, rh);
        _mm512_store_si512(c + 4 * h + 2 * i, sl);
        _mm512_store_si512(c + 4 * h + 2 * i + 8, sh);
    }
}

static void ifk_mul_rec(ulong * c, const ulong * a, const ulong * b, slong n,
                        ulong * scr, const ifk_ctx * C);
static void ifk_mul_rec1(ulong * c, const ulong * a, const ulong * b,
                         slong n, ulong * scr, const ifk_ctx * C);

/* one level of ifk_mul_rec (planes = 2) or of ifk_mul_rec1 (planes = 1,
   the sums reduced, the combination of _mul_combine): with m = n / 32
   blocks, h = 32 ceil(m/2) and l = n - h, c = P0 + x^h (P1 - P0 - P2)
   + x^2h P2 for P0 = a0 b0, P2 = a1 b1 and P1 = (a0 + a1)(b0 + b1) */
FLINT_FORCE_INLINE void
_ifk_mul_level(ulong * c, const ulong * a, const ulong * b, slong n,
               ulong * scr, const ifk_ctx * C, int planes)
{
    slong m = n / 32, h = 32 * ((m + 1) / 2), l = n - h;
    ulong * sa = scr, * sb = sa + h, * p1 = sb + h;
    ulong * rest = p1 + 2 * planes * h;
    int red = (planes == 1 || !C->exact);

    _ifk_add(sa, a, a + h, l, C, red);
    _ifk_add(sb, b, b + h, l, C, red);
    if (l < h)
    {
        flint_mpn_copyi(sa + l, a + l, h - l);
        flint_mpn_copyi(sb + l, b + l, h - l);
    }

    if (planes == 2)
    {
        ifk_mul_rec(c, a, b, h, rest, C);
        ifk_mul_rec(c + 4 * h, a + h, b + h, l, rest, C);
        ifk_mul_rec(p1, sa, sb, h, rest, C);
        _ifk_combine(c, p1, h, l);
    }
    else
    {
        ifk_mul_rec1(c, a, b, h, rest, C);
        ifk_mul_rec1(c + 2 * h, a + h, b + h, l, rest, C);
        ifk_mul_rec1(p1, sa, sb, h, rest, C);
        _mul_combine(c, p1, h, l);
    }
}

/* the planes of c[0 .. 2n - 1] = a b, n a multiple of 32, c and scr
   64-byte aligned */
static void
ifk_mul_rec(ulong * c, const ulong * a, const ulong * b, slong n,
            ulong * scr, const ifk_ctx * C)
{
    if (n == 32)
    {
        if (C->lo_only)
            ifk_leaf_mul_lo(c, a, b);
        else
            ifk_leaf_mul(c, a, b);
    }
    else
        _ifk_mul_level(c, a, b, n, scr, C, 2);
}

/* above the nodes: c[0 .. 2n - 1] congruent to a b modulo n, one plane of
   signed words, for a, b < n */
static void
ifk_mul_rec1(ulong * c, const ulong * a, const ulong * b, slong n,
             ulong * scr, const ifk_ctx * C)
{
    if (n <= C->node)
    {
        ifk_mul_rec(scr, a, b, n, scr + 4 * n, C);
        _ifk_redc(c, scr, 2 * n, C);
    }
    else
    {
        _ifk_mul_level(c, a, b, n, scr, C, 1);
        if (n > 8 * C->node)
            _kara_reduce_signed(c, c, 2 * n, C->mod);
    }
}

/* the scratch of ifk_mul_rec (one_plane = 0) and ifk_mul_rec1 for blocks
   of n */
static slong
_ifk_mul_scratch(slong n, slong node, int one_plane)
{
    slong h;

    if (n <= 32)
        return 0;
    if (one_plane && n <= node)
        return 4 * n + _ifk_mul_scratch(n, node, 0);
    h = 32 * ((n / 32 + 1) / 2);
    if (!one_plane)
        return 6 * h + _ifk_mul_scratch(h, node, 0);
    return 4 * h + FLINT_MAX(_ifk_mul_scratch(h, node, 1),
                             _ifk_mul_scratch(n - h, node, 1));
}

/* the same for the middle products (ifk_mid_rec, ifk_mid_rec1) */
static slong
_ifk_mid_scratch(slong n, slong node, int one_plane)
{
    slong h;

    if (n <= 32)
        return 0;
    if (one_plane && n <= node)
        return 2 * n + _ifk_mid_scratch(n, node, 0);
    h = 32 * ((n / 32 + 1) / 2);
    if (!one_plane)
        return 7 * h + _ifk_mid_scratch(h, node, 0);
    return 6 * h + FLINT_MAX(_ifk_mid_scratch(h, node, 1),
                             _ifk_mid_scratch(n - h, node, 1));
}

/* the steps of the transposed recursion below, in two planes (planes = 2)
   or one (above the nodes) */

/* r[i] += beta[i] for i < l, and r[h + i] -= beta[i] for i < h, two
   planes */
FLINT_FORCE_INLINE void
_ifk_mid_beta(ulong * r, const ulong * beta, slong l, slong h)
{
    slong i;
    __m512i lo, hi;

    for (i = 0; i < l; i += 8)
    {
        lo = _mm512_add_epi64(_mm512_load_si512(r + 2 * i),
                              _mm512_load_si512(beta + 2 * i));
        hi = _mm512_add_epi64(_mm512_load_si512(r + 2 * i + 8),
                              _mm512_load_si512(beta + 2 * i + 8));
        _ifk_renorm(&lo, &hi);
        _mm512_store_si512(r + 2 * i, lo);
        _mm512_store_si512(r + 2 * i + 8, hi);
    }
    for (i = 0; i < h; i += 8)
    {
        ulong * s = r + 2 * (h + i);

        lo = _mm512_sub_epi64(_mm512_load_si512(s),
                              _mm512_load_si512(beta + 2 * i));
        hi = _mm512_sub_epi64(_mm512_load_si512(s + 8),
                              _mm512_load_si512(beta + 2 * i + 8));
        _ifk_renorm(&lo, &hi);
        _mm512_store_si512(s, lo);
        _mm512_store_si512(s + 8, hi);
    }
}

/* lo[t], hi[t] (t < 4) = the planes of the leaf MP(x, y) */
FLINT_FORCE_INLINE void
_ifk_leaf_mid_regs(__m512i * lo, __m512i * hi, const ulong * x,
                   const ulong * y, const ifk_ctx * C)
{
    __m512i w[8];
    int t;

    if (C->lo_only)
        ifk_leaf_mid_lo((ulong *) w, x, y);
    else
        ifk_leaf_mid((ulong *) w, x, y);
    for (t = 0; t < 4; t++)
    {
        lo[t] = w[2 * t];
        hi[t] = w[2 * t + 1];
    }
}

/* acc (lo, hi) += the leaf (tl, th), renormalized (planes = 2), or
   acc (lo) += the REDC of the leaf (planes = 1) */
FLINT_FORCE_INLINE void
_ifk_acc(__m512i * lo, __m512i * hi, const __m512i * tl, const __m512i * th,
         const ifk_ctx * C, int planes)
{
    int t;

    for (t = 0; t < 4; t++)
    {
        if (planes == 2)
        {
            lo[t] = _mm512_add_epi64(lo[t], tl[t]);
            hi[t] = _mm512_add_epi64(hi[t], th[t]);
            _ifk_renorm(lo + t, hi + t);
        }
        else
            lo[t] = _mm512_add_epi64(lo[t],
                                     redc52_2_signed(tl[t], th[t], &C->rc));
    }
}

/* the four vectors of a row at stride st (8: one plane, 16: two planes),
   written out for the same reason as the windows of _ifk_leaf_mid */
#define IFK_LOAD4(v, p, st) \
    do { \
        (v)[0] = _mm512_load_si512((p)); \
        (v)[1] = _mm512_load_si512((p) + (st)); \
        (v)[2] = _mm512_load_si512((p) + 2 * (st)); \
        (v)[3] = _mm512_load_si512((p) + 3 * (st)); \
    } while (0)

#define IFK_STORE4(p, st, v) \
    do { \
        _mm512_store_si512((p), (v)[0]); \
        _mm512_store_si512((p) + (st), (v)[1]); \
        _mm512_store_si512((p) + 2 * (st), (v)[2]); \
        _mm512_store_si512((p) + 3 * (st), (v)[3]); \
    } while (0)

#define IFK_ZERO4(v) \
    do { \
        (v)[0] = (v)[1] = (v)[2] = (v)[3] = _mm512_setzero_si512(); \
    } while (0)

/* r[0 .. 31] = beta[0 .. 31] + MP(x - 32 q, y + 32 q) summed over q < k
   (as _mid_row_up); in one plane, the sum of the k leaves is kept in
   [0, n), as k grows with the blocks (l / 32 leaves for blocks of 2 l + 32
   coefficients) */
FLINT_FORCE_INLINE void
_ifk_row_up(ulong * r, const ulong * beta, const ulong * x, const ulong * y,
            slong k, const ifk_ctx * C, int planes)
{
    __m512i lo[4], hi[4], tl[4], th[4];
    slong q;
    int t;

    if (planes == 2)
    {
        IFK_LOAD4(lo, beta, 16);
        IFK_LOAD4(hi, beta + 8, 16);
    }
    else
        IFK_ZERO4(lo);
    for (q = 0; q < k; q++)
    {
        _ifk_leaf_mid_regs(tl, th, x - 32 * q, y + 32 * q, C);
        if (planes == 2)
            _ifk_acc(lo, hi, tl, th, C, 2);
        else
            for (t = 0; t < 4; t++)
            {
                __m512i v = _mm512_add_epi64(lo[t],
                        redc52_2_signed(tl[t], th[t], &C->rc));

                lo[t] = _mm512_min_epu64(v, _mm512_sub_epi64(v, C->p));
            }
    }
    if (planes == 1)
        for (t = 0; t < 4; t++)
            lo[t] = _mm512_add_epi64(lo[t], _mm512_load_si512(beta + 8 * t));
    IFK_STORE4(r, 8 * planes, lo);
    if (planes == 2)
        IFK_STORE4(r + 8, 16, hi);
}

/* r[32 q .. 32 q + 31] += MP(x + 32 q, y) - beta[32 q .. 32 q + 31] for
   q < k (as _mid_row_down) */
FLINT_FORCE_INLINE void
_ifk_row_down(ulong * r, const ulong * beta, const ulong * x, const ulong * y,
              slong k, const ifk_ctx * C, int planes)
{
    __m512i lo[4], hi[4], tl[4], th[4];
    slong q;
    int t;

    for (q = 0; q < k; q++)
    {
        ulong * rq = r + 32 * planes * q;
        const ulong * bq = beta + 32 * planes * q;

        for (t = 0; t < 4; t++)
        {
            lo[t] = _mm512_sub_epi64(_mm512_load_si512(rq + 8 * planes * t),
                                     _mm512_load_si512(bq + 8 * planes * t));
            hi[t] = (planes == 2)
                ? _mm512_sub_epi64(_mm512_load_si512(rq + 16 * t + 8),
                                   _mm512_load_si512(bq + 16 * t + 8))
                : _mm512_setzero_si512();
        }
        _ifk_leaf_mid_regs(tl, th, x + 32 * q, y, C);
        _ifk_acc(lo, hi, tl, th, C, planes);
        IFK_STORE4(rq, 8 * planes, lo);
        if (planes == 2)
            IFK_STORE4(rq + 8, 16, hi);
    }
}

#endif

/* ---- middle products: the transposed recursion ------------------------- */

/*
    r[0 .. n - 1] = MP(a, b), n a multiple of the leaf length B (16, or 32
    with IFMA), scr 64-byte aligned.

    With b = b0 + x^h b1, b0 of h and b1 of l coefficients, and the windows
    Y0 = a[l - h ..], Y1 = a[l ..], Y2 = a[n ..] of 2h - 1 coefficients (zero
    outside a), r[0 .. h - 1] = MP(Y1, b0) + MP(Y0, b1') and r[h .. n - 1] =
    MP(Y2, b0) + MP(Y1, b1') up to l outputs, b1' being b1 padded with
    h - l zeros; so with beta = MP(Y1, b0 - b1'),

        r[0 .. h - 1] = MP(Y0 + Y1, b1') + beta,
        r[h .. n - 1] = MP(Y1 + Y2, b0) - beta    (first l outputs).

    For h = l (an even number of blocks), these are three middle products
    of size h. For h = l + B (an odd number), MP(Y0 + Y1, b1') is a middle
    product of size l for its first l outputs (on (Y0 + Y1)[B ..], which
    does not read Y0 outside a) and a row of l / B leaves for the last B;
    the first l outputs of MP(Y1 + Y2, b0) are a middle product of size l
    with the first l coefficients of b0 and a row of l / B leaves with its
    last B.

    _mid_level makes one level of this for every engine: one word (words
    modulo 2^64), the reduced levels of one word (sums and differences
    reduced modulo n, the outputs of the leaves of a row reduced lazily
    before they are added, as their sums would not be exact), the doubles
    (reduced after each sum), and IFMA, in two planes up to its nodes and
    in one plane above them as the reduced levels (the leaves of a row
    reduced by REDC). Their values are 8-byte words, P per output (P = 2
    for two planes), which _mid_level and its steps below take as ulong
    pointers; the steps of the doubles cast them back.
*/

#define _KARA_ONE_WORD 0
#define _KARA_DOUBLES 1
#define _KARA_REDUCED 2
#define _KARA_IFMA 3        /* two planes */
#define _KARA_IFMA1 4       /* one plane, above the nodes */

/* the leaf length and the words per output of the engines */
#define _KARA_LEAF(engine) ((engine) >= _KARA_IFMA ? 32 : 16)
#define _KARA_PLANES(engine) ((engine) == _KARA_IFMA ? 2 : 1)

static void _mid_rec(ulong * r, const kara_op * a, const kara_op * b,
                     slong n, ulong * scr);
static void _mid_rec_red(ulong * r, const kara_op * a, const kara_op * b,
                         slong n, ulong * scr, const nmod_t * mod);
#if NMOD_POLY_HAVE_KARATSUBA_FP50
static void fp50_mid_rec(double * r, const double * a, const double * b,
                         slong n, double * scr, const fp50_ctx * cx);
#endif
#if NMOD_POLY_HAVE_IFMA
static void ifk_mid_rec(ulong * r, const ulong * a, const ulong * b, slong n,
                        ulong * scr, const ifk_ctx * C);
static void ifk_mid_rec1(ulong * r, const ulong * a, const ulong * b,
                         slong n, ulong * scr, const ifk_ctx * C);
#endif

/* d[i] = x[i] + y[i] for i < len, d aligned (operands; for the doubles
   and IFMA, their words) */
FLINT_FORCE_INLINE void
_mid_add(kara_op * d, const kara_op * x, const kara_op * y, slong len,
         const void * ctx, int engine)
{
    slong i;

#if NMOD_POLY_HAVE_KARATSUBA_FP50
    if (engine == _KARA_DOUBLES)
    {
        fp50_add((double *) d, (const double *) x, (const double *) y, len,
                 (const fp50_ctx *) ctx);
        return;
    }
#endif
#if NMOD_POLY_HAVE_IFMA
    if (engine == _KARA_IFMA || engine == _KARA_IFMA1)
    {
        const ifk_ctx * C = ctx;

        _ifk_add(d, x, y, len, C, engine == _KARA_IFMA1 || !C->exact);
        return;
    }
#endif
    if (engine == _KARA_REDUCED)
    {
        const nmod_t * mod = ctx;
        vop N = vop_set_n(mod->n);

        for (i = 0; i + 4 <= len; i += 4)
            vop_store_aligned(d + i,
                    vop_addmod_31(vop_load_unaligned(x + i),
                                  vop_load_unaligned(y + i), N));
        for ( ; i < len; i++)
            d[i] = nmod_add(x[i], y[i], *mod);
        return;
    }
    for (i = 0; i + 4 <= len; i += 4)
        vop_store_aligned(d + i, _opsum4(x + i, y + i));
    for ( ; i < len; i++)
        d[i] = x[i] + y[i];
}

/* d[i] = x[i] - y[i] for i < len (a multiple of 4), then d[i] = x[i] up
   to len2 (a multiple of 4), d aligned */
FLINT_FORCE_INLINE void
_mid_sub(kara_op * d, const kara_op * x, const kara_op * y, slong len,
         slong len2, const void * ctx, int engine)
{
    slong i;

#if NMOD_POLY_HAVE_IFMA
    if (engine == _KARA_IFMA || engine == _KARA_IFMA1)
    {
        _ifk_sub(d, x, y, len, len2, (const ifk_ctx *) ctx);
        return;
    }
#endif
#if NMOD_POLY_HAVE_KARATSUBA_FP50
    if (engine == _KARA_DOUBLES)
        fp50_sub((double *) d, (const double *) x, (const double *) y, len,
                 (const fp50_ctx *) ctx);
    else
#endif
    if (engine == _KARA_REDUCED)
    {
        vop N = vop_set_n(((const nmod_t *) ctx)->n);

        for (i = 0; i < len; i += 4)
            vop_store_aligned(d + i,
                    vop_addmod_31(vop_load_unaligned(x + i),
                                  vop_sub(N, vop_load_unaligned(y + i)), N));
    }
    else
        for (i = 0; i < len; i += 4)
            vop_store_aligned(d + i, _opdiff4(x + i, y + i));
    for (i = len; i < len2; i += 4)
        vop_store_aligned(d + i, vop_load_unaligned(x + i));
}

/* the sub-products */
FLINT_FORCE_INLINE void
_mid_recurse(ulong * r, const kara_op * a, const kara_op * b, slong n,
             ulong * scr, const void * ctx, int engine)
{
#if NMOD_POLY_HAVE_IFMA
    if (engine == _KARA_IFMA || engine == _KARA_IFMA1)
    {
        if (engine == _KARA_IFMA)
            ifk_mid_rec(r, a, b, n, scr, (const ifk_ctx *) ctx);
        else
            ifk_mid_rec1(r, a, b, n, scr, (const ifk_ctx *) ctx);
        return;
    }
#endif
#if NMOD_POLY_HAVE_KARATSUBA_FP50
    if (engine == _KARA_DOUBLES)
    {
        fp50_mid_rec((double *) r, (const double *) a, (const double *) b, n,
                     (double *) scr, (const fp50_ctx *) ctx);
        return;
    }
#endif
    if (engine == _KARA_REDUCED)
        _mid_rec_red(r, a, b, n, scr, (const nmod_t *) ctx);
    else
        _mid_rec(r, a, b, n, scr);
}

/* r[i] += beta[i] for i < l, and r[h + i] -= beta[i] for i < h if h > 0
   (outputs; one plane but for _KARA_IFMA) */
FLINT_FORCE_INLINE void
_mid_beta(ulong * r, const ulong * beta, slong l, slong h, const void * ctx,
          int engine)
{
    slong i;

#if NMOD_POLY_HAVE_IFMA
    if (engine == _KARA_IFMA)
    {
        _ifk_mid_beta(r, beta, l, h);
        return;
    }
#endif
#if NMOD_POLY_HAVE_KARATSUBA_FP50
    if (engine == _KARA_DOUBLES)
    {
        double * rd = (double *) r;
        const double * bd = (const double *) beta;
        const fp50_ctx * cx = ctx;

        for (i = 0; i < l; i += 4)
            vec4d_store_unaligned(rd + i, fp50_sum4(rd + i, bd + i, cx));
        for (i = 0; i < h; i += 4)
            vec4d_store_unaligned(rd + h + i, fp50_diff4(rd + h + i, bd + i, cx));
        return;
    }
#else
    (void) ctx;
    (void) engine;
#endif
    for (i = 0; i < l; i += 4)
        vec4n_store_unaligned(r + i, _sum4(r + i, beta + i));
    for (i = 0; i < h; i += 4)
        vec4n_store_unaligned(r + h + i, _diff4(r + h + i, beta + i));
}

#if NMOD_POLY_HAVE_KARATSUBA_LIMBS

/* the node of a middle product: MP(a, b) = MP(a, b0) + 2^16 MP(a, b1),
   both exact, reduced lazily */
static void
_mid_node_limbs(ulong * r, const kara_op * a, const kara_op * b, slong n,
                ulong * scr, const nmod_t * mod)
{
    kara_op * b0 = (kara_op *) scr, * b1 = b0 + n;
    ulong * t = scr + 2 * n;
    const vop M16 = vop_set_n(0xffff);
    slong i;

    FLINT_ASSERT(n <= 32);

    for (i = 0; i < n; i += 4)
    {
        vop x = vop_load_unaligned(b + i);

        vop_store_unaligned(b0 + i, vop_bit_and(x, M16));
        vop_store_unaligned(b1 + i, vop_shift_right16(x));
    }
    _mid_rec(r, a, b0, n, NULL);
    _mid_rec(t, a, b1, n, NULL);
    _nmod_vec_reduce_lazy(r, r, n, *mod);
    _nmod_vec_reduce_lazy(t, t, n, *mod);
    for (i = 0; i < n; i += 4)
        vec4n_store_unaligned(r + i, vec4n_add(vec4n_load_unaligned(r + i),
                vec4n_bit_shift_left(vec4n_load_unaligned(t + i), 16)));
    _nmod_vec_reduce_lazy(r, r, n, *mod);
}

#endif

/* acc[t] += the 16 outputs of a leaf, reduced lazily (reduced levels) */
FLINT_FORCE_INLINE void
_leaf_mid_red_acc(vec4n * acc, const kara_op * x, const kara_op * y,
                  const void * ctx)
{
    const nmod_t * mod = ctx;
    ulong w[16];
    int t;

#if NMOD_POLY_HAVE_KARATSUBA_LIMBS
    if (mod->n > (UWORD(1) << 30))
    {
        ulong scr[48];

        _mid_node_limbs(w, x, y, 16, scr, mod);
    }
    else
#endif
    {
        _leaf_mid(w, x, y);
        _nmod_vec_reduce_lazy(w, w, 16, *mod);
    }
    for (t = 0; t < 4; t++)
        acc[t] = vec4n_add(acc[t], vec4n_load_unaligned(w + 4 * t));
}

/* r[0 .. 15] = beta[0 .. 15] + MP(x - 16 q, y + 16 q) summed over q < k
   (leaves; the last 16 outputs of an odd split) */
FLINT_FORCE_INLINE void
_mid_row_up(ulong * r, const ulong * beta, const kara_op * x,
            const kara_op * y, slong k, const void * ctx, int engine)
{
    slong q;
    int t;

#if NMOD_POLY_HAVE_IFMA
    if (engine == _KARA_IFMA || engine == _KARA_IFMA1)
    {
        _ifk_row_up(r, beta, x, y, k, (const ifk_ctx *) ctx,
                    _KARA_PLANES(engine));
        return;
    }
#endif
#if NMOD_POLY_HAVE_KARATSUBA_FP50
    if (engine == _KARA_DOUBLES)
    {
        const fp50_ctx * cx = ctx;
        vec4d acc[4];

        for (t = 0; t < 4; t++)
            acc[t] = vec4d_load_aligned((const double *) beta + 4 * t);
        for (q = 0; q < k; q++)
            fp50_leaf_mid_acc(acc, (const double *) x - 16 * q,
                              (const double *) y + 16 * q, cx);
        for (t = 0; t < 4; t++)
            vec4d_store_unaligned((double *) r + 4 * t, acc[t]);
        return;
    }
#endif
    {
        vec4n acc[4];

        for (t = 0; t < 4; t++)
            acc[t] = vec4n_load_aligned(beta + 4 * t);
        for (q = 0; q < k; q++)
        {
            if (engine == _KARA_REDUCED)
                _leaf_mid_red_acc(acc, x - 16 * q, y + 16 * q, ctx);
            else
                _leaf_mid_acc(acc, x - 16 * q, y + 16 * q);
        }
        for (t = 0; t < 4; t++)
            vec4n_store_unaligned(r + 4 * t, acc[t]);
    }
}

/* r[16 q .. 16 q + 15] += MP(x + 16 q, y) - beta[16 q .. 16 q + 15] for
   q < k (leaves; the outputs of the other half of an odd split) */
FLINT_FORCE_INLINE void
_mid_row_down(ulong * r, const ulong * beta, const kara_op * x,
              const kara_op * y, slong k, const void * ctx, int engine)
{
    slong q;
    int t;

#if NMOD_POLY_HAVE_IFMA
    if (engine == _KARA_IFMA || engine == _KARA_IFMA1)
    {
        _ifk_row_down(r, beta, x, y, k, (const ifk_ctx *) ctx,
                      _KARA_PLANES(engine));
        return;
    }
#endif
#if NMOD_POLY_HAVE_KARATSUBA_FP50
    if (engine == _KARA_DOUBLES)
    {
        const fp50_ctx * cx = ctx;
        double * rd = (double *) r;
        const double * bd = (const double *) beta;
        vec4d acc[4];

        for (q = 0; q < k; q++)
        {
            for (t = 0; t < 4; t++)
                acc[t] = fp50_diff4(rd + 16 * q + 4 * t, bd + 16 * q + 4 * t, cx);
            fp50_leaf_mid_acc(acc, (const double *) x + 16 * q,
                              (const double *) y, cx);
            for (t = 0; t < 4; t++)
                vec4d_store_unaligned(rd + 16 * q + 4 * t, acc[t]);
        }
        return;
    }
#endif
    {
        vec4n acc[4];

        for (q = 0; q < k; q++)
        {
            for (t = 0; t < 4; t++)
                acc[t] = _diff4(r + 16 * q + 4 * t, beta + 16 * q + 4 * t);
            if (engine == _KARA_REDUCED)
                _leaf_mid_red_acc(acc, x + 16 * q, y, ctx);
            else
                _leaf_mid_acc(acc, x + 16 * q, y);
            for (t = 0; t < 4; t++)
                vec4n_store_unaligned(r + 16 * q + 4 * t, acc[t]);
        }
    }
}

/* one level of the recursion above, n > 2B, scr: (5 + P) h words */
FLINT_FORCE_INLINE void
_mid_level(ulong * r, const kara_op * a, const kara_op * b, slong n,
           ulong * scr, const void * ctx, int engine)
{
    const slong B = _KARA_LEAF(engine), P = _KARA_PLANES(engine);
    slong m = n / B, h = B * ((m + 1) / 2), l = n - h;

    /* s1, s2, db, t1 hold operands (KOP), at the offsets of words */
    if (h == l)
    {
        ulong * s1 = scr, * s2 = scr + 2 * h, * db = scr + 4 * h;
        ulong * beta = db + h, * rest = beta + P * h;

        _mid_sub(KOP(db), b, b + h, h, h, ctx, engine);
        _mid_add(KOP(s1), a, a + h, 2 * h - 1, ctx, engine);
        _mid_add(KOP(s2), a + h, a + 2 * h, 2 * h - 1, ctx, engine);

        _mid_recurse(beta, a + h, KOP(db), h, rest, ctx, engine);
        _mid_recurse(r, KOP(s1), b + h, h, rest, ctx, engine);
        _mid_recurse(r + P * h, KOP(s2), b, h, rest, ctx, engine);

        _mid_beta(r, beta, h, h, ctx, engine);
    }
    else
    {
        /* t1 = (Y0 + Y1)[B ..]: t1[v] = a[v] + a[v + h] for v < 2l + B - 1;
           s2 = Y1 + Y2: s2[u] = a[l + u] + a[n + u] for u < n - 1 */
        ulong * db = scr, * beta = db + h, * t1 = beta + P * h;
        ulong * s2 = t1 + 2 * h, * rest = s2 + 2 * h;
        const kara_op * b1 = b + h;

        _mid_sub(KOP(db), b, b1, l, h, ctx, engine);
        _mid_add(KOP(t1), a, a + h, 2 * l + B - 1, ctx, engine);
        _mid_add(KOP(s2), a + l, a + n, n - 1, ctx, engine);

        _mid_recurse(beta, a + l, KOP(db), h, rest, ctx, engine);

        /* r[0 .. l - 1] and r[l .. h - 1] */
        _mid_recurse(r, KOP(t1), b1, l, rest, ctx, engine);
        _mid_row_up(r + P * l, beta + P * l, KOP(t1) + n - 2 * B, b1, l / B,
                    ctx, engine);
        _mid_beta(r, beta, l, 0, ctx, engine);

        /* r[h .. n - 1] */
        _mid_recurse(r + P * h, KOP(s2) + B, b, l, rest, ctx, engine);
        _mid_row_down(r + P * h, beta, KOP(s2), b + l, l / B, ctx, engine);
    }
}

/* one word: words modulo 2^64 */
static void
_mid_rec(ulong * r, const kara_op * a, const kara_op * b, slong n,
         ulong * scr)
{
    if (n == 16)
        _leaf_mid(r, a, b);
    else if (n == 32)
        _node32_mid(r, a, b);
    else
        _mid_level(r, a, b, n, scr, NULL, _KARA_ONE_WORD);
}

/* the reduced levels, operands in [0, n), outputs congruent modulo n,
   signed (see the products) */
static slong
_mid_rec_red_scratch(slong n)
{
    slong s = NMOD_POLY_HAVE_KARATSUBA_LIMBS ? 3 * 32 : 0, h;

    while (n > 16)
    {
        h = 16 * ((n / 16 + 1) / 2);
        s += 6 * h;
        n = h;
    }

    return s;
}

static void
_mid_rec_red(ulong * r, const kara_op * a, const kara_op * b, slong n,
             ulong * scr, const nmod_t * mod)
{
    if (_nmod_poly_karatsuba_one_word(mod->n, n, n, 1))
    {
        _mid_rec(r, a, b, n, scr);
        _nmod_vec_reduce_lazy(r, r, n, *mod);
    }
#if NMOD_POLY_HAVE_KARATSUBA_LIMBS
    else if (mod->n > (UWORD(1) << 30) && _limb_node_ok(mod->n, n, 1))
        _mid_node_limbs(r, a, b, n, scr, mod);
#endif
    else
        _mid_level(r, a, b, n, scr, mod, _KARA_REDUCED);
}

#if NMOD_POLY_HAVE_KARATSUBA_FP50

/* doubles: r[0 .. n - 1] = MP(a, b) reduced */
static void
fp50_mid_rec(double * r, const double * a, const double * b, slong n,
             double * scr, const fp50_ctx * cx)
{
    if (n == 16)
    {
        vec4d acc[4];
        int t;

        acc[0] = acc[1] = acc[2] = acc[3] = vec4d_zero();
        fp50_leaf_mid_acc(acc, a, b, cx);
        for (t = 0; t < 4; t++)
            vec4d_store_unaligned(r + 4 * t, acc[t]);
    }
    else if (n == 32)
        fp50_node32_mid(r, a, b, scr, cx);
    else
        _mid_level((ulong *) r, (const ulong *) a, (const ulong *) b, n,
                   (ulong *) scr, cx, _KARA_DOUBLES);
}

#endif

#if NMOD_POLY_HAVE_IFMA

/* IFMA: r[0 .. 2n - 1] = the planes of MP(a, b), n a multiple of 32 */
static void
ifk_mid_rec(ulong * r, const ulong * a, const ulong * b, slong n,
            ulong * scr, const ifk_ctx * C)
{
    if (n == 32)
    {
        if (C->lo_only)
            ifk_leaf_mid_lo(r, a, b);
        else
            ifk_leaf_mid(r, a, b);
    }
    else
        _mid_level(r, a, b, n, scr, C, _KARA_IFMA);
}

/* above the nodes: r[0 .. n - 1] congruent to MP(a, b) modulo n, one plane
   of signed words, for a, b < n */
static void
ifk_mid_rec1(ulong * r, const ulong * a, const ulong * b, slong n,
             ulong * scr, const ifk_ctx * C)
{
    if (n <= C->node)
    {
        ifk_mid_rec(scr, a, b, n, scr + 2 * n, C);
        _ifk_redc(r, scr, n, C);
    }
    else
    {
        _mid_level(r, a, b, n, scr, C, _KARA_IFMA1);
        if (n > 8 * C->node)
            _kara_reduce_signed(r, r, n, C->mod);
    }
}

#endif

/* the middle product of one block, exact (mod NULL) or with the reduced
   levels */
FLINT_FORCE_INLINE void
_mid_block(ulong * r, const kara_op * a, const kara_op * b, slong n,
           ulong * scr, const nmod_t * mod)
{
    if (mod)
        _mid_rec_red(r, a, b, n, scr, mod);
    else
        _mid_rec(r, a, b, n, scr);
}

static void _mid_raw(ulong * out, const ulong * a, slong len1,
                     const ulong * b, slong len2, slong nlo, slong m,
                     const nmod_t * mod);

#if KARA_PACKED

/* a block of 16 or 32 coefficients whose operands are words, where one
   word is exact for it: the outputs of _mid_block, the leaves narrowing
   the operands as they load them */
static void
_mid_block_words(ulong * r, const ulong * a, const ulong * b, slong n,
                 const nmod_t * mod)
{
    if (n == 16)
        _leaf_mid_words(r, a, b);
    else
        _node32_mid_words(r, a, b);
    if (mod != NULL)
        _nmod_vec_reduce_lazy(r, r, n, *mod);
}

/* _mid_raw by blocks of N = 16 or 32 coefficients where one word is exact
   for a block: the operands read as words, in place or gathered, as main
   does (packing them would cost more than the one to three leaves of a
   block, and few blocks share them) */
static void
_mid_raw_words(ulong * out, const ulong * a, slong len1, const ulong * b,
               slong len2, slong nlo, slong m, slong N, const nmod_t * mod)
{
    slong k0, s, i, st;
    const ulong * xp, * yp;
    ulong * x, * y, * r;
    TMP_INIT;

    /* one block in place */
    if (len2 == N && m == N && nlo >= N - 1 && nlo + N <= len1)
    {
        _mid_block_words(out, a + nlo - N + 1, b, N, mod);
        return;
    }

    TMP_START;

    x = TMP_ALLOC(4 * N * sizeof(ulong));
    y = x + 2 * N;
    r = y + N;

    if (m >= len2)
    {
        /* blocks of N outputs */
        if (len2 == N)
            yp = b;
        else
        {
            _gather_words(y, b, len2, 0, N);
            yp = y;
        }

        for (k0 = 0; k0 < m; k0 += N)
        {
            st = nlo + k0 - N + 1;
            if (st >= 0 && st + 2 * N - 1 <= len1)
                xp = a + st;
            else
            {
                _gather_words(x, a, len1, st, 2 * N - 1);
                xp = x;
            }

            if (m - k0 >= N)
                _mid_block_words(out + k0, xp, yp, N, mod);
            else if (k0 > 0 && _split_last_block(m - k0, N, len2))
            {
                _mid_raw(out + k0, a, len1, b, len2, nlo + k0, m - k0, mod);
                break;
            }
            else
            {
                _mid_block_words(r, xp, yp, N, mod);
                flint_mpn_copyi(out + k0, r, m - k0);
            }
        }
    }
    else
    {
        /* blocks of N coefficients of b */
        for (s = 0; s * N < len2; s++)
        {
            if ((s + 1) * N <= len2)
                yp = b + s * N;
            else if (s > 0 && _split_last_block(len2 - s * N, N, m))
            {
                ulong * t = TMP_ALLOC(m * sizeof(ulong));
                _mid_raw(t, a, len1, b + s * N, len2 - s * N, nlo - s * N, m,
                         mod);
                for (i = 0; i < m; i++)
                    out[i] += t[i];
                break;
            }
            else
            {
                _gather_words(y, b, len2, s * N, N);
                yp = y;
            }

            st = nlo - s * N - N + 1;
            if (st >= 0 && st + 2 * N - 1 <= len1)
                xp = a + st;
            else
            {
                _gather_words(x, a, len1, st, 2 * N - 1);
                xp = x;
            }

            _mid_block_words(r, xp, yp, N, mod);
            if (s == 0)
                flint_mpn_copyi(out, r, m);
            else
                for (i = 0; i < m; i++)
                    out[i] += r[i];
        }
    }

    TMP_END;
}

#endif

/* out[k] = sum_{i < len2} a[nlo + k - i] b[i] for k < m (a zero outside
   [0, len1)), exact one-word values (mod NULL) or those of the reduced
   levels; out is not aligned. With packed operands, blocks of 16 or 32
   where one word is exact go to _mid_raw_words; otherwise a is packed once
   over all the windows (xa, from xs) and each block of b once. */
static void
_mid_raw(ulong * out, const ulong * a, slong len1, const ulong * b, slong len2,
         slong nlo, slong m, const nmod_t * mod)
{
    slong N, k0, s, i, st;
    const kara_op * xp, * yp;
    ulong * w, * r, * scr;
    kara_op * y;
#if KARA_PACKED
    kara_op * xa;
    slong xs, nw;
#else
    kara_op * x;
#endif
    TMP_INIT;

    /* the bound of the reduced levels relies on the cap of the entry */
    FLINT_ASSERT(mod == NULL || _kara_reduced_ok(mod->n, len2, 1));

    N = KARA_PAD16(FLINT_MIN(len2, m));

#if KARA_PACKED
    if (N <= 32 && (mod == NULL
                    || _nmod_poly_karatsuba_one_word(mod->n, N, N, 1)))
    {
        _mid_raw_words(out, a, len1, b, len2, nlo, m, N, mod);
        return;
    }
#endif

    TMP_START;

    w = KARA_ALIGN64(TMP_ALLOC((4 * N + 8 + (mod ? _mid_rec_red_scratch(N)
                                                 : _mid_rec_scratch(N)))
                               * sizeof(ulong)));
#if KARA_PACKED
    y = KOP(w + 2 * N);
    r = w + 3 * N;
#else
    x = w;
    y = x + 2 * N;
    r = y + N;
#endif
    scr = r + N;

    if (m >= len2)
    {
        /* blocks of N outputs */
#if KARA_PACKED
        _gather(y, b, len2, 0, N);
        yp = y;
        nw = ((m + N - 1) / N) * N + N - 1;
        xs = nlo - N + 1;
        xa = TMP_ALLOC((nw + 1) * sizeof(kara_op));
        _gather(xa, a, len1, xs, nw);
#else
        if (len2 == N)
            yp = b;
        else
        {
            _gather(y, b, len2, 0, N);
            yp = y;
        }
#endif

        for (k0 = 0; k0 < m; k0 += N)
        {
            st = nlo + k0 - N + 1;
#if KARA_PACKED
            xp = xa + (st - xs);
#else
            if (st >= 0 && st + 2 * N - 1 <= len1)
                xp = a + st;
            else
            {
                _gather(x, a, len1, st, 2 * N - 1);
                xp = x;
            }
#endif

            if (m - k0 >= N)
                _mid_block(out + k0, xp, yp, N, scr, mod);
            else if (k0 > 0 && _split_last_block(m - k0, N, len2))
            {
                _mid_raw(out + k0, a, len1, b, len2, nlo + k0, m - k0, mod);
                break;
            }
            else
            {
                _mid_block(r, xp, yp, N, scr, mod);
                flint_mpn_copyi(out + k0, r, m - k0);
            }
        }
    }
    else
    {
        /* blocks of N coefficients of b */
#if KARA_PACKED
        nw = ((len2 + N - 1) / N) * N + N - 1;
        xs = nlo - ((len2 + N - 1) / N) * N + 1;
        xa = TMP_ALLOC((nw + 1) * sizeof(kara_op));
        _gather(xa, a, len1, xs, nw);
#endif
        for (s = 0; s * N < len2; s++)
        {
            if ((s + 1) * N <= len2)
            {
#if KARA_PACKED
                _gather(y, b, len2, s * N, N);
                yp = y;
#else
                yp = b + s * N;
#endif
            }
            else if (s > 0 && _split_last_block(len2 - s * N, N, m))
            {
                ulong * t = TMP_ALLOC(m * sizeof(ulong));
                _mid_raw(t, a, len1, b + s * N, len2 - s * N, nlo - s * N, m,
                         mod);
                for (i = 0; i < m; i++)
                    out[i] += t[i];
                break;
            }
            else
            {
                _gather(y, b, len2, s * N, N);
                yp = y;
            }

            st = nlo - s * N - N + 1;
#if KARA_PACKED
            xp = xa + (st - xs);
#else
            if (st >= 0 && st + 2 * N - 1 <= len1)
                xp = a + st;
            else
            {
                _gather(x, a, len1, st, 2 * N - 1);
                xp = x;
            }
#endif

            _mid_block(r, xp, yp, N, scr, mod);
            if (s == 0)
                flint_mpn_copyi(out, r, m);
            else
                for (i = 0; i < m; i++)
                    out[i] += r[i];
        }
    }

    TMP_END;
}

#if NMOD_POLY_HAVE_KARATSUBA_FP50

/* res[k] = sum_{i < len2} a[nlo + k - i] b[i] mod n for k < m, a zero
   outside [0, len1) */
static void
fp50_mulmid(nn_ptr res, nn_srcptr a, slong len1, nn_srcptr b, slong len2,
            slong nlo, slong m, const nmod_t * mod)
{
    fp50_ctx cx;
    slong N, k0, s, i, st, mdone = m;
    double * w, * ad, * bd, * x, * y, * r, * out, * scr;
    nn_ptr extra = NULL;
    TMP_INIT;

    fp50_init(&cx, mod->n);
    N = KARA_PAD16(FLINT_MIN(len2, m));

    TMP_START;
    w = KARA_ALIGN64(TMP_ALLOC((len1 + len2 + 4 * N + m
                                + fp50_mid_rec_scratch(N) + 16)
                           * sizeof(double)));
    x = w;
    y = x + 2 * N;
    r = y + N;
    scr = r + N;
    out = scr + fp50_mid_rec_scratch(N);
    ad = out + m;
    bd = ad + len1;

    fp50_to_double(ad, a, len1);
    fp50_to_double(bd, b, len2);

    if (m >= len2)
    {
        _gather((ulong *) y, (const ulong *) bd, len2, 0, N);
        for (k0 = 0; k0 < m; k0 += N)
        {
            if (k0 > 0 && m - k0 < N && _split_last_block(m - k0, N, len2))
            {
                mdone = k0;
                break;
            }
            st = nlo + k0 - N + 1;
            _gather((ulong *) x, (const ulong *) ad, len1, st, 2 * N - 1);
            fp50_mid_rec(r, x, y, N, scr, &cx);
            memcpy(out + k0, r, FLINT_MIN(N, m - k0) * sizeof(double));
        }
    }
    else
    {
        for (s = 0; s * N < len2; s++)
        {
            if (s > 0 && (s + 1) * N > len2
                    && _split_last_block(len2 - s * N, N, m))
            {
                extra = TMP_ALLOC(m * sizeof(ulong));
                fp50_mulmid(extra, a, len1, b + s * N, len2 - s * N,
                            nlo - s * N, m, mod);
                break;
            }
            _gather((ulong *) y, (const ulong *) bd, len2, s * N, N);
            _gather((ulong *) x, (const ulong *) ad, len1,
                    nlo - s * N - N + 1, 2 * N - 1);
            fp50_mid_rec(r, x, y, N, scr, &cx);
            if (s == 0)
                memcpy(out, r, m * sizeof(double));
            else
                for (i = 0; i < m; i++)
                    out[i] = fp50_red1(out[i] + r[i], &cx);
        }
    }

    fp50_from_double(res, out, mdone, &cx);
    if (mdone < m)
        fp50_mulmid(res + mdone, a, len1, b, len2, nlo + mdone, m - mdone,
                    mod);
    if (extra != NULL)
        _nmod_vec_add(res, res, extra, m, *mod);

    TMP_END;
}

#endif

#if NMOD_POLY_HAVE_IFMA

/* g[i] = b[i] 2^104 mod n for i < len */
static void
_ifk_scale(ulong * g, const ulong * b, slong len, const nmod_t * mod)
{
    ulong c = nmod_set_ui(UWORD(1) << 52, *mod);

    _nmod_vec_scalar_mul_nmod(g, b, len, nmod_mul(c, c, *mod), *mod);
}

/* as _split_last_block, for blocks of 32 */
static int
_ifk_split_last_block(slong r, slong n, slong l)
{
    slong rp = KARA_PAD32(r);

    if (r <= 0 || rp >= n)
        return 0;
    return ((l + rp - 1) / rp) * _nmod_poly_karatsuba_leaves(rp / 32)
        < _nmod_poly_karatsuba_leaves(n / 32);
}

/* res[0 .. nout - 1] = the first nout coefficients of a b mod n, for
   len1 >= len2 >= 1 and nout <= len1 + len2 - 1 */
static void
ifk_mul(nn_ptr res, nn_srcptr a, slong len1, nn_srcptr b, slong len2,
        slong nout, const nmod_t * mod)
{
    ifk_ctx C;
    slong N = KARA_PAD32(len2), nb = (len1 + N - 1) / N, k0, i, P;
    ulong * w, * ga, * gb, * out, * p, * scr;
    TMP_INIT;

    _ifk_init(&C, N, mod);
    P = (N <= C.node) ? 2 : 1;

    TMP_START;
    w = KARA_ALIGN64(TMP_ALLOC((2 * N + P * (nb + 1) * N + 2 * P * N + 24
                                + _ifk_mul_scratch(N, C.node, P == 1))
                               * sizeof(ulong)));
    ga = w + 8;     /* the leaves read before a block, masked */
    gb = ga + N;
    out = gb + N;
    p = out + P * (nb + 1) * N;
    scr = p + 2 * P * N;

    _ifk_scale(gb, b, len2, mod);
    flint_mpn_zero(gb + len2, N - len2);

    for (k0 = 0; k0 < len1; k0 += N)
    {
        slong la = FLINT_MIN(N, len1 - k0);
        ulong * d = (k0 == 0) ? out : p;

        flint_mpn_copyi(ga, a + k0, la);
        flint_mpn_zero(ga + la, N - la);
        if (P == 2)
            ifk_mul_rec(d, ga, gb, N, scr, &C);
        else
            ifk_mul_rec1(d, ga, gb, N, scr, &C);

        /* the first N outputs overlap the previous block */
        if (k0 != 0)
        {
            ulong * o = out + P * k0;

            for (i = 0; i < P * N; i += 8)
                _mm512_store_si512(o + i, _mm512_add_epi64(
                        _mm512_load_si512(o + i), _mm512_load_si512(p + i)));
            for ( ; i < 2 * P * N; i += 8)
                _mm512_store_si512(o + i, _mm512_load_si512(p + i));
        }
    }

    if (P == 2)
        _ifk_redc(res, out, nout, &C);
    else
        _kara_reduce_signed(res, out, nout, mod);

    TMP_END;
}

/* res[0 .. cnt - 1] = the first cnt outputs of the middle product of one
   block of N mod n; r, scr scratch */
static void
_ifk_mid_block(nn_ptr res, slong cnt, const ulong * x, const ulong * y,
               slong N, ulong * r, ulong * scr, const ifk_ctx * C)
{
    if (N <= C->node)
    {
        ifk_mid_rec(r, x, y, N, scr, C);
        _ifk_redc(res, r, cnt, C);
    }
    else
    {
        ifk_mid_rec1(r, x, y, N, scr, C);
        _kara_reduce_signed(res, r, cnt, C->mod);
    }
}

/* res[k] = sum_{i < len2} a[nlo + k - i] b[i] mod n for k < m, a zero
   outside [0, len1) (as fp50_mulmid, each block reduced) */
static void
ifk_mulmid(nn_ptr res, nn_srcptr a, slong len1, nn_srcptr b, slong len2,
           slong nlo, slong m, const nmod_t * mod)
{
    ifk_ctx C;
    slong N = KARA_PAD32(FLINT_MIN(len2, m)), k0, s, st, mdone = m, ns;
    ulong * w, * x, * y, * r, * scr, * bs;
    const ulong * xp;
    nn_ptr extra = NULL, t;
    TMP_INIT;

    _ifk_init(&C, N, mod);
    ns = _ifk_mid_scratch(N, C.node, N > C.node);

    TMP_START;
    w = KARA_ALIGN64(TMP_ALLOC((5 * N + ns + len2 + m + 8) * sizeof(ulong)));
    x = w;
    y = x + 2 * N;
    r = y + N;
    scr = r + 2 * N;
    bs = scr + ns;
    t = bs + len2;

    _ifk_scale(bs, b, len2, mod);

    if (m >= len2)
    {
        /* blocks of N outputs */
        _gather(y, bs, len2, 0, N);
        for (k0 = 0; k0 < m; k0 += N)
        {
            if (k0 > 0 && m - k0 < N && _ifk_split_last_block(m - k0, N, len2))
            {
                mdone = k0;
                break;
            }
            st = nlo + k0 - N + 1;
            if (st >= 0 && st + 2 * N - 1 <= len1)
                xp = a + st;
            else
            {
                _gather(x, a, len1, st, 2 * N - 1);
                xp = x;
            }
            _ifk_mid_block(res + k0, FLINT_MIN(N, m - k0), xp, y, N, r, scr,
                           &C);
        }
    }
    else
    {
        /* blocks of N coefficients of b */
        for (s = 0; s * N < len2; s++)
        {
            if (s > 0 && (s + 1) * N > len2
                    && _ifk_split_last_block(len2 - s * N, N, m))
            {
                extra = TMP_ALLOC(m * sizeof(ulong));
                ifk_mulmid(extra, a, len1, b + s * N, len2 - s * N,
                           nlo - s * N, m, mod);
                break;
            }
            _gather(y, bs, len2, s * N, N);
            st = nlo - s * N - N + 1;
            if (st >= 0 && st + 2 * N - 1 <= len1)
                xp = a + st;
            else
            {
                _gather(x, a, len1, st, 2 * N - 1);
                xp = x;
            }
            _ifk_mid_block((s == 0) ? res : t, m, xp, y, N, r, scr, &C);
            if (s > 0)
                _nmod_vec_add(res, res, t, m, *mod);
        }
    }

    if (mdone < m)
        ifk_mulmid(res + mdone, a, len1, b, len2, nlo + mdone, m - mdone, mod);
    if (extra != NULL)
        _nmod_vec_add(res, res, extra, m, *mod);

    TMP_END;
}

#endif

/* ---- the rule ---------------------------------------------------------- */

/*
    Whether to take the Karatsuba for a product of the given kind (see
    impl.h for the shapes: s, l, unbalanced). The rule in one word is in
    impl.h (_nmod_poly_want_karatsuba_one_word), as the dispatchers inline
    it; the rule of the doubles is below. _nmod_poly_karatsuba_in_range
    (impl.h) checks necessary conditions first: keep it weaker than both.
*/

#if NMOD_POLY_HAVE_KARATSUBA_FP50

/*
    The rule of the doubles (2^30 <= n < 2^50; below, one word takes the
    products, exact or with reduced levels): the block length s must lie in
    [lo, hi], outside some lengths that pad badly.

    lo, by range of n and shape (_fp_lo), with the AVX2 or the AVX-512 rules
    (FLINT_NMOD_POLY_KARA_AVX512_RULES: the rows and the classical code are
    faster there). The Karatsuba starts later where the classical code is
    fast: up to about 2^30.5, where its dot products split into two words,
    for middle products of few outputs (len2 >= 4m) and for unbalanced
    shapes. Exceptions: balanced squares and low products of lengths that
    cost as much as longer ones (_fp_left_out); with the AVX2 rules,
    products below 2^32 up to 128 take nearly empty last blocks, but not
    33-36 and 65-68; up to 2^30.5, products and middle products of 12
    blocks only from 187, and middle products and balanced low products
    below 128 not where a short last block costs more than 1.2 (l/s) times
    the s x s block; with IFMA (even n only), middle products with
    len2 >= 8m not up to 2^30.5 and from 64 above 32 bits.

    hi, where fft_small takes over, by the number of primes it needs: 192
    with two (squares 128), 512 with three, from about 46 bits (squares 256,
    low products 384); two thirds of that for unbalanced shapes and, with
    two primes, for 9s/8 < l <= 3s/2 (fft_small's transform stays the same
    there while the Karatsuba grows); 128 where fft_small transforms n
    directly (unbalanced shapes 64, or 32 with a longer side of at least 8
    blocks except low products), 48 for its own primes (squares 32,
    unbalanced 16); at most 192 up to 2^30.5 (squares 128); with the
    AVX-512 rules squares at most 64 up to 32 bits, with the AVX2 rules
    balanced low products at most 335 at 48-50 bits. fft_small takes two
    primes while len2 2^(2 bits) is at most the product of its first two,
    about 2^99.96: the test 2 bits + FLINT_BIT_COUNT(len2 - 1) <= 99 is
    exact at powers of 2.

    Beyond hi, the Karatsuba takes the balanced shapes just after a
    doubling of fft_small's transform that flint-mparam.h gives to the
    other algorithms (FLINT_NMOD_POLY_FFT_SMALL_STEP_LEN, _fp_fft_step).
*/

/* the ranges of n of the rule (rows of the tables) */
#define FP_N30H 0   /* 2^30 <= n <= 1515531528 (about 2^30.5) */
#define FP_N31 1    /* 1515531528 < n < 2^31 */
#define FP_N32 2    /* 2^31 <= n < 2^32 */
#define FP_N50 3    /* 2^32 <= n < 2^50 */

/* the shapes (columns): balanced full products, squares, low and middle
   products (the kinds); unbalanced full and low products, l < 8s and
   l >= 8s; unbalanced middle products, l < 8s and l >= 8s; middle products
   of few outputs, 4m <= len2 < 8m and len2 >= 8m */
#define FP_MUL _NMOD_POLY_KIND_MUL
#define FP_SQR _NMOD_POLY_KIND_SQR
#define FP_LOW _NMOD_POLY_KIND_LOW
#define FP_MID _NMOD_POLY_KIND_MID
#define FP_LM_U8 4
#define FP_LM_UF 5
#define FP_MID_U8 6
#define FP_MID_UF 7
#define FP_FEW 8
#define FP_FEW8 9

static slong
_fp_lo(int avx512, int row, int shape)
{
    static const short lo[2][4][10] = {
    {   /* AVX2 rules */
        /*              mul  sqr  low  mid   u8   uf  mu8  muf  few few8 */
        /* <= 2^30.5 */ {  0,   0,   0,   0,  16,  24,  16,  24, 128, 128 },
        /* < 2^31    */ {  0,   0,   0,   0,  16,  20,  16,  20,  16,  16 },
        /* < 2^32    */ {  0,   0,   0,   0,  16,  20,  16,  20,  16,  16 },
        /* < 2^50    */ {  0,   0,  16,   0,   0,   0,   0,   0,  16,  16 }
    },
    {   /* AVX-512 rules (low products at 31-32 bits from 13, at 33-50 bits
           from 16, see _fp_left_out) */
        /*              mul  sqr  low  mid   u8   uf  mu8  muf  few few8 */
        /* <= 2^30.5 */ {  0,   0,  13,   0,  24,  24,  24,  24, 128, 128 },
        /* < 2^31    */ {  0,   0,  13,   0,  24,  24,  24,  24,  24,  24 },
        /* < 2^32    */ {  0,   0,  13,   0,  24,  24,  24,  24,  24,  24 },
        /* < 2^50    */ {  0,   0,  16,   0,  12,  16,  12,  16,  16,  32 }
    }};

    return lo[avx512][row][shape];
}

/* whether s is one of the lengths of balanced squares and low products
   left out, in [a, b] (0: none) */
static int
_fp_left_out(int avx512, int row, int kind, slong s)
{
    static const short ex[2][4][2][8] = {
    {   /* AVX2 rules:      squares            low products */
        /* <= 2^30.5 */ {{33, 40,  0,  0}, {17,  31, 33, 105}},
        /* < 2^31    */ {{33, 40,  0,  0}, {17,  27,  0,   0}},
        /* < 2^32    */ {{33, 40,  0,  0}, {17,  27,  0,   0}},
        /* < 2^50    */ {{17, 23,  0,  0}, {17,  27, 33,  40}}
    },
    {   /* AVX-512 rules. Low products above 2^30.5: the Karatsuba at or
           just above 16 times a power of 2 and from 106, where the other
           algorithms would take fft_small; the classical code in between
           (31 and 63 cost the Karatsuba what 32 and 64 cost). Squares at
           31-32 bits not at 18-24, where KS is faster */
        /* <= 2^30.5 */ {{18, 24, 33, 40}, {17,  31, 33, 105}},
        /* < 2^31    */ {{18, 24, 33, 40}, {17,  31, 34,  63, 66, 105}},
        /* < 2^32    */ {{18, 24, 33, 40}, {17,  31, 34,  63, 66, 105}},
        /* < 2^50    */ {{17, 23,  0,  0}, {17,  30, 34,  57, 66,  95}}
    }};
    const short * e = ex[avx512][row][kind == _NMOD_POLY_KIND_LOW];
    int i;

    for (i = 0; i < 8 && e[i] != 0; i += 2)
        if (s >= e[i] && s <= e[i + 1])
            return 1;

    return 0;
}

/* the padding check (_nmod_poly_karatsuba_blocks_ok) of the doubles */
static int
_fp_pad(int kind, slong bits, ulong n)
{
    if (kind == _NMOD_POLY_KIND_LOW)
        return _NMOD_POLY_KARATSUBA_PAD_LOOSE;
    if (kind == _NMOD_POLY_KIND_SQR)
        return (bits <= 35) ? _NMOD_POLY_KARATSUBA_PAD_STRICT
                            : _NMOD_POLY_KARATSUBA_PAD_LOOSE;
    if (kind == _NMOD_POLY_KIND_MUL)
        return (bits <= 32) ? _NMOD_POLY_KARATSUBA_PAD_STRICT
                            : _NMOD_POLY_KARATSUBA_PAD_LOOSE;
    return (n <= UWORD(1515531528)) ? _NMOD_POLY_KARATSUBA_PAD_STRICT
                                    : _NMOD_POLY_KARATSUBA_PAD_LOOSE;
}

/* the leaves of a product or middle product whose longer dimension l is cut
   into blocks of PAD16(s), a short last block split (_split_last_block) */
static slong
_kara_leaves(slong l, slong s)
{
    slong n = KARA_PAD16(s), q = l / n, r = l - q * n, rp = KARA_PAD16(r);

    if (r == 0)
        return q * _nmod_poly_karatsuba_leaves(n / 16);
    if (q > 0 && _split_last_block(r, n, s))
        return q * _nmod_poly_karatsuba_leaves(n / 16)
            + ((s + rp - 1) / rp) * _nmod_poly_karatsuba_leaves(rp / 16);
    return (q + 1) * _nmod_poly_karatsuba_leaves(n / 16);
}

#if !NMOD_POLY_HAVE_IFMA
/* the shapes just after a doubling of fft_small's transform that
   flint-mparam.h gives to the doubles (see impl.h); s and l as in
   _nmod_poly_want_karatsuba, before any peel */
static int
_fp_fft_step(slong len1, slong len2, int kind, slong bits, slong s, slong l,
             ulong n)
{
    int k = (kind == _NMOD_POLY_KIND_MUL) ? 0
          : (kind == _NMOD_POLY_KIND_SQR) ? 1
          : (kind == _NMOD_POLY_KIND_MID) ? 2 : -1;

    return k >= 0 && l < 2 * s
        && _nmod_poly_fft_small_step(len1, len2, s, k, bits, n);
}
#endif

static int
_want_fp50(slong len1, slong len2, slong m, int kind,
           slong bits, slong s, slong l, ulong n)
{
    const int avx512 = FLINT_NMOD_POLY_KARA_AVX512_RULES;
    int unbalanced = (l >= 2 * s), near = (l < 8 * s);
    int few = (kind == _NMOD_POLY_KIND_MID && len2 >= 4 * m);
    int up_to_30h = (n <= UWORD(1515531528));
    int one_prime = (2 * bits + FLINT_BIT_COUNT(len2 - 1) <= 99);
    int row, shape, pad;
    slong lo, hi;

    FLINT_ASSERT(bits > 30);

    row = (bits == 31) ? (up_to_30h ? FP_N30H : FP_N31)
        : (bits == 32) ? FP_N32 : FP_N50;

    if (few)
        shape = near ? FP_FEW : FP_FEW8;
    else if (unbalanced)
        shape = (kind == _NMOD_POLY_KIND_MID)
            ? (near ? FP_MID_U8 : FP_MID_UF) : (near ? FP_LM_U8 : FP_LM_UF);
    else
        shape = kind;   /* FP_SQR, FP_LOW, FP_MUL and FP_MID are the kinds */

    lo = _fp_lo(avx512, row, shape);

#if NMOD_POLY_HAVE_IFMA
    if (shape == FP_FEW8)
    {
        if (up_to_30h)
            return 0;
        if (bits > 32)
            lo = FLINT_MAX(lo, 64);
    }
#endif

    if (s < lo)
        return 0;

    if (!unbalanced && (kind == _NMOD_POLY_KIND_SQR
                        || kind == _NMOD_POLY_KIND_LOW)
            && _fp_left_out(avx512, row, kind, s))
        return 0;

    /* up to 2^30.5, main's dot products grow with l, while a short last
       block costs the Karatsuba a padded block: not more than 1.2 (l/s)
       times the leaves of the s x s block, for middle products and balanced
       low products below 128 */
    if (row == FP_N30H && s < 128 && (kind == _NMOD_POLY_KIND_MID
                || (kind == _NMOD_POLY_KIND_LOW && !unbalanced))
            && 5 * s * _kara_leaves(l, s)
               > 6 * l * _nmod_poly_karatsuba_leaves(KARA_PAD16(s) / 16))
        return 0;

    pad = _fp_pad(kind, bits, n);

    if (!avx512 && kind == _NMOD_POLY_KIND_MUL && bits <= 32 && s <= 128)
    {
        if ((s > 32 && s <= 36) || (s > 64 && s <= 68))
            return 0;
        pad = _NMOD_POLY_KARATSUBA_PAD_LOOSE;
    }

    if (!_nmod_poly_karatsuba_blocks_ok(s, kind, pad))
        return 0;

    if (up_to_30h && s > 176 && s < 187
            && (kind == _NMOD_POLY_KIND_MUL
                || kind == _NMOD_POLY_KIND_MID))
        return 0;

    /* both branches allow s <= 32: ask fft_small only beyond */
    if (s > 32 && _nmod_poly_fft_small_direct(len1, len2, n))
    {
        hi = !unbalanced ? 128
           : (near || kind == _NMOD_POLY_KIND_LOW) ? 64 : 32;
    }
    else
    {
        if (one_prime)
            hi = (kind == _NMOD_POLY_KIND_SQR) ? 128 : 192;
        else
            hi = (kind == _NMOD_POLY_KIND_SQR) ? 256
               : (kind == _NMOD_POLY_KIND_LOW) ? 384 : 512;
        if (unbalanced || (one_prime && 8 * l > 9 * s && 2 * l <= 3 * s))
            hi = 2 * hi / 3;
    }

    /* with the AVX2 rules at 48-50 bits, balanced low products up to 335,
       beyond which fft_small is faster */
    if (!avx512 && kind == _NMOD_POLY_KIND_LOW && !unbalanced && bits >= 48)
        hi = FLINT_MIN(hi, 335);

    if (bits == 50 && s > 16 && _nmod_poly_is_fft_small_prime(n))
        hi = unbalanced ? 16 : (kind == _NMOD_POLY_KIND_SQR) ? 32 : 48;

    if (up_to_30h)
        hi = FLINT_MIN(hi, (kind == _NMOD_POLY_KIND_SQR) ? 128 : 192);

    if (avx512 && kind == _NMOD_POLY_KIND_SQR && bits <= 32)
        hi = FLINT_MIN(hi, 64);

    return s <= hi;
}

#endif

#if NMOD_POLY_HAVE_KARATSUBA_LIMBS

/*
    The rule of the limbs (31 and 32 bits). The limbs pad s to
    b = ceil(s/16) blocks of 16 and split them in halves; they lose where
    the halves pad badly: 3 blocks not nearly filled, 5, and 9 to 11. At 31
    bits, from 13 coefficients (16 for unbalanced shapes; not 17-19, 17-23
    for unbalanced shapes, 17-26 and 33-36 for middle products), up to 544
    (squares 288, low products 448, middle products 320, unbalanced shapes
    256, but 128 for middle products of few outputs); 5 and 9 to 11 blocks
    only filled to 84%; low products from 32, of 3 or 5 blocks only filled;
    beyond 320, products and low products only with a longer side of s, or
    of s + 2 to s + s/8. At 32 bits, where the limbs cost more: 13-16
    coefficients (16 for unbalanced shapes; not for low products), or 2, 4
    or 8 blocks filled to 84% (for products also 12 to 19 blocks, up to
    304, for unbalanced shapes 7 blocks, up to 128); low products of
    112-288 only; no middle products (the limbs take them for n < 2^31).
    For a prime that fft_small transforms directly, up to 128 (64 for
    unbalanced shapes). Not for products and low products of up to 6 blocks
    whose longer side passes s by at most s / 8 (a short last block).
*/
static int
_want_limbs(slong len1, slong len2, int kind, slong bits, slong s, slong l,
            ulong n)
{
    int unbalanced = (l >= 2 * s), mid = (kind == _NMOD_POLY_KIND_MID);
    slong b = (s + 15) / 16;
    int filled = (25 * s >= 21 * 16 * b), ok;

    if (bits == 31)
    {
        if (unbalanced)
            ok = s >= 16 && s <= (mid ? 128 : 256) && (s < 17 || s > 23);
        else if (mid)
            ok = ((s >= 13 && s <= 16) || (s >= 27 && s <= 320))
                && (s < 33 || s > 36);
        else if (kind == _NMOD_POLY_KIND_LOW)
            ok = s >= 32 && s <= 448 && ((b != 3 && b != 5) || filled);
        else
            ok = s >= 13 && s <= ((kind == _NMOD_POLY_KIND_SQR) ? 288 : 544)
                && (s < 17 || s > 19)
                && ((b != 5 && (b < 9 || b > 11)) || filled)
                && (b != 3 || s >= 44);

        if (ok && !mid && !unbalanced && s > 320 && l > s
                && (l - s == 1 || 8 * (l - s) > s))
            ok = 0;
    }
    else
    {

        if (mid)
            ok = 0;
        else if (s <= 16)
            ok = s >= 13 && kind != _NMOD_POLY_KIND_LOW
                && (s == 16 || !unbalanced);
        else if (unbalanced)
            ok = s <= 128 && filled
                && (b == 2 || b == 4 || b == 7 || b == 8);
        else if (kind == _NMOD_POLY_KIND_LOW)
            ok = s >= 112 && s <= 288;
        else if (kind == _NMOD_POLY_KIND_SQR)
            ok = filled && (b == 2 || b == 4 || b == 8);
        else
            ok = s <= 304 && filled
                && (b == 2 || b == 4 || b == 8 || b >= 12);
    }

    if (ok && s > 32 && _nmod_poly_fft_small_direct(len1, len2, n))
        ok = s <= (unbalanced ? 64 : 128);

    /* products and low products of up to 6 blocks whose longer side ends
       in a short last block (at most s / 8) */
    if (ok && !mid && !unbalanced && b <= 6 && l > s && 8 * (l - s) <= s)
        ok = 0;

    return ok;
}

#endif

#if NMOD_POLY_HAVE_IFMA

/*
    The rule with IFMA, from 12 bits (for odd n above 30 bits, the doubles
    taking even n up to 50 bits): before the kernel, the lengths of
    _nmod_poly_karatsuba_ifma_from_bits (checked by the dispatchers); else
    from blocks of 32 coefficients (20 with the one-word code, 64 for middle
    products of at least 8 times fewer outputs than len2). The longest
    blocks are those where fft_small takes over:
    FLINT_NMOD_POLY_IFMA_KARA_ONE_PRIME_MAX_LEN where it needs one prime by
    the sizes (half of it for squares), else
    FLINT_NMOD_POLY_IFMA_KARA_MUL_MAX_LEN(bits) and, for squares and low
    products, FLINT_NMOD_POLY_IFMA_KARA_SQR_MAX_LEN(bits) and
    FLINT_NMOD_POLY_IFMA_KARA_LOW_MAX_LEN(bits) (the Karatsuba computes the
    full product, fft_small only the low half),
    FLINT_NMOD_POLY_IFMA_KARA_MAX_LEN_FFT_PRIME for its own 50-bit primes;
    half of all this for unbalanced shapes, and then a quarter for a prime
    n that it transforms directly (other than its own).
*/
static int
_want_ifma(slong len1, slong len2, slong m, int kind, slong bits, slong s,
           slong l, ulong n)
{
    int sqr = (kind == _NMOD_POLY_KIND_SQR);
    int fft_prime = (bits == 50 && _nmod_poly_is_fft_small_prime(n));
    slong hi;

    if (s < ((kind == _NMOD_POLY_KIND_MID && len2 >= 8 * m) ? 64
             : _nmod_poly_ifma_kara_one_word(bits) ? 20 : 32))
        return 0;

    if (fft_prime)
        hi = FLINT_NMOD_POLY_IFMA_KARA_MAX_LEN_FFT_PRIME;
    else if (2 * bits + FLINT_BIT_COUNT(len2) <= 50)
        hi = FLINT_NMOD_POLY_IFMA_KARA_ONE_PRIME_MAX_LEN / (sqr ? 2 : 1);
    else
        hi = sqr ? FLINT_NMOD_POLY_IFMA_KARA_SQR_MAX_LEN(bits)
           : (kind == _NMOD_POLY_KIND_LOW)
           ? FLINT_NMOD_POLY_IFMA_KARA_LOW_MAX_LEN(bits)
           : FLINT_NMOD_POLY_IFMA_KARA_MUL_MAX_LEN(bits);

    if (l >= 2 * s)
        hi /= 2;

    /* after the half: the quarter is tested on the bound of the shape */
    if (!fft_prime && s > hi / 4
            && _nmod_poly_fft_small_direct(len1, len2, n))
        hi /= 4;

    return s <= hi && (!(n & 1) || _nmod_poly_ifma_kara_one_word(bits)
                       || _kara_ifma_ok(n));
}

#endif

static slong _kara_peels(slong len1, slong len2, slong m, ulong n, int pow2,
                         int sqr);

int
_nmod_poly_want_karatsuba(slong len1, slong len2, slong m, int kind, ulong n)
{
    int mid = (kind == _NMOD_POLY_KIND_MID);
    slong bits = FLINT_BIT_COUNT(n);
    slong s = mid ? FLINT_MIN(len2, m) : len2;
    slong l = mid ? FLINT_MAX(len2, m)
                  : (kind == _NMOD_POLY_KIND_LOW) ? m : len1;
    slong r;

    if (bits > (NMOD_POLY_HAVE_IFMA ? 52 : 50) || ((len2 < 12 || m < 12)
            && !_nmod_poly_karatsuba_from_8(len2, m, kind, bits)))
        return 0;

#if NMOD_POLY_HAVE_KARATSUBA_FP50 && !NMOD_POLY_HAVE_IFMA
    /* just after a doubling of fft_small's transform, before any peel (see
       _want_fp50) */
    if (s > 128 && bits > 32 && _fp_fft_step(len1, len2, kind, bits, s, l, n))
        return 1;
#endif

    /* the shapes whose shorter operand _mulmid_karatsuba peels (16 k + r,
       see _kara_peel): the rules judge the product without the peeled
       coefficients, which cost one or two scalar addmuls each, within the
       ranges of the original shape; above 30 bits, where the dispatchers
       ask n (in one word the rules of the bit size take most of them).
       Squares and low products only for 16 b + 1 with b a power of 2: for
       the other b, the rules took some that ran slower */
    if (!mid && bits > 30 && len2 > 16
            && (r = _kara_peels(len1, len2, m, n, kind != _NMOD_POLY_KIND_MUL,
                                kind == _NMOD_POLY_KIND_SQR)))
    {
        slong l1 = FLINT_MIN(len1, m), l2 = FLINT_MIN(len2, m), mm;

        if (!_nmod_poly_karatsuba_in_range(len2, m, kind, bits))
            return 0;

        if (l1 < l2)
            FLINT_SWAP(slong, l1, l2);
        if (l1 == l2)
            l1 -= r;
        l2 -= r;
        mm = FLINT_MIN(m, l1 + l2 - 1);

        return _nmod_poly_want_karatsuba(l1, l2, mm,
                (kind == _NMOD_POLY_KIND_LOW && mm == l1 + l2 - 1)
                    ? _NMOD_POLY_KIND_MUL : kind, n);
    }

#if NMOD_POLY_HAVE_IFMA
    if (bits >= 12 && ((n & 1) || bits <= 30))
        return _want_ifma(len1, len2, m, kind, bits, s, l, n);
    if (bits > 50)
        return 0;
#endif

#if !NMOD_POLY_HAVE_KARATSUBA_FP50
    /* nothing takes the middle products that the reduced levels decline
       (_mulmid_karatsuba) */
    if (mid && !_kara_reduced_ok(n, len2, 1)
            && !_nmod_poly_karatsuba_one_word(n, s, len2, 1))
        return 0;
#endif

    /* one word, exact or with reduced levels; n = 2^30 has 31 bits, and
       the dispatchers decline the shapes that 31 bits exclude */
    if (n <= (UWORD(1) << 30))
        return (bits <= 30
                || _nmod_poly_karatsuba_in_range(len2, m, kind, bits))
            && _nmod_poly_want_karatsuba_one_word(len1, len2, m, kind,
                                                  FLINT_MIN(bits, 30), n);

#if NMOD_POLY_HAVE_KARATSUBA_LIMBS
    if (bits <= 32)
        return _want_limbs(len1, len2, kind, bits, s, l, n);
#endif

#if NMOD_POLY_HAVE_KARATSUBA_FP50
    return _want_fp50(len1, len2, m, kind, bits, s, l, n);
#else
    return 0;
#endif
}

/* ---- entry point ------------------------------------------------------- */

#if NMOD_POLY_HAVE_KARATSUBA_FP50 || NMOD_POLY_HAVE_IFMA

typedef void (*_kara_mul_t)(nn_ptr, nn_srcptr, slong, nn_srcptr, slong,
                            slong, const nmod_t *);

/* res[0 .. nhi - 1] = a b for len1 >= len2 by the driver f (fp50_mul or
   ifk_mul): a[0 .. q - 1] b, and the short last block b a[q .. len1 - 1]
   apart, added */
static void
_kara_mul_split(nn_ptr res, nn_srcptr a, slong q, slong len1, nn_srcptr b,
                slong len2, slong nhi, const nmod_t * mod, _kara_mul_t f)
{
    slong n1 = FLINT_MIN(nhi, q + len2 - 1), k;

    f(res, a, q, b, len2, n1, mod);
    if (nhi > q)
    {
        slong n2 = FLINT_MIN(nhi - q, len1 - q + len2 - 1);
        nn_ptr t;
        TMP_INIT;

        TMP_START;
        t = TMP_ALLOC(n2 * sizeof(ulong));
        f(t, b, len2, a + q, len1 - q, n2, mod);
        for (k = q; k < q + n2; k++)
            res[k] = (k < n1) ? nmod_add(res[k], t[k - q], *mod) : t[k - q];
        TMP_END;
    }
}

#endif

/* the engines, as chosen by _mulmid_karatsuba (or one forced, for the
   tests) */
#define _KARA_AUTO 0
#define _KARA_FORCE_DOUBLES 1
#define _KARA_FORCE_REDUCED 2
#define _KARA_FORCE_IFMA 3

#define _KARA_RUN_EXACT 0
#define _KARA_RUN_REDUCED 1
#define _KARA_RUN_IFMA 2
#define _KARA_RUN_DOUBLES 3
#define _KARA_RUN_CLASSICAL 4

/*
    The engine, for blocks of s coefficients (the shorter operand of a
    product; the shorter of len2 and the outputs of a middle product, whose
    outputs are sums of len2 products): the first that holds of
    1. with AVX512-IFMA, IFMA's code, for odd n with 2^11 <= n < 2^52
       (_kara_ifma_ok) and s > 16, but not below 12 bits nor where
       FLINT_NMOD_POLY_IFMA_KARA_ONE_WORD(bits)
       (_nmod_poly_ifma_kara_one_word), nor at 30 bits where
       FLINT_NMOD_POLY_IFMA_KARA_ONE_WORD(29) and one word is exact (see
       impl.h);
    2. one word, exact (_nmod_poly_karatsuba_one_word: n up to about 2^26
       for 1024 coefficients, 2^28 for 256, 2^30 for 16, one bit less for
       middle products);
    3. one word with reduced upper levels (_kara_reduced_ok): n <= 2^30 and
       len2 <= 2^17; with NEON also n < 2^32 (2^31 for middle products) and
       len2 <= 2^14, on 16-bit limbs at the lowest levels;
    4. with AVX512-IFMA, IFMA's code for the other odd n with
       2^11 <= n < 2^52;
    5. the doubles, for n < 2^50 (with FMA, not on aarch64);
    6. the classical code.
    _nmod_poly_mulmid_karatsuba_fp50, _reduced and _ifma force 5, 3 and 4
    where they hold (else the doubles or the classical code). Which shapes
    the dispatchers send to the Karatsuba is the rule, above and in
    impl.h.
*/
static int
_kara_engine(ulong n, slong s, slong len2, int mid, int force)
{
#if NMOD_POLY_HAVE_IFMA
    if (force == _KARA_AUTO && s > 16
            && !_nmod_poly_ifma_kara_one_word(FLINT_BIT_COUNT(n))
            && !(FLINT_BIT_COUNT(n) == 30
                 && FLINT_NMOD_POLY_IFMA_KARA_ONE_WORD(29)
                 && _nmod_poly_karatsuba_one_word(n, s, len2, mid))
            && _kara_ifma_ok(n))
        return _KARA_RUN_IFMA;
#endif
    if (force == _KARA_AUTO && _nmod_poly_karatsuba_one_word(n, s, len2, mid))
        return _KARA_RUN_EXACT;
    if ((force == _KARA_AUTO || force == _KARA_FORCE_REDUCED)
            && _kara_reduced_ok(n, len2, mid))
        return _KARA_RUN_REDUCED;
#if NMOD_POLY_HAVE_IFMA
    if ((force == _KARA_AUTO || force == _KARA_FORCE_IFMA)
            && _kara_ifma_ok(n))
        return _KARA_RUN_IFMA;
#endif
    return (NMOD_POLY_HAVE_KARATSUBA_FP50 && n < (UWORD(1) << 50))
        ? _KARA_RUN_DOUBLES : _KARA_RUN_CLASSICAL;
}

/* how many trailing coefficients r _mulmid_karatsuba leaves out of a shorter
   operand of l2 = b blk + r coefficients (blocks of 32 with IFMA, else of
   16), with a longer one of l1 (0: none); full says whether the product is
   wanted whole.
   r = 1: operands of different lengths only when b is a power of 2 from 2:
   otherwise the longer operand keeps its b + 1 blocks and the product costs
   about as much. Operands of the same length not when b + 1 is a power of
   2 from b = 7, whose b + 1 blocks cost no more than b.
   r >= 2: full products of operands of the same length, b a power of 2, up
   to FLINT_NMOD_POLY_KARA_PEEL_MAX(bits, blk, b) (squares, sqr: up to
   FLINT_NMOD_POLY_KARA_PEEL_SQR_MAX(bits, blk, b)): their padding costs
   the Karatsuba what 16 (b + 1) costs. */
static slong
_kara_peel(slong l1, slong l2, int run, ulong n, int full, int sqr)
{
    slong blk = 16, b, r;

    (void) n;   /* unused where flint-mparam.h sets no peel */
#if NMOD_POLY_HAVE_IFMA
    if (run == _KARA_RUN_IFMA)
        blk = 32;
#else
    (void) run;
#endif
    if (l2 <= blk)
        return 0;

    b = l2 / blk;
    r = l2 - b * blk;

    if (r == 1)
    {
        if (l1 != l2)
            return (b >= 2 && (b & (b - 1)) == 0) ? 1 : 0;

        return (b < 7 || ((b + 1) & b) != 0) ? 1 : 0;
    }

    if (r == 0 || l1 != l2 || !full || (b & (b - 1)) != 0)
        return 0;

    if (r > (sqr ? FLINT_NMOD_POLY_KARA_PEEL_SQR_MAX(FLINT_BIT_COUNT(n), blk, b)
                 : FLINT_NMOD_POLY_KARA_PEEL_MAX(FLINT_BIT_COUNT(n), blk, b)))
        return 0;

    return r;
}

/* how many coefficients _mulmid_karatsuba peels off the shorter operand of
   the full or low product of len1 x len2 to m coefficients (for the rules),
   0 for none; with pow2, only when the shorter operand has b blocks plus 1,
   b a power of 2. The length comes first: _kara_engine costs a few ns */
static slong
_kara_peels(slong len1, slong len2, slong m, ulong n, int pow2, int sqr)
{
    slong l1 = FLINT_MIN(len1, m), l2 = FLINT_MIN(len2, m), b, r;
    int run;

    if (l1 < l2)
        FLINT_SWAP(slong, l1, l2);

    if (l2 <= 16 || (l2 & 15) == 0 || ((l2 & 15) != 1
            && (l1 != l2 || m < l1 + l2 - 1)))
        return 0;

    run = _kara_engine(n, l2, l2, 0, _KARA_AUTO);

    if (!(run == _KARA_RUN_EXACT || run == _KARA_RUN_REDUCED
#if NMOD_POLY_HAVE_IFMA
            || run == _KARA_RUN_IFMA
#endif
#if NMOD_POLY_HAVE_KARATSUBA_FP50
            || run == _KARA_RUN_DOUBLES
#endif
            ))
        return 0;

    r = _kara_peel(l1, l2, run, n, m >= l1 + l2 - 1, sqr);

    if (r == 0 || !pow2)
        return r;

#if NMOD_POLY_HAVE_IFMA
    b = l2 / ((run == _KARA_RUN_IFMA) ? 32 : 16);
#else
    b = l2 / 16;
#endif
    return ((b & (b - 1)) == 0) ? r : 0;
}

/* the full product of poly1 (l1) and poly2 (l2 <= l1) truncated to nhi,
   with the last pr coefficients of the shorter operand (of both when
   l1 = l2) peeled off (see _kara_peel); out of line, so that
   _mulmid_karatsuba keeps a small frame on the shapes it does not peel */
static void _mulmid_karatsuba(nn_ptr res, nn_srcptr poly1, slong len1,
               nn_srcptr poly2, slong len2, slong nlo, slong nhi,
               const nmod_t * mod, int force);

FLINT_STATIC_NOINLINE void
_mulmid_karatsuba_peeled(nn_ptr res, nn_srcptr poly1, slong l1,
                         nn_srcptr poly2, slong l2, slong nhi, slong pr,
                         const nmod_t * mod, int force)
{
    ulong b = poly2[l2 - 1];
    slong h = FLINT_MIN(nhi, l1 + l2 - 2);

    if (l1 == l2)
    {
        slong k = l2 - pr, i;

        h = FLINT_MIN(nhi, 2 * k - 1);
        _mulmid_karatsuba(res, poly1, k, poly2, k, 0, h, mod, force);
        for (i = h; i < nhi; i++)
            res[i] = 0;
        for (i = 0; i < pr && k + i < nhi; i++)
        {
            slong t = FLINT_MIN(k, nhi - (k + i));

            _nmod_vec_scalar_addmul_nmod(res + k + i, poly2, t,
                                         poly1[k + i], *mod);
            _nmod_vec_scalar_addmul_nmod(res + k + i, poly1, t,
                                         poly2[k + i], *mod);
        }
        if (nhi > 2 * k)
        {
            if (pr == 1)
                res[2 * k] = nmod_mul(poly1[k], b, *mod);
            else
            {
                ulong t[32];
                slong c = FLINT_MIN(2 * pr - 1, nhi - 2 * k);

                FLINT_ASSERT(2 * pr - 1 <= 32);
                _nmod_poly_mullow_classical(t, poly1 + k, pr,
                                            poly2 + k, pr, c, *mod);
                _nmod_vec_add(res + 2 * k, res + 2 * k, t, c, *mod);
            }
        }
        return;
    }

    _mulmid_karatsuba(res, poly1, l1, poly2, l2 - 1, 0, h, mod, force);
    if (nhi > h)
        res[h] = 0;
    if (nhi > l2 - 1)
        _nmod_vec_scalar_addmul_nmod(res + l2 - 1, poly1,
                             FLINT_MIN(l1, nhi - (l2 - 1)), b, *mod);
    return;
}

static void
_mulmid_karatsuba(nn_ptr res, nn_srcptr poly1, slong len1, nn_srcptr poly2,
                  slong len2, slong nlo, slong nhi, const nmod_t * mod,
                  int force)
{
    TMP_INIT;

    FLINT_ASSERT(len1 >= 1 && len2 >= 1);
    FLINT_ASSERT(0 <= nlo && nlo < nhi && nhi <= len1 + len2 - 1);

    if (nlo == 0)
    {
        /* the full product of the operands truncated to nhi */
        slong l1 = FLINT_MIN(len1, nhi), l2 = FLINT_MIN(len2, nhi), pr;
        ulong * c;
        int run, exact;

        if (l1 < l2)
        {
            FLINT_SWAP(nn_srcptr, poly1, poly2);
            FLINT_SWAP(slong, l1, l2);
        }

        run = _kara_engine(mod->n, l2, l2, 0, force);
        exact = (run == _KARA_RUN_EXACT);

        /* a shorter operand of 16 k + 1 coefficients (32 k + 1 with IFMA)
           takes a whole block more, and subproduct trees and powers make
           these lengths: the product without its last coefficient b, then b
           times the longer operand added; for operands of the same length,
           without the last r coefficients of both, (A' + A'' x^k)
           (B' + B'' x^k), the r coefficients of A'' and B'' by scalar
           addmuls and A'' B'' by the classical code; not for every such
           shape (_kara_peel) */
        if ((exact || run == _KARA_RUN_REDUCED
#if NMOD_POLY_HAVE_IFMA
             || run == _KARA_RUN_IFMA
#endif
#if NMOD_POLY_HAVE_KARATSUBA_FP50
             || run == _KARA_RUN_DOUBLES
#endif
             ) && (pr = _kara_peel(l1, l2, run, mod->n, nhi == l1 + l2 - 1,
                                  poly1 == poly2 && l1 == l2)) != 0)
        {
            _mulmid_karatsuba_peeled(res, poly1, l1, poly2, l2, nhi, pr, mod,
                                     force);
            return;
        }

        if (exact || run == _KARA_RUN_REDUCED)
        {
            /* q in whole blocks of nb, then r; a division only for more
               than one block */
            const nmod_t * red = exact ? NULL : mod;
            slong nb = KARA_PAD16(l2), i;
            slong q = (l1 > nb) ? (l1 / nb) * nb : l1, r = l1 - q;

            TMP_START;
            c = KARA_ALIGN64(TMP_ALLOC((l1 + 2 * KARA_PAD16(l2) + 8)
                                       * sizeof(ulong)));
            if (r > 0 && _split_last_block(r, nb, l2))
            {
                ulong * c2 = KARA_ALIGN64(TMP_ALLOC((l2 + 2 * KARA_PAD16(r)
                                                     + 8) * sizeof(ulong)));
                _mul_raw(c, poly1, q, poly2, l2, red);
                _mul_raw(c2, poly2, l2, poly1 + q, r, red);
                for (i = 0; i < r + l2 - 1; i++)
                    c[q + i] = (i < nb) ? c[q + i] + c2[i] : c2[i];
            }
            else
                _mul_raw(c, poly1, l1, poly2, l2, red);
            if (exact)
                _nmod_vec_reduce(res, c, nhi, *mod);
            else
                _kara_reduce_signed(res, c, nhi, mod);
            TMP_END;
        }
#if NMOD_POLY_HAVE_IFMA
        else if (run == _KARA_RUN_IFMA)
        {
            slong nb = KARA_PAD32(l2);
            slong q = (l1 > nb) ? (l1 / nb) * nb : l1;

            if (l1 > q && _ifk_split_last_block(l1 - q, nb, l2))
                _kara_mul_split(res, poly1, q, l1, poly2, l2, nhi, mod,
                                ifk_mul);
            else
                ifk_mul(res, poly1, l1, poly2, l2, nhi, mod);
        }
#endif
#if NMOD_POLY_HAVE_KARATSUBA_FP50
        else if (run == _KARA_RUN_DOUBLES)
        {
            slong nb = KARA_PAD16(l2);
            slong q = (l1 > nb) ? (l1 / nb) * nb : l1;

            if (l1 > q && _split_last_block(l1 - q, nb, l2))
                _kara_mul_split(res, poly1, q, l1, poly2, l2, nhi, mod,
                                fp50_mul);
            else
                fp50_mul(res, poly1, l1, poly2, l2, nhi, mod);
        }
#endif
        else
            _nmod_poly_mulmid_classical(res, poly1, l1, poly2, l2, 0, nhi, *mod);
    }
    else
    {
        slong m;
        ulong * c;
        int run, exact;

        _nmod_poly_mulmid_trim(&poly1, &len1, &poly2, &len2, &nlo, &nhi);
        m = nhi - nlo;

        run = _kara_engine(mod->n, FLINT_MIN(len2, m), len2, 1, force);
        exact = (run == _KARA_RUN_EXACT);

        if (exact || run == _KARA_RUN_REDUCED)
        {
            TMP_START;
            c = TMP_ALLOC(m * sizeof(ulong));
            _mid_raw(c, poly1, len1, poly2, len2, nlo, m, exact ? NULL : mod);
            if (exact)
                _nmod_vec_reduce(res, c, m, *mod);
            else
                _kara_reduce_signed(res, c, m, mod);
            TMP_END;
        }
#if NMOD_POLY_HAVE_IFMA
        else if (run == _KARA_RUN_IFMA)
            ifk_mulmid(res, poly1, len1, poly2, len2, nlo, m, mod);
#endif
#if NMOD_POLY_HAVE_KARATSUBA_FP50
        else if (run == _KARA_RUN_DOUBLES)
            fp50_mulmid(res, poly1, len1, poly2, len2, nlo, m, mod);
#endif
        else
            _nmod_poly_mulmid_classical(res, poly1, len1, poly2, len2, nlo,
                                        nlo + m, *mod);
    }
}

/* mod by value, as in the dispatchers, which can then jump here with
   their own arguments (tail calls, see impl.h) */
void
_nmod_poly_mulmid_karatsuba(nn_ptr res, nn_srcptr poly1, slong len1,
                       nn_srcptr poly2, slong len2, slong nlo, slong nhi, nmod_t mod)
{
    _mulmid_karatsuba(res, poly1, len1, poly2, len2, nlo, nhi, &mod,
                      _KARA_AUTO);
}

void
_nmod_poly_mulmid_karatsuba_fp50(nn_ptr res, nn_srcptr poly1, slong len1,
                       nn_srcptr poly2, slong len2, slong nlo, slong nhi, nmod_t mod)
{
    _mulmid_karatsuba(res, poly1, len1, poly2, len2, nlo, nhi, &mod,
                      _KARA_FORCE_DOUBLES);
}

void
_nmod_poly_mulmid_karatsuba_reduced(nn_ptr res, nn_srcptr poly1, slong len1,
                       nn_srcptr poly2, slong len2, slong nlo, slong nhi, nmod_t mod)
{
    _mulmid_karatsuba(res, poly1, len1, poly2, len2, nlo, nhi, &mod,
                      _KARA_FORCE_REDUCED);
}

void
_nmod_poly_mulmid_karatsuba_ifma(nn_ptr res, nn_srcptr poly1, slong len1,
                       nn_srcptr poly2, slong len2, slong nlo, slong nhi, nmod_t mod)
{
    _mulmid_karatsuba(res, poly1, len1, poly2, len2, nlo, nhi, &mod,
                      _KARA_FORCE_IFMA);
}

#else

int
_nmod_poly_want_karatsuba(slong len1, slong len2, slong m, int kind, ulong n)
{
    (void) len1;
    (void) len2;
    (void) m;
    (void) kind;
    (void) n;
    return 0;
}

/* without AVX2 (or a 32-bit build): the classical code */
void
_nmod_poly_mulmid_karatsuba(nn_ptr res, nn_srcptr poly1, slong len1,
                       nn_srcptr poly2, slong len2, slong nlo, slong nhi, nmod_t mod)
{
    _nmod_poly_mulmid_classical(res, poly1, len1, poly2, len2, nlo, nhi, mod);
}

void
_nmod_poly_mulmid_karatsuba_fp50(nn_ptr res, nn_srcptr poly1, slong len1,
                       nn_srcptr poly2, slong len2, slong nlo, slong nhi, nmod_t mod)
{
    _nmod_poly_mulmid_classical(res, poly1, len1, poly2, len2, nlo, nhi, mod);
}

void
_nmod_poly_mulmid_karatsuba_reduced(nn_ptr res, nn_srcptr poly1, slong len1,
                       nn_srcptr poly2, slong len2, slong nlo, slong nhi, nmod_t mod)
{
    _nmod_poly_mulmid_classical(res, poly1, len1, poly2, len2, nlo, nhi, mod);
}

void
_nmod_poly_mulmid_karatsuba_ifma(nn_ptr res, nn_srcptr poly1, slong len1,
                       nn_srcptr poly2, slong len2, slong nlo, slong nhi, nmod_t mod)
{
    _nmod_poly_mulmid_classical(res, poly1, len1, poly2, len2, nlo, nhi, mod);
}

#endif
