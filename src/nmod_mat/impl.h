/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_MAT_IMPL_H
#define NMOD_MAT_IMPL_H

#include "flint.h"
#include "flint-mparam.h"  /* FLINT_NMOD_MAT_MUL_FP50_U32_{MIN,MAX}_K */
#include <stdint.h>         /* _nmod_mat_mul_rows_uint32 */
#include "nmod_vec.h"
#include "nmod_mat.h"

/*
    Whether nmod_mat_mul_u52 has a kernel: it needs AVX512-IFMA (with F and
    DQ) at compile time and 64-bit words; otherwise it declines every
    multiplication. Both mul_u52.c and the dispatch in mul.c test this.
*/
#if FLINT_BITS == 64 && defined(__AVX512F__) && defined(__AVX512DQ__) \
        && defined(__AVX512IFMA__) \
        && !defined(FLINT_MACHINE_VECTORS_FORCE_GENERIC) \
        && !defined(FLINT_MACHINE_VECTORS_STRICT_C)
# define NMOD_MAT_HAVE_MUL_U52 1
#else
# define NMOD_MAT_HAVE_MUL_U52 0
#endif

/*
    Whether the double precision primitives of mul_fp_vec.h have a vector
    backend (AVX-512, AVX2 + FMA, AArch64 NEON), on which nmod_mat_mul_fp50
    and the delayed-reduction nmod_mat_nmod_vec_mul rely; mirrors the
    selection in that header.
*/
#if FLINT_BITS == 64 \
        && ((defined(__AVX512F__) && defined(__AVX512DQ__)) \
            || (defined(__AVX2__) && (defined(__FMA__) || defined(_MSC_VER))) \
            || (defined(__ARM_NEON) && defined(__aarch64__)) \
            || defined(_M_ARM64)) \
        && !defined(FLINT_MACHINE_VECTORS_FORCE_GENERIC) \
        && !defined(FLINT_MACHINE_VECTORS_STRICT_C) \
        && !defined(NMOD_MAT_FP_FORCE_GENERIC)
# define NMOD_MAT_HAVE_FPV 1
#else
# define NMOD_MAT_HAVE_FPV 0
#endif

/*
    Whether the vector-matrix products of nmod_vec_mul.c have their
    integer path for moduli up to 2^32 on x86 without IFMA (vpmuludq
    products split at bit 56, as in the dot products of nmod_vec/dot.c).
*/
#if FLINT_BITS == 64 && !NMOD_MAT_HAVE_MUL_U52 \
        && ((defined(__AVX512F__) && defined(__AVX512DQ__)) \
            || defined(__AVX2__)) \
        && !defined(FLINT_MACHINE_VECTORS_FORCE_GENERIC) \
        && !defined(FLINT_MACHINE_VECTORS_STRICT_C)
# define NMOD_MAT_HAVE_VECMAT_U32 1
#else
# define NMOD_MAT_HAVE_VECMAT_U32 0
#endif

/* whether that x86 code has 512-bit vectors (VMU_VL in nmod_vec_mul.c) or
   256-bit ones (AVX2) */
#if NMOD_MAT_HAVE_VECMAT_U32 && defined(__AVX512F__)
# define NMOD_MAT_HAVE_VECMAT_512 1
#else
# define NMOD_MAT_HAVE_VECMAT_512 0
#endif

/*
    Moduli up to 2^32 on x86 without IFMA: whether the rows path takes the
    floating point products of the moduli below 2^50 (fp50, when there is a
    vector FMA) rather than the u32 path, for vectors of length len and B
    with ncols columns: u32 reduces each entry of the result with scalar
    two-word reductions, which dominate for short vectors, whereas fp50
    reduces them in vectors.
*/
#define NMOD_MAT_VECMAT_U32_TO_FP50(len, ncols) \
    (NMOD_MAT_HAVE_FPV \
     && (len) <= (((ncols) >= 16) ? FLINT_MIN((ncols), 32) : 6))

/*
    Whether the vector-matrix products of nmod_vec_mul.c have their u64
    path, for the moduli the paths above leave (on x86 with AVX2 or
    AVX-512: n >= 2^50, n > 2^52 with IFMA, and 2^32 < n < 2^50 without a
    vector FMA): the entries are split into two limbs of at most 32 bits
    whose vpmuludq products are accumulated in several lanes, as in the
    split limbs dot products of nmod_vec/dot_split_limbs.c. Then every
    modulus has a SIMD path.
*/
#if FLINT_BITS == 64 && defined(__AVX2__) \
        && !defined(FLINT_MACHINE_VECTORS_FORCE_GENERIC) \
        && !defined(FLINT_MACHINE_VECTORS_STRICT_C)
# define NMOD_MAT_HAVE_VECMAT_U64 1
#else
# define NMOD_MAT_HAVE_VECMAT_U64 0
#endif

/*
    Whether the products of this directory have their NEON integer paths
    for the moduli up to 2^31 (AArch64): 32 x 32 -> 64-bit products
    accumulated in 64-bit lanes by umlal, folded every few products as in
    the fold path of x86 (see _nmod_vec_dot_folds in nmod_vec.h): the rows path
    (nmod_mat_nmod_vec_mul and the products with few rows),
    nmod_mat_mul_nmod_vec, the few-columns path and the products with few
    rows on uint32 entries.
*/
#if FLINT_BITS == 64 && defined(__ARM_NEON) && defined(__aarch64__) \
        && !defined(FLINT_MACHINE_VECTORS_FORCE_GENERIC) \
        && !defined(FLINT_MACHINE_VECTORS_STRICT_C)
# define NMOD_MAT_HAVE_VECMAT_NEON 1
#else
# define NMOD_MAT_HAVE_VECMAT_NEON 0
#endif

/* whether _nmod_mat_mul_rows_simd has a SIMD path for this modulus (which
   nmod_mat_nmod_vec_mul uses when B is wide enough), rather than one modular
   multiplication per entry; _IS_U64: whether this is the u64 path */
#define _NMOD_MAT_NMOD_VEC_MUL_IS_SIMD_SMALL(n) \
    ((NMOD_MAT_HAVE_MUL_U52 && (n) <= (UWORD(1) << 52)) \
     || (NMOD_MAT_HAVE_VECMAT_U32 && (n) <= (UWORD(1) << 32)) \
     || (NMOD_MAT_HAVE_FPV && (n) < (UWORD(1) << 50)))
#define NMOD_MAT_NMOD_VEC_MUL_IS_SIMD(n) \
    (_NMOD_MAT_NMOD_VEC_MUL_IS_SIMD_SMALL(n) || NMOD_MAT_HAVE_VECMAT_U64)
#define NMOD_MAT_NMOD_VEC_MUL_IS_U64(n) \
    (NMOD_MAT_HAVE_VECMAT_U64 && !_NMOD_MAT_NMOD_VEC_MUL_IS_SIMD_SMALL(n))

/*
    The fewest columns of B for which nmod_mat_mul uses the u64 path of
    _nmod_mat_mul_rows_simd with 2 rows or more (one row goes through
    nmod_mat_nmod_vec_mul and its own rule; see also _nmod_mat_mul_rows_wanted
    in mul.c for 4 and 5 columns): from 6 columns on it was faster
    than nmod_mat_mul_classical for the inner dimensions k = 2..512 and 2 to
    4 rows (Zen 4, Ice Lake SP, Cascade Lake, 51 to 64 bits), and than what
    nmod_mat_mul did with 6 to 15 columns (also nmod_mat_mul_k52 at 51-52
    bits without IFMA) by 1.1-2.4x, except at 64 bits with 4 rows and
    k = 512 (up to 1.3x slower, Ice Lake SP); with 4 columns it won only
    up to k = 32, and it lost with 2.
*/
#define NMOD_MAT_MUL_ROWS_U64_MIN_COLS 6

/*
    Whether the few-columns products of mul_cols.c have a vectorized path
    for this modulus, and the most columns of B for which nmod_mat_mul
    uses them: n <= 2^52 on AVX512-IFMA (u52; u64 when the inner dimension
    is too large for u52), 2^32 < n < 2^50 with a vector backend of
    mul_fp_vec.h otherwise, but n <= 2^31 on NEON (the NEON dot products:
    1.3-1.9 times faster than the classical code from k = 64 at 2 and 3
    columns on Apple M4, whereas the fp50 dot products lost to it, by 1.2
    to 2.1 times at 5 to 8 rows and 50 bits; other moduli go to
    mul_classical: transposed columns + nmod_vec_dot). Above 2^52, the u64
    tier of mul_cols.c is not faster than mul_classical, whose dot products
    are the split-limbs / u64 ones.
*/
#if NMOD_MAT_HAVE_MUL_U52
# define NMOD_MAT_MUL_COLS_IS_SIMD(n) ((n) <= (UWORD(1) << 52))
# define NMOD_MAT_MUL_COLS_MAX 8
#elif FLINT_BITS == 64
# define NMOD_MAT_MUL_COLS_IS_SIMD(n) \
    (NMOD_MAT_HAVE_VECMAT_NEON ? (n) <= (UWORD(1) << 31) \
     : (NMOD_MAT_HAVE_FPV && (n) > (UWORD(1) << 32) && (n) < (UWORD(1) << 50)))
# define NMOD_MAT_MUL_COLS_MAX 4
#else
# define NMOD_MAT_MUL_COLS_IS_SIMD(n) 0
# define NMOD_MAT_MUL_COLS_MAX 4
#endif

/*
    Most rows of A for which nmod_mat_mul uses _nmod_mat_mul_rows_simd (the
    most rows it takes in one call). With IFMA the u52 path reads B once
    for up to 8 rows. On x86 without IFMA the fold path (n <= 2^31) does
    too, and its other paths take the rows in groups of 4 inside a call:
    against groups of 4 in the fold path, one pass of 8 rows was 1.45 to
    1.68 times faster at 6 rows and 1.26 to 1.44 times at 8 on Cascade
    Lake (D x D matrices from D = 3008, 20 and 30 bits), 1.04 to 1.25
    times below; with AVX2 code (one vector per block beyond 4 rows) 1.09
    to 1.36 times at 6 rows on Zen 4, Ice Lake SP and Cascade Lake, but
    1.04 to 1.28 times slower while B is small, where the AVX2 code keeps
    groups of 4 (see _nmod_mat_mul_rows_simd_large).
*/
#if NMOD_MAT_HAVE_MUL_U52 || NMOD_MAT_HAVE_VECMAT_U32
# define NMOD_MAT_MUL_ROWS_MAX 8
#else
# define NMOD_MAT_MUL_ROWS_MAX 4
#endif

/*
    With AVX512-IFMA, the inner dimension from which nmod_mat_mul takes the
    few-columns path for B with 3 columns and 2 to 8 rows of A, for
    2^26 < n <= 2^52 (_nmod_mat_mul_rows_wanted in mul.c): it took 0.60 to
    0.95 of the time of the rows path from k = 16 on Zen 4, but 1.03 to
    1.14 times as long on Ice Lake SP, whence the parameter
    FLINT_NMOD_MAT_MUL_COLS3_MIN_K of flint-mparam.h (0: never).
*/

/*
    The number of entries of B read (len x ncols) from which
    _nmod_mat_mul_rows_simd treats B as large (see nmod_vec_mul.c): B read
    as streams by the u52 path too, software prefetches, and the u64 path
    rather than fp50 for 2^32 < n < 2^50 on x86 without IFMA. These were
    slower while B fits in L3: the u52 streams 0.71-0.94x on Zen 4 (16 MB
    of L3) and 0.82-1.04x on Ice Lake SP (39 MB per socket) at D = 1024
    (B of 8 MB), and faster from D = 1600 (Zen 4) or 2048 to 3008 (Ice
    Lake SP). The default, 2^21 entries (16 MB), suits an L3 of 16 MB;
    flint-mparam.h may set it per machine.
*/
#ifndef FLINT_NMOD_MAT_MUL_ROWS_STREAM_ENTRIES
# define FLINT_NMOD_MAT_MUL_ROWS_STREAM_ENTRIES (WORD(1) << 21)
#endif

/*
    Band limits: beyond NMOD_MAT_MUL_ROWS_MAX rows, nmod_mat_mul cuts A into
    balanced blocks of at most NMOD_MAT_MUL_ROWS_MAX rows and runs each
    through _nmod_mat_mul_rows_simd (one pass over B per block), up to the
    number of rows below; beyond it, the SIMD kernels or the classical code
    take over. The blocks win for moderately many rows because the kernels
    pack all of B and pad A to a whole tile at each call. How the limits
    are applied: _nmod_mat_mul_rows_band_max in mul.c.

    NMOD_MAT_MUL_ROWS_BAND_MAX + suffix, moduli, value:
    _LOW          IFMA, n <= 2^26;           32 with IFMA or 512-bit vectors,
                  x86 fold path, n <= 2^31   10 with 256-bit vectors
    _LOW_LARGE    the same, large B          16 with 256-bit vectors
    (none)        IFMA, 2^26 < n <= 2^52;    16; 6 on NEON (8 if k >= 64
                  NEON fold path             and n <= 32)
    _FP50         no IFMA, 2^32 < n < 2^50   12 with 512-bit vectors, 10 with
                                             256-bit vectors, 8 on NEON
    _FP50_LARGE   the same, large B          no band with 256-bit vectors
    _U64          2^52 < n <= 2^61           64
    _U64_HALVES   above 2^61                 16 (with IFMA only for k <= 128
                                             or large B; without IFMA, 64
                                             there)

    Large B means k n >= FLINT_NMOD_MAT_MUL_ROWS_STREAM_ENTRIES. There is no
    limit for 8 to 23 columns and k > 8n where _nmod_mat_mul_rows_long holds,
    and no band without IFMA for 2^31 < n <= 2^32.

    Measured from 9 to 64 rows, k, n = 64 to 8192, 20 to 63 bits, on Zen 4
    and Ice Lake SP (IFMA), Cascade Lake (AVX-512), Meteor Lake (AVX2) and
    Apple M4: with these limits nmod_mat_mul is within 1.00 to 1.07 times
    the best route on average. With 256-bit vectors the blocks only win up
    to 10 rows while B is small; above 2^61 the classical code wins for
    medium k and n.
*/
#if NMOD_MAT_HAVE_MUL_U52 || NMOD_MAT_HAVE_VECMAT_512
# define NMOD_MAT_MUL_ROWS_BAND_MAX 16
# define NMOD_MAT_MUL_ROWS_BAND_MAX_LOW 32
# define NMOD_MAT_MUL_ROWS_BAND_MAX_LOW_LARGE 32
# define NMOD_MAT_MUL_ROWS_BAND_MAX_FP50 12
# define NMOD_MAT_MUL_ROWS_BAND_MAX_FP50_LARGE 12
#elif NMOD_MAT_HAVE_VECMAT_U32
# define NMOD_MAT_MUL_ROWS_BAND_MAX 16
# define NMOD_MAT_MUL_ROWS_BAND_MAX_LOW 10
# define NMOD_MAT_MUL_ROWS_BAND_MAX_LOW_LARGE 16
# define NMOD_MAT_MUL_ROWS_BAND_MAX_FP50 10
# define NMOD_MAT_MUL_ROWS_BAND_MAX_FP50_LARGE NMOD_MAT_MUL_ROWS_MAX
#elif NMOD_MAT_HAVE_VECMAT_NEON
# define NMOD_MAT_MUL_ROWS_BAND_MAX 6
# define NMOD_MAT_MUL_ROWS_BAND_MAX_LOW 6
# define NMOD_MAT_MUL_ROWS_BAND_MAX_LOW_LARGE 6
# define NMOD_MAT_MUL_ROWS_BAND_MAX_FP50 8
# define NMOD_MAT_MUL_ROWS_BAND_MAX_FP50_LARGE 8
#else
# define NMOD_MAT_MUL_ROWS_BAND_MAX NMOD_MAT_MUL_ROWS_MAX
# define NMOD_MAT_MUL_ROWS_BAND_MAX_LOW NMOD_MAT_MUL_ROWS_MAX
# define NMOD_MAT_MUL_ROWS_BAND_MAX_LOW_LARGE NMOD_MAT_MUL_ROWS_MAX
# define NMOD_MAT_MUL_ROWS_BAND_MAX_FP50 NMOD_MAT_MUL_ROWS_MAX
# define NMOD_MAT_MUL_ROWS_BAND_MAX_FP50_LARGE NMOD_MAT_MUL_ROWS_MAX
#endif
#define NMOD_MAT_MUL_ROWS_BAND_MAX_U64 64
#define NMOD_MAT_MUL_ROWS_BAND_MAX_U64_HALVES 16

/* whether nmod_mat_mul has SIMD kernels for this modulus (mul_u32 below
   2^32 on any 64-bit target, mul_u52 with IFMA, mul_fp50 or mul_k52 with
   a vector FMA, up to 2^52), which use several threads */
#if FLINT_BITS == 64
# define NMOD_MAT_MUL_HAVE_SIMD_KERNEL(n) \
    ((n) <= (UWORD(1) << 32) \
     || ((n) <= (UWORD(1) << 52) && (NMOD_MAT_HAVE_MUL_U52 || NMOD_MAT_HAVE_FPV)))
#else
# define NMOD_MAT_MUL_HAVE_SIMD_KERNEL(n) 0
#endif

/* whether, for this modulus, nmod_mat_mul prefers the SIMD kernels to
   _nmod_mat_mul_rows_simd for the shapes both can take: moduli below 2^32
   when the rows engine only has its floating point tier for them (no
   IFMA, no x86 integer tier; on NEON above 2^31, where it has no fold
   tier), where nmod_mat_mul_u32 is faster (no such kernel on 32-bit
   targets) */
#if FLINT_BITS != 64 || NMOD_MAT_HAVE_MUL_U52 || NMOD_MAT_HAVE_VECMAT_U32
# define NMOD_MAT_MUL_ROWS_PREFER_KERNEL(n) 0
#elif NMOD_MAT_HAVE_VECMAT_NEON
# define NMOD_MAT_MUL_ROWS_PREFER_KERNEL(n) \
    ((n) > (UWORD(1) << 31) && (n) <= (UWORD(1) << 32))
#else
# define NMOD_MAT_MUL_ROWS_PREFER_KERNEL(n) ((n) <= (UWORD(1) << 32))
#endif

/*
    Inner dimensions k for which nmod_mat_mul prefers nmod_mat_mul_fp50 to
    nmod_mat_mul_u32 for moduli up to 2^32 (flint-mparam.h parameters
    FLINT_NMOD_MAT_MUL_FP50_U32_MIN_K / _MAX_K, empty range if MIN > MAX):
    with so few products per entry the per-entry work of u32 dominates (it
    costs the same at 20 and 31 bits). 1000 x k x 1000, fp50 / u32 at
    k = 1, 2, 3: 0.5-0.9 on the AVX2 machines measured (Broadwell to Arrow
    Lake); with AVX-512 0.61-0.94 on Zen 4, 0.77-0.82 on Cascade Lake, 0.84,
    0.79, 0.88 on Ice Lake (Xeon), but 1.07, 0.73, 0.84 on Emerald Rapids
    and 0.77, 1.09, 1.39 on Tiger Lake (a single 512-bit FMA unit); 0.82,
    1.06, 1.27 on Apple M4. Typical values: k = 1..3 on AVX2, k = 1 with
    AVX-512 or NEON. Not used without vector code (no NMOD_MAT_HAVE_FPV).
*/

/* the parameters of nmod_mat_mul, which every flint-mparam.h must define */
#if !defined(FLINT_NMOD_MAT_MUL_SIMD_MIN_DIM) \
    || !defined(FLINT_NMOD_MAT_MUL_BLAS_1PASS_CUTOFF) \
    || !defined(FLINT_NMOD_MAT_MUL_BLAS_1PASS_CUTOFF_MT) \
    || !defined(FLINT_NMOD_MAT_MUL_SIMD_STRASSEN_CUTOFF) \
    || !defined(FLINT_NMOD_MAT_MUL_U52_MIN_BITS) \
    || !defined(FLINT_NMOD_MAT_MUL_U52_LO_MAX_BITS) \
    || !defined(FLINT_NMOD_MAT_MUL_U52_MIN_K) \
    || !defined(FLINT_NMOD_MAT_MUL_K52_MIN_BITS) \
    || !defined(FLINT_NMOD_MAT_MUL_K52_BLAS_CUTOFF) \
    || !defined(FLINT_NMOD_MAT_MUL_FP50_MAX_BITS) \
    || !defined(FLINT_NMOD_MAT_MUL_FP50_U32_MIN_K) \
    || !defined(FLINT_NMOD_MAT_MUL_FP50_U32_MAX_K) \
    || !defined(FLINT_NMOD_MAT_MUL_COLS3_MIN_K) \
    || !defined(FLINT_NMOD_MAT_MUL_TILES_STRASSEN_CUTOFF) \
    || !defined(FLINT_NMOD_MAT_MUL_TILES_U32_MAX_BITS) \
    || !defined(FLINT_NMOD_MAT_MUL_TILES_COPY_MIN_ENTRIES) \
    || !defined(FLINT_NMOD_MAT_MUL_THREADS_MIN_PRODUCTS)
# error "flint-mparam.h must define all FLINT_NMOD_MAT_MUL_* parameters (see src/mpn_extras/generic/flint-mparam.h)"
#endif

#include "nmod_types.h"
#include "nmod.h"

#include "nmod_vec.h"   /* _nmod_vec_dot_folds, _nmod_vec_dot_fold_reduce */

#if NMOD_MAT_HAVE_VECMAT_NEON
#include <arm_neon.h>

/* four entries below 2^32 of a ulong array, as 32-bit lanes */
FLINT_FORCE_INLINE uint32x4_t
_nmod_mat_neon_load4(const ulong * p)
{
    return vuzp1q_u32(vreinterpretq_u32_u64(vld1q_u64((const uint64_t *) p)),
                      vreinterpretq_u32_u64(vld1q_u64((const uint64_t *) p + 2)));
}

/* the first w of them (0 <= w < 4), the other lanes zero */
FLINT_FORCE_INLINE uint32x4_t
_nmod_mat_neon_load4_part(const ulong * p, slong w)
{
    uint32_t t[4] = {0, 0, 0, 0};
    slong k;

    for (k = 0; k < w; k++)
        t[k] = (uint32_t) p[k];
    return vld1q_u32(t);
}

/* x[0] += the products of lanes 0, 1 of b and a, x[1] += those of lanes
   2, 3 (umlal, umlal2) */
FLINT_FORCE_INLINE void
_nmod_mat_neon_mac(uint64x2_t * x, uint32x4_t b, uint32x4_t a)
{
    x[0] = vmlal_u32(x[0], vget_low_u32(b), vget_low_u32(a));
    x[1] = vmlal_high_u32(x[1], b, a);
}

/*
    c[j] = sum_{i < len} x[i] y[j][i] mod n for 1 <= R <= 4 vectors y[j]
    sharing the loads of x, for n <= 2^31 (entries reduced), F =
    _nmod_vec_dot_folds(n), len < 2^34 (mul_nmod_vec.c): the matrix-vector
    products and the few-columns path on NEON.
*/
void _nmod_mat_neon_dots(ulong * c, const ulong * x, const ulong * const * y,
                         slong R, slong len, nmod_t mod, slong F);

/* the fold of a lane (see _nmod_vec_dot_folds): returns x >> 32 and cuts x
   to its low 32 bits */
FLINT_FORCE_INLINE uint64x2_t
_nmod_mat_neon_fold(uint64x2_t * x)
{
    const uint64x2_t h = vshrq_n_u64(*x, 32);

    *x = vandq_u64(*x, vdupq_n_u64(UWORD(0xFFFFFFFF)));
    return h;
}
#endif


/*
    nmod_mat_mul_strassen, except that the products of the recursion whose
    dimensions are all at least cutoff (if cutoff > 0) use Strassen again
    instead of going back to nmod_mat_mul. This is for the tests, which use
    small cutoffs to exercise several levels and all parities of the
    dimensions.
*/
void _nmod_mat_mul_strassen_cutoff(nmod_mat_t C, const nmod_mat_t A,
                                   const nmod_mat_t B, slong cutoff);

/*
    c[s] = a[s] * B for 1 <= r <= NMOD_MAT_MUL_ROWS_MAX vectors a[s] of
    length len (1 <= len <= B->r), the rows of B being read once for all
    of them, with the delayed reductions of nmod_mat_nmod_vec_mul (which
    uses the case r = 1 when B is wide enough for it, see
    vecmat_use_rows_simd in nmod_vec_mul.c). Returns 0 without doing
    anything when the modulus has
    no SIMD path (NMOD_MAT_NMOD_VEC_MUL_IS_SIMD). The c[s] must not overlap
    the a[s] nor B.
*/
int _nmod_mat_mul_rows_simd(ulong * const * c, const ulong * const * a,
                            slong r, slong len, const nmod_mat_t B);

/*
    _nmod_mat_mul_rows_simd with the choice between the paths for large B
    (large = 1) and the others (large = 0) made by the caller rather than
    by FLINT_NMOD_MAT_MUL_ROWS_STREAM_ENTRIES: for the tests, which check
    both on small matrices.
*/
int _nmod_mat_mul_rows_simd_large(ulong * const * c, const ulong * const * a,
                                  slong r, slong len, const nmod_mat_t B,
                                  int large);

/*
    c[s] = a[s] * B for r >= 1 vectors a[s] of length len >= 1, with uint32
    entries (behind _nmod_mat_mul_rows_u32, which takes rows of A and C by
    pointer and stride and leaves large at -1; the tests pass large to
    reach both paths): B has len rows of ncols >= 1 entries,
    stride entries apart, and the c[s] have ncols entries, which must not
    overlap the a[s] nor B. For n <= 2^31 on x86 with AVX2 and on AArch64
    with NEON (see nmod_vec_mul.c); returns 0 without doing anything
    otherwise. large: 1 or 0 for the paths for large B or not, -1 to choose
    from the size of B (twice FLINT_NMOD_MAT_MUL_ROWS_STREAM_ENTRIES
    entries); NEON has no separate path for large B.
*/
int _nmod_mat_mul_rows_uint32(uint32_t * const * c, const uint32_t * const * a,
                              slong r, slong len, const uint32_t * B,
                              slong stride, slong ncols, nmod_t mod,
                              int large);

/*
    C = A * B for B with 1 <= B->c <= NMOD_MAT_MUL_COLS_MAX columns and
    A->c >= 1, each row of A multiplied with all the columns of B at once
    (mul_cols.c). Returns 0 without doing anything when the modulus has no
    SIMD path (NMOD_MAT_MUL_COLS_IS_SIMD). C must not alias A or B.
*/
int _nmod_mat_mul_cols_simd(nmod_mat_t C, const nmod_mat_t A,
                            const nmod_mat_t B);

/*
    C = A * B for tiny matrices, all dimensions at most 8 (mul.c): each
    entry is a dot product accumulated in one, two or three words and
    reduced once. nmod_mat_mul uses it when all dimensions are at most
    NMOD_MAT_MUL_TINY_MAX. C may alias A or B.
*/
#define NMOD_MAT_MUL_TINY_MAX 3
void _nmod_mat_mul_tiny(nmod_mat_t C, const nmod_mat_t A, const nmod_mat_t B);

/*
    PLE decomposition (ple*.c). The internal functions take
    Q = pivots_nonpivots (not NULL) and a bound max_nonpivots on the number
    of columns without pivot met while some rows are not yet pivot rows:
    if it is nonnegative and exceeded, they stop and return -1, leaving P,
    Q and A undefined. A negative bound means no limit. _nmod_mat_ple
    chooses the algorithm.
*/
slong _nmod_mat_ple(slong * P, slong * Q, nmod_mat_t A, slong max_nonpivots);
slong _nmod_mat_ple_classical(slong * P, slong * Q, nmod_mat_t A,
                              slong max_nonpivots);
slong _nmod_mat_ple_classical_delayed(slong * P, slong * Q, nmod_mat_t A,
                                      slong max_nonpivots);
slong _nmod_mat_ple_crout(slong * P, slong * Q, nmod_mat_t A,
                          slong max_nonpivots);
slong _nmod_mat_ple_recursive(slong * P, slong * Q, nmod_mat_t A,
                              slong max_nonpivots);

/* the recursion of _nmod_mat_ple_recursive, whose subproblems with
   min(m, n) >= cutoff recurse again and the others use the delayed
   algorithm; with cutoff <= 0, the subproblems use _nmod_mat_ple (this
   is _nmod_mat_ple_recursive). Small cutoffs are for the tests. */
slong _nmod_mat_ple_recursive_cutoff(slong * P, slong * Q, nmod_mat_t A,
                                     slong max_nonpivots, slong cutoff);

/* upward rotation: moves P[r] to position k and P[k..r-1] down to
   P[k+1..r] (k <= r) */
static inline void
_nmod_mat_ple_rotate(slong * P, slong k, slong r)
{
    slong i, t = P[r];

    for (i = r; i > k; i--)
        P[i] = P[i - 1];
    P[k] = t;
}

/*
    End of the base cases that swap rows (delayed, Crout). These store
    the pivot row k in row k of A, and the other rows in the rows rank, ...,
    m - 1 of A in any order, orig[i] being the index in the input of the
    row stored in row i of A. The pivot of a column is the row with a
    nonzero entry of smallest index in the input among the rows that are
    not pivot rows yet, which is the first one in the logical order of
    ple_classical.c (these rows are in increasing order there), and P[k] =
    orig[k] for k < rank. This function sets P[rank..m) to the indices of
    the other rows in increasing order, puts these rows in this order (orig
    is destroyed), and appends the columns without pivot to Q in
    increasing order.
*/
void _nmod_mat_ple_rows_finish(slong * P, slong * Q, nmod_mat_t A,
                               slong * orig, slong rank);

/* new row i of A = old row perm[i], in place (fixed rows not touched) */
void _nmod_mat_ple_permute_rows(nmod_mat_t A, const slong * perm);

/* end of the base cases: rows put in the order of P, columns without
   pivot appended to Q in increasing order */
void _nmod_mat_ple_finish(slong * P, slong * Q, nmod_mat_t A, slong rank);

/* the public interface of an algorithm: flags, NULL pivots_nonpivots */
slong _nmod_mat_ple_wrap(slong * P, slong * pivots_nonpivots, nmod_mat_t A,
        int flags, slong (* ple)(slong *, slong *, nmod_mat_t, slong));

/*
    Products by register tiles reading B in place (mul_tiles.c), with one of
    several ways to accumulate the products, chosen by _nmod_mat_mul_tiles_kind
    for k rows of B and the modulus n (0: none).

    _nmod_mat_mul_tiles computes D = C + A B, or C - A B (neg), or +-A B (C
    NULL), for the m x k matrix A; D may be C but may not overlap A or B. With
    copy, B is read from copies of blocks of columns: this pays for the
    larger k (rows of B in conflict in the caches). Returns 0, with nothing
    done, if k < 1 or if kind is not available or not suitable for n.
*/
#define NMOD_MAT_HAVE_TILES (FLINT_BITS == 64 && NMOD_MAT_HAVE_FPV \
    && (NMOD_MAT_HAVE_VECMAT_U64 || NMOD_MAT_HAVE_VECMAT_NEON))

/*
    With AVX512-IFMA, most bits of n for which the products are accumulated in
    one word (U32) rather than by halves of 52 bits (U52) from k = 5. Both
    take two operations per product; on Zen 4, U52 was 1.1 to 1.3 times slower
    at 27 to 30 bits, whereas Ice Lake SP preferred it (0: never U32). This is
    FLINT_NMOD_MAT_MUL_TILES_U32_MAX_BITS, in flint-mparam.h.

    FLINT_NMOD_MAT_MUL_TILES_COPY_MIN_ENTRIES, in flint-mparam.h, is the number
    of entries of B from which the tiles read copies of blocks of its columns
    rather than B in place, for k >= 16 and 12 to 31 rows; an eighth of it from
    32 rows, and 2 or 4 times it for 6 to 11 rows. There, copies take 0.35 to
    1.05 of the time on Intel processors (0.55 to 0.8 from 32 rows for moduli
    up to 26 bits on Ice Lake SP), but they never paid on Zen 4 and Apple M4
    (0: never).
*/

#define NMOD_MAT_TILES_U32 1
#define NMOD_MAT_TILES_LO26 2
#define NMOD_MAT_TILES_U52 3
#define NMOD_MAT_TILES_FP 4
#define NMOD_MAT_TILES_D2 5
#define NMOD_MAT_TILES_I64 6
#define NMOD_MAT_TILES_D3 7
#define NMOD_MAT_TILES_S32 8        /* triangular solves only */
#define NMOD_MAT_TILES_F2 9         /* triangular solves only */

int _nmod_mat_mul_tiles_kind(slong k, ulong n);
int _nmod_mat_mul_tiles(ulong * D, slong dstride, const ulong * C,
        slong cstride, const ulong * A, slong astride, slong m, slong k,
        const nmod_mat_t B, int neg, int kind, int copy);

/* whether the single-threaded products of an m x k by a k x n matrix, added to
   a matrix if acc is nonzero, should use the tiles: 0 no, 1 with B in place,
   2 with copies */
int _nmod_mat_mul_tiles_route(slong m, slong k, slong n, ulong modn, int acc);

/*
    Whether nmod_mat_mul, with one thread, uses Strassen for the product of an
    m x k by a k x n matrix modulo modn > 255, on top of the products that it
    would use otherwise. This compares min_dim = min(m, k, n) with a parameter
    of flint-mparam.h (0 to 4: never, since nmod_mat_mul_strassen sends
    dimensions up to 4 back to nmod_mat_mul):

    - FLINT_NMOD_MAT_MUL_SIMD_STRASSEN_CUTOFF up to 2^32, and from 2^50 to
      2^52 without IFMA, where large products use the packed kernels;
    - FLINT_NMOD_MAT_MUL_TILES_STRASSEN_CUTOFF for the other moduli, where
      they use the tiles. The tiles have no packing and are fast on small
      blocks, and a product costs more than for small moduli, whereas an
      addition does not: this cutoff is the smaller one.

    Returns 0 for the moduli above 2^32 without tiles: nmod_mat_mul then has
    its own limits.

    Fitted on timings with 0 to 4 levels of Strassen, for 19 square shapes of
    dimension 128 to 3000 and 39 rectangular ones with a least dimension of
    150 to 900, at 14 to 64 bits, on Zen 4 and Ice Lake SP (IFMA and AVX2
    code), Meteor Lake, Cascade Lake and Apple M4. The least dimension is
    enough for the rule: the number of levels it gives takes on average 1.00
    to 1.05 of the time of the best one, for each processor and size of
    modulus. Below 128, one level never gained more than 5%.
*/
static inline int
_nmod_mat_mul_want_strassen(slong min_dim, slong k, ulong modn)
{
#if FLINT_BITS == 64
    const int packed = modn < (UWORD(1) << 32)
        || (NMOD_MAT_HAVE_TILES && !NMOD_MAT_HAVE_MUL_U52
            && modn >= (UWORD(1) << 50) && modn <= (UWORD(1) << 52));
    const slong cutoff = packed ? FLINT_NMOD_MAT_MUL_SIMD_STRASSEN_CUTOFF
                                : FLINT_NMOD_MAT_MUL_TILES_STRASSEN_CUTOFF;

    return cutoff > 4 && min_dim >= cutoff
        && (packed || _nmod_mat_mul_tiles_kind(k, modn) != 0);
#else
    (void) min_dim; (void) k; (void) modn;
    return 0;
#endif
}

/*
    The number of threads for the choice of a route for the product of an
    m x k by a k x n matrix: 1 (the routes for one thread, in particular the
    tiles) rather than flint_get_num_threads() when the threaded routes do not
    pay, that is

    - for m k n < FLINT_NMOD_MAT_MUL_THREADS_MIN_PRODUCTS (flint-mparam.h),
      and an eighth of it above 2^52, where a product costs more. With 2 to
      8 threads, products of dimension 20 to 60 took 1.3 to 1.9 times as
      long as with one on average at 20 to 50 bits, depending on the
      processor. On timings of 59 shapes (dimensions from 6 to 3000) at 20 to
      63 bits, the time over the best of one thread and several was 1.2 to
      1.8 on average (up to 17) with the threaded routes only, and is 1.01 to
      1.06 (up to 2.8) with the limit 2^20 and the condition below, on Zen 4,
      Meteor Lake, Cascade Lake and Apple M4; on an Ice Lake SP with two
      sockets, 2.3 becomes 1.05 with 2^23;
    - above 2^52 (no SIMD kernel) with a dimension below
      NMOD_MAT_MUL_TRANSPOSE_CUTOFF, where nmod_mat_mul_classical_threaded
      uses a single thread: up to 7.6 times as long as the tiles.
*/
static inline slong
_nmod_mat_mul_num_threads(slong m, slong k, slong n, ulong modn)
{
    slong num_threads = flint_get_num_threads();

#if NMOD_MAT_HAVE_TILES
    const int large = modn > (UWORD(1) << 52);

    if (num_threads > 1
            && ((large ? 8.0 : 1.0) * (double) m * (double) k * (double) n
                    < (double) FLINT_NMOD_MAT_MUL_THREADS_MIN_PRODUCTS
                || (large && FLINT_MIN(FLINT_MIN(m, k), n)
                                 < NMOD_MAT_MUL_TRANSPOSE_CUTOFF)))
        num_threads = 1;
#else
    (void) m; (void) k; (void) n; (void) modn;
#endif

    return num_threads;
}

/*
    Whether nmod_mat_addmul and nmod_mat_submul (single-threaded, below
    the Strassen cutoff) should compute A * B with nmod_mat_mul and add
    it, rather than with the fused classical _nmod_mat_mul_classical_op:
    when nmod_mat_mul has a faster kernel than the classical code for the
    modulus (mul_u8; with 64-bit words mul_u32, mul_u52,
    mul_fp50, mul_k52 and the row and column engines), except for tiny
    products and for B with fewer than 4 columns, where the temporary
    matrix and the extra pass cost as much as they save. Above 2^52 on x86,
    this concerns what is left by the tiles, which add C themselves: with
    AVX2 code, nmod_mat_mul loses for k < 32, and for 9 columns above 2^61
    (1.15 to 1.23 times as long on Ice Lake SP and Meteor Lake). Also when
    nmod_mat_mul uses Strassen: the crossover is the same as without the
    sum, even against the tiles, which add C with no temporary matrix.
*/
static inline int
_nmod_mat_addmul_want_mul(slong m, slong k, slong n, nmod_t mod)
{
    if (n < 4 || m * k * FLINT_MIN(n, 128) < 128)
        return 0;

    if (mod.n > 255
            && _nmod_mat_mul_want_strassen(FLINT_MIN(FLINT_MIN(m, k), n), k, mod.n))
        return 1;

    /* nmod_mat_mul_u8, which does not pay for its conversions below
       dimension 16 */
    if (mod.n <= 255 && FLINT_MIN(m, k) >= 8 && n >= 8)
        return FLINT_MIN(m, k) >= 16 && n >= 16;

#if FLINT_BITS == 64
    if (mod.n <= (UWORD(1) << 32))
        return 1;

    if (mod.n <= (UWORD(1) << 52) && (NMOD_MAT_HAVE_MUL_U52 || NMOD_MAT_HAVE_FPV))
        return 1;

    if (NMOD_MAT_HAVE_VECMAT_U64)
        return n >= 8 && (NMOD_MAT_HAVE_VECMAT_512 || (k >= 32 && n != 9));
#endif

    return 0;
}

/*
    D = C + A B (add = 1) or C - A B (add = 0) for a column A and a row B:
    each row of D is a scalar multiple of B added to the row of C, with no
    temporary matrix and no accumulation (see the outer products in
    nmod_mat_mul). Returns 0, with nothing done, for the other shapes, where
    several threads are used, or if D is A or B.
*/
static inline int
_nmod_mat_addmul_outer(nmod_mat_t D, const nmod_mat_t C, const nmod_mat_t A,
                       const nmod_mat_t B, int add)
{
    slong i;

    if (A->c != 1 || B->c < 2 || D == A || D == B
            || _nmod_mat_mul_num_threads(A->r, 1, B->c, D->mod.n) != 1)
        return 0;

    for (i = 0; i < A->r; i++)
    {
        const ulong a = nmod_mat_entry(A, i, 0);

        if (D != C)
            _nmod_vec_set(nmod_mat_entry_ptr(D, i, 0),
                          nmod_mat_entry_ptr(C, i, 0), B->c);
        _nmod_vec_scalar_addmul_nmod(nmod_mat_entry_ptr(D, i, 0),
                                     nmod_mat_entry_ptr(B, 0, 0), B->c,
                                     add ? a : nmod_neg(a, D->mod), D->mod);
    }

    return 1;
}

/*
    D = C + A B (add = 1) or C - A B (add = 0) by tiles, with no temporary
    matrix, for the shapes where nmod_mat_mul uses them without Strassen.
    Returns 0, with nothing done, for the other ones, where several threads
    are used, or if D is A or B.
*/
static inline int
_nmod_mat_addmul_tiles(nmod_mat_t D, const nmod_mat_t C, const nmod_mat_t A,
                       const nmod_mat_t B, int add)
{
    const slong m = A->r, k = A->c, n = B->c;
    int route;

    /* up to 255: nmod_mat_mul_u8 */
    if (C->mod.n <= 255 || D == A || D == B
            || _nmod_mat_mul_num_threads(m, k, n, C->mod.n) != 1
            || _nmod_mat_mul_want_strassen(FLINT_MIN(FLINT_MIN(m, k), n), k,
                                           C->mod.n))
        return 0;

    route = _nmod_mat_mul_tiles_route(m, k, n, C->mod.n, 1);

    return route != 0
        && _nmod_mat_mul_tiles(D->entries, D->stride, C->entries, C->stride,
                               A->entries, A->stride, m, k, B, !add,
                               _nmod_mat_mul_tiles_kind(k, C->mod.n),
                               route == 2);
}

/*
    Triangular solves by substitution with delayed reductions
    (solve_tri_delayed.c), for an r x r triangular T (lower or upper) and B
    with k columns (T X = B, right = 0) or k rows (X T = B, right = 1).
    X may alias B; the diagonal of T is not read if unit is nonzero.

    _nmod_mat_solve_tri_rows_delayed computes X (or X^T, B being transposed
    by blocks) by rows, each as a combination of the previous ones: vectors
    of length k. _nmod_mat_solve_tri_right_axpy_delayed solves X T = B row
    by row, adding x[j] times the row j of T to the remaining entries:
    vectors of length at most r - 1.

    The choices between these kernels, the dot products, the recursive solves
    and the tiles are below (_nmod_mat_solve_tri_route, then
    _nmod_mat_solve_tri_param).
*/
void _nmod_mat_solve_tri_rows_delayed(nmod_mat_t X, const nmod_mat_t T,
        const nmod_mat_t B, int unit, int upper, int right);
void _nmod_mat_solve_tri_right_axpy_delayed(nmod_mat_t X, const nmod_mat_t T,
        const nmod_mat_t B, int unit, int upper);

/*
    The same solves by register tiles with vectorised reductions
    (solve_tri_tiles.c), T being r x r with r at most
    NMOD_MAT_SOLVE_TRI_TILES_MAX_DIM. With copy (always for right = 1), the
    blocks of columns of X are solved in a contiguous buffer rather than in
    place (see NMOD_MAT_SOLVE_TRI_TILES_COPY below). Returns 0, with nothing done, if r is
    larger or if n has no kind of arithmetic (n = 1, some multiples of 2^32 or
    2^52, no vector code). The bounds on the sums need a dimension of at most
    256.

    _nmod_mat_solve_tri_tiles_route tells, for k right-hand sides, whether to
    use this (TILES), to use it on the blocks of a recursive solve (RECURSIVE),
    or to follow _nmod_mat_solve_tri_param below (OTHER).
*/
#define NMOD_MAT_SOLVE_TRI_TILES_MAX_DIM 256
#define NMOD_MAT_SOLVE_TRI_TILES_COPY_MIN_DIM 96
/* the choice of copy for left solves of dimension r, for X with this stride:
   from r = 96, and already from r = 32 for strides that are multiples of 4096
   bytes, where the rows of X share few sets of the level 1 cache. The latter
   made solves 1.1 to 1.4 times faster on Intel processors; copying may cost 2
   to 4% on Zen 4 and Apple M4 */
#define NMOD_MAT_SOLVE_TRI_TILES_COPY(r, stride) \
    ((r) >= NMOD_MAT_SOLVE_TRI_TILES_COPY_MIN_DIM \
     || ((r) >= 32 && (stride) % 512 == 0))

int _nmod_mat_solve_tri_tiles(nmod_mat_t X, const nmod_mat_t T,
        const nmod_mat_t B, int unit, int upper, int right, int copy);

#define NMOD_MAT_SOLVE_TRI_OTHER 0
#define NMOD_MAT_SOLVE_TRI_TILES 1
#define NMOD_MAT_SOLVE_TRI_RECURSIVE 2

int _nmod_mat_solve_tri_tiles_route(slong r, slong k, ulong n, int unit,
        int right);

FLINT_FORCE_INLINE int
_nmod_mat_solve_tri_route(slong r, slong k, ulong n, int unit, int right)
{
    /* no call for the smallest solves */
    if (!NMOD_MAT_HAVE_TILES || r < 3 || k < 4)
        return NMOD_MAT_SOLVE_TRI_OTHER;

    return _nmod_mat_solve_tri_tiles_route(r, k, n, unit, right);
}

/*
    Choices of the triangular solves, for a triangular matrix of dimension r
    and k columns (left) or rows (right) of B, by class of machine (AVX-512
    IFMA, AArch64 NEON, other) and range of the modulus n: n <= 3 * 2^29,
    n <= 2^31, n < 2^32, n <= 2^52, above (accumulations of the delayed
    kernels, dot products and matrix products differ between them), and
    n = 2 (last entry: recursion behaves differently there).
    - left classical: by rows of X if k >= max(lk, r / lc), otherwise one dot
      product per entry;
    - right classical: by rows of X^T if k >= max(rk, r / rc), otherwise axpy
      if r <= ar or k <= ak, otherwise dot products;
    - top level (nmod_mat_solve_tril etc.), when the tiles are not wanted
      (_nmod_mat_solve_tri_route): recursive if r >= LAr and
      k >= LAk, or if r >= Lr, k >= Lk and r k >= Lp (left); r >= RAr and
      k >= RAk, or r >= Rr, k >= Rk and r k >= Rp (right); otherwise
      classical.
    Fitted on uniformly random inputs (Zen 4 and Ice Lake for IFMA, Apple
    M4 for NEON, Cascade Lake for the others); the recursion from timings
    of the classical solve and of one level of recursion (r = 16..1024,
    k = 4..1024), then checked against the previous choice with the whole
    recursion, keeping the previous values where they did better.
*/
typedef struct
{
    short lk, lc, rk, rc, ar, ak, LAr, LAk, Lr, Lk, Lp, RAr, RAk, Rr, Rk, Rp;
}
_nmod_mat_solve_tri_param_struct;

#define _TRI_NEVER 32767

#if NMOD_MAT_HAVE_MUL_U52
# define _NMOD_MAT_SOLVE_TRI_PARAMS \
    {{3, 6, 6, 4, 256, 32, 48, 48, 48, 12, 512, 64, 64, 64, 1, 2048}, \
     {3, 4, 6, 2, 128, 8, 64, 64, 24, 12, 0, 64, 64, 32, 1, 96}, \
     {3, 2, 6, 2, 64, 4, 64, 64, 8, 12, 128, 64, 64, 24, 1, 64}, \
     {3, 3, 4, 2, 64, 4, 64, 64, 8, 8, 128, 64, 64, 24, 1, 64}, \
     {3, 3, 4, 2, 64, 4, 64, 64, 768, 24, 0, 128, 128, 512, 1, 0}, \
     {3, 6, 6, 4, 256, 32, 64, 64, 48, 12, 0, 64, 64, 64, 24, 0}}
#elif (defined(__ARM_NEON) && defined(__aarch64__)) || defined(_M_ARM64)
# define _NMOD_MAT_SOLVE_TRI_PARAMS \
    {{2, 12, 4, 2, 16, 63, 64, 64, 32, 8, 512, 64, 64, 48, 16, 0}, \
     {2, 12, 4, 2, 16, 63, 64, 64, 16, 8, 0, 32, 32, 32, 8, 512}, \
     {2, 8, 4, 4, 16, 63, 64, 64, 24, 8, 0, 32, 32, 32, 8, 256}, \
     {3, 8, 4, 4, 256, 16, 64, 64, 384, 8, 0, 64, 64, 256, 12, 0}, \
     {3, 12, 4, 8, 256, 16, 256, 256, 512, 24, 0, _TRI_NEVER, _TRI_NEVER, 384, 12, 8192}, \
     {2, 12, 4, 2, 16, 63, 64, 64, 32, 8, 512, 64, 64, 48, 16, 0}}
#else
# define _NMOD_MAT_SOLVE_TRI_PARAMS \
    {{4, 4, 6, 4, 128, 16, 48, 48, 48, 4, 4096, 64, 24, 512, 1, 0}, \
     {6, 4, 6, 2, 64, 4, 64, 64, 24, 24, 1024, 32, 32, 32, 1, 512}, \
     {4, 2, 4, 1, 32, 4, 48, 32, 512, 1, 1024, 64, 32, 256, 2, 0}, \
     {3, 3, 4, 2, 256, 8, 32, 32, 32, 8, 256, 32, 32, 32, 1, 256}, \
     {3, 3, 4, 2, 64, 8, 64, 64, _TRI_NEVER, _TRI_NEVER, 0, 256, 256, 512, 8, 0}, \
     {4, 4, 6, 4, 128, 16, 64, 64, 384, 2, 1024, 64, 64, 64, 24, 0}}
#endif

FLINT_FORCE_INLINE const _nmod_mat_solve_tri_param_struct *
_nmod_mat_solve_tri_param(ulong n)
{
    static const _nmod_mat_solve_tri_param_struct tab[6] =
        _NMOD_MAT_SOLVE_TRI_PARAMS;
#if FLINT_BITS == 64
    return tab + ((n == 2) ? 5 : (n <= (UWORD(3) << 29)) ? 0 : (n <= (UWORD(1) << 31)) ? 1
                  : (n < (UWORD(1) << 32)) ? 2 : (n <= (UWORD(1) << 52)) ? 3 : 4);
#else
    return tab + ((n == 2) ? 5 : (n <= (UWORD(3) << 13)) ? 0 : (n <= (UWORD(1) << 15)) ? 1 : 2);
#endif
}

#define NMOD_MAT_SOLVE_TRI_LEFT_ROWS(r, k, n) \
    ((k) >= FLINT_MAX(_nmod_mat_solve_tri_param(n)->lk, \
                      (r) / _nmod_mat_solve_tri_param(n)->lc))
#define NMOD_MAT_SOLVE_TRI_RIGHT_ROWS(r, k, n) \
    ((k) >= FLINT_MAX(_nmod_mat_solve_tri_param(n)->rk, \
                      (r) / _nmod_mat_solve_tri_param(n)->rc))
#define NMOD_MAT_SOLVE_TRI_RIGHT_AXPY(r, k, n) \
    ((r) <= _nmod_mat_solve_tri_param(n)->ar \
     || (k) <= _nmod_mat_solve_tri_param(n)->ak)
#define NMOD_MAT_SOLVE_TRI_LEFT_REC(r, k, n) \
    (((r) >= _nmod_mat_solve_tri_param(n)->LAr \
      && (k) >= _nmod_mat_solve_tri_param(n)->LAk) \
     || ((r) >= _nmod_mat_solve_tri_param(n)->Lr \
         && (k) >= _nmod_mat_solve_tri_param(n)->Lk \
         && (r) * (k) >= _nmod_mat_solve_tri_param(n)->Lp))
#define NMOD_MAT_SOLVE_TRI_RIGHT_REC(r, k, n) \
    (((r) >= _nmod_mat_solve_tri_param(n)->RAr \
      && (k) >= _nmod_mat_solve_tri_param(n)->RAk) \
     || ((r) >= _nmod_mat_solve_tri_param(n)->Rr \
         && (k) >= _nmod_mat_solve_tri_param(n)->Rk \
         && (r) * (k) >= _nmod_mat_solve_tri_param(n)->Rp))

#endif
