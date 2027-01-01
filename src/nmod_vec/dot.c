/*
    Copyright (C) 2011, 2021 Fredrik Johansson
    Copyright (C) 2024 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "nmod.h"
#include "nmod_vec.h"
#include "impl_simd.h"

// the loops of the AVX2 code below
#if (defined(__AVX2__) && FLINT_BITS == 64)
#   include "machine_vectors.h"
#endif // if defined(__AVX2__)

/*
    Kernels for n <= 2^32 (doc: algorithms/linear-algebra/dot-products#simd32),
    on entries in [0, n); rev: vec2[len - 1 - i] instead of vec2[i]. In the
    _DOT2_SPLIT and _DOT2_HALF bands, len <= 2^32 (_nmod_vec_dot_params
    returns _DOT2 beyond): the sums of the low and of the high halves of the
    products then fit one word each. They multiply 32 x 32 -> 64 bits in
    64-bit lanes, four accumulators:
      dot1 (the _DOT1 band, the dot product below 2^64): the lanes add the
        products.
      fold (n <= 2^31): the lanes add F products between two folds, which
        move the high 32 bits of each lane to a second accumulator; the
        total hi 2^32 + lo is reduced at the end (see _nmod_vec_dot_folds in
        nmod_vec.h). F is fixed on each band: 8 in the _DOT2_SPLIT band
        (n <= 1515531528 < 1518500250), 4 in the _DOT2_HALF band up to 2^31,
        since computing it on every call cost more than the extra folds.
      h32: per vector X += p and Xh += p >> 32 (four operations); the low
        halves of the products sum to X - 2^32 Xh over all lanes, exact
        since this sum fits one word (len <= 2^32, or the _DOT1 band).
    With AVX-512, against the AVX2 loops of this file (Dec 2026, Ice Lake,
    Cascade Lake, Zen 4):
    - dot1 from NMOD_VEC_DOT1_ZMM_MIN_LEN terms when vec1 and vec2 (for the
      rev form, vec2 + len) are on 64-byte boundaries: 1.07-1.56x on Ice
      Lake and Cascade Lake, 0.99-1.41x on Zen 4. Off these boundaries, it
      lost at 16-224 terms (0.80-0.89x on Ice Lake), since loads that cross
      cache lines slowed it 1.4-2.2x; there the plain form starts at
      NMOD_VEC_DOT_ALIGN_MIN_LEN terms with aligned loads (1.08-1.85x), and
      the rev form, which has no aligned loads and lost at every length
      (0.73-0.98x), keeps the AVX2 loop.
    - fold in the _DOT2_SPLIT band from NMOD_VEC_DOT_FOLD_ZMM_MIN_LEN terms;
      plain 1.01-1.54x (Ice Lake), 0.97-1.45x (Cascade Lake), 0.90-1.07x
      (Zen 4) on aligned vectors, 1.0-1.46x with the aligned loads
      otherwise; the rev form only on aligned vectors (off them
      0.71-0.93x). In the callers (rotated inputs), fold lost at
      256 terms (0.82-0.88x on Ice Lake, Zen 4 and Sapphire Rapids) and won
      from 384 (1.17-1.24x on Intel, level on Zen 4).
    - h32 in the _DOT2_HALF band from NMOD_VEC_DOT_HALF_MIN_LEN terms
      (plain: 0.89-0.93x at 64 terms in the callers, 1.04-1.11x at 96,
      1.07-1.19x at 128, while the AVX2 loop gains 1.07-1.30x at 12-48) and
      NMOD_VEC_DOT_HALF_REV_MIN_LEN terms (rev: 0.62-0.88x at 16 terms and
      0.81-1.09x at 24 in the callers, 0.98-1.37x at 32, up to 3.6x beyond).
    With AVX2 alone, in the _DOT2_HALF band, fold up to 2^31 and h32 above:
    plain from NMOD_VEC_DOT_HALF_MIN_LEN terms (Meteor Lake, callers:
    0.76-0.94x at 32-64 terms, 0.93-0.99x at 96-128, level at 256,
    1.01-1.08x from 384), rev from NMOD_VEC_DOT_HALF_REV_MIN_LEN terms
    (level at 16-32, 1.43-2.28x from 48).

    Below the kernels of the _DOT2_HALF band, the loops are split at
    NMOD_VEC_DOT_HALF_PEEL_LEN (plain) and NMOD_VEC_DOT_HALF_REV_PEEL_LEN
    (rev). gcc unrolls a loop completely when it knows that the loop runs
    at most 16 steps (4 terms a step in the plain loop, 1 in the rev loop),
    so below these lengths the loops are straight code. A single loop up
    to the kernel thresholds above ran 0.87-0.97x as fast at 12-48 terms in
    the callers (gcc 13-15: Ice Lake, Zen 4, Meteor Lake; Cascade
    Lake was 1.03-1.12x faster with it at 16-48). With AVX2 alone, the rev
    loop is not split, since its kernel starts at 32 terms.
*/
#define NMOD_VEC_DOT1_ZMM_MIN_LEN 16
#define NMOD_VEC_DOT_FOLD_ZMM_MIN_LEN 384
#if NMOD_VEC_SIMD_ZMM
# define NMOD_VEC_DOT_HALF_MIN_LEN 96
# define NMOD_VEC_DOT_HALF_REV_MIN_LEN 32
# define NMOD_VEC_DOT_HALF_PEEL_LEN 64
# define NMOD_VEC_DOT_HALF_REV_PEEL_LEN 16
#else
# define NMOD_VEC_DOT_HALF_MIN_LEN 256
# define NMOD_VEC_DOT_HALF_REV_MIN_LEN 32
# define NMOD_VEC_DOT_HALF_PEEL_LEN 32
# define NMOD_VEC_DOT_HALF_REV_PEEL_LEN 32
#endif
#if NMOD_VEC_DOT_HALF_PEEL_LEN > NMOD_VEC_DOT_HALF_MIN_LEN \
    || NMOD_VEC_DOT_HALF_REV_PEEL_LEN > NMOD_VEC_DOT_HALF_REV_MIN_LEN
# error "the _DOT2_HALF loops must be split below their kernel thresholds"
#endif
#define NMOD_VEC_DOT_SPLIT_FOLDS 8
#define NMOD_VEC_DOT_HALF_FOLDS(n) (((n) <= (UWORD(1) << 31)) ? 4 : 0)

/* the static functions take the fields of the modulus, which a function
   of a band passes on by a tail call (on AArch64, a struct of three words
   passed by value is a copy in the frame of the caller) */
#define _NV_MOD_ARGS(mod) (mod).n, (mod).ninv, (mod).norm

/* what the caller has checked; see above the AVX-512 kernels */
#if FLINT_WANT_ASSERT
# define _NV_ASSUME(cond) FLINT_ASSERT(cond)
#else
# define _NV_ASSUME(cond) do { if (!(cond)) FLINT_UNREACHABLE; } while (0)
#endif

#define _DOT_LO32 UWORD(0xFFFFFFFF)

#if NMOD_VEC_SIMD_ZMM

/* the vector sources (impl_simd.h): mode 0 plain, 1 rev, 2 aligned loads */
#define _DOT_MUL_ZMM(k) _mm512_mul_epu32(_nv_zsrc_v1(&s, (k), mode), _nv_zsrc_v2(&s, (k), mode))

/* the products of the head of mode 2 (h < 8 entries), zeros if h = 0 */
FLINT_FORCE_INLINE __m512i
_dot_head_zmm(nn_srcptr v1, nn_srcptr v2, slong h)
{
    return _mm512_mul_epu32(_mm512_maskz_loadu_epi64(_NV_ZMASK(h), v1),
                            _mm512_maskz_loadu_epi64(_NV_ZMASK(h), v2));
}

FLINT_FORCE_INLINE ulong
_dot1_zmm(nn_srcptr v1, nn_srcptr v2, slong len, nmod_t mod, int mode)
{
    __m512i a0 = _mm512_setzero_si512(), a1 = a0, a2 = a0, a3 = a0, x, y;
    _nv_zsrc s;
    const slong h = _nv_zsrc_init(&s, v1, v2, len, mode);
    const slong stop = _nv_zsrc_stop(&s, mode);
    slong k;
    ulong res;

    if (h != 0)
        a3 = _dot_head_zmm(v1, v2, h);
    len = s.len;
    for (k = 0; k + 32 <= stop; k += 32)
    {
        a0 = _mm512_add_epi64(a0, _DOT_MUL_ZMM(k));
        a1 = _mm512_add_epi64(a1, _DOT_MUL_ZMM(k + 8));
        a2 = _mm512_add_epi64(a2, _DOT_MUL_ZMM(k + 16));
        a3 = _mm512_add_epi64(a3, _DOT_MUL_ZMM(k + 24));
    }
    for ( ; k + 8 <= stop; k += 8)
        a0 = _mm512_add_epi64(a0, _DOT_MUL_ZMM(k));
    while (k < len)
    {
        const slong t = FLINT_MIN(8, len - k);
        _nv_zsrc_tail(&s, k, t, mode, &x, &y);
        a1 = _mm512_add_epi64(a1, _mm512_mul_epu32(x, y));
        if (mode == 2 && s.d != 0 && t == 8)
            _nv_zsrc_advance(&s, k);
        k += t;
    }
    res = _mm512_reduce_add_epi64(_mm512_add_epi64(_mm512_add_epi64(a0, a1),
                                                   _mm512_add_epi64(a2, a3)));
    NMOD_RED(res, res, mod);
    return res;
}

#define _DOT_FOLD_ZMM(a, h) \
    do { h = _mm512_add_epi64(h, _mm512_srli_epi64(a, 32)); \
         a = _mm512_and_si512(a, lo32); } while (0)
#define _DOT_H32_ZMM(a, h, p) \
    do { __m512i _p = (p); a = _mm512_add_epi64(a, _p); \
         h = _mm512_add_epi64(h, _mm512_srli_epi64(_p, 32)); } while (0)

/* fold (F >= 1, at most _nmod_vec_dot_folds(n)) or h32 (F = 0) */
FLINT_FORCE_INLINE ulong
_dotf_zmm(nn_srcptr v1, nn_srcptr v2, slong len, nmod_t mod, slong F, int mode)
{
    const __m512i lo32 = _mm512_set1_epi64(_DOT_LO32);
    __m512i a0 = _mm512_setzero_si512(), a1 = a0, a2 = a0, a3 = a0;
    __m512i h0 = a0, h1 = a0, h2 = a0, h3 = a0, x, y;
    _nv_zsrc s;
    const slong h = _nv_zsrc_init(&s, v1, v2, len, mode);
    const slong stop = _nv_zsrc_stop(&s, mode);
    slong k = 0;
    ulong hi, lo;

    if (h != 0)
    {
        /* one product per lane, as after a fold */
        a3 = _dot_head_zmm(v1, v2, h);
        if (F != 0)
            _DOT_FOLD_ZMM(a3, h3);
        else
            h3 = _mm512_srli_epi64(a3, 32);
    }
    len = s.len;

    if (F == 0)
    {
        for ( ; k + 32 <= stop; k += 32)
        {
            _DOT_H32_ZMM(a0, h0, _DOT_MUL_ZMM(k));
            _DOT_H32_ZMM(a1, h1, _DOT_MUL_ZMM(k + 8));
            _DOT_H32_ZMM(a2, h2, _DOT_MUL_ZMM(k + 16));
            _DOT_H32_ZMM(a3, h3, _DOT_MUL_ZMM(k + 24));
        }
        for ( ; k + 8 <= stop; k += 8)
            _DOT_H32_ZMM(a0, h0, _DOT_MUL_ZMM(k));
        while (k < len)
        {
            const slong t = FLINT_MIN(8, len - k);
            _nv_zsrc_tail(&s, k, t, mode, &x, &y);
            _DOT_H32_ZMM(a1, h1, _mm512_mul_epu32(x, y));
            if (mode == 2 && s.d != 0 && t == 8)
                _nv_zsrc_advance(&s, k);
            k += t;
        }
        /* the low halves of the products of each lane: a - 2^32 h */
        a0 = _mm512_sub_epi64(a0, _mm512_slli_epi64(h0, 32));
        a1 = _mm512_sub_epi64(a1, _mm512_slli_epi64(h1, 32));
        a2 = _mm512_sub_epi64(a2, _mm512_slli_epi64(h2, 32));
        a3 = _mm512_sub_epi64(a3, _mm512_slli_epi64(h3, 32));
    }
    else
    {
        /* blocks of F steps of four vectors: F products per lane, then a
           fold */
        while (k + 32 * F <= stop)
        {
            slong e;
            for (e = 0; e < F; e++, k += 32)
            {
                a0 = _mm512_add_epi64(a0, _DOT_MUL_ZMM(k));
                a1 = _mm512_add_epi64(a1, _DOT_MUL_ZMM(k + 8));
                a2 = _mm512_add_epi64(a2, _DOT_MUL_ZMM(k + 16));
                a3 = _mm512_add_epi64(a3, _DOT_MUL_ZMM(k + 24));
            }
            _DOT_FOLD_ZMM(a0, h0); _DOT_FOLD_ZMM(a1, h1);
            _DOT_FOLD_ZMM(a2, h2); _DOT_FOLD_ZMM(a3, h3);
        }
        /* fewer than F steps */
        for ( ; k + 32 <= stop; k += 32)
        {
            a0 = _mm512_add_epi64(a0, _DOT_MUL_ZMM(k));
            a1 = _mm512_add_epi64(a1, _DOT_MUL_ZMM(k + 8));
            a2 = _mm512_add_epi64(a2, _DOT_MUL_ZMM(k + 16));
            a3 = _mm512_add_epi64(a3, _DOT_MUL_ZMM(k + 24));
        }
        _DOT_FOLD_ZMM(a0, h0); _DOT_FOLD_ZMM(a1, h1);
        _DOT_FOLD_ZMM(a2, h2); _DOT_FOLD_ZMM(a3, h3);
        /* at most three vectors, one per accumulator, and the tails, each
           folded: one product per lane after a fold */
        if (k + 8 <= stop)
        {
            a0 = _mm512_add_epi64(a0, _DOT_MUL_ZMM(k));
            k += 8;
        }
        if (k + 8 <= stop)
        {
            a2 = _mm512_add_epi64(a2, _DOT_MUL_ZMM(k));
            k += 8;
        }
        if (k + 8 <= stop)
        {
            a3 = _mm512_add_epi64(a3, _DOT_MUL_ZMM(k));
            k += 8;
        }
        while (k < len)
        {
            const slong t = FLINT_MIN(8, len - k);
            _nv_zsrc_tail(&s, k, t, mode, &x, &y);
            a1 = _mm512_add_epi64(a1, _mm512_mul_epu32(x, y));
            _DOT_FOLD_ZMM(a1, h1);
            if (mode == 2 && s.d != 0 && t == 8)
                _nv_zsrc_advance(&s, k);
            k += t;
        }
        _DOT_FOLD_ZMM(a0, h0); _DOT_FOLD_ZMM(a2, h2); _DOT_FOLD_ZMM(a3, h3);
    }
    lo = _mm512_reduce_add_epi64(_mm512_add_epi64(_mm512_add_epi64(a0, a1),
                                                  _mm512_add_epi64(a2, a3)));
    hi = _mm512_reduce_add_epi64(_mm512_add_epi64(_mm512_add_epi64(h0, h1),
                                                  _mm512_add_epi64(h2, h3)));
    return _nmod_vec_dot_fold_reduce(hi, lo, mod);
}

#undef _DOT_FOLD_ZMM
#undef _DOT_H32_ZMM
#undef _DOT_MUL_ZMM

/*
    The function of each band (_nmod_vec_dot1, _nmod_vec_dot2_half, ...)
    only checks the length and jumps: its kernels and its loops are static
    noinline functions, so that it sets up no frame of its own (with the
    loops inside, gcc saved six registers and aligned the stack before the
    checks, 1.5-3 ns on the paths of the kernels). _NV_ASSUME tells each
    kernel and each loop the lengths for which its band calls it, which
    keeps the code they had inside the functions of the bands, after the
    checks: gcc unrolls the AVX2 loop of _DOT2_HALF fully below 64 terms
    (without, 12-32 terms took 1.1-1.25x longer on Sapphire Rapids).
    The plain forms: aligned loads from NMOD_VEC_DOT_ALIGN_MIN_LEN terms
    unless vec1 and vec2 are both on 64-byte boundaries (impl_simd.h).
*/
FLINT_STATIC_NOINLINE ulong
_dot1_zmm_plain(nn_srcptr v1, nn_srcptr v2, slong len, nmod_t mod)
{
    _NV_ASSUME(len >= NMOD_VEC_DOT1_ZMM_MIN_LEN);
    return _NV_ZSRC_ALIGN(v1, v2, len) ? _dot1_zmm(v1, v2, len, mod, 2)
                                       : _dot1_zmm(v1, v2, len, mod, 0);
}

FLINT_FORCE_INLINE ulong
_dotf_zmm_plain(nn_srcptr v1, nn_srcptr v2, slong len, nmod_t mod, slong F)
{
    return _NV_ZSRC_ALIGN(v1, v2, len) ? _dotf_zmm(v1, v2, len, mod, F, 2)
                                       : _dotf_zmm(v1, v2, len, mod, F, 0);
}

FLINT_STATIC_NOINLINE ulong
_dot1_zmm_rev(nn_srcptr v1, nn_srcptr v2, slong len, nmod_t mod)
{
    _NV_ASSUME(len >= NMOD_VEC_DOT1_ZMM_MIN_LEN);
    return _dot1_zmm(v1, v2, len, mod, 1);
}

FLINT_FORCE_INLINE ulong
_dotf_zmm_rev(nn_srcptr v1, nn_srcptr v2, slong len, nmod_t mod, slong F)
{
    return _dotf_zmm(v1, v2, len, mod, F, 1);
}

/* one function per fold count (with the count as an argument, the half
   kernel took 1.1x longer at 64-128 terms on Sapphire Rapids) */
FLINT_STATIC_NOINLINE ulong
_dot2_split_zmm(nn_srcptr v1, nn_srcptr v2, slong len, nmod_t mod)
{
    _NV_ASSUME(len >= NMOD_VEC_DOT_FOLD_ZMM_MIN_LEN);
    return _dotf_zmm_plain(v1, v2, len, mod, NMOD_VEC_DOT_SPLIT_FOLDS);
}

FLINT_STATIC_NOINLINE ulong
_dot2_split_zmm_rev(nn_srcptr v1, nn_srcptr v2, slong len, nmod_t mod)
{
    _NV_ASSUME(len >= NMOD_VEC_DOT_FOLD_ZMM_MIN_LEN);
    return _dotf_zmm_rev(v1, v2, len, mod, NMOD_VEC_DOT_SPLIT_FOLDS);
}

FLINT_STATIC_NOINLINE ulong
_dot2_half_zmm(nn_srcptr v1, nn_srcptr v2, slong len, nmod_t mod)
{
    _NV_ASSUME(len >= NMOD_VEC_DOT_HALF_MIN_LEN);
    return _dotf_zmm_plain(v1, v2, len, mod, 0);
}

FLINT_STATIC_NOINLINE ulong
_dot2_half_zmm_rev(nn_srcptr v1, nn_srcptr v2, slong len, nmod_t mod)
{
    _NV_ASSUME(len >= NMOD_VEC_DOT_HALF_REV_MIN_LEN);
    return _dotf_zmm_rev(v1, v2, len, mod, 0);
}

#elif NMOD_VEC_SIMD_YMM

FLINT_FORCE_INLINE __m256i
_dot_mul_ymm(nn_srcptr v1, nn_srcptr v2, slong len, slong k, int rev)
{
    __m256i y = rev ? _mm256_permute4x64_epi64(
                          _mm256_loadu_si256((const __m256i *) (v2 + len - 4 - k)), 0x1B)
                    : _mm256_loadu_si256((const __m256i *) (v2 + k));
    return _mm256_mul_epu32(_mm256_loadu_si256((const __m256i *) (v1 + k)), y);
}

#define _DOT_FOLD_YMM(a, h) \
    do { h = _mm256_add_epi64(h, _mm256_srli_epi64(a, 32)); \
         a = _mm256_and_si256(a, lo32); } while (0)
#define _DOT_ACC_YMM(a, h, p) \
    do { __m256i _p = (p); a = _mm256_add_epi64(a, _p); \
         if (F == 0) h = _mm256_add_epi64(h, _mm256_srli_epi64(_p, 32)); } while (0)

FLINT_FORCE_INLINE ulong
_dot_hsum_ymm(__m256i a0, __m256i a1, __m256i a2, __m256i a3)
{
    __m256i s = _mm256_add_epi64(_mm256_add_epi64(a0, a1), _mm256_add_epi64(a2, a3));
    __m128i t = _mm_add_epi64(_mm256_castsi256_si128(s), _mm256_extracti128_si256(s, 1));
    return (ulong) _mm_cvtsi128_si64(t) + (ulong) _mm_extract_epi64(t, 1);
}

/* fold (F >= 1, at most _nmod_vec_dot_folds(n)) or h32 (F = 0) */
FLINT_FORCE_INLINE ulong
_dotf_ymm(nn_srcptr v1, nn_srcptr v2, slong len, nmod_t mod, slong F, int rev)
{
    const __m256i lo32 = _mm256_set1_epi64x(_DOT_LO32);
    __m256i a0 = _mm256_setzero_si256(), a1 = a0, a2 = a0, a3 = a0;
    __m256i h0 = a0, h1 = a0, h2 = a0, h3 = a0;
    slong k = 0;
    ulong hi, lo, sl;

    if (F != 0)
        while (k + 16 * F <= len)
        {
            slong e;
            for (e = 0; e < F; e++, k += 16)
            {
                a0 = _mm256_add_epi64(a0, _dot_mul_ymm(v1, v2, len, k, rev));
                a1 = _mm256_add_epi64(a1, _dot_mul_ymm(v1, v2, len, k + 4, rev));
                a2 = _mm256_add_epi64(a2, _dot_mul_ymm(v1, v2, len, k + 8, rev));
                a3 = _mm256_add_epi64(a3, _dot_mul_ymm(v1, v2, len, k + 12, rev));
            }
            _DOT_FOLD_YMM(a0, h0); _DOT_FOLD_YMM(a1, h1);
            _DOT_FOLD_YMM(a2, h2); _DOT_FOLD_YMM(a3, h3);
        }
    /* for fold, fewer than F steps */
    for ( ; k + 16 <= len; k += 16)
    {
        _DOT_ACC_YMM(a0, h0, _dot_mul_ymm(v1, v2, len, k, rev));
        _DOT_ACC_YMM(a1, h1, _dot_mul_ymm(v1, v2, len, k + 4, rev));
        _DOT_ACC_YMM(a2, h2, _dot_mul_ymm(v1, v2, len, k + 8, rev));
        _DOT_ACC_YMM(a3, h3, _dot_mul_ymm(v1, v2, len, k + 12, rev));
    }
    if (F != 0)
    {
        _DOT_FOLD_YMM(a0, h0); _DOT_FOLD_YMM(a1, h1);
        _DOT_FOLD_YMM(a2, h2); _DOT_FOLD_YMM(a3, h3);
    }
    /* at most three vectors, one per accumulator (one product per lane after
       the folds) */
    if (k + 4 <= len) { _DOT_ACC_YMM(a0, h0, _dot_mul_ymm(v1, v2, len, k, rev)); k += 4; }
    if (k + 4 <= len) { _DOT_ACC_YMM(a1, h1, _dot_mul_ymm(v1, v2, len, k, rev)); k += 4; }
    if (k + 4 <= len) { _DOT_ACC_YMM(a2, h2, _dot_mul_ymm(v1, v2, len, k, rev)); k += 4; }
    if (F != 0)
    {
        _DOT_FOLD_YMM(a0, h0); _DOT_FOLD_YMM(a1, h1); _DOT_FOLD_YMM(a2, h2);
    }
    else
    {
        /* the low halves of the products of each lane: a - 2^32 h */
        a0 = _mm256_sub_epi64(a0, _mm256_slli_epi64(h0, 32));
        a1 = _mm256_sub_epi64(a1, _mm256_slli_epi64(h1, 32));
        a2 = _mm256_sub_epi64(a2, _mm256_slli_epi64(h2, 32));
        a3 = _mm256_sub_epi64(a3, _mm256_slli_epi64(h3, 32));
    }
    sl = _dot_hsum_ymm(a0, a1, a2, a3);
    hi = _dot_hsum_ymm(h0, h1, h2, h3) + (sl >> 32);
    lo = sl & _DOT_LO32;
    /* the last 0 to 3 entries */
    for ( ; k < len; k++)
    {
        ulong p = v1[k] * (rev ? v2[len - 1 - k] : v2[k]);
        hi += p >> 32;
        lo += p & _DOT_LO32;
    }
    return _nmod_vec_dot_fold_reduce(hi, lo, mod);
}

#undef _DOT_FOLD_YMM
#undef _DOT_ACC_YMM

/* not inlined into the functions of the bands, as for the 512-bit kernels */
FLINT_STATIC_NOINLINE ulong
_dotf_ymm_plain(nn_srcptr v1, nn_srcptr v2, slong len, nmod_t mod, slong F)
{
    _NV_ASSUME(len >= NMOD_VEC_DOT_HALF_MIN_LEN);
    return _dotf_ymm(v1, v2, len, mod, F, 0);
}

FLINT_STATIC_NOINLINE ulong
_dotf_ymm_rev(nn_srcptr v1, nn_srcptr v2, slong len, nmod_t mod, slong F)
{
    _NV_ASSUME(len >= NMOD_VEC_DOT_HALF_REV_MIN_LEN);
    return _dotf_ymm(v1, v2, len, mod, F, 1);
}

#elif NMOD_VEC_SIMD_NEON

/*
    NEON: h32 for every n <= 2^32, 8 entries per step (UMULL, ADD, USRA):
    in the _DOT2_SPLIT and _DOT2_HALF bands from NMOD_VEC_DOT_NEON_MIN_LEN
    (plain) and NMOD_VEC_DOT_NEON_REV_MIN_LEN (rev) terms, in the _DOT1
    band from NMOD_VEC_DOT1_NEON_MIN_LEN (plain) and
    NMOD_VEC_DOT1_REV_NEON_MIN_LEN (rev) terms. On Apple M4 (Dec 2026, vectors off 64-byte boundaries),
    against the scalar code: 1.14-1.82x in the _DOT2_SPLIT and _DOT2_HALF
    bands from 16 terms (against _DOT2, which the parameters gave there);
    in the _DOT1 band 0.88-0.97x at 28-256 terms, 1.02-1.30x from 384, the
    rev form 1.04-1.44x from 96-128. The fold kernel was close but behind at
    16-32 terms. The callers that chain rev dot products, each output feeding
    the next one, lose where the rev kernel starts (inv_series 0.78-0.89x at
    30-32 bits and 32-128 terms), hence a rev threshold of its own.
*/
#define NMOD_VEC_DOT_NEON_MIN_LEN 16
#define NMOD_VEC_DOT_NEON_REV_MIN_LEN 16
#define NMOD_VEC_DOT1_NEON_MIN_LEN 384
#define NMOD_VEC_DOT1_REV_NEON_MIN_LEN 128
#if NMOD_VEC_DOT_NEON_REV_MIN_LEN < NMOD_VEC_DOT_NEON_MIN_LEN \
    || NMOD_VEC_DOT1_REV_NEON_MIN_LEN < NMOD_VEC_DOT_NEON_MIN_LEN
# error "_doth_neon_rev assumes at least NMOD_VEC_DOT_NEON_MIN_LEN terms"
#endif

FLINT_FORCE_INLINE ulong
_doth_neon(nn_srcptr v1, nn_srcptr v2, slong len, nmod_t mod, int rev)
{
    uint64x2_t a0 = vdupq_n_u64(0), a1 = a0, a2 = a0, a3 = a0;
    uint64x2_t h0 = a0, h1 = a0, h2 = a0, h3 = a0;
    slong k;
    ulong hi, lo;

    for (k = 0; k + 8 <= len; k += 8)
    {
        uint32x4_t x0 = _nv_neon_ld4_u32(v1 + k), x1 = _nv_neon_ld4_u32(v1 + k + 4);
        uint32x4_t y0 = rev ? _nv_neon_ld4_u32_rev(v2 + len - 4 - k) : _nv_neon_ld4_u32(v2 + k);
        uint32x4_t y1 = rev ? _nv_neon_ld4_u32_rev(v2 + len - 8 - k) : _nv_neon_ld4_u32(v2 + k + 4);
        uint64x2_t p0 = vmull_u32(vget_low_u32(x0), vget_low_u32(y0));
        uint64x2_t p1 = vmull_high_u32(x0, y0);
        uint64x2_t p2 = vmull_u32(vget_low_u32(x1), vget_low_u32(y1));
        uint64x2_t p3 = vmull_high_u32(x1, y1);
        a0 = vaddq_u64(a0, p0); h0 = vsraq_n_u64(h0, p0, 32);
        a1 = vaddq_u64(a1, p1); h1 = vsraq_n_u64(h1, p1, 32);
        a2 = vaddq_u64(a2, p2); h2 = vsraq_n_u64(h2, p2, 32);
        a3 = vaddq_u64(a3, p3); h3 = vsraq_n_u64(h3, p3, 32);
    }
    /* the low halves of the products of each lane: a - 2^32 h */
    a0 = vsubq_u64(a0, vshlq_n_u64(h0, 32));
    a1 = vsubq_u64(a1, vshlq_n_u64(h1, 32));
    a2 = vsubq_u64(a2, vshlq_n_u64(h2, 32));
    a3 = vsubq_u64(a3, vshlq_n_u64(h3, 32));
    lo = vaddvq_u64(vaddq_u64(vaddq_u64(a0, a1), vaddq_u64(a2, a3)));
    hi = vaddvq_u64(vaddq_u64(vaddq_u64(h0, h1), vaddq_u64(h2, h3)));
    /* the last 0 to 7 entries */
    for ( ; k < len; k++)
    {
        ulong p = v1[k] * (rev ? v2[len - 1 - k] : v2[k]);
        hi += p >> 32;
        lo += p & _DOT_LO32;
    }
    return _nmod_vec_dot_fold_reduce(hi, lo, mod);
}

/* not inlined into the functions of the bands, as for the x86 kernels */
FLINT_STATIC_NOINLINE ulong
_doth_neon_plain(nn_srcptr v1, nn_srcptr v2, slong len, ulong mod_n, ulong mod_ninv, flint_bitcnt_t mod_norm)
{
    const nmod_t mod = {mod_n, mod_ninv, mod_norm};
    _NV_ASSUME(len >= NMOD_VEC_DOT_NEON_MIN_LEN);  /* the least of the callers */
    return _doth_neon(v1, v2, len, mod, 0);
}

FLINT_STATIC_NOINLINE ulong
_doth_neon_rev(nn_srcptr v1, nn_srcptr v2, slong len, ulong mod_n, ulong mod_ninv, flint_bitcnt_t mod_norm)
{
    const nmod_t mod = {mod_n, mod_ninv, mod_norm};
    _NV_ASSUME(len >= NMOD_VEC_DOT_NEON_MIN_LEN);  /* the least of the callers */
    return _doth_neon(v1, v2, len, mod, 1);
}

#endif

int _nmod_vec_dot_bound_limbs(slong len, nmod_t mod)
{
    if (NMOD_IS_HALFLIMB(mod)) /* implies <= 2 limbs */
    {
        const ulong t0 = (mod.n - 1) * (mod.n - 1);
        ulong u1, u0;
        umul_ppmm(u1, u0, t0, len);
        if (u1 != 0)
            return 2;
        return (u0 != 0);
    }

    ulong t2, t1, t0, u1, u0;
    umul_ppmm(t1, t0, mod.n - 1, mod.n - 1);
    umul_ppmm(t2, t1, t1, len);
    umul_ppmm(u1, u0, t0, len);
    add_sssaaaaaa(t2, t1, t0,  t2, t1, UWORD(0),  UWORD(0), u1, u0);

    if (t2 != 0)
        return 3;
    if (t1 != 0)
        return 2;
    return (t0 != 0);
}

int _nmod_vec_dot_bound_limbs_from_params(slong len, nmod_t mod, dot_params_t params)
{
    if (params.method == _DOT_POW2)
        return _nmod_vec_dot_bound_limbs(len, mod);
    if (params.method == _DOT0)
        return 0;
    if (params.method <= _DOT1)
        return 1;
    if (params.method <= _DOT2)
        return 2;
    return 3;
}

/*-------------------------------------------*/
/*     dot product: vec1[i] * vec2[i]        */
/*-------------------------------------------*/

ulong _nmod_vec_dot_pow2(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod)
{
    ulong res; slong i;
    _NMOD_VEC_DOT1(res, i, len, vec1[i], vec2[i], mod)
    return res;
}

#if defined(__AVX2__) && FLINT_BITS == 64
FLINT_STATIC_NOINLINE ulong
_dot1_loop(nn_srcptr vec1, nn_srcptr vec2, slong len, ulong mod_n, ulong mod_ninv, flint_bitcnt_t mod_norm)
{
    const nmod_t mod = {mod_n, mod_ninv, mod_norm};
#if NMOD_VEC_SIMD_ZMM
    _NV_ASSUME(len < NMOD_VEC_DOT_ALIGN_MIN_LEN);
#endif
    vec4n dp = vec4n_zero();

    slong i = 0;
    for ( ; i+31 < len; i += 32)
    {
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+ 0), vec4n_load_unaligned(vec2+i+ 0)));
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+ 4), vec4n_load_unaligned(vec2+i+ 4)));
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+ 8), vec4n_load_unaligned(vec2+i+ 8)));
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+12), vec4n_load_unaligned(vec2+i+12)));
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+16), vec4n_load_unaligned(vec2+i+16)));
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+20), vec4n_load_unaligned(vec2+i+20)));
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+24), vec4n_load_unaligned(vec2+i+24)));
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+28), vec4n_load_unaligned(vec2+i+28)));
    }

    for ( ; i + 3 < len; i += 4)
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i), vec4n_load_unaligned(vec2+i)));

    ulong res = vec4n_horizontal_sum(dp);

    for (; i < len; i++)
        res += vec1[i] * vec2[i];

    NMOD_RED(res, res, mod);
    return res;
}
#else  // if defined(__AVX2__) && FLINT_BITS == 64
FLINT_STATIC_NOINLINE ulong
_dot1_loop(nn_srcptr vec1, nn_srcptr vec2, slong len, ulong mod_n, ulong mod_ninv, flint_bitcnt_t mod_norm)
{
    const nmod_t mod = {mod_n, mod_ninv, mod_norm};
#if NMOD_VEC_SIMD_NEON
    _NV_ASSUME(len < NMOD_VEC_DOT1_NEON_MIN_LEN);
#endif
    ulong res; slong i;
    _NMOD_VEC_DOT1(res, i, len, vec1[i], vec2[i], mod)
    return res;
}
#endif  // if defined(__AVX2__) && FLINT_BITS == 64

ulong _nmod_vec_dot1(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod)
{
#if NMOD_VEC_SIMD_ZMM
    if (len >= NMOD_VEC_DOT_ALIGN_MIN_LEN
            || (len >= NMOD_VEC_DOT1_ZMM_MIN_LEN && _NV_ZSRC_BOTH_ALIGNED(vec1, vec2)))
        return _dot1_zmm_plain(vec1, vec2, len, mod);
#endif
#if NMOD_VEC_SIMD_NEON
    if (len >= NMOD_VEC_DOT1_NEON_MIN_LEN)
        return _doth_neon_plain(vec1, vec2, len, _NV_MOD_ARGS(mod));
#endif
    return _dot1_loop(vec1, vec2, len, _NV_MOD_ARGS(mod));
}

#if FLINT_BITS == 64
#if defined(__AVX2__)
FLINT_STATIC_NOINLINE ulong
_dot2_split_loop(nn_srcptr vec1, nn_srcptr vec2, slong len, ulong mod_n, ulong mod_ninv, flint_bitcnt_t mod_norm, ulong pow2_precomp)
{
    const nmod_t mod = {mod_n, mod_ninv, mod_norm};
#if NMOD_VEC_SIMD_ZMM
    _NV_ASSUME(len < NMOD_VEC_DOT_FOLD_ZMM_MIN_LEN);
#endif
    const vec4n low_bits = vec4n_set_n(DOT_SPLIT_MASK);
    vec4n dp_lo = vec4n_zero();
    vec4n dp_hi = vec4n_zero();

    slong i = 0;
    for ( ; i+31 < len; i += 32)
    {
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+ 0), vec4n_load_unaligned(vec2+i+ 0)));
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+ 4), vec4n_load_unaligned(vec2+i+ 4)));
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+ 8), vec4n_load_unaligned(vec2+i+ 8)));
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+12), vec4n_load_unaligned(vec2+i+12)));
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+16), vec4n_load_unaligned(vec2+i+16)));
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+20), vec4n_load_unaligned(vec2+i+20)));
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+24), vec4n_load_unaligned(vec2+i+24)));
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+28), vec4n_load_unaligned(vec2+i+28)));

        dp_hi = vec4n_add(dp_hi, vec4n_bit_shift_right(dp_lo, DOT_SPLIT_BITS));
        dp_lo = vec4n_bit_and(dp_lo, low_bits);
    }

    for ( ; i + 3 < len; i += 4)
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i), vec4n_load_unaligned(vec2+i)));

    dp_hi = vec4n_add(dp_hi, vec4n_bit_shift_right(dp_lo, DOT_SPLIT_BITS));
    dp_lo = vec4n_bit_and(dp_lo, low_bits);

    ulong hsum_lo = vec4n_horizontal_sum(dp_lo);
    const ulong hsum_hi = vec4n_horizontal_sum(dp_hi) + (hsum_lo >> DOT_SPLIT_BITS);
    hsum_lo &= DOT_SPLIT_MASK;

    for (; i < len; i++)
        hsum_lo += vec1[i] * vec2[i];

    ulong res;
    _NMOD_VEC_DOT_SPLIT_COMBINE(res, hsum_hi, hsum_lo, pow2_precomp, mod);
    return res;
}
#else  // defined(__AVX2__)
FLINT_STATIC_NOINLINE ulong
_dot2_split_loop(nn_srcptr vec1, nn_srcptr vec2, slong len, ulong mod_n, ulong mod_ninv, flint_bitcnt_t mod_norm, ulong pow2_precomp)
{
    const nmod_t mod = {mod_n, mod_ninv, mod_norm};
#if NMOD_VEC_SIMD_NEON
    _NV_ASSUME(len < NMOD_VEC_DOT_NEON_MIN_LEN);
#endif
    ulong res; slong i;
    _NMOD_VEC_DOT2_SPLIT(res, i, len, vec1[i], vec2[i], mod, pow2_precomp)
    return res;
}
#endif  // defined(__AVX2__)

ulong _nmod_vec_dot2_split(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod, ulong pow2_precomp)
{
#if NMOD_VEC_SIMD_ZMM
    if (len >= NMOD_VEC_DOT_FOLD_ZMM_MIN_LEN)
        return _dot2_split_zmm(vec1, vec2, len, mod);
#endif
#if NMOD_VEC_SIMD_NEON
    if (len >= NMOD_VEC_DOT_NEON_MIN_LEN)
        return _doth_neon_plain(vec1, vec2, len, _NV_MOD_ARGS(mod));
#endif
    return _dot2_split_loop(vec1, vec2, len, _NV_MOD_ARGS(mod), pow2_precomp);
}
#endif  // FLINT_BITS == 64

#if FLINT_BITS == 64 && defined(__AVX2__)
FLINT_FORCE_INLINE ulong
_dot2_half_loop_body(nn_srcptr vec1, nn_srcptr vec2, slong len, ulong mod_n, ulong mod_ninv, flint_bitcnt_t mod_norm, ulong pow2_precomp)
{
    const nmod_t mod = {mod_n, mod_ninv, mod_norm};
    const vec4n low_bits = vec4n_set_n(DOT_SPLIT_MASK);
    vec4n dp_lo = vec4n_zero();
    vec4n dp_hi = vec4n_zero();

    slong i = 0;
    // DOT_SPLIT_BITS == 56: we can accumulate up to 2**8 == 256 integers of <= DOT_SPLIT_BITS bits without overflow
    for ( ; i+255 < len; i += 256)
    {
        ulong j = 0;
        for ( ; j+3 < 256; j += 4)
        {
            __m256i prod = vec4n_mul(vec4n_load_unaligned(vec1+i+j), vec4n_load_unaligned(vec2+i+j));
            dp_hi = vec4n_add(dp_hi, vec4n_bit_shift_right(prod, DOT_SPLIT_BITS));
            dp_lo = vec4n_add(dp_lo, vec4n_bit_and(prod, low_bits));
        }
        // dp_lo might be very close to full 64 bits: move its bits 56..63 to dp_hi
        dp_hi = vec4n_add(dp_hi, vec4n_bit_shift_right(dp_lo, DOT_SPLIT_BITS));
        dp_lo = vec4n_bit_and(dp_lo, low_bits);
    }

    // less than 256 terms remaining
    // we can accumulate all of the next <= 252 ones
    for ( ; i+3 < len; i += 4)
    {
        __m256i prod = vec4n_mul(vec4n_load_unaligned(vec1+i), vec4n_load_unaligned(vec2+i));
        dp_hi = vec4n_add(dp_hi, vec4n_bit_shift_right(prod, DOT_SPLIT_BITS));
        dp_lo = vec4n_add(dp_lo, vec4n_bit_and(prod, low_bits));
    }

    // since only <= 252 were accumulated, we can safely sum 4 terms horizontally
    ulong hsum_lo = vec4n_horizontal_sum(dp_lo);
    ulong hsum_hi = vec4n_horizontal_sum(dp_hi) + (hsum_lo >> DOT_SPLIT_BITS);
    hsum_lo &= DOT_SPLIT_MASK;

    for ( ; i < len; i++)
    {
        ulong prod = vec1[i] * vec2[i];
        hsum_hi += (prod >> DOT_SPLIT_BITS);
        hsum_lo += (prod & DOT_SPLIT_MASK);
    }

    ulong res;
    _NMOD_VEC_DOT_SPLIT_COMBINE(res, hsum_hi, hsum_lo, pow2_precomp, mod);
    return res;
}

/* below NMOD_VEC_DOT_HALF_PEEL_LEN terms: unrolled completely */
FLINT_STATIC_NOINLINE ulong
_dot2_half_loop(nn_srcptr vec1, nn_srcptr vec2, slong len, ulong mod_n, ulong mod_ninv, flint_bitcnt_t mod_norm, ulong pow2_precomp)
{
#if NMOD_VEC_SIMD_ZMM || NMOD_VEC_SIMD_YMM
    _NV_ASSUME(len < NMOD_VEC_DOT_HALF_PEEL_LEN);
#endif
    return _dot2_half_loop_body(vec1, vec2, len, mod_n, mod_ninv, mod_norm, pow2_precomp);
}

#if NMOD_VEC_SIMD_ZMM || NMOD_VEC_SIMD_YMM
/* from NMOD_VEC_DOT_HALF_PEEL_LEN terms to the kernel: the loop */
FLINT_STATIC_NOINLINE ulong
_dot2_half_loop_long(nn_srcptr vec1, nn_srcptr vec2, slong len, ulong mod_n, ulong mod_ninv, flint_bitcnt_t mod_norm, ulong pow2_precomp)
{
    _NV_ASSUME(len >= NMOD_VEC_DOT_HALF_PEEL_LEN);
    _NV_ASSUME(len < NMOD_VEC_DOT_HALF_MIN_LEN);
    return _dot2_half_loop_body(vec1, vec2, len, mod_n, mod_ninv, mod_norm, pow2_precomp);
}
#endif
#elif !NMOD_VEC_SIMD_NEON  // FLINT_BITS == 64 && defined(__AVX2__)
FLINT_STATIC_NOINLINE ulong
_dot2_half_loop(nn_srcptr vec1, nn_srcptr vec2, slong len, ulong mod_n, ulong mod_ninv, flint_bitcnt_t mod_norm, ulong pow2_precomp)
{
    const nmod_t mod = {mod_n, mod_ninv, mod_norm};
    ulong res; slong i;
    _NMOD_VEC_DOT2_HALF(res, i, len, vec1[i], vec2[i], mod)
    return res;
}
#endif  // FLINT_BITS == 64 && defined(__AVX2__)

ulong _nmod_vec_dot2_half(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod, ulong pow2_precomp)
{
#if NMOD_VEC_SIMD_ZMM || NMOD_VEC_SIMD_YMM
    if (len < NMOD_VEC_DOT_HALF_PEEL_LEN)
        return _dot2_half_loop(vec1, vec2, len, _NV_MOD_ARGS(mod), pow2_precomp);
#endif
#if NMOD_VEC_SIMD_ZMM
    if (len >= NMOD_VEC_DOT_HALF_MIN_LEN)
        return _dot2_half_zmm(vec1, vec2, len, mod);
#elif NMOD_VEC_SIMD_YMM
    if (len >= NMOD_VEC_DOT_HALF_MIN_LEN)
        return _dotf_ymm_plain(vec1, vec2, len, mod, NMOD_VEC_DOT_HALF_FOLDS(mod.n));
#elif NMOD_VEC_SIMD_NEON
    if (len >= NMOD_VEC_DOT_NEON_MIN_LEN)
        return _doth_neon_plain(vec1, vec2, len, _NV_MOD_ARGS(mod));
#endif
#if NMOD_VEC_SIMD_ZMM || NMOD_VEC_SIMD_YMM
    return _dot2_half_loop_long(vec1, vec2, len, _NV_MOD_ARGS(mod), pow2_precomp);
#elif NMOD_VEC_SIMD_NEON
    /* below, the loop of _DOT2, here rather than in a call of
       _nmod_vec_dot2 through the PLT (0.67-0.90x at 12-16 terms in the
       callers) or of a function of its own: the scalar loop of _DOT2_HALF
       never beat it (Apple M4) */
    {
        ulong res; slong i;
        (void) pow2_precomp;
        _NMOD_VEC_DOT2(res, i, len, vec1[i], vec2[i], mod)
        return res;
    }
#else
    return _dot2_half_loop(vec1, vec2, len, _NV_MOD_ARGS(mod), pow2_precomp);
#endif
}

/*
    The two-limb band (_DOT2) and the three-limb bands (_DOT3_ACC, _DOT3):
    the SIMD kernels of dot_u52.c, dot_split_limbs.c and dot_u64.c from their
    thresholds (nmod_vec.h, flint-mparam.h), tried in this order, else the
    scalar loop of the band:
    - two limbs: u52 for n <= 2^52, split limbs for
      n <= 2^NMOD_VEC_DOT_SPLIT_LIMBS_MAX_BITS, u64 for n > 2^52, all only
      for n > 2^32, where the band starts beyond 11 terms (a direct call
      with a smaller n runs the scalar loop);
    - three limbs: split limbs for n <= 2^NMOD_VEC_DOT_SPLIT_LIMBS_MAX_BITS,
      then u64.
*/
#define _DOT2_KERNELS(SUF, ...)                                             \
    _DOT2_KERNEL_U52(SUF, __VA_ARGS__)                                      \
    _DOT2_KERNEL_SPLIT(SUF, __VA_ARGS__)                                    \
    _DOT2_KERNEL_U64(SUF, __VA_ARGS__)
#define _DOT3_KERNELS(SUF, ...)                                             \
    _DOT3_KERNEL_SPLIT(SUF, __VA_ARGS__)                                    \
    _DOT3_KERNEL_U64(SUF, __VA_ARGS__)

#if NMOD_VEC_HAVE_DOT_U52
# define _DOT2_KERNEL_U52(SUF, ...)                                         \
    if (len >= NMOD_VEC_DOT_U52_MIN_LEN && !NMOD_IS_HALFLIMB(mod)          \
            && mod.n <= (UWORD(1) << 52))                                   \
        return _nv_dot_u52 ## SUF(__VA_ARGS__);
#else
# define _DOT2_KERNEL_U52(SUF, ...)
#endif
#if NMOD_VEC_DOT_SPLIT_LIMBS_ENABLED
# define _DOT2_KERNEL_SPLIT(SUF, ...)                                       \
    if (len >= NMOD_VEC_DOT_SPLIT_LIMBS_MIN_LEN && !NMOD_IS_HALFLIMB(mod)  \
            && mod.n <= NMOD_VEC_DOT_SPLIT_LIMBS_MAX_N)                     \
        return _nv_dot_split_limbs ## SUF(__VA_ARGS__);
#else
# define _DOT2_KERNEL_SPLIT(SUF, ...)
#endif
#if NMOD_VEC_HAVE_DOT_U64
# define _DOT2_KERNEL_U64(SUF, ...)                                         \
    if (len >= NMOD_VEC_DOT_U64_MIN_LEN && mod.n > (UWORD(1) << 52))       \
        return _nv_dot_u64 ## SUF(__VA_ARGS__);
# define _DOT3_KERNEL_U64(SUF, ...)                                         \
    if (len >= NMOD_VEC_DOT3_U64_MIN_LEN)                                   \
        return _nv_dot_u64 ## SUF(__VA_ARGS__);
#else
# define _DOT2_KERNEL_U64(SUF, ...)
# define _DOT3_KERNEL_U64(SUF, ...)
#endif
#if NMOD_VEC_DOT3_SPLIT_LIMBS_ENABLED
# define _DOT3_KERNEL_SPLIT(SUF, ...)                                       \
    if (len >= NMOD_VEC_DOT3_SPLIT_LIMBS_MIN_LEN                            \
            && mod.n <= NMOD_VEC_DOT_SPLIT_LIMBS_MAX_N)                     \
        return _nv_dot_split_limbs ## SUF(__VA_ARGS__);
#else
# define _DOT3_KERNEL_SPLIT(SUF, ...)
#endif

FLINT_STATIC_NOINLINE ulong
_dot2_loop(nn_srcptr vec1, nn_srcptr vec2, slong len, ulong mod_n, ulong mod_ninv, flint_bitcnt_t mod_norm)
{
    const nmod_t mod = {mod_n, mod_ninv, mod_norm};
    ulong res; slong i;
    _NMOD_VEC_DOT2(res, i, len, vec1[i], vec2[i], mod)
    return res;
}

ulong _nmod_vec_dot2(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod)
{
    _DOT2_KERNELS(, vec1, vec2, len, mod)
    return _dot2_loop(vec1, vec2, len, _NV_MOD_ARGS(mod));
}

FLINT_STATIC_NOINLINE ulong
_dot3_loop(nn_srcptr vec1, nn_srcptr vec2, slong len, ulong mod_n, ulong mod_ninv, flint_bitcnt_t mod_norm)
{
    const nmod_t mod = {mod_n, mod_ninv, mod_norm};
    ulong res; slong i;
    _NMOD_VEC_DOT3(res, i, len, vec1[i], vec2[i], mod)
    return res;
}

ulong _nmod_vec_dot3(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod)
{
    _DOT3_KERNELS(, vec1, vec2, len, mod)
    return _dot3_loop(vec1, vec2, len, _NV_MOD_ARGS(mod));
}

FLINT_STATIC_NOINLINE ulong
_dot3_acc_loop(nn_srcptr vec1, nn_srcptr vec2, slong len, ulong mod_n, ulong mod_ninv, flint_bitcnt_t mod_norm)
{
    const nmod_t mod = {mod_n, mod_ninv, mod_norm};
    ulong res; slong i;
    _NMOD_VEC_DOT3_ACC(res, i, len, vec1[i], vec2[i], mod)
    return res;
}

ulong _nmod_vec_dot3_acc(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod)
{
    _DOT3_KERNELS(, vec1, vec2, len, mod)
    return _dot3_acc_loop(vec1, vec2, len, _NV_MOD_ARGS(mod));
}


/*-----------------------------------------------*/
/*   dot product rev: vec1[i] * vec2[len-1-i]    */
/*-----------------------------------------------*/

ulong _nmod_vec_dot_pow2_rev(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod)
{
    ulong res; slong i;
    _NMOD_VEC_DOT1(res, i, len, vec1[i], vec2[len-1-i], mod)
    return res;
}

#if defined(__AVX2__) && FLINT_BITS == 64
FLINT_STATIC_NOINLINE ulong
_dot1_rev_loop(nn_srcptr vec1, nn_srcptr vec2, slong len, ulong mod_n, ulong mod_ninv, flint_bitcnt_t mod_norm)
{
    const nmod_t mod = {mod_n, mod_ninv, mod_norm};
    vec4n dp = vec4n_zero();

    slong i = 0;
    for ( ; i+31 < len; i += 32)
    {
        const ulong ii = len - 32 - i; // >= 0
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+ 0), vec4n_permute_3_2_1_0(vec4n_load_unaligned(vec2+ii+28))));
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+ 4), vec4n_permute_3_2_1_0(vec4n_load_unaligned(vec2+ii+24))));
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+ 8), vec4n_permute_3_2_1_0(vec4n_load_unaligned(vec2+ii+20))));
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+12), vec4n_permute_3_2_1_0(vec4n_load_unaligned(vec2+ii+16))));
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+16), vec4n_permute_3_2_1_0(vec4n_load_unaligned(vec2+ii+12))));
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+20), vec4n_permute_3_2_1_0(vec4n_load_unaligned(vec2+ii+ 8))));
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+24), vec4n_permute_3_2_1_0(vec4n_load_unaligned(vec2+ii+ 4))));
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+28), vec4n_permute_3_2_1_0(vec4n_load_unaligned(vec2+ii+ 0))));
    }

    for ( ; i + 3 < len; i += 4)
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i), vec4n_permute_3_2_1_0(vec4n_load_unaligned(vec2+len-4-i))));

    ulong res = vec4n_horizontal_sum(dp);

    for (; i < len; i++)
        res += vec1[i] * vec2[len-1-i];

    NMOD_RED(res, res, mod);
    return res;
}
#else  // if defined(__AVX2__) && FLINT_BITS == 64
FLINT_STATIC_NOINLINE ulong
_dot1_rev_loop(nn_srcptr vec1, nn_srcptr vec2, slong len, ulong mod_n, ulong mod_ninv, flint_bitcnt_t mod_norm)
{
    const nmod_t mod = {mod_n, mod_ninv, mod_norm};
#if NMOD_VEC_SIMD_NEON
    _NV_ASSUME(len < NMOD_VEC_DOT1_REV_NEON_MIN_LEN);
#endif
    ulong res; slong i;
    _NMOD_VEC_DOT1(res, i, len, vec1[i], vec2[len-1-i], mod)
    return res;
}
#endif  // if defined(__AVX2__) && FLINT_BITS == 64

ulong _nmod_vec_dot1_rev(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod)
{
#if NMOD_VEC_SIMD_ZMM
    if (len >= NMOD_VEC_DOT1_ZMM_MIN_LEN && _NV_ZSRC_BOTH_ALIGNED(vec1, vec2 + len))
        return _dot1_zmm_rev(vec1, vec2, len, mod);
#endif
#if NMOD_VEC_SIMD_NEON
    if (len >= NMOD_VEC_DOT1_REV_NEON_MIN_LEN)
        return _doth_neon_rev(vec1, vec2, len, _NV_MOD_ARGS(mod));
#endif
    return _dot1_rev_loop(vec1, vec2, len, _NV_MOD_ARGS(mod));
}

#if FLINT_BITS == 64
#if defined(__AVX2__)
FLINT_STATIC_NOINLINE ulong
_dot2_split_rev_loop(nn_srcptr vec1, nn_srcptr vec2, slong len, ulong mod_n, ulong mod_ninv, flint_bitcnt_t mod_norm, ulong pow2_precomp)
{
    const nmod_t mod = {mod_n, mod_ninv, mod_norm};
    const vec4n low_bits = vec4n_set_n(DOT_SPLIT_MASK);
    vec4n dp_lo = vec4n_zero();
    vec4n dp_hi = vec4n_zero();

    slong i = 0;
    for ( ; i+31 < len; i += 32)
    {
        const ulong ii = len - 32 - i; // >= 0
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+ 0), vec4n_permute_3_2_1_0(vec4n_load_unaligned(vec2+ii+28))));
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+ 4), vec4n_permute_3_2_1_0(vec4n_load_unaligned(vec2+ii+24))));
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+ 8), vec4n_permute_3_2_1_0(vec4n_load_unaligned(vec2+ii+20))));
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+12), vec4n_permute_3_2_1_0(vec4n_load_unaligned(vec2+ii+16))));
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+16), vec4n_permute_3_2_1_0(vec4n_load_unaligned(vec2+ii+12))));
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+20), vec4n_permute_3_2_1_0(vec4n_load_unaligned(vec2+ii+ 8))));
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+24), vec4n_permute_3_2_1_0(vec4n_load_unaligned(vec2+ii+ 4))));
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+28), vec4n_permute_3_2_1_0(vec4n_load_unaligned(vec2+ii+ 0))));

        dp_hi = vec4n_add(dp_hi, vec4n_bit_shift_right(dp_lo, DOT_SPLIT_BITS));
        dp_lo = vec4n_bit_and(dp_lo, low_bits);
    }

    for ( ; i + 3 < len; i += 4)
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i), vec4n_permute_3_2_1_0(vec4n_load_unaligned(vec2+len-4-i))));

    dp_hi = vec4n_add(dp_hi, vec4n_bit_shift_right(dp_lo, DOT_SPLIT_BITS));
    dp_lo = vec4n_bit_and(dp_lo, low_bits);

    ulong hsum_lo = vec4n_horizontal_sum(dp_lo);
    const ulong hsum_hi = vec4n_horizontal_sum(dp_hi) + (hsum_lo >> DOT_SPLIT_BITS);
    hsum_lo &= DOT_SPLIT_MASK;

    for (; i < len; i++)
        hsum_lo += vec1[i] * vec2[len-1-i];

    ulong res;
    _NMOD_VEC_DOT_SPLIT_COMBINE(res, hsum_hi, hsum_lo, pow2_precomp, mod);
    return res;
}
#else  // defined(__AVX2__)
FLINT_STATIC_NOINLINE ulong
_dot2_split_rev_loop(nn_srcptr vec1, nn_srcptr vec2, slong len, ulong mod_n, ulong mod_ninv, flint_bitcnt_t mod_norm, ulong pow2_precomp)
{
    const nmod_t mod = {mod_n, mod_ninv, mod_norm};
#if NMOD_VEC_SIMD_NEON
    _NV_ASSUME(len < NMOD_VEC_DOT_NEON_REV_MIN_LEN);
#endif
    ulong res; slong i;
    _NMOD_VEC_DOT2_SPLIT(res, i, len, vec1[i], vec2[len-1-i], mod, pow2_precomp)
    return res;
}
#endif  // defined(__AVX2__)

ulong _nmod_vec_dot2_split_rev(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod, ulong pow2_precomp)
{
#if NMOD_VEC_SIMD_ZMM
    if (len >= NMOD_VEC_DOT_FOLD_ZMM_MIN_LEN && _NV_ZSRC_BOTH_ALIGNED(vec1, vec2 + len))
        return _dot2_split_zmm_rev(vec1, vec2, len, mod);
#endif
#if NMOD_VEC_SIMD_NEON
    if (len >= NMOD_VEC_DOT_NEON_REV_MIN_LEN)
        return _doth_neon_rev(vec1, vec2, len, _NV_MOD_ARGS(mod));
#endif
    return _dot2_split_rev_loop(vec1, vec2, len, _NV_MOD_ARGS(mod), pow2_precomp);
}
#endif  // FLINT_BITS == 64

#if !NMOD_VEC_SIMD_NEON
/* with AVX2 or AVX-512, below NMOD_VEC_DOT_HALF_REV_PEEL_LEN terms:
   unrolled completely */
FLINT_STATIC_NOINLINE ulong
_dot2_half_rev_loop(nn_srcptr vec1, nn_srcptr vec2, slong len, ulong mod_n, ulong mod_ninv, flint_bitcnt_t mod_norm)
{
    const nmod_t mod = {mod_n, mod_ninv, mod_norm};
#if NMOD_VEC_SIMD_ZMM || NMOD_VEC_SIMD_YMM
    _NV_ASSUME(len < NMOD_VEC_DOT_HALF_REV_PEEL_LEN);
#endif
    ulong res; slong i;
    _NMOD_VEC_DOT2_HALF(res, i, len, vec1[i], vec2[len-1-i], mod)
    return res;
}
#endif

#if NMOD_VEC_SIMD_ZMM || NMOD_VEC_SIMD_YMM
/* from NMOD_VEC_DOT_HALF_REV_PEEL_LEN terms to the kernel: the loop (none
   with AVX2 alone, where the two lengths are the same) */
FLINT_STATIC_NOINLINE ulong
_dot2_half_rev_loop_long(nn_srcptr vec1, nn_srcptr vec2, slong len, ulong mod_n, ulong mod_ninv, flint_bitcnt_t mod_norm)
{
    const nmod_t mod = {mod_n, mod_ninv, mod_norm};
    _NV_ASSUME(len >= NMOD_VEC_DOT_HALF_REV_PEEL_LEN);
    _NV_ASSUME(len < NMOD_VEC_DOT_HALF_REV_MIN_LEN);
    ulong res; slong i;
    _NMOD_VEC_DOT2_HALF(res, i, len, vec1[i], vec2[len-1-i], mod)
    return res;
}
#endif

ulong _nmod_vec_dot2_half_rev(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod)
{
#if NMOD_VEC_SIMD_ZMM || NMOD_VEC_SIMD_YMM
    if (len < NMOD_VEC_DOT_HALF_REV_PEEL_LEN)
        return _dot2_half_rev_loop(vec1, vec2, len, _NV_MOD_ARGS(mod));
#endif
#if NMOD_VEC_SIMD_ZMM
    if (len >= NMOD_VEC_DOT_HALF_REV_MIN_LEN)
        return _dot2_half_zmm_rev(vec1, vec2, len, mod);
#elif NMOD_VEC_SIMD_YMM
    if (len >= NMOD_VEC_DOT_HALF_REV_MIN_LEN)
        return _dotf_ymm_rev(vec1, vec2, len, mod, NMOD_VEC_DOT_HALF_FOLDS(mod.n));
#elif NMOD_VEC_SIMD_NEON
    if (len >= NMOD_VEC_DOT_NEON_REV_MIN_LEN)
        return _doth_neon_rev(vec1, vec2, len, _NV_MOD_ARGS(mod));
#endif
#if NMOD_VEC_SIMD_ZMM || NMOD_VEC_SIMD_YMM
    return _dot2_half_rev_loop_long(vec1, vec2, len, _NV_MOD_ARGS(mod));
#elif NMOD_VEC_SIMD_NEON
    /* the loop of _DOT2 inline, as in _nmod_vec_dot2_half */
    {
        ulong res; slong i;
        _NMOD_VEC_DOT2(res, i, len, vec1[i], vec2[len-1-i], mod)
        return res;
    }
#else
    return _dot2_half_rev_loop(vec1, vec2, len, _NV_MOD_ARGS(mod));
#endif
}

FLINT_STATIC_NOINLINE ulong
_dot2_rev_loop(nn_srcptr vec1, nn_srcptr vec2, slong len, ulong mod_n, ulong mod_ninv, flint_bitcnt_t mod_norm)
{
    const nmod_t mod = {mod_n, mod_ninv, mod_norm};
    ulong res; slong i;
    _NMOD_VEC_DOT2(res, i, len, vec1[i], vec2[len-1-i], mod)
    return res;
}

ulong _nmod_vec_dot2_rev(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod)
{
    _DOT2_KERNELS(_rev, vec1, vec2, len, mod)
    return _dot2_rev_loop(vec1, vec2, len, _NV_MOD_ARGS(mod));
}

FLINT_STATIC_NOINLINE ulong
_dot3_acc_rev_loop(nn_srcptr vec1, nn_srcptr vec2, slong len, ulong mod_n, ulong mod_ninv, flint_bitcnt_t mod_norm)
{
    const nmod_t mod = {mod_n, mod_ninv, mod_norm};
    ulong res; slong i;
    _NMOD_VEC_DOT3_ACC(res, i, len, vec1[i], vec2[len-1-i], mod)
    return res;
}

ulong _nmod_vec_dot3_acc_rev(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod)
{
    _DOT3_KERNELS(_rev, vec1, vec2, len, mod)
    return _dot3_acc_rev_loop(vec1, vec2, len, _NV_MOD_ARGS(mod));
}

FLINT_STATIC_NOINLINE ulong
_dot3_rev_loop(nn_srcptr vec1, nn_srcptr vec2, slong len, ulong mod_n, ulong mod_ninv, flint_bitcnt_t mod_norm)
{
    const nmod_t mod = {mod_n, mod_ninv, mod_norm};
    ulong res; slong i;
    _NMOD_VEC_DOT3(res, i, len, vec1[i], vec2[len-1-i], mod)
    return res;
}

ulong _nmod_vec_dot3_rev(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod)
{
    _DOT3_KERNELS(_rev, vec1, vec2, len, mod)
    return _dot3_rev_loop(vec1, vec2, len, _NV_MOD_ARGS(mod));
}

/*-----------------------------------------------*/
/*   dot product ptr: vec1[i] * vec2[i][offset]  */
/*-----------------------------------------------*/

ulong _nmod_vec_dot_pow2_ptr(nn_srcptr vec1, const nn_ptr * vec2, slong offset, slong len, nmod_t mod)
{
    ulong res; slong i;
    _NMOD_VEC_DOT1(res, i, len, vec1[i], vec2[i][offset], mod)
    return res;
}

ulong _nmod_vec_dot1_ptr(nn_srcptr vec1, const nn_ptr * vec2, slong offset, slong len, nmod_t mod)
#if defined(__AVX2__) && FLINT_BITS == 64
{
    vec4n dp = vec4n_zero();

    slong i = 0;
    for ( ; i+31 < len; i += 32)
    {
        vec4n vec2_4n;
        vec2_4n = vec4n_set_n4(vec2[i+ 0][offset], vec2[i+ 1][offset], vec2[i+ 2][offset], vec2[i+ 3][offset]);
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+ 0), vec2_4n));
        vec2_4n = vec4n_set_n4(vec2[i+ 4][offset], vec2[i+ 5][offset], vec2[i+ 6][offset], vec2[i+ 7][offset]);
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+ 4), vec2_4n));
        vec2_4n = vec4n_set_n4(vec2[i+ 8][offset], vec2[i+ 9][offset], vec2[i+10][offset], vec2[i+11][offset]);
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+ 8), vec2_4n));
        vec2_4n = vec4n_set_n4(vec2[i+12][offset], vec2[i+13][offset], vec2[i+14][offset], vec2[i+15][offset]);
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+12), vec2_4n));
        vec2_4n = vec4n_set_n4(vec2[i+16][offset], vec2[i+17][offset], vec2[i+18][offset], vec2[i+19][offset]);
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+16), vec2_4n));
        vec2_4n = vec4n_set_n4(vec2[i+20][offset], vec2[i+21][offset], vec2[i+22][offset], vec2[i+23][offset]);
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+20), vec2_4n));
        vec2_4n = vec4n_set_n4(vec2[i+24][offset], vec2[i+25][offset], vec2[i+26][offset], vec2[i+27][offset]);
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+24), vec2_4n));
        vec2_4n = vec4n_set_n4(vec2[i+28][offset], vec2[i+29][offset], vec2[i+30][offset], vec2[i+31][offset]);
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i+28), vec2_4n));
    }

    for ( ; i + 3 < len; i += 4)
    {
        vec4n vec2_4n = vec4n_set_n4(vec2[i+0][offset], vec2[i+1][offset], vec2[i+2][offset], vec2[i+3][offset]);
        dp = vec4n_add(dp, vec4n_mul(vec4n_load_unaligned(vec1+i), vec2_4n));
    }

    ulong res = vec4n_horizontal_sum(dp);

    for (; i < len; i++)
        res += vec1[i] * vec2[i][offset];

    NMOD_RED(res, res, mod);
    return res;
}
#else  // if defined(__AVX2__) && FLINT_BITS == 64
{
    ulong res; slong i;
    _NMOD_VEC_DOT1(res, i, len, vec1[i], vec2[i][offset], mod)
    return res;
}
#endif  // if defined(__AVX2__) && FLINT_BITS == 64

#if FLINT_BITS == 64
ulong _nmod_vec_dot2_split_ptr(nn_srcptr vec1, const nn_ptr * vec2, slong offset, slong len, nmod_t mod, ulong pow2_precomp)
#if defined(__AVX2__)
{
    const vec4n low_bits = vec4n_set_n(DOT_SPLIT_MASK);
    vec4n dp_lo = vec4n_zero();
    vec4n dp_hi = vec4n_zero();

    slong i = 0;
    for ( ; i+31 < len; i += 32)
    {
        vec4n vec2_4n;
        vec2_4n = vec4n_set_n4(vec2[i+ 0][offset], vec2[i+ 1][offset], vec2[i+ 2][offset], vec2[i+ 3][offset]);
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+ 0), vec2_4n));
        vec2_4n = vec4n_set_n4(vec2[i+ 4][offset], vec2[i+ 5][offset], vec2[i+ 6][offset], vec2[i+ 7][offset]);
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+ 4), vec2_4n));
        vec2_4n = vec4n_set_n4(vec2[i+ 8][offset], vec2[i+ 9][offset], vec2[i+10][offset], vec2[i+11][offset]);
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+ 8), vec2_4n));
        vec2_4n = vec4n_set_n4(vec2[i+12][offset], vec2[i+13][offset], vec2[i+14][offset], vec2[i+15][offset]);
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+12), vec2_4n));
        vec2_4n = vec4n_set_n4(vec2[i+16][offset], vec2[i+17][offset], vec2[i+18][offset], vec2[i+19][offset]);
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+16), vec2_4n));
        vec2_4n = vec4n_set_n4(vec2[i+20][offset], vec2[i+21][offset], vec2[i+22][offset], vec2[i+23][offset]);
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+20), vec2_4n));
        vec2_4n = vec4n_set_n4(vec2[i+24][offset], vec2[i+25][offset], vec2[i+26][offset], vec2[i+27][offset]);
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+24), vec2_4n));
        vec2_4n = vec4n_set_n4(vec2[i+28][offset], vec2[i+29][offset], vec2[i+30][offset], vec2[i+31][offset]);
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i+28), vec2_4n));

        dp_hi = vec4n_add(dp_hi, vec4n_bit_shift_right(dp_lo, DOT_SPLIT_BITS));
        dp_lo = vec4n_bit_and(dp_lo, low_bits);
    }

    for ( ; i + 3 < len; i += 4)
    {
        vec4n vec2_4n = vec4n_set_n4(vec2[i+0][offset], vec2[i+1][offset], vec2[i+2][offset], vec2[i+3][offset]);
        dp_lo = vec4n_add(dp_lo, vec4n_mul(vec4n_load_unaligned(vec1+i), vec2_4n));
    }

    dp_hi = vec4n_add(dp_hi, vec4n_bit_shift_right(dp_lo, DOT_SPLIT_BITS));
    dp_lo = vec4n_bit_and(dp_lo, low_bits);

    ulong hsum_lo = vec4n_horizontal_sum(dp_lo);
    const ulong hsum_hi = vec4n_horizontal_sum(dp_hi) + (hsum_lo >> DOT_SPLIT_BITS);
    hsum_lo &= DOT_SPLIT_MASK;

    for (; i < len; i++)
        hsum_lo += vec1[i] * vec2[i][offset];

    ulong res;
    _NMOD_VEC_DOT_SPLIT_COMBINE(res, hsum_hi, hsum_lo, pow2_precomp, mod);
    return res;
}
#else  // defined(__AVX2__)
{
    ulong res; slong i;
#if defined(NMOD_VEC_DOT2_SPLIT_MAX_LEN)
    /* AArch64: _DOT2 from this length (nmod_vec.h); a copy of its loop
       here took 1.05-1.15x longer at 256-768 terms (Apple M4) */
    if (len >= NMOD_VEC_DOT2_SPLIT_MAX_LEN)
        return _nmod_vec_dot2_ptr(vec1, vec2, offset, len, mod);
#endif
    _NMOD_VEC_DOT2_SPLIT(res, i, len, vec1[i], vec2[i][offset], mod, pow2_precomp)
    return res;
}
#endif  // defined(__AVX2__)
#endif  // FLINT_BITS == 64

ulong _nmod_vec_dot2_half_ptr(nn_srcptr vec1, const nn_ptr * vec2, slong offset, slong len, nmod_t mod)
{
#if defined(NMOD_VEC_DOT2_SPLIT_MAX_LEN)
    /* AArch64: _DOT2 at every length (nmod_vec.h), as in the split form */
    return _nmod_vec_dot2_ptr(vec1, vec2, offset, len, mod);
#else
    ulong res; slong i;
    _NMOD_VEC_DOT2_HALF(res, i, len, vec1[i], vec2[i][offset], mod)
    return res;
#endif
}

ulong _nmod_vec_dot2_ptr(nn_srcptr vec1, const nn_ptr * vec2, slong offset, slong len, nmod_t mod)
{
    ulong res; slong i;
    _NMOD_VEC_DOT2(res, i, len, vec1[i], vec2[i][offset], mod)
    return res;
}

ulong _nmod_vec_dot3_acc_ptr(nn_srcptr vec1, const nn_ptr * vec2, slong offset, slong len, nmod_t mod)
{
    ulong res; slong i;
    _NMOD_VEC_DOT3_ACC(res, i, len, vec1[i], vec2[i][offset], mod)
    return res;
}

ulong _nmod_vec_dot3_ptr(nn_srcptr vec1, const nn_ptr * vec2, slong offset, slong len, nmod_t mod)
{
    ulong res; slong i;
    _NMOD_VEC_DOT3(res, i, len, vec1[i], vec2[i][offset], mod)
    return res;
}

/*----------------------------------------*/
/* notes concerning the different methods */
/*----------------------------------------*/

// Why no vectorization in the general NMOD_VEC_DOT macro?
// attempts at vectorized versions (2024-06-16, for methods _DOT1,
// _DOT2_SPLIT) did not show an advantage except in "regular" cases where
// memory accesses are fast (typically, expr = v[i] or expr = v[len - 1 -i]).
// For these, there is dedicated code anyway.

// 2024-06-16 _DOT2_HALF is slightly faster than _DOT2
// 2024-06-16 _DOT3_ACC is slightly faster than _DOT3

// 3 limbs, conditions mod.n <= UWORD(6521908912666391107):
// we can accumulate 8 terms if n == mod.n is such that
//      8 * (n-1)**2 < 2**(2*FLINT_BITS), this is equivalent to
//      n <= ceil(sqrt(2**(2*FLINT_BITS-3)))

/*---------------------------------------------*/
/* dot product for small modulus via splitting */
/*---------------------------------------------*/

// in short: with current DOT_SPLIT_BITS value 56,
// -> modulus n up to about 2**30.5
//       (more precisely, n <= 1515531528)
// -> no practical constraint on the length: len * (n-1)**2 < 2**s * (2**64 - 1),
//    i.e. len < 2**59 roughly, see (C1); the fold and h32 kernels, which
//    split at 32 bits, need len <= 2**32 (see the top of this file)

// APPROACH:
//
// Let n = mod.n, s = DOT_SPLIT_BITS
// As input, take pow2_precomp == 2**s % n
//
// -> avoiding modular reductions altogether, compute dp_lo and dp_hi such that
// the dot product without modular reduction is dp  =  dp_lo + 2**s * dp_hi
// -> finally, compute (dp_lo + pow2_precomp * dp_hi)  %  n, as a two-word
//    integer: since pow2_precomp < n its high word is < n, so a single
//    NMOD_RED2 suffices, and a one-word NMOD_RED when the high word is 0
//    (see _NMOD_VEC_DOT_SPLIT_COMBINE)
// -> done through repeating this: accumulate a few terms,
// move higher bits to dp_hi and keep lower ones in dp_lo

// PARAMETER CONSTRAINTS:
//
// 2024-06-16: currently, the code accumulates 8 terms as this showed slightly better performance
//
// -> constraint (C0-8):
// if we accumulate 8 terms (each a product of two integers reduced modulo n)
// on top of an s-bit integer, we require
//     2**s - 1 + 8 * (n-1)**2  <  2**64
// so one can take any modulus with
//     n <= 1 + floor(sqrt(2**61 - 2**(s-3)))
// in particular, n-1 < 2**30.5, (n-1)**2 < 2**61, (n-1)**3 < 2**91.5
//
// -> constraint (C0-4):
// similarly, if we accumulate 4 terms on top of an s-bit integer, we require
//     2**s - 1 + 4 * (n-1)**2  <  2**64
// so one can take any modulus with
//     n <= 1 + floor(sqrt(2**62 - 2**(s-2)))
// in particular, n-1 < 2**30.5, (n-1)**2 < 2**61, (n-1)**3 < 2**91.5
//
// -> constraint (C1):
// in the above representation of dp we will use a ulong for dp_hi,
// so we require      len * (n-1)**2 <= 2**s * (2**64 - 1)
// with s = 56 and n <= 1515531528, this means len < 2**59 roughly
//
// -> former constraint (C2), no longer needed:
// up to October 2026 the final value dp_lo + pow2_precomp * dp_hi was
// computed in a single word, which required
//     len * (n-1)**3 + t * (n-1)**2 * 2**s < 2**s * (2**64 + 1 - 2**s)
// where t is the number of products added to dp_lo after the last fold
// (t = 7 for the scalar code, t = 3 for the AVX2 code); _nmod_vec_dot_params
// then fell back to _DOT2 for longer vectors (len > 47546087 at
// n = 1515531528). The table below is kept for reference on the choice of
// s; its length columns are now irrelevant.
//
// sage: for s in range(40,64):
// ....:     nmax8 = 1 + floor(sqrt(2**61 - 2**(s-3)))             # (C0-8)
// ....:     nmax4 = 1 + floor(sqrt(2**62 - 2**(s-2)))             # (C0-4)
// ....:     lenmax4 = floor(2**s * (2**64 - 1) / (nmax4-1)**2)     # (C1)
// ....:     lenmax4_bis = ceil(2**s * (2**64 + 1 - 2**s) / (nmax4-1)**3) - 1       # (C2)
// ....:     lenmax8 = floor(2**s * (2**64 - 1) / (nmax8-1)**2)     # (C1)
// ....:     lenmax8_bis = ceil(2**s * (2**64 + 1 - 2**s) / (nmax8-1)**3) - 1       # (C2)
// ....:     print(f"{s}\t{nmax8.nbits()}\t{nmax8}\t{lenmax8_bis}\t{nmax4}\t{lenmax4_bis}")
// ....:
// s       nbits   nmax8          (C2) for nmax8    nmax4           (C2) for nmax4
// 40      31      1518500205      5792             2147483584      2048
// 41      31      1518500160      11585            2147483520      4096
// 42      31      1518500069      23170            2147483392      8192
// 43      31      1518499888      46340            2147483136      16384
// 44      31      1518499526      92681            2147482624      32768
// 45      31      1518498802      185363           2147481600      65536
// 46      31      1518497354      370728           2147479552      131072
// 47      31      1518494458      741458           2147475456      262145
// 48      31      1518488665      1482921          2147467264      524292
// 49      31      1518477080      2965866          2147450880      1048592
// 50      31      1518453909      5931822          2147418111      2097216
// 51      31      1518407566      11864007         2147352572      4194560
// 52      31      1518314875      23729463         2147221488      8389632
// 53      31      1518129478      47464722         2146959296      16781313
// 54      31      1517758614      94952640         2146434816      33570828
// 55      31      1517016615      189998167        2145385471      67174496
// 56      31      1515531528      380368697        2143285240      134480642
// 57      31      1512556978      762233438        2139078592      269490216
// 58      31      1506590261      1530504392       2130640379      541115017
// 59      31      1494585366      3085595597       2113662895      1090922784
// 60      31      1470281545      6273201268       2079292102      2217911575
// 61      31      1420426920      12986760413      2008787014      4591513178
// 62      31      1315059793      28054608908      1859775394      9918802104
// 63      31      1073741825      68719476736      1518500250      24296004047

