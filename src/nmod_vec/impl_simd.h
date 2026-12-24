/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Private helpers of the SIMD kernels of nmod_vec (reduce.c, ...): the
    instruction sets they use, chosen at compile time from the compiler's
    macros as in nmod_vec.h (so no SIMD code in public headers), and their
    common operations.

    Notation: n of nu bits, 2^(nu - 1) <= n < 2^nu, and
    m = floor((2^(nu + 63) - 1) / n) = 2^63 + floor(ninv / 2),
    the constant of the Barrett step of NMOD_RED; its top half m >> 32 gives
    the quotients of the kernels for nu >= 33, and its shifts the constants of
    those below.

    _nmod_vec_add, _sub and _neg have no kernels: the compilers vectorize
    their loops, and hand-written kernels gained only 1.0-1.2x on long
    vectors and 1.2-1.5x on short ones (Nov 2026).
*/

#ifndef NMOD_VEC_IMPL_SIMD_H
#define NMOD_VEC_IMPL_SIMD_H

#include <stdint.h>
#include "flint.h"
#include "nmod.h"
#include "nmod_vec.h"

#if FLINT_BITS == 64 \
        && !defined(FLINT_MACHINE_VECTORS_FORCE_GENERIC) \
        && !defined(FLINT_MACHINE_VECTORS_STRICT_C)
# if defined(__AVX512F__) && defined(__AVX512DQ__) && defined(__AVX512VL__)
#  define NMOD_VEC_SIMD_ZMM 1
# endif
# if defined(__AVX2__)
#  define NMOD_VEC_SIMD_YMM 1
# endif
# if defined(__ARM_NEON) && defined(__aarch64__)
#  define NMOD_VEC_SIMD_NEON 1
# endif
#endif

#ifndef NMOD_VEC_SIMD_ZMM
# define NMOD_VEC_SIMD_ZMM 0
#endif
#ifndef NMOD_VEC_SIMD_YMM
# define NMOD_VEC_SIMD_YMM 0
#endif
#ifndef NMOD_VEC_SIMD_NEON
# define NMOD_VEC_SIMD_NEON 0
#endif

/* AVX-512 extensions used where present */
#if NMOD_VEC_SIMD_ZMM && defined(__AVX512IFMA__)
# define NMOD_VEC_SIMD_IFMA 1
#else
# define NMOD_VEC_SIMD_IFMA 0
#endif
#if NMOD_VEC_SIMD_ZMM && defined(__AVX512VBMI2__)
# define NMOD_VEC_SIMD_VBMI2 1
#else
# define NMOD_VEC_SIMD_VBMI2 0
#endif

#if NMOD_VEC_SIMD_ZMM || NMOD_VEC_SIMD_YMM
# include <immintrin.h>
#endif
#if NMOD_VEC_SIMD_NEON
# include <arm_neon.h>
#endif

/* NMOD_VEC_SIMD_MIN_LEN, NMOD_VEC_SIMD_SCALAR_MAX_BITS (nmod_vec.h): doc: nmod_vec/simd */
#if (NMOD_VEC_SIMD_ZMM && NMOD_VEC_SIMD_MIN_LEN != FLINT_NMOD_VEC_AVX512_MIN_LEN) \
        || NMOD_VEC_SIMD_ZMM != (NMOD_VEC_SIMD_SCALAR_MAX_BITS(0) == 63) \
        || (NMOD_VEC_SIMD_YMM || NMOD_VEC_SIMD_NEON) != (NMOD_VEC_SIMD_SCALAR_MAX_BITS(0) != 0)
# error "the conditions of the macros of nmod_vec.h and of the kernels differ"
#endif

/* the bits of n for which _nmod_vec_mul and _nmod_vec_reduce have a
   kernel: 2 to NMOD_VEC_SIMD_MUL_MAX_BITS, and from NMOD_VEC_SIMD_REDUCE_MIN_BITS */
#if NMOD_VEC_SIMD_ZMM
# define NMOD_VEC_SIMD_MUL_MAX_BITS 62
#else
# define NMOD_VEC_SIMD_MUL_MAX_BITS 50
#endif
#if NMOD_VEC_SIMD_NEON
# define NMOD_VEC_SIMD_REDUCE_MIN_BITS 6
#else
# define NMOD_VEC_SIMD_REDUCE_MIN_BITS 2
#endif

/*
    The dispatchers test the length and the size of n, then call the kernels
    out of line (FLINT_STATIC_NOINLINE), so that calls running the scalar
    code skip the kernels' setup: inline, it made the dispatchers save up
    to five registers on entry, and short calls without a kernel ran at
    0.77-0.89x a direct call of the scalar code (AVX2, Nov 2026).
*/

/* the constant m above */
#define NMOD_VEC_SIMD_M(mod) ((UWORD(1) << 63) | ((mod).ninv >> 1))

/* for the scalar tails of the AVX2 and NEON kernels: clang would vectorize
   them, which costs more than it saves on at most 3 entries */
#if defined(__clang__)
# define NMOD_VEC_NO_VECTORIZE _Pragma("clang loop vectorize(disable)")
#else
# define NMOD_VEC_NO_VECTORIZE
#endif

/*
    The scalar loops of 63-64 bits (_nmod_vec_mul, scalar_mul, the generic
    scalar_addmul) reduce as NMOD_MUL_PRENORM, NMOD_MUL_FULLWORD and
    nmod_addmul of nmod.h, but with __builtin_unpredictable on the two
    corrections. For some x86 targets (Ice Lake, Cascade Lake, x86-64-v3,
    none), clang's cmov converter turns these corrections into branches,
    which mispredict on most moduli. With the hint, at 64-1024 entries, three
    of five moduli of 62-64 bits ran 2.2-3.5x faster, within 12% of gcc's
    code, and the two just below 2^63 and 2^64, where the corrections are
    rare, 12-23% slower (clang 19, Ice Lake and Cascade Lake, Dec 2026); no
    change on Zen 4, Sapphire Rapids and Apple M4. nmod.h keeps its macros,
    where the hint lost on Zen 4 in the callers (Nov 2026). Without the
    hint, the generic scalar_addmul keeps nmod_addmul (see _NV_ADDMUL).
*/
#if defined(__clang__) && defined(__has_builtin)
# if __has_builtin(__builtin_unpredictable)
#  define _NV_UNPREDICTABLE(x) __builtin_unpredictable(x)
#  define _NV_HAVE_UNPREDICTABLE 1
# endif
#endif
#ifndef _NV_UNPREDICTABLE
# define _NV_UNPREDICTABLE(x) (x)
#endif

/* res = a b mod n, b < n shifted left by norm (mod.norm for
   NMOD_MUL_PRENORM, 0 for NMOD_MUL_FULLWORD when mod.norm = 0) */
#define _NV_MUL_PRENORM(res, a, b, mod, norm)                               \
    do {                                                                    \
        ulong q0xx, q1xx, rxx, p_hixx, p_loxx;                              \
        const ulong nxx = (mod).n << (norm);                                \
        umul_ppmm(p_hixx, p_loxx, (a), (b));                                \
        umul_ppmm(q1xx, q0xx, (mod).ninv, p_hixx);                          \
        add_ssaaaa(q1xx, q0xx, q1xx, q0xx, p_hixx, p_loxx);                 \
        rxx = p_loxx - (q1xx + 1) * nxx;                                    \
        if (_NV_UNPREDICTABLE(rxx > q0xx))                                  \
            rxx += nxx;                                                     \
        (res) = (_NV_UNPREDICTABLE(rxx < nxx) ? rxx : rxx - nxx) >> (norm); \
    } while (0)

/*
    res = s + a b mod n for s, a, b < n (nmod_addmul). Without the hint,
    nmod_addmul itself: gcc compiles the rare last correction of its
    NMOD_RED2 as a branch (FLINT_UNLIKELY), and that of the macro below as
    a conditional move, which made the 64-bit scalar_addmul 1.15-1.17x
    slower at 256-1024 entries (Sapphire Rapids, gcc 13, Dec 2026).
*/
#if !defined(_NV_HAVE_UNPREDICTABLE)
#define _NV_ADDMUL(res, s, a, b, mod)                                       \
    do {                                                                    \
        (res) = nmod_addmul((s), (a), (b), (mod));                          \
    } while (0)
#else
#define _NV_ADDMUL(res, s, a, b, mod)                                       \
    do {                                                                    \
        ulong hixx, loxx, q0xx, q1xx, rxx, u1xx, u0xx;                      \
        const ulong nxx = (mod).n << (mod).norm;                            \
        umul_ppmm(hixx, loxx, (a), (b));                                    \
        add_ssaaaa(hixx, loxx, hixx, loxx, UWORD(0), (s));                  \
        u1xx = (hixx << (mod).norm) + (((mod).norm == 0) ? UWORD(0)         \
                                    : loxx >> (FLINT_BITS - (mod).norm));   \
        u0xx = loxx << (mod).norm;                                          \
        umul_ppmm(q1xx, q0xx, (mod).ninv, u1xx);                            \
        add_ssaaaa(q1xx, q0xx, q1xx, q0xx, u1xx, u0xx);                     \
        rxx = u0xx - (q1xx + 1) * nxx;                                      \
        if (_NV_UNPREDICTABLE(rxx > q0xx))                                  \
            rxx += nxx;                                                     \
        (res) = (_NV_UNPREDICTABLE(rxx < nxx) ? rxx : rxx - nxx)            \
                    >> (mod).norm;                                          \
    } while (0)
#endif

/* the length from which the loops peel to an aligned output (below) */
#define NMOD_VEC_SIMD_PEEL_MIN 128

/* AVX-512 ****************************************************************/

#if NMOD_VEC_SIMD_ZMM

#define _nv_zmm_set1(x) _mm512_set1_epi64((long long) (x))
#define _nv_zmm_ld(p) _mm512_loadu_si512((const void *) (p))
#define _nv_zmm_st(p, x) _mm512_storeu_si512((void *) (p), (x))
/* masked load (zeros in the other lanes) and store of t < 8 entries */
#define _nv_zmm_mask(t) ((__mmask8) ((1u << (t)) - 1))
#define _nv_zmm_mld(k, p) _mm512_maskz_loadu_epi64((k), (const void *) (p))
#define _nv_zmm_mst(p, k, x) _mm512_mask_storeu_epi64((void *) (p), (k), (x))

/* a >= b ? a - b : a, for any a and b > 0 */
FLINT_FORCE_INLINE __m512i _nv_zmm_csub(__m512i a, __m512i b)
{
    return _mm512_min_epu64(a, _mm512_sub_epi64(a, b));
}

/*
    The loops of the AVX-512 kernels. From NMOD_VEC_SIMD_PEEL_MIN entries,
    when the output is not 64-byte aligned and every vector has the same
    offset modulo 64 bytes, one masked step first does the entries up to the
    next 64-byte boundary, then the pointers are advanced: the main loop
    then loads and stores whole cache lines (vectors 16 bytes past a
    boundary, Ice Lake, Cascade Lake and Zen 4, Nov 2026: 1.01-1.09x on
    average over the kernels, up to 1.4-1.7x). With different offsets
    nothing is peeled: aligning the output alone lost up to 16%. Advancing the
    pointers keeps the main loop as without peeling, and the unroll pragma has
    clang unroll it as it does without peeling (with the loop starting at the
    peeled index instead, clang 19 did not unroll it: 3-12% slower on aligned
    data). The length is tested first, so that short vectors skip all of this
    (4-32 entries: 0.88-0.96x otherwise). The last len mod 8 entries are one
    masked step.  STEP1(x) and STEP2(x, y) are expressions of the vectors of
    entries; the macros advance r, a, b and decrease len, so they take local
    copies.
*/
#define _NV_ZMM_SAME64(p, q) (((((uintptr_t) (p)) ^ ((uintptr_t) (q))) & 63) == 0)
#define _NV_ZMM_PEEL_H(r) ((slong) (((-(uintptr_t) (r)) & 63) >> 3))

#if defined(__clang__)
# define _NV_ZMM_UNROLL _Pragma("clang loop unroll_count(4)")
#else
# define _NV_ZMM_UNROLL
#endif

#define _NV_ZMM_LOOP1(STEP1, r, a, len) \
    do { \
        slong _i; \
        if ((len) >= NMOD_VEC_SIMD_PEEL_MIN) \
        { \
            slong _h = _NV_ZMM_PEEL_H(r); \
            if (_h != 0 && _NV_ZMM_SAME64(r, a)) \
            { \
                __mmask8 _k = _nv_zmm_mask(_h); \
                _nv_zmm_mst((r), _k, STEP1(_nv_zmm_mld(_k, (a)))); \
                (r) += _h; (a) += _h; (len) -= _h; \
            } \
        } \
        _NV_ZMM_UNROLL \
        for (_i = 0; _i + 8 <= (len); _i += 8) \
            _nv_zmm_st((r) + _i, STEP1(_nv_zmm_ld((a) + _i))); \
        if (_i < (len)) \
        { \
            __mmask8 _k = _nv_zmm_mask((len) - _i); \
            _nv_zmm_mst((r) + _i, _k, STEP1(_nv_zmm_mld(_k, (a) + _i))); \
        } \
    } while (0)

#define _NV_ZMM_LOOP2(STEP2, r, a, b, len) \
    do { \
        slong _i; \
        if ((len) >= NMOD_VEC_SIMD_PEEL_MIN) \
        { \
            slong _h = _NV_ZMM_PEEL_H(r); \
            if (_h != 0 && _NV_ZMM_SAME64(r, a) && _NV_ZMM_SAME64(r, b)) \
            { \
                __mmask8 _k = _nv_zmm_mask(_h); \
                _nv_zmm_mst((r), _k, STEP2(_nv_zmm_mld(_k, (a)), _nv_zmm_mld(_k, (b)))); \
                (r) += _h; (a) += _h; (b) += _h; (len) -= _h; \
            } \
        } \
        _NV_ZMM_UNROLL \
        for (_i = 0; _i + 8 <= (len); _i += 8) \
            _nv_zmm_st((r) + _i, STEP2(_nv_zmm_ld((a) + _i), _nv_zmm_ld((b) + _i))); \
        if (_i < (len)) \
        { \
            __mmask8 _k = _nv_zmm_mask((len) - _i); \
            _nv_zmm_mst((r) + _i, _k, STEP2(_nv_zmm_mld(_k, (a) + _i), _nv_zmm_mld(_k, (b) + _i))); \
        } \
    } while (0)

/* the same for the products by a scalar: STEPS(x) is the product of the
   entries x of vec, and with add the entries s of r are added, the sum
   corrected by csub with SN (n) */
#define _NV_ZMM_SADD(t, r, add, SN) \
    ((add) ? _nv_zmm_csub(_mm512_add_epi64((t), _nv_zmm_ld(r)), (SN)) : (t))
#define _NV_ZMM_SADDM(t, r, k, add, SN) \
    ((add) ? _nv_zmm_csub(_mm512_add_epi64((t), _nv_zmm_mld((k), (r))), (SN)) : (t))

#define _NV_ZMM_SLOOP(STEPS, r, a, len, add, SN) \
    do { \
        slong _i; \
        if ((len) >= NMOD_VEC_SIMD_PEEL_MIN) \
        { \
            slong _h = _NV_ZMM_PEEL_H(r); \
            if (_h != 0 && _NV_ZMM_SAME64(r, a)) \
            { \
                __mmask8 _k = _nv_zmm_mask(_h); \
                __m512i _t = STEPS(_nv_zmm_mld(_k, (a))); \
                _nv_zmm_mst((r), _k, _NV_ZMM_SADDM(_t, (r), _k, (add), (SN))); \
                (r) += _h; (a) += _h; (len) -= _h; \
            } \
        } \
        _NV_ZMM_UNROLL \
        for (_i = 0; _i + 8 <= (len); _i += 8) \
        { \
            __m512i _t = STEPS(_nv_zmm_ld((a) + _i)); \
            _nv_zmm_st((r) + _i, _NV_ZMM_SADD(_t, (r) + _i, (add), (SN))); \
        } \
        if (_i < (len)) \
        { \
            __mmask8 _k = _nv_zmm_mask((len) - _i); \
            __m512i _t = STEPS(_nv_zmm_mld(_k, (a) + _i)); \
            _nv_zmm_mst((r) + _i, _k, _NV_ZMM_SADDM(_t, (r) + _i, _k, (add), (SN))); \
        } \
    } while (0)

/* the high word of x y, exact (4 products of 32-bit halves); yh = y with
   its halves swapped */
FLINT_FORCE_INLINE __m512i _nv_zmm_mulhi(__m512i x, __m512i y, __m512i yh)
{
    const __m512i lo = _mm512_set1_epi64(0xFFFFFFFF);
    __m512i xh = _mm512_shuffle_epi32(x, 0xB1);
    __m512i w0 = _mm512_mul_epu32(x, y);
    __m512i w1 = _mm512_mul_epu32(x, yh);
    __m512i w2 = _mm512_mul_epu32(xh, y);
    __m512i w3 = _mm512_mul_epu32(xh, yh);
    __m512i s1 = _mm512_add_epi64(w1, _mm512_srli_epi64(w0, 32));
    __m512i s2 = _mm512_add_epi64(w2, _mm512_and_si512(s1, lo));
    return _mm512_add_epi64(_mm512_add_epi64(w3, _mm512_srli_epi64(s1, 32)),
                            _mm512_srli_epi64(s2, 32));
}

/* the high word of x y minus 0, 1 or 2 (3 products: the product of the
   low halves and the carries of the low word are left out) */
FLINT_FORCE_INLINE __m512i _nv_zmm_mulhi_lazy(__m512i x, __m512i y, __m512i yh)
{
    __m512i xh = _mm512_shuffle_epi32(x, 0xB1);
    __m512i w1 = _mm512_mul_epu32(x, yh);
    __m512i w2 = _mm512_mul_epu32(xh, y);
    __m512i w3 = _mm512_mul_epu32(xh, yh);
    return _mm512_add_epi64(w3, _mm512_add_epi64(_mm512_srli_epi64(w1, 32),
                                                 _mm512_srli_epi64(w2, 32)));
}

/* the full product: returns the high word, the low one in *lo */
FLINT_FORCE_INLINE __m512i _nv_zmm_mul_full(__m512i x, __m512i y, __m512i * lo)
{
    const __m512i lm = _mm512_set1_epi64(0xFFFFFFFF);
    __m512i xh = _mm512_shuffle_epi32(x, 0xB1);
    __m512i yh = _mm512_shuffle_epi32(y, 0xB1);
    __m512i w0 = _mm512_mul_epu32(x, y);
    __m512i w1 = _mm512_mul_epu32(x, yh);
    __m512i w2 = _mm512_mul_epu32(xh, y);
    __m512i w3 = _mm512_mul_epu32(xh, yh);
    __m512i s1 = _mm512_add_epi64(w1, _mm512_srli_epi64(w0, 32));
    __m512i s2 = _mm512_add_epi64(w2, _mm512_and_si512(s1, lm));
    *lo = _mm512_or_si512(_mm512_slli_epi64(s2, 32), _mm512_and_si512(w0, lm));
    return _mm512_add_epi64(_mm512_add_epi64(w3, _mm512_srli_epi64(s1, 32)),
                            _mm512_srli_epi64(s2, 32));
}

/*
    The vector sources of the 512-bit dot kernels (dot.c, dot_u52.c): the
    vectors of vec1 and vec2 at entry k, in mode 0 vec2[k + j], in mode 1
    vec2[len - 1 - k - j], and in mode 2 by aligned loads. In mode 2,
    _nv_zsrc_init returns the number h < 8 of head entries, which the kernel
    does with masked loads, so that vec1 + h is on a 64-byte boundary; vec2
    + h is read from the 64-byte boundary b2 at or below it, d words lower,
    and when d != 0 the vector at k is rebuilt from the blocks at b2 + k and
    b2 + k + 8 by one vpermt2q, the second block becoming the first of the
    next vector, so k advances by 8 at each call. The first block, at b2,
    is loaded with its lanes below d masked: when h < d, they lie before
    the start of vec2. A kernel in mode 2 with d != 0 stops its full
    vectors one vector early (_nv_zsrc_stop) and does the last 8 to 15
    entries as tails (_nv_zsrc_tail, then _nv_zsrc_advance after a tail of
    8), whose block loads are masked: nothing outside vec1 and vec2 is
    read. Aligned loads from 256 terms, when vec1 and vec2 are
    not both on 64-byte boundaries, against plain loads (Dec 2026): 1.18-2.41x
    on Ice Lake, 1.06-1.72x on Cascade Lake, 0.90-1.60x on Zen 4; 0.53-1.84x
    at 64-128 terms; level when both are aligned.
*/
#define NMOD_VEC_DOT_ALIGN_MIN_LEN 256
#define _NV_ZSRC_BOTH_ALIGNED(v1, v2) \
        (((((uintptr_t) (v1)) | ((uintptr_t) (v2))) & 63) == 0)
#define _NV_ZSRC_ALIGN(v1, v2, len) ((len) >= NMOD_VEC_DOT_ALIGN_MIN_LEN \
        && !_NV_ZSRC_BOTH_ALIGNED(v1, v2))

typedef struct
{
    const ulong * v1;
    const ulong * v2;
    const ulong * b2;
    slong len;   /* entries from v1 (after the head in mode 2) */
    __m512i idx, prev;
    int d;
}
_nv_zsrc;

#define _NV_ZMASK(t) ((__mmask8) ((1u << (t)) - 1))

FLINT_FORCE_INLINE slong
_nv_zsrc_init(_nv_zsrc * s, const ulong * v1, const ulong * v2, slong len, int mode)
{
    slong h = 0;

    s->idx = s->prev = _mm512_setzero_si512();
    s->d = 0;
    if (mode == 2)
    {
        h = FLINT_MIN(len, (slong) (((-(uintptr_t) v1) & 63) >> 3));
        v1 += h;
        v2 += h;
        len -= h;
        s->d = (int) ((((uintptr_t) v2) & 63) >> 3);
        if (s->d != 0)
        {
            s->idx = _mm512_add_epi64(_mm512_set1_epi64(s->d),
                                      _mm512_set_epi64(7, 6, 5, 4, 3, 2, 1, 0));
            s->prev = _mm512_maskz_load_epi64((__mmask8) (0xFF << s->d),
                                              (const void *) (v2 - s->d));
        }
    }
    s->v1 = v1;
    s->v2 = v2;
    s->b2 = v2 - s->d;
    s->len = len;
    return h;
}

/* the end of the full vectors of the main loops */
FLINT_FORCE_INLINE slong
_nv_zsrc_stop(const _nv_zsrc * s, int mode)
{
    const slong n8 = s->len - s->len % 8;
    return (mode == 2 && s->d != 0) ? FLINT_MAX(0, n8 - 8) : n8;
}

FLINT_FORCE_INLINE __m512i
_nv_zsrc_v1(const _nv_zsrc * s, slong k, int mode)
{
    return (mode == 2) ? _mm512_load_si512((const void *) (s->v1 + k))
                       : _mm512_loadu_si512((const void *) (s->v1 + k));
}

FLINT_FORCE_INLINE __m512i
_nv_zsrc_v2(_nv_zsrc * s, slong k, int mode)
{
    if (mode == 0)
        return _mm512_loadu_si512((const void *) (s->v2 + k));
    else if (mode == 1)
        return _mm512_permutexvar_epi64(_mm512_set_epi64(0, 1, 2, 3, 4, 5, 6, 7),
                   _mm512_loadu_si512((const void *) (s->v2 + s->len - 8 - k)));
    else if (s->d == 0)
        return _mm512_load_si512((const void *) (s->v2 + k));
    else
    {
        __m512i next = _mm512_load_si512((const void *) (s->b2 + k + 8));
        __m512i y = _mm512_permutex2var_epi64(s->prev, s->idx, next);
        s->prev = next;
        return y;
    }
}

/* the vectors of the last 0 < t <= 8 entries from k, zeros in vec1 beyond
   them (so the other lanes of vec2 do not matter) */
FLINT_FORCE_INLINE void
_nv_zsrc_tail(const _nv_zsrc * s, slong k, slong t, int mode, __m512i * x, __m512i * y)
{
    const __mmask8 m = _NV_ZMASK(t);

    *x = _mm512_maskz_loadu_epi64(m, (const void *) (s->v1 + k));
    if (mode == 0 || (mode == 2 && s->d == 0))
        *y = _mm512_maskz_loadu_epi64(m, (const void *) (s->v2 + k));
    else if (mode == 1)
        *y = _mm512_permutexvar_epi64(
                _mm512_sub_epi64(_mm512_set1_epi64(t - 1),
                                 _mm512_set_epi64(7, 6, 5, 4, 3, 2, 1, 0)),
                _mm512_maskz_loadu_epi64(m, (const void *) (s->v2 + s->len - k - t)));
    else
    {
        /* the entries needed from the next block */
        const slong c = s->d + t - 8;
        __m512i next = (c > 0) ? _mm512_maskz_loadu_epi64(_NV_ZMASK(c),
                                     (const void *) (s->b2 + k + 8))
                               : _mm512_setzero_si512();
        *y = _mm512_permutex2var_epi64(s->prev, s->idx, next);
    }
}

/* mode 2, d != 0, after a tail of 8 entries at k: the block at k + 8 becomes
   the first block, loaded with a mask up to the end of vec2 */
FLINT_FORCE_INLINE void
_nv_zsrc_advance(_nv_zsrc * s, slong k)
{
    const slong c = FLINT_MIN(8, s->d + (s->len - k - 8));
    s->prev = _mm512_maskz_loadu_epi64(_NV_ZMASK(c), (const void *) (s->b2 + k + 8));
}

#endif /* NMOD_VEC_SIMD_ZMM */

/* AVX2 *******************************************************************/

#if NMOD_VEC_SIMD_YMM

#define _nv_ymm_set1(x) _mm256_set1_epi64x((long long) (x))
#define _nv_ymm_ld(p) _mm256_loadu_si256((const __m256i *) (p))
#define _nv_ymm_st(p, x) _mm256_storeu_si256((__m256i *) (p), (x))

/*
    Two rules for clang, without which it makes some AVX2 kernels up to 2x
    slower than gcc (clang 18 and 19, Nov 2026):
    1. a constant that is only a 32-bit factor of _mm256_mul_epu32 is set
       from a 32-bit value and hidden from the optimizer (_nv_ymm_set1_32):
       otherwise clang may turn x - q n into x + q (-n) with a 64-bit factor
       and emulate a 64-bit product (three products instead of one);
    2. no test on nu or on a flag inside a loop: each kernel is a
       FLINT_FORCE_INLINE body with constant flags, called once per case.
*/
FLINT_FORCE_INLINE __m256i _nv_ymm_set1_32(ulong x)
{
    __m256i v = _mm256_set1_epi64x((long long) (uint32_t) x);
#if defined(__GNUC__)
    __asm__("" : "+x" (v));
#endif
    return v;
}

/* a >= b ? a - b : a, for a, b < 2^63 */
FLINT_FORCE_INLINE __m256i _nv_ymm_csub_s(__m256i a, __m256i b)
{
    __m256i lt = _mm256_cmpgt_epi64(b, a);
    return _mm256_sub_epi64(a, _mm256_andnot_si256(lt, b));
}

/* the same for any a and b, with bx = b ^ 2^63 */
FLINT_FORCE_INLINE __m256i _nv_ymm_csub_u(__m256i a, __m256i b, __m256i bx)
{
    __m256i ax = _mm256_xor_si256(a, _mm256_set1_epi64x(INT64_MIN));
    __m256i lt = _mm256_cmpgt_epi64(bx, ax);
    return _mm256_sub_epi64(a, _mm256_andnot_si256(lt, b));
}

/* the same on 32-bit lanes, for a, b < 2^32 */
FLINT_FORCE_INLINE __m256i _nv_ymm_csub_32(__m256i a, __m256i b)
{
    return _mm256_min_epu32(a, _mm256_sub_epi32(a, b));
}

/*
    The peel of the AVX2 kernels: from NMOD_VEC_SIMD_PEEL_MIN entries, when
    the output r is not 32-byte aligned and the inputs a and b (b = a for
    one input) have the same offset modulo 32 bytes, the number of entries
    up to the next 32-byte boundary of r, which the scalar code does first;
    otherwise 0. Without it, the 256-bit loads and stores of vectors 16 bytes
    past a 64-byte boundary (as flint_malloc often returns) cross cache
    lines: 5-12% slower on recent cores and 5-18% on Broadwell; with it,
    1.02-1.20x (Nov 2026).
*/
FLINT_FORCE_INLINE slong
_nv_ymm_peel(const void * r, const void * a, const void * b, slong len)
{
    const uintptr_t ur = (uintptr_t) r;

    if (len < NMOD_VEC_SIMD_PEEL_MIN || (ur & 31) == 0
            || (((ur ^ (uintptr_t) a) | (ur ^ (uintptr_t) b)) & 31) != 0)
        return 0;
    return (slong) (((-ur) & 31) >> 3);
}

#endif /* NMOD_VEC_SIMD_YMM */

/* NEON *******************************************************************/

#if NMOD_VEC_SIMD_NEON

#define _nv_neon_ld(p) vld1q_u64((const uint64_t *) (p))
#define _nv_neon_st(p, x) vst1q_u64((uint64_t *) (p), (x))

/* a >= b ? a - b : a, for any a and b */
FLINT_FORCE_INLINE uint64x2_t _nv_neon_csub(uint64x2_t a, uint64x2_t b)
{
    return vsubq_u64(a, vandq_u64(b, vcgeq_u64(a, b)));
}

/* four entries of p (below 2^32) on 32-bit lanes, in order or reversed
   (lane j holds p[3 - j]), and back */
FLINT_FORCE_INLINE uint32x4_t
_nv_neon_ld4_u32(const ulong * p)
{
    return vuzp1q_u32(vreinterpretq_u32_u64(_nv_neon_ld(p)),
                      vreinterpretq_u32_u64(_nv_neon_ld(p + 2)));
}

FLINT_FORCE_INLINE uint32x4_t
_nv_neon_ld4_u32_rev(const ulong * p)
{
    return vrev64q_u32(vuzp1q_u32(vreinterpretq_u32_u64(_nv_neon_ld(p + 2)),
                                  vreinterpretq_u32_u64(_nv_neon_ld(p))));
}

FLINT_FORCE_INLINE void
_nv_neon_st4_u32(ulong * p, uint32x4_t t)
{
    _nv_neon_st(p, vmovl_u32(vget_low_u32(t)));
    _nv_neon_st(p + 2, vmovl_high_u32(t));
}

/*
    On the M4, interleaving 4 entries in NEON with 4 entries in scalar code
    (the scalar multiplier runs beside the NEON one) nearly doubles the
    speed of the reduction and of the products below 2^32: from 20 entries,
    1.4-2.1x and 2.7-3.7x over the scalar code, against 1.2-1.6x and
    1.6-2.4x for the NEON loops alone (Nov 2026); at 4 entries the hybrid
    loops ran at 0.71-0.93x. They replace the NEON ones from this length.
    The NEON kernels follow the second clang rule of the AVX2 ones (clang
    is the compiler of macOS).
*/
#define NMOD_VEC_SIMD_HYBRID_MIN 16

#endif /* NMOD_VEC_SIMD_NEON */

/* AVX2 and NEON: doubles through machine_vectors.h ***********************/

#if !NMOD_VEC_SIMD_ZMM && (NMOD_VEC_SIMD_YMM || NMOD_VEC_SIMD_NEON)

# include "machine_vectors.h"

/*
    The lazy output of the doubles kernels: stores z + n, in (0, 2n), for z
    an integer in (-n, n). On AVX2, n is folded into the constant 2^52 of the
    conversion to integers (t52n = 2^52 + n): one addition fewer than z + n
    then vec4d_convert_limited_vec4n (1.04-1.16x for mul and scalar_mul,
    Nov 2026); NEON converts with one instruction, so it adds n.
*/
FLINT_FORCE_INLINE void
_nv_st4_lazy(ulong * r, vec4d z, vec4d vn, vec4d t52n)
{
#if NMOD_VEC_SIMD_YMM
    _mm256_storeu_si256((__m256i *) r, _mm256_castpd_si256(
        _mm256_xor_pd(_mm256_add_pd(z, t52n), _mm256_set1_pd(0x1.0p52))));
    (void) vn;
#else
    vec4n_store_unaligned(r, vec4d_convert_limited_vec4n(vec4d_add(z, vn)));
    (void) t52n;
#endif
}

#endif

/*
    The kernels of dot_u52.c, dot_u64.c and dot_split_limbs.c as the
    functions of the bands (dot.c) call them: hidden, so that these calls do
    not go through the PLT of libflint (one more indirect jump, 1-2 ns at
    32-64 terms). The exported _nmod_vec_dot_u52, ... jump to them.
*/
#if defined(__GNUC__) && (defined(__ELF__) || defined(__APPLE__))
# define _NV_HIDDEN __attribute__((visibility("hidden")))
#else
# define _NV_HIDDEN
#endif

#if NMOD_VEC_HAVE_DOT_U52
_NV_HIDDEN ulong _nv_dot_u52(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod);
_NV_HIDDEN ulong _nv_dot_u52_rev(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod);
#endif
#if NMOD_VEC_HAVE_DOT_U64
_NV_HIDDEN ulong _nv_dot_u64(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod);
_NV_HIDDEN ulong _nv_dot_u64_rev(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod);
#endif
#if NMOD_VEC_HAVE_DOT_SPLIT_LIMBS
_NV_HIDDEN ulong _nv_dot_split_limbs(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod);
_NV_HIDDEN ulong _nv_dot_split_limbs_rev(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod);
#endif

#endif
