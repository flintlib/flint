/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Dot products for moduli up to 2^52 with AVX512-IFMA, the strategy of
    nmod_mat_mul_u52: the 104-bit product of two entries below 2^52 is
    accumulated as its low and high 52-bit halves (vpmadd52luq / huq) in
    two 64-bit lanes.

    Four independent pairs of accumulators hide the latency of the fused
    multiply-adds: 32 terms per loop iteration, two IFMA per 8 terms, and
    the loop is bound by the two loads per 8 terms. Every U52_DOT_CHUNK
    iterations the four pairs are added (each lane then holds at most
    4 * U52_DOT_CHUNK + 4 = 508 halves, and the eight lanes together
    8 * 508 * (2^52 - 1) < 2^64) and summed across the lanes into a
    two-limb total, reduced at the very end. That total is the unreduced
    dot product, which the function of the two-limb band (_nmod_vec_dot2,
    dot.c) only sends here when it fits two limbs (a direct caller must
    ensure the same), from FLINT_NMOD_VEC_DOT_U52_MIN_LEN terms; called
    directly, the kernel runs at any length. The tail of fewer than 8 terms
    goes through masked loads.

    The three variants (vec1[i] * vec2[i], vec1[i] * vec2[len-1-i] and
    vec1[i] * vec2[i][offset]) differ only in how the 8 entries of vec2
    are gathered.
*/

#include "nmod.h"
#include "nmod_vec.h"
#include "impl_simd.h"

#if NMOD_VEC_HAVE_DOT_U52

#include <immintrin.h>

#define U52_DOT_NACC 4
#define U52_DOT_UNROLL (8 * U52_DOT_NACC)
/* 4 * 126 + 4 vectors of the remainder = 508 halves per lane < 2^61 */
#define U52_DOT_CHUNK 126

typedef struct
{
    __m512i lo[U52_DOT_NACC];
    __m512i hi[U52_DOT_NACC];
} u52_dot_acc;

FLINT_FORCE_INLINE void
u52_dot_acc_zero(u52_dot_acc * a)
{
    int j;
    for (j = 0; j < U52_DOT_NACC; j++)
    {
        a->lo[j] = _mm512_setzero_si512();
        a->hi[j] = _mm512_setzero_si512();
    }
}

FLINT_FORCE_INLINE void
u52_dot_acc_step(u52_dot_acc * a, int j, __m512i x, __m512i y)
{
    a->lo[j] = _mm512_madd52lo_epu64(a->lo[j], x, y);
    a->hi[j] = _mm512_madd52hi_epu64(a->hi[j], x, y);
}

/* t1:t0 += sum of the lanes of the lo's + 2^52 * sum of the lanes of the
   hi's, the lanes being below 2^61 */
FLINT_FORCE_INLINE void
u52_dot_acc_dump(ulong * t1, ulong * t0, const u52_dot_acc * a)
{
    __m512i lo = _mm512_add_epi64(_mm512_add_epi64(a->lo[0], a->lo[1]),
                                  _mm512_add_epi64(a->lo[2], a->lo[3]));
    __m512i hi = _mm512_add_epi64(_mm512_add_epi64(a->hi[0], a->hi[1]),
                                  _mm512_add_epi64(a->hi[2], a->hi[3]));
    ulong slo = _mm512_reduce_add_epi64(lo);
    ulong shi = _mm512_reduce_add_epi64(hi);

    add_ssaaaa(*t1, *t0, *t1, *t0, shi >> 12, shi << 52);
    add_ssaaaa(*t1, *t0, *t1, *t0, UWORD(0), slo);
}

/*
    Chunks of U52_DOT_CHUNK unrolled iterations; after the last chunk, the at
    most three remaining vectors go to accumulators 0, 1 and 2, and the
    masked tail to accumulator 3, each by a constant index. Indexed by a
    counter, the accumulators were kept on the stack: the kernel took
    1.10-1.25x longer at 32-128 terms on Sapphire Rapids, and up to 1.46x on
    Zen 4 when gcc placed these stack accesses differently.
*/
#define U52_DOT_REM(J, LOAD2)                                               \
    if (i < vecs)                                                           \
    {                                                                       \
        u52_dot_acc_step(&acc, J,                                           \
                _mm512_loadu_si512((const void *) (vec1 + i)), LOAD2(i));   \
        i += 8;                                                             \
    }

#define U52_DOT_BODY(LOAD2, LOAD2_MASKED)                                   \
    u52_dot_acc acc;                                                        \
    ulong t1 = 0, t0 = 0, res;                                              \
    slong i = 0, stop;                                                      \
    const slong full = len - len % U52_DOT_UNROLL;                          \
    const slong vecs = len - len % 8;                                       \
    int j;                                                                  \
                                                                            \
    u52_dot_acc_zero(&acc);                                                 \
                                                                            \
    while (i < full)                                                        \
    {                                                                       \
        stop = FLINT_MIN(full, i + U52_DOT_CHUNK * U52_DOT_UNROLL);         \
        for ( ; i < stop; i += U52_DOT_UNROLL)                              \
            for (j = 0; j < U52_DOT_NACC; j++)                              \
                u52_dot_acc_step(&acc, j,                                   \
                    _mm512_loadu_si512((const void *) (vec1 + i + 8 * j)),  \
                    LOAD2(i + 8 * j));                                      \
        if (i < full)                                                       \
        {                                                                   \
            u52_dot_acc_dump(&t1, &t0, &acc);                               \
            u52_dot_acc_zero(&acc);                                         \
        }                                                                   \
    }                                                                       \
                                                                            \
    U52_DOT_REM(0, LOAD2)                                                   \
    U52_DOT_REM(1, LOAD2)                                                   \
    U52_DOT_REM(2, LOAD2)                                                   \
                                                                            \
    if (i < len)                                                            \
    {                                                                       \
        const __mmask8 m = (__mmask8) ((1 << (len - i)) - 1);               \
        u52_dot_acc_step(&acc, 3,                                           \
                _mm512_maskz_loadu_epi64(m, (const void *) (vec1 + i)),     \
                LOAD2_MASKED(i, m));                                        \
    }                                                                       \
                                                                            \
    u52_dot_acc_dump(&t1, &t0, &acc);                                       \
    NMOD2_RED2(res, t1, t0, mod);                                           \
    return res;

#if NMOD_VEC_SIMD_ZMM
/*
    The same with aligned loads (the vector sources of impl_simd.h, mode 2):
    the head of h < 8 entries goes to the fourth pair, the full vectors
    stop one vector early when vec2 is realigned, and the last entries are
    one or two masked tails in the first pair. Each lane of the sum of the
    four pairs holds at most 4 U52_DOT_CHUNK + 6 = 510 halves between two
    dumps (the head, one remaining vector in each of the first three pairs
    and two tails), still below 512 as the bounds above need.
*/
FLINT_STATIC_NOINLINE ulong
_u52_dot_aligned(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod)
{
    u52_dot_acc acc;
    ulong t1 = 0, t0 = 0, res;
    _nv_zsrc s;
    const slong h = _nv_zsrc_init(&s, vec1, vec2, len, 2);
    const slong stop = _nv_zsrc_stop(&s, 2);
    const slong full = stop - stop % U52_DOT_UNROLL;
    __m512i x, y;
    slong i = 0, cstop;
    int j;

    u52_dot_acc_zero(&acc);
    if (h != 0)
        u52_dot_acc_step(&acc, 3, _mm512_maskz_loadu_epi64(_NV_ZMASK(h), vec1),
                         _mm512_maskz_loadu_epi64(_NV_ZMASK(h), vec2));
    len = s.len;

    while (i < full)
    {
        cstop = FLINT_MIN(full, i + U52_DOT_CHUNK * U52_DOT_UNROLL);
        for ( ; i < cstop; i += U52_DOT_UNROLL)
            for (j = 0; j < U52_DOT_NACC; j++)
                u52_dot_acc_step(&acc, j, _nv_zsrc_v1(&s, i + 8 * j, 2),
                                 _nv_zsrc_v2(&s, i + 8 * j, 2));
        if (i < full)
        {
            u52_dot_acc_dump(&t1, &t0, &acc);
            u52_dot_acc_zero(&acc);
        }
    }
    /* at most three vectors remain, by constant indices as above */
#define U52_DOT_REM_ALIGNED(J)                                              \
    if (i + 8 <= stop)                                                      \
    {                                                                       \
        u52_dot_acc_step(&acc, J, _nv_zsrc_v1(&s, i, 2),                    \
                         _nv_zsrc_v2(&s, i, 2));                            \
        i += 8;                                                             \
    }
    U52_DOT_REM_ALIGNED(0)
    U52_DOT_REM_ALIGNED(1)
    U52_DOT_REM_ALIGNED(2)
#undef U52_DOT_REM_ALIGNED
    while (i < len)
    {
        const slong t = FLINT_MIN(8, len - i);
        _nv_zsrc_tail(&s, i, t, 2, &x, &y);
        u52_dot_acc_step(&acc, 0, x, y);
        if (s.d != 0 && t == 8)
            _nv_zsrc_advance(&s, i);
        i += t;
    }

    u52_dot_acc_dump(&t1, &t0, &acc);
    NMOD2_RED2(res, t1, t0, mod);
    return res;
}
#endif

ulong
_nv_dot_u52(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod)
{
#if NMOD_VEC_SIMD_ZMM
    if (_NV_ZSRC_ALIGN(vec1, vec2, len))
        return _u52_dot_aligned(vec1, vec2, len, mod);
#endif

#define LOAD2(k) _mm512_loadu_si512((const void *) (vec2 + (k)))
#define LOAD2_MASKED(k, m) _mm512_maskz_loadu_epi64(m, (const void *) (vec2 + (k)))
    U52_DOT_BODY(LOAD2, LOAD2_MASKED)
#undef LOAD2
#undef LOAD2_MASKED
}

ulong
_nv_dot_u52_rev(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod)
{
    /* lane j of LOAD2(k) is vec2[len - 1 - k - j]; for the masked tail of
       c = len - k terms, lane j < c is vec2[c - 1 - j] (the lanes j >= c
       meet zeros of vec1) */
    const __m512i rev = _mm512_set_epi64(0, 1, 2, 3, 4, 5, 6, 7);
#define LOAD2(k) _mm512_permutexvar_epi64(rev, \
        _mm512_loadu_si512((const void *) (vec2 + len - 8 - (k))))
#define LOAD2_MASKED(k, m) _mm512_permutexvar_epi64( \
        _mm512_sub_epi64(_mm512_set1_epi64(len - (k) - 1), \
                         _mm512_set_epi64(7, 6, 5, 4, 3, 2, 1, 0)), \
        _mm512_maskz_loadu_epi64(m, (const void *) vec2))
    U52_DOT_BODY(LOAD2, LOAD2_MASKED)
#undef LOAD2
#undef LOAD2_MASKED
}

/* exported, for t-dot_simd and callers outside FLINT; the functions of the
   bands call the hidden functions above (impl_simd.h) */
ulong
_nmod_vec_dot_u52(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod)
{
    return _nv_dot_u52(vec1, vec2, len, mod);
}

ulong
_nmod_vec_dot_u52_rev(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod)
{
    return _nv_dot_u52_rev(vec1, vec2, len, mod);
}

ulong
_nmod_vec_dot_u52_ptr(nn_srcptr vec1, const nn_ptr * vec2, slong offset,
                      slong len, nmod_t mod)
{
    /* vec2[k][offset]: the 8 row pointers, each plus 8*offset bytes */
    const void * base = (const void *) (offset * (slong) sizeof(ulong));
#define LOAD2(k) _mm512_i64gather_epi64( \
        _mm512_loadu_si512((const void *) (vec2 + (k))), base, 1)
#define LOAD2_MASKED(k, m) _mm512_mask_i64gather_epi64( \
        _mm512_setzero_si512(), m, \
        _mm512_maskz_loadu_epi64(m, (const void *) (vec2 + (k))), base, 1)
    U52_DOT_BODY(LOAD2, LOAD2_MASKED)
#undef LOAD2
#undef LOAD2_MASKED
}

#else

/* never chosen by _nmod_vec_dot2 without AVX512-IFMA */
ulong
_nmod_vec_dot_u52(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod)
{
    return _nmod_vec_dot2(vec1, vec2, len, mod);
}

ulong
_nmod_vec_dot_u52_rev(nn_srcptr vec1, nn_srcptr vec2, slong len, nmod_t mod)
{
    return _nmod_vec_dot2_rev(vec1, vec2, len, mod);
}

ulong
_nmod_vec_dot_u52_ptr(nn_srcptr vec1, const nn_ptr * vec2, slong offset,
                      slong len, nmod_t mod)
{
    return _nmod_vec_dot2_ptr(vec1, vec2, offset, len, mod);
}

#endif
