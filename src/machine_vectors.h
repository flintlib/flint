/*
    Copyright (C) 2022 Daniel Schultz
    Copyright (C) 2023 Mathieu Gouttenoire

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#ifndef MACHINE_VECTORS_H
#define MACHINE_VECTORS_H

#if defined(_MSC_VER) && !defined(__clang__)
# define ALIGN_STRUCT(x) __declspec(align(x))
#else
# define ALIGN_STRUCT(x) __attribute__((aligned(x)))
#endif

#include <math.h>
#include <stdint.h>
#include <string.h>

#include "flint.h"

/*
    The AVX2 and NEON backends provide integer vectors with ulong lanes
    and use intrinsics that exist only in 64-bit mode, so they require a
    64-bit word size; a 32-bit build uses the generic backends. This
    matters because machine_vectors.h is included by machine_vectors/
    gemm.c on every target, whereas it was previously reached only from
    fft_small, which is built only in 64-bit configurations.

    FLINT_MACHINE_VECTORS_FORCE_GENERIC selects the generic backends even
    on a target that has AVX2 or NEON; FLINT_MACHINE_VECTORS_STRICT_C
    additionally selects the strict ISO C tier over GNU vector
    extensions. Both are intended for testing and profiling.
*/
#if defined(FLINT_MACHINE_VECTORS_FORCE_GENERIC) \
        || defined(FLINT_MACHINE_VECTORS_STRICT_C) \
        || FLINT_BITS != 64
# define FLINT_MACHINE_VECTORS_GENERIC 1
#endif

#if !defined(FLINT_MACHINE_VECTORS_GENERIC)
# if defined(__GNUC__)
#  if defined(__AVX2__)
#   include <immintrin.h>
#  elif defined(__ARM_NEON)
#   include <arm_neon.h>
#  endif
# elif defined(_MSC_VER)
#  if defined(__AVX2__)
#   include <intrin.h>
#  elif defined(_M_ARM64)
#   include <arm_neon.h>
#  endif
# endif
#endif

#include "templates.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
    muladd returns a b + c for code that needs speed rather than a single
    rounding. On AVX2, AVX-512 and NEON it is fmadd (an FMA instruction);
    on the generic backends it is a * b + c, which the compiler may or may
    not contract into an FMA, whereas fmadd calls fma lane by lane, which
    is slow where the target has no FMA instruction.
*/
#define FLINT_MV_MULADD_IS_FMADD(V) \
FLINT_FORCE_INLINE V V##_muladd(V a, V b, V c) { return V##_fmadd(a, b, c); }

#if defined(__AVX2__) && !defined(FLINT_MACHINE_VECTORS_GENERIC)
/*
    In general the machine vector types should either be passed by const ref or
    the whole function should be forced inline as some platforms have buggy
    pass by value.
*/

typedef ulong vec1n;
typedef __m128i vec2n;
typedef __m256i vec4n;
typedef struct {__m256i e1, e2;} vec8n;

typedef double vec1d;
typedef __m128d vec2d;
typedef __m256d vec4d;
typedef struct {__m256d e1, e2;} vec8d;

typedef float vec1f;
typedef __m128 vec4f;
typedef __m256 vec8f;
typedef struct {__m256 e1, e2;} vec16f;

# if defined(__AVX512F__)
/*
    Types backed by a single zmm register. vec8d is already taken (and is
    deliberately two ymm: one zmm has been found to reduce instruction level
    parallelism in existing code), so zmm-backed types carry a "z" suffix.
*/
typedef __m512i vec8nz;
typedef __m512d vec8dz;
typedef struct {vec8dz e1, e2;} vec16dz;
typedef __m512 vec16fz;
typedef struct {vec16fz e1, e2;} vec32fz;
# endif



/* vec1d -- AVX2 ***********************************************************/

FLINT_FORCE_INLINE vec1d vec1d_load(const double* a) {
    return a[0];
}

FLINT_FORCE_INLINE vec1d vec1d_load_aligned(const double* a) {
    return a[0];
}

FLINT_FORCE_INLINE vec1d vec1d_load_unaligned(const double* a) {
    return a[0];
}

FLINT_FORCE_INLINE void vec1d_store(double* z, vec1d a) {
    z[0] = a;
}

FLINT_FORCE_INLINE void vec1d_store_aligned(double* z, vec1d a) {
    z[0] = a;
}

FLINT_FORCE_INLINE void vec1d_store_unaligned(double* z, vec1d a) {
    z[0] = a;
}

FLINT_FORCE_INLINE int vec1d_same(double a, double b) {
    return a == b;
}

FLINT_FORCE_INLINE vec1d vec1d_set_d(double a) {
    return a;
}

FLINT_FORCE_INLINE vec1d vec1d_round(vec1d a) {
    return rint(a);
}

FLINT_FORCE_INLINE vec1d vec1d_zero(void) {
    return 0.0;
}

FLINT_FORCE_INLINE vec1d vec1d_one(void) {
    return 1.0;
}

FLINT_FORCE_INLINE vec1d vec1d_add(vec1d a, vec1d b) {
    return a + b;
}

FLINT_FORCE_INLINE vec1d vec1d_sub(vec1d a, vec1d b) {
    return a - b;
}

FLINT_FORCE_INLINE vec1d vec1d_addsub(vec1d a, vec1d b) {
    return a - b;
}

FLINT_FORCE_INLINE vec1d vec1d_neg(vec1d a) {
    return -a;
}

FLINT_FORCE_INLINE vec1d vec1d_abs(vec1d a) {
    return fabs(a);
}

FLINT_FORCE_INLINE vec1d vec1d_max(vec1d a, vec1d b) {
    return fmax(a, b);
}

FLINT_FORCE_INLINE vec1d vec1d_min(vec1d a, vec1d b) {
    return fmin(a, b);
}

FLINT_FORCE_INLINE vec1d vec1d_mul(vec1d a, vec1d b) {
    return a*b;
}

FLINT_FORCE_INLINE vec1d vec1d_half(vec1d a) {
    return a*0.5;
}

FLINT_FORCE_INLINE vec1d vec1d_div(vec1d a, vec1d b) {
    return a/b;
}

FLINT_FORCE_INLINE vec1d vec1d_fmadd(vec1d a, vec1d b, vec1d c) {
    return fma(a, b, c);
}

FLINT_FORCE_INLINE vec1d vec1d_fmsub(vec1d a, vec1d b, vec1d c) {
    return fma(a, b, -c);
}

FLINT_FORCE_INLINE vec1d vec1d_fnmadd(vec1d a, vec1d b, vec1d c) {
    return fma(-a, b, c);
}

FLINT_FORCE_INLINE vec1d vec1d_fnmsub(vec1d a, vec1d b, vec1d c) {
    return fma(-a, b, -c);
}

FLINT_FORCE_INLINE vec1d vec1d_blendv(vec1d a, vec1d b, vec1d c) {
    return c >= 0 ? a : b;
}

/* [0,n] -> [-n/2, n/2] */
FLINT_FORCE_INLINE vec1d vec1d_reduce_0n_to_pmhn(vec1d a, vec1d n) {
    vec1d halfn = 0.5*n;
    return a > halfn ? a - n : a;
}

FLINT_FORCE_INLINE vec1d vec1d_reduce_pm1n_to_pmhn(vec1d a, vec1d n) {
    vec1d t = a + n;
    vec1d halfn = 0.5*n;
    if (a > halfn)
        return a - n;
    else if (t < halfn)
        return t;
    else
        return a;
}

/* [0,2n) to [0,n) */
FLINT_FORCE_INLINE vec1d vec1d_reduce_2n_to_n(vec1d a, vec1d n) {
    return a-n >= 0 ? a-n : a;
}


/* vec4d -- AVX2 ***********************************************************/

FLINT_FORCE_INLINE void vec4d_print(vec4d a)
{
#ifdef _MSC_VER
    double as[4];
    _mm256_storeu_pd(as, a);
    flint_printf("{%f, %f, %f, %f}", as[0], as[1], as[2], as[3]);
#else
    flint_printf("{%f, %f, %f, %f}", a[0], a[1], a[2], a[3]);
#endif
}

FLINT_FORCE_INLINE double vec4d_get_index(vec4d a, const int i) {
#ifdef _MSC_VER
    double as[4];
    _mm256_storeu_pd(as, a);
    return as[i];
#else
    return a[i];
#endif
}

FLINT_FORCE_INLINE vec4d vec4d_load(const double* a) {
    return _mm256_load_pd(a);
}

FLINT_FORCE_INLINE vec4d vec4d_load_aligned(const double* a) {
    return _mm256_load_pd(a);
}

FLINT_FORCE_INLINE vec4d vec4d_load_unaligned(const double* a) {
    return _mm256_loadu_pd(a);
}

FLINT_FORCE_INLINE void vec4d_store(double* z, vec4d a) {
    _mm256_store_pd(z, a);
}

FLINT_FORCE_INLINE void vec4d_store_aligned(double* z, vec4d a) {
    _mm256_store_pd(z, a);
}

FLINT_FORCE_INLINE void vec4d_store_unaligned(double* z, vec4d a) {
    _mm256_storeu_pd(z, a);
}

FLINT_FORCE_INLINE int vec4d_same(vec4d a, vec4d b) {
#ifdef _MSC_VER
    double as[4], bs[4];
    _mm256_storeu_pd(as, a);
    _mm256_storeu_pd(bs, b);
    return as[0] == bs[0] && as[1] == bs[1] && as[2] == bs[2] && as[3] == bs[3];
#else
    return a[0] == b[0] && a[1] == b[1] && a[2] == b[2] && a[3] == b[3];
#endif
}

FLINT_FORCE_INLINE vec4d vec4d_set_d(double a) {
    return _mm256_set1_pd(a);
}

FLINT_FORCE_INLINE vec4d vec4d_set_d4(double a0, double a1, double a2, double a3) {
    return _mm256_set_pd(a3, a2, a1, a0);
}

FLINT_FORCE_INLINE vec4d vec4d_round(vec4d a) {
    return _mm256_round_pd(a, 4);
}

FLINT_FORCE_INLINE vec4d vec4d_zero(void) {
    return _mm256_setzero_pd();
}

FLINT_FORCE_INLINE vec4d vec4d_one(void) {
    return vec4d_set_d(1);
}

FLINT_FORCE_INLINE vec4d vec4d_add(vec4d a, vec4d b) {
    return _mm256_add_pd(a, b);
}

FLINT_FORCE_INLINE vec4d vec4d_sub(vec4d a, vec4d b) {
    return _mm256_sub_pd(a, b);
}

FLINT_FORCE_INLINE vec4d vec4d_addsub(vec4d a, vec4d b) {
    return _mm256_addsub_pd(a, b);
}

FLINT_FORCE_INLINE vec4d vec4d_neg(vec4d a) {
    __m256d mask = _mm256_castsi256_pd(_mm256_set1_epi64x(UWORD(0x8000000000000000)));
    return _mm256_xor_pd(a, mask);
}

FLINT_FORCE_INLINE vec4d vec4d_abs(vec4d a) {
    __m256d mask = _mm256_castsi256_pd(_mm256_set1_epi64x(UWORD(0x7fffffffffffffff)));
    return _mm256_and_pd(a, mask);
}

FLINT_FORCE_INLINE vec4d vec4d_max(vec4d a, vec4d b) {
    return _mm256_max_pd(a, b);
}

FLINT_FORCE_INLINE vec4d vec4d_min(vec4d a, vec4d b) {
    return _mm256_min_pd(a, b);
}

FLINT_FORCE_INLINE vec4d vec4d_mul(vec4d a, vec4d b) {
    return _mm256_mul_pd(a, b);
}

FLINT_FORCE_INLINE vec4d vec4d_half(vec4d a) {
    return vec4d_mul(a, vec4d_set_d(0.5));
}

FLINT_FORCE_INLINE vec4d vec4d_div(vec4d a, vec4d b) {
    return _mm256_div_pd(a, b);
}

FLINT_FORCE_INLINE vec4d vec4d_fmadd(vec4d a, vec4d b, vec4d c) {
#ifndef AVOID_AVX2
    return _mm256_fmadd_pd(a, b, c);
#else
    return _mm256_macc_pd(a, b, c);
#endif
}

FLINT_FORCE_INLINE vec4d vec4d_fmsub(vec4d a, vec4d b, vec4d c) {
#ifndef AVOID_AVX2
    return _mm256_fmsub_pd(a, b, c);
#else
    return _mm256_msub_pd(a, b, c);
#endif
}

FLINT_FORCE_INLINE vec4d vec4d_fnmadd(vec4d a, vec4d b, vec4d c) {
#ifndef AVOID_AVX2
    return _mm256_fnmadd_pd(a, b, c);
#else
    return _mm256_nmacc_pd(a, b, c);
#endif
}

FLINT_FORCE_INLINE vec4d vec4d_fnmsub(vec4d a, vec4d b, vec4d c) {
#ifndef AVOID_AVX2
    return _mm256_fnmsub_pd(a, b, c);
#else
    return _mm256_nmsub_pd(a, b, c);
#endif
}


FLINT_FORCE_INLINE vec4d vec4d_blendv(vec4d a, vec4d b, vec4d c) {
    return _mm256_blendv_pd(a, b, c);
}

// return {a[0], b[0], a[2], b[2]}
FLINT_FORCE_INLINE vec4d vec4d_unpacklo(vec4d a, vec4d b) {
    return _mm256_unpacklo_pd(a, b);
}

// return {a[1], b[1], a[3], b[3]}
FLINT_FORCE_INLINE vec4d vec4d_unpackhi(vec4d a, vec4d b) {
    return _mm256_unpackhi_pd(a, b);
}

/* permute_i0_i1_i2_i3(a): return {a[i0], a[i1], a[i2], a[i3]} */
#ifndef AVOID_AVX2
#define DEFINE_IT(i0, i1, i2, i3) \
FLINT_FORCE_INLINE vec4d CAT6(vec4d, permute, i0, i1, i2, i3)(vec4d a) { \
    return _mm256_permute4x64_pd(a, i0 + 4*(i1 + 4*(i2 + 4*i3))); \
}
#else
#define DEFINE_IT(i0, i1, i2, i3) \
FLINT_FORCE_INLINE vec4d CAT6(vec4d, permute, i0, i1, i2, i3)(vec4d a) { \
    return vec4d_set_d4(a[i0], a[i1], a[i2], a[i3]); \
}
#endif
DEFINE_IT(0,1,1,0)
DEFINE_IT(0,2,0,2)
DEFINE_IT(0,2,1,3)
DEFINE_IT(1,3,1,3)
DEFINE_IT(3,1,2,0)
DEFINE_IT(3,2,1,0)
#undef DEFINE_IT

/* permute2_i0_i1(a):  return {v[i0], v[i1]}
                    |   v[0]     |    v[1]    |    v[2]    |   v[3]     |
                      a[0], a[1]   a[2], a[3]   b[0], b[1]   b[2], b[3]
*/
#define DEFINE_IT(i0, i1) \
FLINT_FORCE_INLINE vec4d CAT4(vec4d, permute2, i0, i1)(vec4d a, vec4d b) { \
    return _mm256_permute2f128_pd(a, b, i0 + 16*i1); \
}
DEFINE_IT(0,2)
DEFINE_IT(1,3)
#undef DEFINE_IT

FLINT_FORCE_INLINE vec4d vec4d_unpack_lo_permute_0_2_1_3(vec4d u, vec4d v) {
    return vec4d_permute_0_2_1_3(vec4d_unpacklo(u, v));
}

FLINT_FORCE_INLINE vec4d vec4d_unpack_hi_permute_0_2_1_3(vec4d u, vec4d v) {
    return vec4d_permute_0_2_1_3(vec4d_unpackhi(u, v));
}

FLINT_FORCE_INLINE vec4d vec4d_unpackhi_permute_3_1_2_0(vec4d u, vec4d v) {
    return vec4d_permute_3_1_2_0(vec4d_unpackhi(u, v));
}

FLINT_FORCE_INLINE vec4d vec4d_unpacklo_permute_3_1_2_0(vec4d u, vec4d v) {
    return vec4d_permute_3_1_2_0(vec4d_unpacklo(u, v));
}

/* view the 4 vectors as the rows of a 4x4 matrix */
#define VEC4D_TRANSPOSE(z0, z1, z2, z3, a0, a1, a2, a3) \
{ \
    vec4d _t0, _t1, _t2, _t3; \
    _t0 = vec4d_unpacklo(a0, a1); \
    _t1 = vec4d_unpackhi(a0, a1); \
    _t2 = vec4d_unpacklo(a2, a3); \
    _t3 = vec4d_unpackhi(a2, a3); \
    z0 = vec4d_permute2_0_2(_t0, _t2); \
    z1 = vec4d_permute2_0_2(_t1, _t3); \
    z2 = vec4d_permute2_1_3(_t0, _t2); \
    z3 = vec4d_permute2_1_3(_t1, _t3); \
}

FLINT_FORCE_INLINE vec4d vec4d_cmp_ge(vec4d a, vec4d b) {
    return _mm256_cmp_pd(a, b, _CMP_GE_OQ);
}

FLINT_FORCE_INLINE vec4d vec4d_cmp_gt(vec4d a, vec4d b) {
    return _mm256_cmp_pd(a, b, _CMP_GT_OQ);
}

/*
    Masks, bitwise operations and integer lanes (every backend provides
    these with the same semantics):

    vec4d_cmp_xx(a, b) returns a mask with all bits set in the lanes
    where the predicate holds and all bits clear elsewhere. eq, lt, le,
    gt, ge are ordered (false if a lane of a or b is a NaN); ne, nlt,
    nle, ngt, nge are their negations (true on a NaN).
    vec4d_blendv(a, b, c) takes the lane from b where the sign bit of c
    is set and from a elsewhere, so a mask works as c.
    vec4d_movemask(a) collects the sign bits: lane i gives bit i.
    vec4d_bit_and/or/xor act on the bits; vec4d_bit_andnot(a, b) is
    (~a) & b.
    vec4d_bits_* view each lane as a uint64_t: add and sub are modulo
    2^64 and the shifts are logical.
    vec4di holds 4 table indices: vec4d_to_index(a) converts lanes
    holding integers in [0, 2^31), and vec4d_gather(t, i) returns
    {t[i0], t[i1], t[i2], t[i3]}.
*/

FLINT_FORCE_INLINE vec4d vec4d_cmp_eq(vec4d a, vec4d b) {
    return _mm256_cmp_pd(a, b, _CMP_EQ_OQ);
}

FLINT_FORCE_INLINE vec4d vec4d_cmp_ne(vec4d a, vec4d b) {
    return _mm256_cmp_pd(a, b, _CMP_NEQ_UQ);
}

FLINT_FORCE_INLINE vec4d vec4d_cmp_lt(vec4d a, vec4d b) {
    return _mm256_cmp_pd(a, b, _CMP_LT_OQ);
}

FLINT_FORCE_INLINE vec4d vec4d_cmp_le(vec4d a, vec4d b) {
    return _mm256_cmp_pd(a, b, _CMP_LE_OQ);
}

FLINT_FORCE_INLINE vec4d vec4d_cmp_nlt(vec4d a, vec4d b) {
    return _mm256_cmp_pd(a, b, _CMP_NLT_UQ);
}

FLINT_FORCE_INLINE vec4d vec4d_cmp_nle(vec4d a, vec4d b) {
    return _mm256_cmp_pd(a, b, _CMP_NLE_UQ);
}

FLINT_FORCE_INLINE vec4d vec4d_cmp_ngt(vec4d a, vec4d b) {
    return _mm256_cmp_pd(a, b, _CMP_NGT_UQ);
}

FLINT_FORCE_INLINE vec4d vec4d_cmp_nge(vec4d a, vec4d b) {
    return _mm256_cmp_pd(a, b, _CMP_NGE_UQ);
}

FLINT_FORCE_INLINE vec4d vec4d_bit_and(vec4d a, vec4d b) {
    return _mm256_and_pd(a, b);
}

FLINT_FORCE_INLINE vec4d vec4d_bit_or(vec4d a, vec4d b) {
    return _mm256_or_pd(a, b);
}

FLINT_FORCE_INLINE vec4d vec4d_bit_xor(vec4d a, vec4d b) {
    return _mm256_xor_pd(a, b);
}

FLINT_FORCE_INLINE vec4d vec4d_bit_andnot(vec4d a, vec4d b) {
    return _mm256_andnot_pd(a, b);
}

FLINT_FORCE_INLINE int vec4d_movemask(vec4d a) {
    return _mm256_movemask_pd(a);
}

FLINT_FORCE_INLINE vec4d vec4d_sqrt(vec4d a) {
    return _mm256_sqrt_pd(a);
}

FLINT_FORCE_INLINE vec4d vec4d_bits_set_u64(uint64_t a) {
    return _mm256_castsi256_pd(_mm256_set1_epi64x((long long) a));
}

FLINT_FORCE_INLINE vec4d vec4d_bits_add(vec4d a, vec4d b) {
    return _mm256_castsi256_pd(_mm256_add_epi64(_mm256_castpd_si256(a), _mm256_castpd_si256(b)));
}

FLINT_FORCE_INLINE vec4d vec4d_bits_sub(vec4d a, vec4d b) {
    return _mm256_castsi256_pd(_mm256_sub_epi64(_mm256_castpd_si256(a), _mm256_castpd_si256(b)));
}

FLINT_FORCE_INLINE vec4d vec4d_bits_shl(vec4d a, int n) {
    return _mm256_castsi256_pd(_mm256_slli_epi64(_mm256_castpd_si256(a), n));
}

FLINT_FORCE_INLINE vec4d vec4d_bits_shr(vec4d a, int n) {
    return _mm256_castsi256_pd(_mm256_srli_epi64(_mm256_castpd_si256(a), n));
}

typedef __m128i vec4di;

FLINT_FORCE_INLINE vec4di vec4d_to_index(vec4d a) {
    return _mm256_cvtpd_epi32(a);
}

FLINT_FORCE_INLINE vec4d vec4d_gather(const double * t, vec4di i) {
    return _mm256_i32gather_pd(t, i, 8);
}

FLINT_FORCE_INLINE vec4d vec4d_reduce_0n_to_pmhn(vec4d a, vec4d n) {
    vec4d halfn = vec4d_half(n);
    return vec4d_blendv(a, vec4d_sub(a, n), vec4d_cmp_gt(a, halfn));
}

FLINT_FORCE_INLINE vec4d vec4d_reduce_pm1n_to_pmhn(vec4d a, vec4d n) {
    vec4d halfn = vec4d_half(n);
    vec4d t = vec4d_blendv(n, vec4d_neg(n), a);
    a = vec4d_blendv(a, vec4d_sub(a, t), vec4d_cmp_gt(vec4d_abs(a), halfn));
    return a;
}

/* [0,2n) to [0,n) */
FLINT_FORCE_INLINE vec4d vec4d_reduce_2n_to_n(vec4d a, vec4d n) {
    vec4d s = vec4d_sub(a, n);
    return vec4d_blendv(s, a, s);
}

FLINT_FORCE_INLINE vec4n vec4d_convert_limited_vec4n(vec4d a) {
    __m256d t = _mm256_set1_pd(0x1.0p52);
    return _mm256_castpd_si256(_mm256_xor_pd(_mm256_add_pd(a, t), t));
}

/* vec4n -- AVX2 ***********************************************************/

FLINT_FORCE_INLINE void vec4n_print(vec4n a)
{
    flint_printf("[hi %016llx_%016llx_%016llx_%016llx lo]",
        _mm256_extract_epi64(a, 3),
        _mm256_extract_epi64(a, 2),
        _mm256_extract_epi64(a, 1),
        _mm256_extract_epi64(a, 0));
}

FLINT_FORCE_INLINE vec4n vec4n_load_unaligned(const ulong* a) {
    return _mm256_loadu_si256((__m256i*) a);
}

FLINT_FORCE_INLINE void vec4n_store_unaligned(ulong* z, vec4n a) {
    _mm256_storeu_si256((__m256i*) z, a);
}

/* same, as two 16-byte stores (see nmod_mat/transpose.c) */
FLINT_FORCE_INLINE void vec4n_store_unaligned_halves(ulong* z, vec4n a) {
    _mm_storeu_si128((__m128i*) z, _mm256_castsi256_si128(a));
    _mm_storeu_si128((__m128i*) (z + 2), _mm256_extracti128_si256(a, 1));
}

/* return {a[0], b[0], a[2], b[2]} */
FLINT_FORCE_INLINE vec4n vec4n_unpacklo(vec4n a, vec4n b) {
    return _mm256_unpacklo_epi64(a, b);
}

/* return {a[1], b[1], a[3], b[3]} */
FLINT_FORCE_INLINE vec4n vec4n_unpackhi(vec4n a, vec4n b) {
    return _mm256_unpackhi_epi64(a, b);
}

/* permute2_i0_i1(a, b): return {v[i0], v[i1]}, as for vec4d */
#define DEFINE_IT(i0, i1) \
FLINT_FORCE_INLINE vec4n CAT4(vec4n, permute2, i0, i1)(vec4n a, vec4n b) { \
    return _mm256_permute2x128_si256(a, b, i0 + 16*i1); \
}
DEFINE_IT(0,2)
DEFINE_IT(1,3)
#undef DEFINE_IT

/* view the 4 vectors as the rows of a 4x4 matrix, as VEC4D_TRANSPOSE */
#define VEC4N_TRANSPOSE(z0, z1, z2, z3, a0, a1, a2, a3) \
{ \
    vec4n _t0, _t1, _t2, _t3; \
    _t0 = vec4n_unpacklo(a0, a1); \
    _t1 = vec4n_unpackhi(a0, a1); \
    _t2 = vec4n_unpacklo(a2, a3); \
    _t3 = vec4n_unpackhi(a2, a3); \
    z0 = vec4n_permute2_0_2(_t0, _t2); \
    z1 = vec4n_permute2_0_2(_t1, _t3); \
    z2 = vec4n_permute2_1_3(_t0, _t2); \
    z3 = vec4n_permute2_1_3(_t1, _t3); \
}

/* permute_i0_i1_i2_i3(a): return {a[i0], a[i1], a[i2], a[i3]} */
#ifndef AVOID_AVX2
#define DEFINE_IT(i0, i1, i2, i3)                                        \
FLINT_FORCE_INLINE vec4n CAT6(vec4n, permute, i0, i1, i2, i3)(vec4n a) { \
    return _mm256_permute4x64_epi64(a, i0 + 4*(i1 + 4*(i2 + 4*i3)));     \
}
#else
#define DEFINE_IT(i0, i1, i2, i3)                                        \
FLINT_FORCE_INLINE vec4n CAT6(vec4n, permute, i0, i1, i2, i3)(vec4n a) { \
    return vec4n_set_n4(a[i0], a[i1], a[i2], a[i3]);                     \
}
#endif
DEFINE_IT(3,2,1,0)
#undef DEFINE_IT

FLINT_FORCE_INLINE vec4n vec4n_zero(void)
{
    return _mm256_setzero_si256();
}

FLINT_FORCE_INLINE vec4n vec4n_set_n4(ulong a0, ulong a1, ulong a2, ulong a3) {
    return _mm256_set_epi64x(a3, a2, a1, a0);
}

FLINT_FORCE_INLINE vec4n vec4n_set_n(ulong a) {
  return _mm256_set1_epi64x(a);
}

FLINT_FORCE_INLINE vec4n vec4n_add(vec4n a, vec4n b)
{
    return _mm256_add_epi64(a, b);
}

FLINT_FORCE_INLINE vec4n vec4n_sub(vec4n a, vec4n b)
{
    return _mm256_sub_epi64(a, b);
}

/* for n < 2^63 */
FLINT_FORCE_INLINE vec4n vec4n_addmod_limited(vec4n a, vec4n b, vec4n n)
{
    vec4n s = vec4n_add(a, b);
    vec4n t = vec4n_sub(s, n);
    vec4n m = _mm256_srai_epi32(t, 31);
          m = _mm256_shuffle_epi32(m, 1 + 4*(1 + 4*(3 + 4*(3))));
    return _mm256_blendv_epi8(t, s, m);
}

/* for n <= 2^31: a + b < 2^32 fits in the low halves of the lanes, and is
   reduced by a minimum on 32-bit lanes (the high halves stay zero) */
FLINT_FORCE_INLINE vec4n vec4n_addmod_31(vec4n a, vec4n b, vec4n n)
{
    vec4n s = vec4n_add(a, b);
    return _mm256_min_epu32(s, _mm256_sub_epi32(s, n));
}

FLINT_FORCE_INLINE vec4n vec4n_addmod(vec4n a, vec4n b, vec4n n)
{
    vec4n tt = vec4n_set_n(0x8000000000000000);
    vec4n s = vec4n_add(a, b);
#if 0
    vec4n  m = vec4n_sub(n, tt);
    vec4n t0 = vec4n_sub(m, a);
    vec4n t1 = vec4n_sub(b, tt);
    vec4n t2 = vec4n_sub(t1, t0);
    return _mm256_blendv_epi8(s, t2, _mm256_cmpgt_epi64(t1, t0));
#else
    vec4n t0 = vec4n_sub(s, n);
    vec4n t1 = vec4n_sub(a, tt);
    vec4n t2 = vec4n_sub(t0, tt);
    return _mm256_blendv_epi8(t0, s, _mm256_cmpgt_epi64(t2, t1));
#endif
}

/* the products of the low 32 bits of the lanes, as unsigned 64-bit integers
 * (vec4n_mul) or as signed ones, modulo 2^64 (vec4n_mul_signed); AVX2 and
 * NEON only */
FLINT_FORCE_INLINE vec4n vec4n_mul(vec4n u, vec4n v)
{
    return _mm256_mul_epu32(u, v);
}

FLINT_FORCE_INLINE vec4n vec4n_mul_signed(vec4n u, vec4n v)
{
    return _mm256_mul_epi32(u, v);
}

// compilers accept non-(compile-time-)constant b with srli
// (still, faster if constant)
FLINT_FORCE_INLINE vec4n vec4n_bit_shift_right(vec4n a, ulong b) {
    return _mm256_srli_epi64(a, b);
}

#define vec4n_bit_shift_right_32(a) vec4n_bit_shift_right((a), 32)

FLINT_FORCE_INLINE vec4n vec4n_bit_and(vec4n a, vec4n b) {
    return _mm256_and_si256(a, b);
}

FLINT_FORCE_INLINE vec4n vec4n_bit_or(vec4n a, vec4n b) {
    return _mm256_or_si256(a, b);
}

FLINT_FORCE_INLINE vec4n vec4n_bit_shift_left(vec4n a, ulong b) {
    return _mm256_slli_epi64(a, b);
}

FLINT_FORCE_INLINE vec4n vec4n_load_aligned(const ulong* a) {
    return _mm256_load_si256((const __m256i*) a);
}

FLINT_FORCE_INLINE void vec4n_store_aligned(ulong* z, vec4n a) {
    _mm256_store_si256((__m256i*) z, a);
}

/* return {b[3], a[0], a[1], a[2]}: the lanes of a moved up by one, the
   top lane of b entering at the bottom */
FLINT_FORCE_INLINE vec4n vec4n_shift_lanes_up(vec4n a, vec4n b) {
    return _mm256_alignr_epi8(a, _mm256_permute2x128_si256(b, a, 0x21), 8);
}

FLINT_FORCE_INLINE vec4d vec4n_convert_limited_vec4d(vec4n a) {
    __m256d t = _mm256_set1_pd(0x1.0p52);
    return _mm256_sub_pd(_mm256_or_pd(_mm256_castsi256_pd(a), t), t);
}

// horizontal sum
FLINT_FORCE_INLINE ulong vec4n_horizontal_sum(vec4n a) {
    vec4n a_hi = _mm256_shuffle_epi32(a, 14);  // 14 == 0b00001110
    vec4n sum_lo = _mm256_add_epi64(a, a_hi);
    vec2n sum_hi = _mm256_extracti128_si256(sum_lo, 1);
    vec2n sum = _mm_add_epi64(_mm256_castsi256_si128(sum_lo), sum_hi);
    return (ulong) _mm_cvtsi128_si64(sum);
}


/* vec8d -- AVX2 ***********************************************************/

FLINT_FORCE_INLINE double vec8d_get_index(vec8d a, int i) {
    return i < 4 ? vec4d_get_index(a.e1, i) : vec4d_get_index(a.e2, i - 4);
}

FLINT_FORCE_INLINE vec8d vec8d_set_d(double a) {
    vec4d z1 = vec4d_set_d(a);
    vec8d z = {z1, z1};
    return z;
}

FLINT_FORCE_INLINE vec8d vec8d_set_d8(double a0, double a1, double a2, double a3, double a4, double a5, double a6, double a7) {
    vec4d z1 = vec4d_set_d4(a0, a1, a2, a3);
    vec4d z2 = vec4d_set_d4(a4, a5, a6, a7);
    vec8d z = {z1, z2};
    return z;
}

FLINT_FORCE_INLINE vec8d vec8d_load(const double* a) {
    vec8d z = {vec4d_load(a+0), vec4d_load(a+4)};
    return z;
}

FLINT_FORCE_INLINE vec8d vec8d_load_aligned(const double* a) {
    vec8d z = {vec4d_load_aligned(a+0), vec4d_load_aligned(a+4)};
    return z;
}

FLINT_FORCE_INLINE vec8d vec8d_load_unaligned(const double* a) {
    vec8d z = {vec4d_load_unaligned(a+0), vec4d_load_unaligned(a+4)};
    return z;
}

FLINT_FORCE_INLINE void vec8d_store(double* z, vec8d a) {
    vec4d_store(z+0, a.e1);
    vec4d_store(z+4, a.e2);
}

FLINT_FORCE_INLINE void vec8d_store_aligned(double* z, vec8d a) {
    vec4d_store_aligned(z+0, a.e1);
    vec4d_store_aligned(z+4, a.e2);
}

FLINT_FORCE_INLINE void vec8d_store_unaligned(double* z, vec8d a) {
    vec4d_store_unaligned(z+0, a.e1);
    vec4d_store_unaligned(z+4, a.e2);
}

FLINT_FORCE_INLINE int vec8d_same(vec8d a, vec8d b) {
    return vec4d_same(a.e1, b.e1) && vec4d_same(a.e2, b.e2);
}

FLINT_FORCE_INLINE vec8d vec8n_convert_limited_vec8d(vec8n a) {
    vec8d z = {vec4n_convert_limited_vec4d(a.e1), vec4n_convert_limited_vec4d(a.e2)};
    return z;
}

/* !!! the outputs are also permuted !!! */
FLINT_FORCE_INLINE vec8d _vec8i32_convert_vec8d(__m256i a)
{
    __m256i mask = _mm256_set1_epi32(0x43300000);
    __m256i ak0 = _mm256_unpacklo_epi32(a, mask);
    __m256i ak1 = _mm256_unpackhi_epi32(a, mask);
    __m256d t = _mm256_set1_pd(0x1.0p52);
    vec8d z;
    z.e1 = _mm256_sub_pd(_mm256_castsi256_pd(ak0), t);
    z.e2 = _mm256_sub_pd(_mm256_castsi256_pd(ak1), t);
    return z;
}


/*
    round_mul(a, b): round(a*b) to the nearest integer.

    With FLINT_FFT_SMALL_ROUND_USE_NATIVE (set per architecture in
    flint-mparam.h) this is round(mul(a, b)) using vroundpd. Otherwise it
    uses the magic constant R = 1.5*2^52: fmadd(a, b, R) is the exact a*b + R
    correctly rounded to an integer (single rounding), then R is subtracted
    exactly. This requires |a*b| <= 2^51 and round-to-nearest mode, has
    q_error = 1/2 exactly, and avoids vroundpd, which is 2 uops with 8 cycles
    latency on Intel cores since Skylake (but 1 uop, 3 cycles on Zen 2-5).

    The requirement |a*b| <= 2^51 is not checked, and violating it does not
    give a rounding error but something else: for a*b > 2^51 the result is
    an integer that may be off by more than 1/2 (the spacing of the doubles
    near R + a*b is 2 or more), and for a*b < -2^51 it may not be an integer
    at all (the spacing near R + a*b is 1/2 or less). With native rounding
    there is no such requirement, so a caller exceeding it goes unnoticed
    on the targets that use native rounding (see mulmod_fast below).

    FLINT_ROUND_MUL_USE_ROUND / FLINT_ROUND_MUL_USE_MAGIC force either
    choice, for testing and profiling.
*/
#include "flint-mparam.h"

#ifndef FLINT_FFT_SMALL_ROUND_USE_NATIVE
# define FLINT_FFT_SMALL_ROUND_USE_NATIVE 1
#endif

#if defined(FLINT_ROUND_MUL_USE_ROUND) \
    || (FLINT_FFT_SMALL_ROUND_USE_NATIVE && !defined(FLINT_ROUND_MUL_USE_MAGIC))
FLINT_FORCE_INLINE vec1d vec1d_round_mul(vec1d a, vec1d b) { return vec1d_round(vec1d_mul(a, b)); }
FLINT_FORCE_INLINE vec4d vec4d_round_mul(vec4d a, vec4d b) { return vec4d_round(vec4d_mul(a, b)); }
#else
FLINT_FORCE_INLINE vec1d vec1d_round_mul(vec1d a, vec1d b) {
    return vec1d_sub(vec1d_fmadd(a, b, 6755399441055744.0), 6755399441055744.0);
}
FLINT_FORCE_INLINE vec4d vec4d_round_mul(vec4d a, vec4d b) {
    vec4d R = vec4d_set_d(6755399441055744.0);
    return vec4d_sub(vec4d_fmadd(a, b, R), R);
}
#endif

/*
    reduce_pm1no_to_0n(a, n): return a mod n in [0,n) assuming a in (-n,n).

    vec4d_blendv tests the sign bit, so a = -0.0 gives n rather than 0 for
    vec4d (and vec8d); vec1d, which compares with 0, returns -0.0. This is
    a known property, kept to save an instruction (a comparison a < 0
    would fix it). reduce_to_0n inherits it, but only for a = -0.0: in
    round-to-nearest mode, reduce_to_pm1no returns -0.0 only for a = -0.0.
*/
#define DEFINE_IT(V) \
FLINT_FORCE_INLINE V V##_reduce_pm1no_to_0n(V a, V n) { \
    return V##_blendv(a, V##_add(a, n), a); \
}
DEFINE_IT(vec1d)
DEFINE_IT(vec4d)
#undef DEFINE_IT

/*
    reduce_to_pm1n(a, n, ninv): return a mod n in [-n,n], for |a| < 2^53
    and, when round_mul uses the magic constant, |a*ninv| <= 2^51 (about
    |a| <= 2^51*n). The second condition follows from the first for n >= 4;
    for n <= 3 and |a| close to 2^53 the result can be wrong (for negative
    a not even an integer). The same applies to reduce_to_pm1no and
    reduce_to_0n.

    [-n, n] is the documented range, used in the bound analyses of the
    transforms. The result is a - q*n with q the nearest integer to a
    computed a*ninv, whose relative error is at most 2^-52 (ninv, and the
    rounding of mul(a, ninv) on the native-rounding path), so in fact
    |result| <= n/2 + 2^-52*|a| <= n/2 + 2 for |a| < 2^53. The truncated
    inverse transform relies on this tighter range, see the end of
    mulmod_satisfies_bounds.c.
*/
#define DEFINE_IT(V) \
FLINT_FORCE_INLINE V V##_reduce_to_pm1n(V a, V n, V ninv) { \
    return V##_fnmadd(V##_round_mul(a, ninv), n, a); \
}
DEFINE_IT(vec1d)
DEFINE_IT(vec4d)
#undef DEFINE_IT

/* reduce_to_pm1no(a, n, ninv): return a mod n in (-n,n), see reduce_to_pm1n */
#define DEFINE_IT(V) \
FLINT_FORCE_INLINE V V##_reduce_to_pm1no(V a, V n, V ninv) { \
    return V##_fnmadd(V##_round_mul(a, ninv), n, a); \
}
DEFINE_IT(vec1d)
DEFINE_IT(vec4d)
#undef DEFINE_IT


/* reduce_to_0n(a, n, ninv): return a mod n in [0,n), with the assumptions
   of reduce_to_pm1n and the -0.0 caveat of reduce_pm1no_to_0n */
#define DEFINE_IT(V) \
FLINT_FORCE_INLINE V V##_reduce_to_0n(V a, V n, V ninv) { \
    return V##_reduce_pm1no_to_0n(V##_reduce_to_pm1no(a, n, ninv), n); \
}
DEFINE_IT(vec1d)
DEFINE_IT(vec4d)
#undef DEFINE_IT

#define DEFINE_IT(V) \
FLINT_FORCE_INLINE int V##_same_mod(V a, V b, V n, V ninv) { \
    return V##_same(V##_reduce_to_0n(a, n, ninv), V##_reduce_to_0n(b, n, ninv)); \
}
DEFINE_IT(vec1d)
DEFINE_IT(vec4d)
#undef DEFINE_IT

/*
    mulmod(a, b, n, 1.0/n): return a*b mod n
    assuming fft_small_mulmod_satisfies_bounds(n):
     Products a*b in the range (-2*n^2, 2*n^2) are reduced to the range (-1*n, 1*n).
     Products a*b in the range (-4*n^2, 4*n^2) are reduced to the range (-3/2*n, 3/2*n).
    otherwise the more pessimistic:
     Products a*b in the range (-2*n^2, 2*n^2) are reduced to the range (-9/8*n, 9/8*n).
     Products a*b in the range (-4*n^2, 4*n^2) are reduced to the range (-7/4*n, 7/4*n).
    floating point round mode is always assumed to be set to nearest

    These are the documented ranges, proven in mulmod_satisfies_bounds.c
    and used in the bound analyses of the transforms. The result is
    a*b - q*n with q the nearest integer to a computed h*ninv, h = mul(a, b),
    whose error relative to a*b/n is at most 3*2^-53 (rounding of h, error
    of ninv, rounding of mul(h, ninv)), so independently of the above
     |result| <= n/2 + 3*2^-53*|a*b|      for |a*b| < 2^103.
    In particular products larger than 4*n^2 still give a correct
    representative, only a larger one. The bound is close to n/2 when
    |a*b| is far below 2^53*n, e.g. when one operand is a twiddle factor
    in (-n/2, n/2) and the other is small.
    The truncated inverse transform relies on this tighter range, see the
    end of mulmod_satisfies_bounds.c.
*/
#define DEFINE_IT(V) \
FLINT_FORCE_INLINE V V##_mulmod(V a, V b, V n, V ninv) { \
    V h = V##_mul(a, b); \
    V q = V##_round(V##_mul(h, ninv)); \
    V l = V##_fmsub(a, b, h); \
    return V##_add(V##_fnmadd(q, n, h), l); \
} \
 \
FLINT_FORCE_INLINE V V##_nmulmod(V a, V b, V n, V ninv) { \
    V h = V##_mul(a, b); \
    V q = V##_round(V##_mul(h, ninv)); \
    V l = V##_fnmadd(a, b, h); \
    return V##_sub(l, V##_fnmadd(q, n, h)); \
}

DEFINE_IT(vec1d)
DEFINE_IT(vec4d)
#undef DEFINE_IT

/*
    mulmod_fast(a, b, n, ninv): same as mulmod, with round_mul for the quotient.

    Requires |a*b| <= 2^51*n, which for n < 2^50 is implied by |a*b| < 2*n^2
    (this is how the callers state it). Under this condition the
    result is a*b mod n in (-n, n), as for mulmod, assuming
    fft_small_mulmod_satisfies_bounds(n) (the quotient is computed at
    least as accurately as in mulmod), and |result| <= n/2 + 2^-52*|a*b|
    on the magic-constant path (n/2 + 3*2^-53*|a*b| on the native path).

    Unlike for mulmod, larger products are not allowed.
    With the magic constant (FLINT_FFT_SMALL_ROUND_USE_NATIVE 0, set for the
    Intel targets in their flint-mparam.h) a violation is silent: for
    a*b > 2^51*n the result is still a correct representative, possibly
    outside (-n, n), but for a*b < -2^51*n it may not be an integer, that is,
    it is wrong (for instance mulmod_fast(-(3n - 1), n - 1) with
    n = 1086317488242689).
    With native rounding (other x86-64 targets, ARM) mulmod_fast is exactly
    mulmod, so a caller violating the requirement goes unnoticed there;
    defining FLINT_ROUND_MUL_USE_MAGIC forces the magic constant on any
    x86-64 target, for testing.
*/
#define DEFINE_IT(V) \
FLINT_FORCE_INLINE V V##_mulmod_fast(V a, V b, V n, V ninv) { \
    V h = V##_mul(a, b); \
    V q = V##_round_mul(h, ninv); \
    V l = V##_fmsub(a, b, h); \
    return V##_add(V##_fnmadd(q, n, h), l); \
} \
 \
FLINT_FORCE_INLINE V V##_nmulmod_fast(V a, V b, V n, V ninv) { \
    V h = V##_mul(a, b); \
    V q = V##_round_mul(h, ninv); \
    V l = V##_fnmadd(a, b, h); \
    return V##_sub(l, V##_fnmadd(q, n, h)); \
}
DEFINE_IT(vec1d)
DEFINE_IT(vec4d)
#undef DEFINE_IT




#define EXTEND_VEC_DEF0(U, V, f) \
FLINT_FORCE_INLINE V V##f(void) { \
    U z1 = U##f(); \
    U z2 = U##f(); \
    V z = {z1, z2}; \
    return z; \
}

#define EXTEND_VEC_DEF1(U, V, f) \
FLINT_FORCE_INLINE V V##f(V a) { \
    U z1 = U##f(a.e1); \
    U z2 = U##f(a.e2); \
    V z = {z1, z2}; \
    return z; \
}

#define EXTEND_VEC_DEF2(U, V, f) \
FLINT_FORCE_INLINE V V##f(V a, V b) { \
    U z1 = U##f(a.e1, b.e1); \
    U z2 = U##f(a.e2, b.e2); \
    V z = {z1, z2}; \
    return z; \
}

#define EXTEND_VEC_DEF3(U, V, f) \
FLINT_FORCE_INLINE V V##f(V a, V b, V c) { \
    U z1 = U##f(a.e1, b.e1, c.e1); \
    U z2 = U##f(a.e2, b.e2, c.e2); \
    V z = {z1, z2}; \
    return z; \
}

#define EXTEND_VEC_DEF4(U, V, f) \
FLINT_FORCE_INLINE V V##f(V a, V b, V c, V d) { \
    U z1 = U##f(a.e1, b.e1, c.e1, d.e1); \
    U z2 = U##f(a.e2, b.e2, c.e2, d.e2); \
    V z = {z1, z2}; \
    return z; \
}

EXTEND_VEC_DEF0(vec4d, vec8d, _zero)
EXTEND_VEC_DEF1(vec4d, vec8d, _neg)
EXTEND_VEC_DEF1(vec4d, vec8d, _round)
EXTEND_VEC_DEF2(vec4d, vec8d, _add)
EXTEND_VEC_DEF2(vec4d, vec8d, _sub)
EXTEND_VEC_DEF2(vec4d, vec8d, _min)
EXTEND_VEC_DEF2(vec4d, vec8d, _max)
EXTEND_VEC_DEF2(vec4d, vec8d, _mul)
EXTEND_VEC_DEF2(vec4d, vec8d, _div)
EXTEND_VEC_DEF2(vec4d, vec8d, _reduce_pm1n_to_pmhn)
EXTEND_VEC_DEF2(vec4d, vec8d, _reduce_pm1no_to_0n)
EXTEND_VEC_DEF2(vec4d, vec8d, _reduce_2n_to_n)
EXTEND_VEC_DEF3(vec4d, vec8d, _reduce_to_pm1n)
EXTEND_VEC_DEF3(vec4d, vec8d, _reduce_to_pm1no)
EXTEND_VEC_DEF3(vec4d, vec8d, _reduce_to_0n)
EXTEND_VEC_DEF3(vec4d, vec8d, _fmadd)
EXTEND_VEC_DEF3(vec4d, vec8d, _fmsub)
EXTEND_VEC_DEF3(vec4d, vec8d, _fnmadd)
EXTEND_VEC_DEF3(vec4d, vec8d, _fnmsub)
EXTEND_VEC_DEF3(vec4d, vec8d, _blendv)
EXTEND_VEC_DEF3(vec4n, vec8n, _addmod)
EXTEND_VEC_DEF3(vec4n, vec8n, _addmod_limited)
EXTEND_VEC_DEF4(vec4d, vec8d, _mulmod)
EXTEND_VEC_DEF4(vec4d, vec8d, _nmulmod)
EXTEND_VEC_DEF4(vec4d, vec8d, _mulmod_fast)
EXTEND_VEC_DEF4(vec4d, vec8d, _nmulmod_fast)


#undef EXTEND_VEC_DEF4
#undef EXTEND_VEC_DEF3
#undef EXTEND_VEC_DEF2
#undef EXTEND_VEC_DEF1
#undef EXTEND_VEC_DEF0



/* vec8n -- AVX2 ***********************************************************/

FLINT_FORCE_INLINE vec8n vec8n_load_unaligned(const ulong* a) {
    vec8n z = {vec4n_load_unaligned(a+0), vec4n_load_unaligned(a+4)};
    return z;
}

FLINT_FORCE_INLINE vec8n vec8n_set_n(ulong a) {
    vec4n x = vec4n_set_n(a);
    vec8n z = {x, x};
    return z;
}

FLINT_FORCE_INLINE vec8n vec8n_bit_shift_right(vec8n a, ulong b) {
    vec8n z = {vec4n_bit_shift_right(a.e1, b), vec4n_bit_shift_right(a.e2, b)};
    return z;
}

#define vec8n_bit_shift_right_32(a) vec8n_bit_shift_right((a), 32)

FLINT_FORCE_INLINE vec8n vec8n_bit_and(vec8n a, vec8n b) {
    vec8n z = {vec4n_bit_and(a.e1, b.e1), vec4n_bit_and(a.e2, b.e2)};
    return z;
}




/* vec1f -- AVX2 ***********************************************************/

FLINT_FORCE_INLINE vec1f vec1f_load(const float* a) {
    return a[0];
}

FLINT_FORCE_INLINE vec1f vec1f_load_aligned(const float* a) {
    return a[0];
}

FLINT_FORCE_INLINE vec1f vec1f_load_unaligned(const float* a) {
    return a[0];
}

FLINT_FORCE_INLINE void vec1f_store(float* z, vec1f a) {
    z[0] = a;
}

FLINT_FORCE_INLINE void vec1f_store_aligned(float* z, vec1f a) {
    z[0] = a;
}

FLINT_FORCE_INLINE void vec1f_store_unaligned(float* z, vec1f a) {
    z[0] = a;
}

FLINT_FORCE_INLINE vec1f vec1f_zero(void) {
    return 0.0f;
}

FLINT_FORCE_INLINE vec1f vec1f_set_f(float a) {
    return a;
}

FLINT_FORCE_INLINE vec1f vec1f_add(vec1f a, vec1f b) {
    return a + b;
}

FLINT_FORCE_INLINE vec1f vec1f_sub(vec1f a, vec1f b) {
    return a - b;
}

FLINT_FORCE_INLINE vec1f vec1f_mul(vec1f a, vec1f b) {
    return a * b;
}

FLINT_FORCE_INLINE vec1f vec1f_fmadd(vec1f a, vec1f b, vec1f c) {
    return fmaf(a, b, c);
}

FLINT_FORCE_INLINE vec1f vec1f_fnmadd(vec1f a, vec1f b, vec1f c) {
    return fmaf(-a, b, c);
}

FLINT_FORCE_INLINE vec1f vec1f_floor(vec1f a) {
    return floorf(a);
}

/* vec4f -- AVX2 ***********************************************************/

FLINT_FORCE_INLINE vec4f vec4f_load(const float* a) {
    return _mm_load_ps(a);
}

FLINT_FORCE_INLINE vec4f vec4f_load_aligned(const float* a) {
    return _mm_load_ps(a);
}

FLINT_FORCE_INLINE vec4f vec4f_load_unaligned(const float* a) {
    return _mm_loadu_ps(a);
}

FLINT_FORCE_INLINE void vec4f_store(float* z, vec4f a) {
    _mm_store_ps(z, a);
}

FLINT_FORCE_INLINE void vec4f_store_aligned(float* z, vec4f a) {
    _mm_store_ps(z, a);
}

FLINT_FORCE_INLINE void vec4f_store_unaligned(float* z, vec4f a) {
    _mm_storeu_ps(z, a);
}

FLINT_FORCE_INLINE vec4f vec4f_zero(void) {
    return _mm_setzero_ps();
}

FLINT_FORCE_INLINE vec4f vec4f_set_f(float a) {
    return _mm_set1_ps(a);
}

FLINT_FORCE_INLINE vec4f vec4f_add(vec4f a, vec4f b) {
    return _mm_add_ps(a, b);
}

FLINT_FORCE_INLINE vec4f vec4f_sub(vec4f a, vec4f b) {
    return _mm_sub_ps(a, b);
}

FLINT_FORCE_INLINE vec4f vec4f_mul(vec4f a, vec4f b) {
    return _mm_mul_ps(a, b);
}

FLINT_FORCE_INLINE vec4f vec4f_fmadd(vec4f a, vec4f b, vec4f c) {
    return _mm_fmadd_ps(a, b, c);
}

FLINT_FORCE_INLINE vec4f vec4f_fnmadd(vec4f a, vec4f b, vec4f c) {
    return _mm_fnmadd_ps(a, b, c);
}

FLINT_FORCE_INLINE vec4f vec4f_floor(vec4f a) {
    return _mm_floor_ps(a);
}

/* vec8f -- AVX2 ***********************************************************/

FLINT_FORCE_INLINE vec8f vec8f_load(const float* a) {
    return _mm256_load_ps(a);
}

FLINT_FORCE_INLINE vec8f vec8f_load_aligned(const float* a) {
    return _mm256_load_ps(a);
}

FLINT_FORCE_INLINE vec8f vec8f_load_unaligned(const float* a) {
    return _mm256_loadu_ps(a);
}

FLINT_FORCE_INLINE void vec8f_store(float* z, vec8f a) {
    _mm256_store_ps(z, a);
}

FLINT_FORCE_INLINE void vec8f_store_aligned(float* z, vec8f a) {
    _mm256_store_ps(z, a);
}

FLINT_FORCE_INLINE void vec8f_store_unaligned(float* z, vec8f a) {
    _mm256_storeu_ps(z, a);
}

FLINT_FORCE_INLINE vec8f vec8f_zero(void) {
    return _mm256_setzero_ps();
}

FLINT_FORCE_INLINE vec8f vec8f_set_f(float a) {
    return _mm256_set1_ps(a);
}

FLINT_FORCE_INLINE vec8f vec8f_add(vec8f a, vec8f b) {
    return _mm256_add_ps(a, b);
}

FLINT_FORCE_INLINE vec8f vec8f_sub(vec8f a, vec8f b) {
    return _mm256_sub_ps(a, b);
}

FLINT_FORCE_INLINE vec8f vec8f_mul(vec8f a, vec8f b) {
    return _mm256_mul_ps(a, b);
}

FLINT_FORCE_INLINE vec8f vec8f_fmadd(vec8f a, vec8f b, vec8f c) {
    return _mm256_fmadd_ps(a, b, c);
}

FLINT_FORCE_INLINE vec8f vec8f_fnmadd(vec8f a, vec8f b, vec8f c) {
    return _mm256_fnmadd_ps(a, b, c);
}

FLINT_FORCE_INLINE vec8f vec8f_floor(vec8f a) {
    return _mm256_floor_ps(a);
}

/* floor for the double types -- AVX2 **************************************/

FLINT_FORCE_INLINE vec1d vec1d_floor(vec1d a) {
    return floor(a);
}

FLINT_FORCE_INLINE vec2d vec2d_floor(vec2d a) {
    return _mm_floor_pd(a);
}

FLINT_FORCE_INLINE vec4d vec4d_floor(vec4d a) {
    return _mm256_floor_pd(a);
}

#if defined(__AVX512F__)
/* vec8dz -- AVX512F *******************************************************/

FLINT_FORCE_INLINE vec8dz vec8dz_load(const double* a) {
    return _mm512_load_pd(a);
}

FLINT_FORCE_INLINE vec8dz vec8dz_load_aligned(const double* a) {
    return _mm512_load_pd(a);
}

FLINT_FORCE_INLINE vec8dz vec8dz_load_unaligned(const double* a) {
    return _mm512_loadu_pd(a);
}

FLINT_FORCE_INLINE void vec8dz_store(double* z, vec8dz a) {
    _mm512_store_pd(z, a);
}

FLINT_FORCE_INLINE void vec8dz_store_aligned(double* z, vec8dz a) {
    _mm512_store_pd(z, a);
}

FLINT_FORCE_INLINE void vec8dz_store_unaligned(double* z, vec8dz a) {
    _mm512_storeu_pd(z, a);
}

FLINT_FORCE_INLINE vec8dz vec8dz_zero(void) {
    return _mm512_setzero_pd();
}

FLINT_FORCE_INLINE vec8dz vec8dz_set_d(double a) {
    return _mm512_set1_pd(a);
}

FLINT_FORCE_INLINE vec8dz vec8dz_add(vec8dz a, vec8dz b) {
    return _mm512_add_pd(a, b);
}

FLINT_FORCE_INLINE vec8dz vec8dz_sub(vec8dz a, vec8dz b) {
    return _mm512_sub_pd(a, b);
}

FLINT_FORCE_INLINE vec8dz vec8dz_mul(vec8dz a, vec8dz b) {
    return _mm512_mul_pd(a, b);
}

FLINT_FORCE_INLINE vec8dz vec8dz_fmadd(vec8dz a, vec8dz b, vec8dz c) {
    return _mm512_fmadd_pd(a, b, c);
}

FLINT_FORCE_INLINE vec8dz vec8dz_fnmadd(vec8dz a, vec8dz b, vec8dz c) {
    return _mm512_fnmadd_pd(a, b, c);
}

FLINT_FORCE_INLINE vec8dz vec8dz_fmsub(vec8dz a, vec8dz b, vec8dz c) {
    return _mm512_fmsub_pd(a, b, c);
}

FLINT_FORCE_INLINE vec8dz vec8dz_fnmsub(vec8dz a, vec8dz b, vec8dz c) {
    return _mm512_fnmsub_pd(a, b, c);
}

FLINT_FORCE_INLINE vec8dz vec8dz_floor(vec8dz a) {
    return _mm512_floor_pd(a);
}

/* vec16fz -- AVX512F ******************************************************/

FLINT_FORCE_INLINE vec16fz vec16fz_load(const float* a) {
    return _mm512_load_ps(a);
}

FLINT_FORCE_INLINE vec16fz vec16fz_load_aligned(const float* a) {
    return _mm512_load_ps(a);
}

FLINT_FORCE_INLINE vec16fz vec16fz_load_unaligned(const float* a) {
    return _mm512_loadu_ps(a);
}

FLINT_FORCE_INLINE void vec16fz_store(float* z, vec16fz a) {
    _mm512_store_ps(z, a);
}

FLINT_FORCE_INLINE void vec16fz_store_aligned(float* z, vec16fz a) {
    _mm512_store_ps(z, a);
}

FLINT_FORCE_INLINE void vec16fz_store_unaligned(float* z, vec16fz a) {
    _mm512_storeu_ps(z, a);
}

FLINT_FORCE_INLINE vec16fz vec16fz_zero(void) {
    return _mm512_setzero_ps();
}

FLINT_FORCE_INLINE vec16fz vec16fz_set_f(float a) {
    return _mm512_set1_ps(a);
}

FLINT_FORCE_INLINE vec16fz vec16fz_add(vec16fz a, vec16fz b) {
    return _mm512_add_ps(a, b);
}

FLINT_FORCE_INLINE vec16fz vec16fz_sub(vec16fz a, vec16fz b) {
    return _mm512_sub_ps(a, b);
}

FLINT_FORCE_INLINE vec16fz vec16fz_mul(vec16fz a, vec16fz b) {
    return _mm512_mul_ps(a, b);
}

FLINT_FORCE_INLINE vec16fz vec16fz_fmadd(vec16fz a, vec16fz b, vec16fz c) {
    return _mm512_fmadd_ps(a, b, c);
}

FLINT_FORCE_INLINE vec16fz vec16fz_fnmadd(vec16fz a, vec16fz b, vec16fz c) {
    return _mm512_fnmadd_ps(a, b, c);
}

FLINT_FORCE_INLINE vec16fz vec16fz_floor(vec16fz a) {
    return _mm512_floor_ps(a);
}

FLINT_MV_MULADD_IS_FMADD(vec8dz)
FLINT_MV_MULADD_IS_FMADD(vec16fz)
#endif

FLINT_MV_MULADD_IS_FMADD(vec1d)
FLINT_MV_MULADD_IS_FMADD(vec4d)
FLINT_MV_MULADD_IS_FMADD(vec8d)
FLINT_MV_MULADD_IS_FMADD(vec1f)
FLINT_MV_MULADD_IS_FMADD(vec4f)
FLINT_MV_MULADD_IS_FMADD(vec8f)

#elif (defined(__ARM_NEON) || defined(_M_ARM64)) \
        && !defined(FLINT_MACHINE_VECTORS_GENERIC)

typedef ulong vec1n;
typedef uint64x2_t vec2n;
typedef struct {vec2n e1, e2;} vec4n;
typedef struct {vec4n e1, e2;} vec8n;

typedef double vec1d;
typedef float64x2_t vec2d;
typedef struct {vec2d e1, e2;} vec4d;
typedef struct {vec4d e1, e2;} vec8d;

typedef float vec1f;
typedef float32x4_t vec4f;
typedef struct {vec4f e1, e2;} vec8f;
typedef struct {vec8f e1, e2;} vec16f;

#define EXTEND_VEC_DEF0(U, V, f) \
FLINT_FORCE_INLINE V V##f(void) { \
    U z1 = U##f(); \
    U z2 = U##f(); \
    V z = {z1, z2}; return z; \
}

#define EXTEND_VEC_DEF1(U, V, f) \
FLINT_FORCE_INLINE V V##f(V a) { \
    U z1 = U##f(a.e1); \
    U z2 = U##f(a.e2); \
    V z = {z1, z2}; return z; \
}

#define EXTEND_VEC_DEF2(U, V, f) \
FLINT_FORCE_INLINE V V##f(V a, V b) { \
    U z1 = U##f(a.e1, b.e1); \
    U z2 = U##f(a.e2, b.e2); \
    V z = {z1, z2}; return z; \
}

#define EXTEND_VEC_DEF3(U, V, f) \
FLINT_FORCE_INLINE V V##f(V a, V b, V c) { \
    U z1 = U##f(a.e1, b.e1, c.e1); \
    U z2 = U##f(a.e2, b.e2, c.e2); \
    V z = {z1, z2}; return z; \
}

#define EXTEND_VEC_DEF4(U, V, f) \
FLINT_FORCE_INLINE V V##f(V a, V b, V c, V d) { \
    U z1 = U##f(a.e1, b.e1, c.e1, d.e1); \
    U z2 = U##f(a.e2, b.e2, c.e2, d.e2); \
    V z = {z1, z2}; return z; \
}


/* floating point stuff ******************************************************/

/* vec1d -- NEON/ARM64 *********************************************/

FLINT_FORCE_INLINE vec1d vec1d_load(const double* a) {
    return a[0];
}

FLINT_FORCE_INLINE vec1d vec1d_load_aligned(const double* a) {
    return a[0];
}

FLINT_FORCE_INLINE vec1d vec1d_load_unaligned(const double* a) {
    return a[0];
}

FLINT_FORCE_INLINE void vec1d_store(double* z, vec1d a) {
    z[0] = a;
}

FLINT_FORCE_INLINE void vec1d_store_aligned(double* z, vec1d a) {
    z[0] = a;
}

FLINT_FORCE_INLINE void vec1d_store_unaligned(double* z, vec1d a) {
    z[0] = a;
}

FLINT_FORCE_INLINE int vec1d_same(double a, double b) {
    return a == b;
}

FLINT_FORCE_INLINE vec1d vec1d_set_d(double a) {
    return a;
}

FLINT_FORCE_INLINE vec1d vec1d_round(vec1d a) {
    return rint(a);
}

FLINT_FORCE_INLINE vec1d vec1d_zero(void) {
    return 0.0;
}

FLINT_FORCE_INLINE vec1d vec1d_one(void) {
    return 1.0;
}

FLINT_FORCE_INLINE vec1d vec1d_add(vec1d a, vec1d b) {
    return a + b;
}

FLINT_FORCE_INLINE vec1d vec1d_sub(vec1d a, vec1d b) {
    return a - b;
}

FLINT_FORCE_INLINE vec1d vec1d_addsub(vec1d a, vec1d b) {
    return a - b;
}

FLINT_FORCE_INLINE vec1d vec1d_neg(vec1d a) {
    return -a;
}

FLINT_FORCE_INLINE vec1d vec1d_abs(vec1d a) {
    return fabs(a);
}

FLINT_FORCE_INLINE vec1d vec1d_max(vec1d a, vec1d b) {
    return fmax(a, b);
}

FLINT_FORCE_INLINE vec1d vec1d_min(vec1d a, vec1d b) {
    return fmin(a, b);
}

FLINT_FORCE_INLINE vec1d vec1d_mul(vec1d a, vec1d b) {
    return a*b;
}

FLINT_FORCE_INLINE vec1d vec1d_half(vec1d a) {
    return a*0.5;
}

FLINT_FORCE_INLINE vec1d vec1d_div(vec1d a, vec1d b) {
    return a/b;
}

FLINT_FORCE_INLINE vec1d vec1d_fmadd(vec1d a, vec1d b, vec1d c) {
    return fma(a, b, c);
}

FLINT_FORCE_INLINE vec1d vec1d_fmsub(vec1d a, vec1d b, vec1d c) {
    return fma(a, b, -c);
}

FLINT_FORCE_INLINE vec1d vec1d_fnmadd(vec1d a, vec1d b, vec1d c) {
    return fma(-a, b, c);
}

FLINT_FORCE_INLINE vec1d vec1d_fnmsub(vec1d a, vec1d b, vec1d c) {
    return fma(-a, b, -c);
}

FLINT_FORCE_INLINE vec1d vec1d_blendv(vec1d a, vec1d b, vec1d c) {
    return c >= 0 ? a : b;
}

/* [0,n] -> [-n/2, n/2] */
FLINT_FORCE_INLINE vec1d vec1d_reduce_0n_to_pmhn(vec1d a, vec1d n) {
    vec1d halfn = 0.5*n;
    return a > halfn ? a - n : a;
}

FLINT_FORCE_INLINE vec1d vec1d_reduce_pm1n_to_pmhn(vec1d a, vec1d n) {
    vec1d t = a + n;
    vec1d halfn = 0.5*n;
    if (a > halfn)
        return a - n;
    else if (t < halfn)
        return t;
    else
        return a;
}

/* vec2d -- NEON/ARM64 *********************************************/

FLINT_FORCE_INLINE double vec2d_get_index(vec2d a, int i) {
#ifdef _MSC_VER
    double as[2];
    vst1q_f64(as, a);
    return as[i];
#else
    return a[i];
#endif
}

FLINT_FORCE_INLINE vec2d vec2d_set_d2(double a0, double a1)
{
    double ALIGN_STRUCT(16) data[2] = {a0, a1};
    return vld1q_f64((float64_t *) data);
}

FLINT_FORCE_INLINE vec2d vec2d_set_d(double a)
{
    return vdupq_n_f64(a);
}

FLINT_FORCE_INLINE vec2d vec2d_load(const double* a)
{
    return vld1q_f64(a);
}

FLINT_FORCE_INLINE vec2d vec2d_load_unaligned(const double* a)
{
    return vld1q_f64(a);
}

FLINT_FORCE_INLINE vec2d vec2d_load_aligned(const double* a)
{
    return vld1q_f64(a);
}

FLINT_FORCE_INLINE void vec2d_store(double* z, vec2d a)
{
    vst1q_f64(z, a);
}

FLINT_FORCE_INLINE void vec2d_store_unaligned(double* z, vec2d a)
{
    vst1q_f64(z, a);
}

FLINT_FORCE_INLINE void vec2d_store_aligned(double* z, vec2d a)
{
    vst1q_f64(z, a);
}

FLINT_FORCE_INLINE vec2d vec2d_zero(void)
{
    return vdupq_n_f64(0.0);
}

FLINT_FORCE_INLINE vec2d vec2d_one(void)
{
    return vdupq_n_f64(1.0);
}

FLINT_FORCE_INLINE vec2d vec2d_neg(vec2d a)
{
    return vnegq_f64(a);
}

FLINT_FORCE_INLINE vec2d vec2d_abs(vec2d a)
{
    return vabsq_f64(a);
}

FLINT_FORCE_INLINE vec2d vec2d_min(vec2d a, vec2d b)
{
    return vminq_f64(a, b);
}

FLINT_FORCE_INLINE vec2d vec2d_max(vec2d a, vec2d b)
{
    return vmaxq_f64(a, b);
}

/* masks and bits: see the AVX2 section for the semantics */

#define VEC2D_U(a) vreinterpretq_u64_f64(a)
#define VEC2D_F(a) vreinterpretq_f64_u64(a)

FLINT_FORCE_INLINE vec2d vec2d_cmp_eq(vec2d a, vec2d b) {
    return VEC2D_F(vceqq_f64(a, b));
}

FLINT_FORCE_INLINE vec2d vec2d_cmp_lt(vec2d a, vec2d b) {
    return VEC2D_F(vcltq_f64(a, b));
}

FLINT_FORCE_INLINE vec2d vec2d_cmp_le(vec2d a, vec2d b) {
    return VEC2D_F(vcleq_f64(a, b));
}

FLINT_FORCE_INLINE vec2d vec2d_cmp_gt(vec2d a, vec2d b) {
    return VEC2D_F(vcgtq_f64(a, b));
}

FLINT_FORCE_INLINE vec2d vec2d_cmp_ge(vec2d a, vec2d b) {
    return VEC2D_F(vcgeq_f64(a, b));
}

FLINT_FORCE_INLINE vec2d vec2d_cmp_ne(vec2d a, vec2d b) {
    return VEC2D_F(vreinterpretq_u64_u32(vmvnq_u32(vreinterpretq_u32_u64(vceqq_f64(a, b)))));
}

#define VEC2D_CMP_NOT(name, op) \
FLINT_FORCE_INLINE vec2d vec2d_cmp_##name(vec2d a, vec2d b) { \
    return VEC2D_F(vreinterpretq_u64_u32(vmvnq_u32(vreinterpretq_u32_u64(op(a, b))))); \
}
VEC2D_CMP_NOT(nlt, vcltq_f64)
VEC2D_CMP_NOT(nle, vcleq_f64)
VEC2D_CMP_NOT(ngt, vcgtq_f64)
VEC2D_CMP_NOT(nge, vcgeq_f64)
#undef VEC2D_CMP_NOT

FLINT_FORCE_INLINE vec2d vec2d_blendv(vec2d a, vec2d b, vec2d c) {
    uint64x2_t m = vreinterpretq_u64_s64(vshrq_n_s64(vreinterpretq_s64_f64(c), 63));
    return vbslq_f64(m, b, a);
}

FLINT_FORCE_INLINE vec2d vec2d_bit_and(vec2d a, vec2d b) {
    return VEC2D_F(vandq_u64(VEC2D_U(a), VEC2D_U(b)));
}

FLINT_FORCE_INLINE vec2d vec2d_bit_or(vec2d a, vec2d b) {
    return VEC2D_F(vorrq_u64(VEC2D_U(a), VEC2D_U(b)));
}

FLINT_FORCE_INLINE vec2d vec2d_bit_xor(vec2d a, vec2d b) {
    return VEC2D_F(veorq_u64(VEC2D_U(a), VEC2D_U(b)));
}

FLINT_FORCE_INLINE vec2d vec2d_bit_andnot(vec2d a, vec2d b) {
    return VEC2D_F(vbicq_u64(VEC2D_U(b), VEC2D_U(a)));
}

FLINT_FORCE_INLINE int vec2d_movemask(vec2d a) {
    uint64x2_t s = vshrq_n_u64(VEC2D_U(a), 63);
    return (int) (vgetq_lane_u64(s, 0) | (vgetq_lane_u64(s, 1) << 1));
}

FLINT_FORCE_INLINE vec2d vec2d_sqrt(vec2d a) {
    return vsqrtq_f64(a);
}

FLINT_FORCE_INLINE vec2d vec2d_bits_set_u64(uint64_t a) {
    return VEC2D_F(vdupq_n_u64(a));
}

FLINT_FORCE_INLINE vec2d vec2d_bits_add(vec2d a, vec2d b) {
    return VEC2D_F(vaddq_u64(VEC2D_U(a), VEC2D_U(b)));
}

FLINT_FORCE_INLINE vec2d vec2d_bits_sub(vec2d a, vec2d b) {
    return VEC2D_F(vsubq_u64(VEC2D_U(a), VEC2D_U(b)));
}

FLINT_FORCE_INLINE vec2d vec2d_bits_shl(vec2d a, int n) {
    return VEC2D_F(vshlq_u64(VEC2D_U(a), vdupq_n_s64(n)));
}

FLINT_FORCE_INLINE vec2d vec2d_bits_shr(vec2d a, int n) {
    return VEC2D_F(vshlq_u64(VEC2D_U(a), vdupq_n_s64(-n)));
}

#undef VEC2D_U
#undef VEC2D_F

FLINT_FORCE_INLINE vec2d vec2d_add(vec2d a, vec2d b)
{
    return vaddq_f64(a, b);
}

FLINT_FORCE_INLINE vec2d vec2d_sub(vec2d a, vec2d b)
{
    return vsubq_f64(a, b);
}

FLINT_FORCE_INLINE vec2d vec2d_mul(vec2d a, vec2d b)
{
    return vmulq_f64(a, b);
}

FLINT_FORCE_INLINE vec2d vec2d_half(vec2d a)
{
    return vmulq_n_f64(a, 0.5);
}

FLINT_FORCE_INLINE vec2d vec2d_fmadd(vec2d a, vec2d b, vec2d c) {
    return vfmaq_f64(c, a, b);
}

FLINT_FORCE_INLINE vec2d vec2d_fnmadd(vec2d a, vec2d b, vec2d c) {
    return vfmsq_f64(c, a, b);
}

/* these two might be slow due to the extra negation; fmsub computes
   a b + (-c), as fma(a, b, -c) and the other backends, rather than
   -(c - a b), which has the other sign for an exact zero */
FLINT_FORCE_INLINE vec2d vec2d_fmsub(vec2d a, vec2d b, vec2d c) {
    return vfmaq_f64(vnegq_f64(c), a, b);
}

FLINT_FORCE_INLINE vec2d vec2d_fnmsub(vec2d a, vec2d b, vec2d c) {
    return vnegq_f64(vfmaq_f64(c, a, b));
}

FLINT_FORCE_INLINE vec2d vec2d_div(vec2d a, vec2d b)
{
    return vdivq_f64(a, b);
}

FLINT_FORCE_INLINE vec2d vec2d_round(vec2d a)
{
    return vrndnq_f64(a);
}

FLINT_FORCE_INLINE vec2d vec2d_unpacklo(vec2d a, vec2d b) {
    return vtrn1q_f64(a, b);
}

FLINT_FORCE_INLINE vec2d vec2d_unpackhi(vec2d a, vec2d b) {
    return vtrn2q_f64(a, b);
}

FLINT_FORCE_INLINE vec1d vec1d_reduce_to_pm1no(vec1d a, vec1d n, vec1d ninv) {
    return vec1d_fnmadd(vec1d_round(vec1d_mul(a, ninv)), n, a);
}

FLINT_FORCE_INLINE vec2d vec2d_reduce_to_pm1no(vec2d a, vec2d n, vec2d ninv) {
    return vec2d_fnmadd(vec2d_round(vec2d_mul(a, ninv)), n, a);
}

FLINT_FORCE_INLINE vec1d vec1d_reduce_to_pm1n(vec1d a, vec1d n, vec1d ninv) {
    return vec1d_fnmadd(vec1d_round(vec1d_mul(a, ninv)), n, a);
}

FLINT_FORCE_INLINE vec2d vec2d_reduce_to_pm1n(vec2d a, vec2d n, vec2d ninv) {
    return vec2d_fnmadd(vec2d_round(vec2d_mul(a, ninv)), n, a);
}

FLINT_FORCE_INLINE vec2d vec2d_reduce_0n_to_pmhn(vec2d a, vec2d n) {
    vec2d halfn = vec2d_half(n);
    return vbslq_f64(vcgtq_f64(a, halfn), vec2d_sub(a, n), a);
}

FLINT_FORCE_INLINE vec2d vec2d_reduce_pm1n_to_pmhn(vec2d a, vec2d n) {
    vec2d halfn = vec2d_half(n);
    vec2d t = vec2d_add(a, n);

    vec2n condition_a = vcgtq_f64(a, halfn);
    vec2n condition_t = vcltq_f64(t, halfn);

    return vbslq_f64(condition_a, vec2d_sub(a, n), vbslq_f64(condition_t, t, a));
}

FLINT_FORCE_INLINE vec1d vec1d_reduce_pm1no_to_0n(vec1d a, vec1d n) {
    return a >= 0 ? a : a + n;
}

FLINT_FORCE_INLINE vec2d vec2d_reduce_pm1no_to_0n(vec2d a, vec2d n) {
    return vbslq_f64(vcgeq_f64(a, vec2d_zero()), a, vaddq_f64(a, n));
}

FLINT_FORCE_INLINE vec1d vec1d_reduce_to_0n(vec1d a, vec1d n, vec1d ninv) {
    return vec1d_reduce_pm1no_to_0n(vec1d_reduce_to_pm1no(a, n, ninv), n);
}

FLINT_FORCE_INLINE vec2d vec2d_reduce_to_0n(vec2d a, vec2d n, vec2d ninv) {
    return vec2d_reduce_pm1no_to_0n(vec2d_reduce_to_pm1no(a, n, ninv), n);
}


/* mulmod(a, b, n, ninv): return a*b mod n,
   with the ranges and assumptions documented in the AVX2 section */
#define DEFINE_IT(V) \
FLINT_FORCE_INLINE V V##_mulmod(V a, V b, V n, V ninv) { \
    V h = V##_mul(a, b); \
    V q = V##_round(V##_mul(h, ninv)); \
    V l = V##_fnmadd(a, b, h); \
    return V##_sub(V##_fnmadd(q, n, h), l); \
} \
 \
FLINT_FORCE_INLINE V V##_nmulmod(V a, V b, V n, V ninv) { \
    V h = V##_mul(a, b); \
    V q = V##_round(V##_mul(h, ninv)); \
    V l = V##_fnmadd(a, b, h); \
    return V##_sub(l, V##_fnmadd(q, n, h)); \
}

DEFINE_IT(vec1d)
DEFINE_IT(vec2d)
#undef DEFINE_IT

/* mulmod_fast: see the AVX2 section. frintn is cheap on ARM cores, so here it
   is simply mulmod (the requirement |a*b| <= 2^51*n of mulmod_fast is not
   needed here, hence not exercised by tests run on ARM). */
#define DEFINE_IT(V) \
FLINT_FORCE_INLINE V V##_mulmod_fast(V a, V b, V n, V ninv) { \
    return V##_mulmod(a, b, n, ninv); \
} \
 \
FLINT_FORCE_INLINE V V##_nmulmod_fast(V a, V b, V n, V ninv) { \
    return V##_nmulmod(a, b, n, ninv); \
}
DEFINE_IT(vec1d)
DEFINE_IT(vec2d)
#undef DEFINE_IT



/* vec4d -- NEON/ARM64 *********************************************/

FLINT_FORCE_INLINE vec4d vec4d_set_vec2d2(vec2d a, vec2d b) {
    vec4d z = {a, b}; return z;
}

FLINT_FORCE_INLINE double vec4d_get_index(vec4d a, int i) {
    return i < 2 ? vec2d_get_index(a.e1, i) : vec2d_get_index(a.e2, i - 2);
}

FLINT_FORCE_INLINE vec4d vec4d_set_d4(double a0, double a1, double a2, double a3)
{
    return vec4d_set_vec2d2(vec2d_set_d2(a0, a1), vec2d_set_d2(a2, a3));
}

FLINT_FORCE_INLINE vec4d vec4d_set_d(double a)
{
    vec2d z1 = vec2d_set_d(a);
    vec4d z = {z1, z1}; return z;
}

FLINT_FORCE_INLINE void vec4d_store(double* z, vec4d a)
{
    vec2d_store(z+0, a.e1);
    vec2d_store(z+2, a.e2);
}

FLINT_FORCE_INLINE void vec4d_store_aligned(double* z, vec4d a)
{
    vec2d_store_aligned(z+0, a.e1);
    vec2d_store_aligned(z+2, a.e2);
}

FLINT_FORCE_INLINE void vec4d_store_unaligned(double* z, vec4d a)
{
    vec2d_store_unaligned(z+0, a.e1);
    vec2d_store_unaligned(z+2, a.e2);
}

FLINT_FORCE_INLINE vec4d vec4d_load(const double* a)
{
    return vec4d_set_vec2d2(vec2d_load(a+0),
                            vec2d_load(a+2));
}

FLINT_FORCE_INLINE vec4d vec4d_load_aligned(const double* a)
{
    return vec4d_set_vec2d2(vec2d_load_aligned(a+0),
                            vec2d_load_aligned(a+2));
}

FLINT_FORCE_INLINE vec4d vec4d_load_unaligned(const double* a)
{
    return vec4d_set_vec2d2(vec2d_load_unaligned(a+0),
                            vec2d_load_unaligned(a+2));
}

FLINT_FORCE_INLINE vec4d vec4d_permute_0_2_1_3(vec4d a)
{
    return vec4d_set_vec2d2(vec2d_unpacklo(a.e1, a.e2),
                            vec2d_unpackhi(a.e1, a.e2));
}

FLINT_FORCE_INLINE vec4d vec4d_permute_3_2_1_0(vec4d a) {
    return vec4d_set_vec2d2(vextq_f64(a.e2, a.e2, 1),
                            vextq_f64(a.e1, a.e1, 1));
}

FLINT_FORCE_INLINE vec4d vec4d_permute_3_1_2_0(vec4d a) {
    vec2d z1 = vzip2q_f64(a.e2, a.e1);
    vec2d z2 = vzip1q_f64(a.e2, a.e1);
    return vec4d_set_vec2d2(z1, z2);
}

FLINT_FORCE_INLINE vec4d vec4d_permute2_0_2(vec4d a, vec4d b) {
    return vec4d_set_vec2d2(a.e1, b.e1);
}

FLINT_FORCE_INLINE vec4d vec4d_permute2_1_3(vec4d a, vec4d b) {
    return vec4d_set_vec2d2(a.e2, b.e2);
}

FLINT_FORCE_INLINE vec4d vec4d_unpack_lo_permute_0_2_1_3(vec4d u, vec4d v) {
    return vec4d_set_vec2d2(vec2d_unpacklo(u.e1, u.e2),
                            vec2d_unpacklo(v.e1, v.e2));
}

FLINT_FORCE_INLINE vec4d vec4d_unpack_hi_permute_0_2_1_3(vec4d u, vec4d v) {
    return vec4d_set_vec2d2(vec2d_unpackhi(u.e1, u.e2),
                            vec2d_unpackhi(v.e1, v.e2));
}

FLINT_FORCE_INLINE vec4d vec4d_unpackhi_permute_3_1_2_0(vec4d u, vec4d v) {
    return vec4d_set_vec2d2(vec2d_unpackhi(v.e2, v.e1),
                            vec2d_unpackhi(u.e2, u.e1));
}

FLINT_FORCE_INLINE vec4d vec4d_unpacklo_permute_3_1_2_0(vec4d u, vec4d v) {
    return vec4d_set_vec2d2(vec2d_unpacklo(v.e2, v.e1),
                            vec2d_unpacklo(u.e2, u.e1));
}

#define VEC4D_TRANSPOSE(z0, z1, z2, z3, a0, a1, a2, a3) \
{ \
    vec4d _t0, _t1, _t2, _t3; \
    _t0 = vec4d_unpacklo(a0, a1); \
    _t1 = vec4d_unpackhi(a0, a1); \
    _t2 = vec4d_unpacklo(a2, a3); \
    _t3 = vec4d_unpackhi(a2, a3); \
    z0 = vec4d_permute2_0_2(_t0, _t2); \
    z1 = vec4d_permute2_0_2(_t1, _t3); \
    z2 = vec4d_permute2_1_3(_t0, _t2); \
    z3 = vec4d_permute2_1_3(_t1, _t3); \
}

EXTEND_VEC_DEF0(vec2d, vec4d, _zero)
EXTEND_VEC_DEF0(vec2d, vec4d, _one)
EXTEND_VEC_DEF1(vec2d, vec4d, _neg)
EXTEND_VEC_DEF1(vec2d, vec4d, _round)
EXTEND_VEC_DEF2(vec2d, vec4d, _add)
EXTEND_VEC_DEF2(vec2d, vec4d, _sub)
EXTEND_VEC_DEF2(vec2d, vec4d, _min)
EXTEND_VEC_DEF2(vec2d, vec4d, _max)
EXTEND_VEC_DEF2(vec2d, vec4d, _mul)
EXTEND_VEC_DEF2(vec2d, vec4d, _div)
EXTEND_VEC_DEF2(vec2d, vec4d, _reduce_pm1n_to_pmhn)
EXTEND_VEC_DEF2(vec2d, vec4d, _reduce_pm1no_to_0n)
EXTEND_VEC_DEF2(vec2d, vec4d, _unpacklo)
EXTEND_VEC_DEF2(vec2d, vec4d, _unpackhi)
EXTEND_VEC_DEF3(vec2d, vec4d, _reduce_to_pm1n)
EXTEND_VEC_DEF3(vec2d, vec4d, _reduce_to_pm1no)
EXTEND_VEC_DEF3(vec2d, vec4d, _reduce_to_0n)
EXTEND_VEC_DEF3(vec2d, vec4d, _fmadd)
EXTEND_VEC_DEF3(vec2d, vec4d, _fmsub)
EXTEND_VEC_DEF3(vec2d, vec4d, _fnmadd)
EXTEND_VEC_DEF3(vec2d, vec4d, _fnmsub)
EXTEND_VEC_DEF3(vec2d, vec4d, _blendv)
EXTEND_VEC_DEF4(vec2d, vec4d, _mulmod)
EXTEND_VEC_DEF4(vec2d, vec4d, _nmulmod)
EXTEND_VEC_DEF4(vec2d, vec4d, _mulmod_fast)
EXTEND_VEC_DEF4(vec2d, vec4d, _nmulmod_fast)
EXTEND_VEC_DEF1(vec2d, vec4d, _abs)
EXTEND_VEC_DEF1(vec2d, vec4d, _sqrt)
EXTEND_VEC_DEF2(vec2d, vec4d, _cmp_eq)
EXTEND_VEC_DEF2(vec2d, vec4d, _cmp_ne)
EXTEND_VEC_DEF2(vec2d, vec4d, _cmp_lt)
EXTEND_VEC_DEF2(vec2d, vec4d, _cmp_le)
EXTEND_VEC_DEF2(vec2d, vec4d, _cmp_gt)
EXTEND_VEC_DEF2(vec2d, vec4d, _cmp_ge)
EXTEND_VEC_DEF2(vec2d, vec4d, _cmp_nlt)
EXTEND_VEC_DEF2(vec2d, vec4d, _cmp_nle)
EXTEND_VEC_DEF2(vec2d, vec4d, _cmp_ngt)
EXTEND_VEC_DEF2(vec2d, vec4d, _cmp_nge)
EXTEND_VEC_DEF2(vec2d, vec4d, _bit_and)
EXTEND_VEC_DEF2(vec2d, vec4d, _bit_or)
EXTEND_VEC_DEF2(vec2d, vec4d, _bit_xor)
EXTEND_VEC_DEF2(vec2d, vec4d, _bit_andnot)
EXTEND_VEC_DEF2(vec2d, vec4d, _bits_add)
EXTEND_VEC_DEF2(vec2d, vec4d, _bits_sub)

FLINT_FORCE_INLINE int vec4d_movemask(vec4d a) {
    return vec2d_movemask(a.e1) | (vec2d_movemask(a.e2) << 2);
}

FLINT_FORCE_INLINE vec4d vec4d_bits_set_u64(uint64_t a) {
    vec2d z = vec2d_bits_set_u64(a);
    return vec4d_set_vec2d2(z, z);
}

FLINT_FORCE_INLINE vec4d vec4d_bits_shl(vec4d a, int n) {
    return vec4d_set_vec2d2(vec2d_bits_shl(a.e1, n), vec2d_bits_shl(a.e2, n));
}

FLINT_FORCE_INLINE vec4d vec4d_bits_shr(vec4d a, int n) {
    return vec4d_set_vec2d2(vec2d_bits_shr(a.e1, n), vec2d_bits_shr(a.e2, n));
}

FLINT_FORCE_INLINE vec4d vec4d_permute_0_1_1_0(vec4d a) {
    return vec4d_set_vec2d2(a.e1, vextq_f64(a.e1, a.e1, 1));
}

FLINT_FORCE_INLINE vec4d vec4d_permute_0_2_0_2(vec4d a) {
    vec2d t = vec2d_unpacklo(a.e1, a.e2);
    return vec4d_set_vec2d2(t, t);
}

FLINT_FORCE_INLINE vec4d vec4d_permute_1_3_1_3(vec4d a) {
    vec2d t = vec2d_unpackhi(a.e1, a.e2);
    return vec4d_set_vec2d2(t, t);
}

typedef struct {int64x2_t e1, e2;} vec4di;

FLINT_FORCE_INLINE vec4di vec4d_to_index(vec4d a) {
    vec4di z;
    z.e1 = vcvtq_s64_f64(a.e1);
    z.e2 = vcvtq_s64_f64(a.e2);
    return z;
}

FLINT_FORCE_INLINE vec4d vec4d_gather(const double * t, vec4di i) {
    vec2d z1 = vld1q_dup_f64(t + vgetq_lane_s64(i.e1, 0));
    vec2d z2 = vld1q_dup_f64(t + vgetq_lane_s64(i.e2, 0));
    z1 = vld1q_lane_f64(t + vgetq_lane_s64(i.e1, 1), z1, 1);
    z2 = vld1q_lane_f64(t + vgetq_lane_s64(i.e2, 1), z2, 1);
    return vec4d_set_vec2d2(z1, z2);
}


/* vec8d -- NEON/ARM64 *********************************************/

FLINT_FORCE_INLINE vec8d vec8d_set_vec4d2(vec4d a, vec4d b) {
    vec8d z = {a, b}; return z;
}

FLINT_FORCE_INLINE double vec8d_get_index(vec8d a, int i) {
    return i < 4 ? vec4d_get_index(a.e1, i) : vec4d_get_index(a.e2, i - 4);
}

FLINT_FORCE_INLINE vec8d vec8d_set_d8(double a0, double a1, double a2, double a3,
                                      double a4, double a5, double a6, double a7)
{
    vec4d z1 = vec4d_set_d4(a0, a1, a2, a3);
    vec4d z2 = vec4d_set_d4(a4, a5, a6, a7);
    vec8d z = {z1, z2}; return z;
}

FLINT_FORCE_INLINE vec8d vec8d_set_d(double a)
{
    vec4d z1 = vec4d_set_d(a);
    vec8d z = {z1, z1}; return z;
}

FLINT_FORCE_INLINE void vec8d_store(double* z, vec8d a)
{
    vec4d_store(z+0, a.e1);
    vec4d_store(z+4, a.e2);
}

FLINT_FORCE_INLINE void vec8d_store_aligned(double* z, vec8d a)
{
    vec4d_store_aligned(z+0, a.e1);
    vec4d_store_aligned(z+4, a.e2);
}

FLINT_FORCE_INLINE void vec8d_store_unaligned(double* z, vec8d a)
{
    vec4d_store_unaligned(z+0, a.e1);
    vec4d_store_unaligned(z+4, a.e2);
}


FLINT_FORCE_INLINE vec8d vec8d_load(const double* a)
{
    vec4d z1 = vec4d_load(a+0);
    vec4d z2 = vec4d_load(a+4);
    vec8d z = {z1, z2}; return z;
}

FLINT_FORCE_INLINE vec8d vec8d_load_aligned(const double* a)
{
    vec4d z1 = vec4d_load_aligned(a+0);
    vec4d z2 = vec4d_load_aligned(a+4);
    vec8d z = {z1, z2}; return z;
}

FLINT_FORCE_INLINE vec8d vec8d_load_unaligned(const double* a)
{
    vec4d z1 = vec4d_load_unaligned(a+0);
    vec4d z2 = vec4d_load_unaligned(a+4);
    vec8d z = {z1, z2}; return z;
}


EXTEND_VEC_DEF0(vec4d, vec8d, _zero)
EXTEND_VEC_DEF0(vec4d, vec8d, _one)
EXTEND_VEC_DEF1(vec4d, vec8d, _neg)
EXTEND_VEC_DEF1(vec4d, vec8d, _round)
EXTEND_VEC_DEF2(vec4d, vec8d, _add)
EXTEND_VEC_DEF2(vec4d, vec8d, _sub)
EXTEND_VEC_DEF2(vec4d, vec8d, _min)
EXTEND_VEC_DEF2(vec4d, vec8d, _max)
EXTEND_VEC_DEF2(vec4d, vec8d, _mul)
EXTEND_VEC_DEF2(vec4d, vec8d, _div)
EXTEND_VEC_DEF2(vec4d, vec8d, _reduce_pm1n_to_pmhn)
EXTEND_VEC_DEF2(vec4d, vec8d, _reduce_pm1no_to_0n)
EXTEND_VEC_DEF2(vec4d, vec8d, _unpacklo)
EXTEND_VEC_DEF2(vec4d, vec8d, _unpackhi)
EXTEND_VEC_DEF3(vec4d, vec8d, _reduce_to_pm1n)
EXTEND_VEC_DEF3(vec4d, vec8d, _reduce_to_pm1no)
EXTEND_VEC_DEF3(vec4d, vec8d, _reduce_to_0n)
EXTEND_VEC_DEF3(vec4d, vec8d, _fmadd)
EXTEND_VEC_DEF3(vec4d, vec8d, _fmsub)
EXTEND_VEC_DEF3(vec4d, vec8d, _fnmadd)
EXTEND_VEC_DEF3(vec4d, vec8d, _fnmsub)
EXTEND_VEC_DEF3(vec4d, vec8d, _blendv)
EXTEND_VEC_DEF4(vec4d, vec8d, _mulmod)
EXTEND_VEC_DEF4(vec4d, vec8d, _nmulmod)
EXTEND_VEC_DEF4(vec4d, vec8d, _mulmod_fast)
EXTEND_VEC_DEF4(vec4d, vec8d, _nmulmod_fast)




FLINT_FORCE_INLINE int vec2d_same(vec2d a, vec2d b) {
#ifdef _MSC_VER
    double as[2], bs[2];
    vst1q_f64(as, a);
    vst1q_f64(bs, b);
    return as[0] == bs[0] && as[1] == bs[1];
#else
    return a[0] == b[0] && a[1] == b[1];
#endif
}


#define DEFINE_IT(V) \
FLINT_FORCE_INLINE int V##_same_mod(V a, V b, V n, V ninv) { \
    return V##_same(V##_reduce_to_0n(a, n, ninv), V##_reduce_to_0n(b, n, ninv)); \
}
DEFINE_IT(vec1d)
DEFINE_IT(vec2d)
#undef DEFINE_IT

/* integer stuff *************************************************************/

/* vec1n -- NEON/ARM64 *********************************************/

FLINT_FORCE_INLINE void vec1n_store_unaligned(ulong* z, vec1n a) {
    z[0] = a;
}

FLINT_FORCE_INLINE vec1n vec1d_convert_limited_vec1n(vec1d a) {
    return (slong)a;
}

// (a + b) % n
FLINT_FORCE_INLINE vec1n vec1n_addmod(vec1n a, vec1n b, vec1n n) {
    vec1n nmb = n - b;
    return nmb > a ? a + b : a - nmb;
}

/* vec2n -- NEON/ARM64 *********************************************/

FLINT_FORCE_INLINE vec2d vec2n_convert_limited_vec2d(vec2n a) {
    float64x2_t t = vdupq_n_f64(0x1.0p52);
    return vsubq_f64(vreinterpretq_f64_u64(vorrq_u64(a, vreinterpretq_u64_f64(t))), t);
}

FLINT_FORCE_INLINE void vec2n_store_unaligned(ulong* z, vec2n a) {
   vst1q_u64((uint64_t *) z, a);
}

FLINT_FORCE_INLINE vec2n vec2d_convert_limited_vec2n(vec2d a) {
    return vcvtnq_u64_f64(a);
}

FLINT_FORCE_INLINE vec2n vec2n_set_n(ulong a) {
    vec2n x = vdupq_n_u64(a);
    return x;
}

FLINT_FORCE_INLINE vec2n vec2n_load_unaligned(const ulong* a) {
    return vld1q_u64((const uint64_t *) a);
}

FLINT_FORCE_INLINE vec2n vec2n_unpacklo(vec2n a, vec2n b) {
    return vtrn1q_u64(a, b);
}

FLINT_FORCE_INLINE vec2n vec2n_unpackhi(vec2n a, vec2n b) {
    return vtrn2q_u64(a, b);
}

// Right shift 32bits
FLINT_FORCE_INLINE vec2n vec2n_bit_shift_right_32(vec2n a) {
    return vshrq_n_u64(a, 32);
}

// AND operation
FLINT_FORCE_INLINE vec2n vec2n_bit_and(vec2n a, vec2n b) {
    return vandq_u64(a, b);
}

// Addition
FLINT_FORCE_INLINE vec2n vec2n_add(vec2n a, vec2n b) {
    return vaddq_u64(a, b);
}

// Substraction
FLINT_FORCE_INLINE vec2n vec2n_sub(vec2n a, vec2n b) {
    return vsubq_u64(a, b);
}

// (a + b) % n
FLINT_FORCE_INLINE vec2n vec2n_addmod(vec2n a, vec2n b, vec2n n) {
    vec2n nmb = vec2n_sub(n, b);
    vec2n sum = vec2n_sub(a, nmb);

    vec2n mask = vcgtq_u64(nmb, a);

    return vec2n_add(sum, vandq_u64(n, mask));
}

// (a + b) % n for n < 2^63
FLINT_FORCE_INLINE vec2n vec2n_addmod_limited(vec2n a, vec2n b, vec2n n) {
    vec2n s = vec2n_add(a, b);

    vec2n mask = vcgeq_u64(s, n);

    return vec2n_sub(s, vandq_u64(n, mask));
}

/* (a + b) % n for n <= 2^31, as vec4n_addmod_31 on AVX2 */
FLINT_FORCE_INLINE vec2n vec2n_addmod_31(vec2n a, vec2n b, vec2n n) {
    uint32x4_t s = vreinterpretq_u32_u64(vaddq_u64(a, b));

    return vreinterpretq_u64_u32(vminq_u32(s, vsubq_u32(s, vreinterpretq_u32_u64(n))));
}

/* the products of the low 32 bits of the lanes, unsigned or signed, as
   vec4n_mul and vec4n_mul_signed (xtn, then umull or smull) */
FLINT_FORCE_INLINE vec2n vec2n_mul(vec2n a, vec2n b) {
    return vmull_u32(vmovn_u64(a), vmovn_u64(b));
}

FLINT_FORCE_INLINE vec2n vec2n_mul_signed(vec2n a, vec2n b) {
    return vreinterpretq_u64_s64(vmull_s32(
                vreinterpret_s32_u32(vmovn_u64(a)),
                vreinterpret_s32_u32(vmovn_u64(b))));
}

/* vec4n -- NEON/ARM64 *********************************************/

FLINT_FORCE_INLINE vec4d vec4n_convert_limited_vec4d(vec4n a) {
    vec2d z1 = vec2n_convert_limited_vec2d(a.e1);
    vec2d z2 = vec2n_convert_limited_vec2d(a.e2);
    vec4d z = {z1, z2}; return z;
}

FLINT_FORCE_INLINE void vec4n_store_unaligned(ulong* z, vec4n a) {
    vec2n_store_unaligned(z+0, a.e1);
    vec2n_store_unaligned(z+2, a.e2);
}

FLINT_FORCE_INLINE void vec4n_store_unaligned_halves(ulong* z, vec4n a) {
    vec4n_store_unaligned(z, a);
}

FLINT_FORCE_INLINE vec4n vec4d_convert_limited_vec4n(vec4d a) {
    vec2n z1 = vec2d_convert_limited_vec2n(a.e1);
    vec2n z2 = vec2d_convert_limited_vec2n(a.e2);
    vec4n z = {z1, z2}; return z;
}

FLINT_FORCE_INLINE vec4n vec4n_set_n(ulong a) {
    vec2n x = vec2n_set_n(a);
    vec4n z = {x, x};
    return z;
}

FLINT_FORCE_INLINE vec4n vec4n_load_unaligned(const ulong* a) {
    vec2n z1 = vec2n_load_unaligned(a+0);
    vec2n z2 = vec2n_load_unaligned(a+2);
    vec4n z = {z1, z2}; return z;
}

FLINT_FORCE_INLINE vec4n vec4n_permute2_0_2(vec4n a, vec4n b) {
    vec4n z = {a.e1, b.e1}; return z;
}

FLINT_FORCE_INLINE vec4n vec4n_permute2_1_3(vec4n a, vec4n b) {
    vec4n z = {a.e2, b.e2}; return z;
}

#define VEC4N_TRANSPOSE(z0, z1, z2, z3, a0, a1, a2, a3) \
{ \
    vec4n _t0, _t1, _t2, _t3; \
    _t0 = vec4n_unpacklo(a0, a1); \
    _t1 = vec4n_unpackhi(a0, a1); \
    _t2 = vec4n_unpacklo(a2, a3); \
    _t3 = vec4n_unpackhi(a2, a3); \
    z0 = vec4n_permute2_0_2(_t0, _t2); \
    z1 = vec4n_permute2_0_2(_t1, _t3); \
    z2 = vec4n_permute2_1_3(_t0, _t2); \
    z3 = vec4n_permute2_1_3(_t1, _t3); \
}

FLINT_FORCE_INLINE vec2n vec2n_bit_shift_right(vec2n a, ulong b) {
    return vshlq_u64(a, vdupq_n_s64(-(int64_t) b));
}

FLINT_FORCE_INLINE vec2n vec2n_bit_shift_left(vec2n a, ulong b) {
    return vshlq_u64(a, vdupq_n_s64((int64_t) b));
}

FLINT_FORCE_INLINE vec2n vec2n_bit_or(vec2n a, vec2n b) {
    return vorrq_u64(a, b);
}

FLINT_FORCE_INLINE vec4n vec4n_zero(void) {
    return vec4n_set_n(0);
}

FLINT_FORCE_INLINE vec4n vec4n_load_aligned(const ulong* a) {
    return vec4n_load_unaligned(a);
}

FLINT_FORCE_INLINE void vec4n_store_aligned(ulong* z, vec4n a) {
    vec4n_store_unaligned(z, a);
}

FLINT_FORCE_INLINE vec4n vec4n_bit_shift_right(vec4n a, ulong b) {
    vec4n z = {vec2n_bit_shift_right(a.e1, b), vec2n_bit_shift_right(a.e2, b)};
    return z;
}

FLINT_FORCE_INLINE vec4n vec4n_bit_shift_left(vec4n a, ulong b) {
    vec4n z = {vec2n_bit_shift_left(a.e1, b), vec2n_bit_shift_left(a.e2, b)};
    return z;
}

/* return {b[3], a[0], a[1], a[2]} */
FLINT_FORCE_INLINE vec4n vec4n_shift_lanes_up(vec4n a, vec4n b) {
    vec4n z = {vextq_u64(b.e2, a.e1, 1), vextq_u64(a.e1, a.e2, 1)};
    return z;
}

EXTEND_VEC_DEF2(vec2n, vec4n, _unpacklo)
EXTEND_VEC_DEF2(vec2n, vec4n, _unpackhi)
EXTEND_VEC_DEF1(vec2n, vec4n, _bit_shift_right_32)
EXTEND_VEC_DEF2(vec2n, vec4n, _bit_or)
EXTEND_VEC_DEF2(vec2n, vec4n, _bit_and)
EXTEND_VEC_DEF2(vec2n, vec4n, _add)
EXTEND_VEC_DEF2(vec2n, vec4n, _sub)
EXTEND_VEC_DEF3(vec2n, vec4n, _addmod)
EXTEND_VEC_DEF3(vec2n, vec4n, _addmod_limited)
EXTEND_VEC_DEF3(vec2n, vec4n, _addmod_31)
EXTEND_VEC_DEF2(vec2n, vec4n, _mul)
EXTEND_VEC_DEF2(vec2n, vec4n, _mul_signed)

/* vec8n -- NEON/ARM64 *********************************************/

FLINT_FORCE_INLINE vec8d vec8n_convert_limited_vec8d(vec8n a) {
    vec4d z1 = vec4n_convert_limited_vec4d(a.e1);
    vec4d z2 = vec4n_convert_limited_vec4d(a.e2);
    vec8d z = {z1, z2}; return z;
}

FLINT_FORCE_INLINE vec8n vec8n_set_n(ulong a) {
    vec4n x = vec4n_set_n(a);
    vec8n z = {x, x};
    return z;
}

FLINT_FORCE_INLINE vec8n vec8n_load_unaligned(const ulong* a)
{
    vec4n z1 = vec4n_load_unaligned(a+0);
    vec4n z2 = vec4n_load_unaligned(a+4);
    vec8n z = {z1, z2}; return z;
}


EXTEND_VEC_DEF1(vec4n, vec8n, _bit_shift_right_32)
EXTEND_VEC_DEF2(vec4n, vec8n, _bit_and)
EXTEND_VEC_DEF2(vec4n, vec8n, _add)
EXTEND_VEC_DEF2(vec4n, vec8n, _sub)
EXTEND_VEC_DEF3(vec4n, vec8n, _addmod)
EXTEND_VEC_DEF3(vec4n, vec8n, _addmod_limited)


#if 0
/*
    vshrq_n_u64(a, n) cannot be used because n must be a compile-time
    constant, and the compiler doesn't see that n is constant
    even if the function is forced inline.
    And vshlq_s64(a, vdupq_n_s64(-(slong) n)) cannot be used to emulate
    vshrq_n_u64(a, n) as it propagates the sign bit.
*/
FLINT_FORCE_INLINE vec2n vec2n_bit_shift_right(vec2n a, ulong n)
{
    return vshrq_n_u64(a, n);
}

FLINT_FORCE_INLINE vec4n vec4n_bit_shift_right(vec4n a, ulong n)
{
    vec4n z = {vec2n_bit_shift_right(a.e1, n), vec2n_bit_shift_right(a.e2, n)};
    return z;
}

FLINT_FORCE_INLINE vec8n vec8n_bit_shift_right(vec8n a, ulong n)
{
    vec8n z = {vec4n_bit_shift_right(a.e1, n), vec4n_bit_shift_right(a.e2, n)};
    return z;
}
#endif



/* vec1f -- NEON/ARM64 *****************************************************/

FLINT_FORCE_INLINE vec1f vec1f_load(const float* a) { return a[0]; }
FLINT_FORCE_INLINE vec1f vec1f_load_aligned(const float* a) { return a[0]; }
FLINT_FORCE_INLINE vec1f vec1f_load_unaligned(const float* a) { return a[0]; }
FLINT_FORCE_INLINE void vec1f_store(float* z, vec1f a) { z[0] = a; }
FLINT_FORCE_INLINE void vec1f_store_aligned(float* z, vec1f a) { z[0] = a; }
FLINT_FORCE_INLINE void vec1f_store_unaligned(float* z, vec1f a) { z[0] = a; }
FLINT_FORCE_INLINE vec1f vec1f_zero(void) { return 0.0f; }
FLINT_FORCE_INLINE vec1f vec1f_set_f(float a) { return a; }
FLINT_FORCE_INLINE vec1f vec1f_add(vec1f a, vec1f b) { return a + b; }
FLINT_FORCE_INLINE vec1f vec1f_sub(vec1f a, vec1f b) { return a - b; }
FLINT_FORCE_INLINE vec1f vec1f_mul(vec1f a, vec1f b) { return a * b; }
FLINT_FORCE_INLINE vec1f vec1f_fmadd(vec1f a, vec1f b, vec1f c) {
    return fmaf(a, b, c);
}
FLINT_FORCE_INLINE vec1f vec1f_fnmadd(vec1f a, vec1f b, vec1f c) {
    return fmaf(-a, b, c);
}
FLINT_FORCE_INLINE vec1f vec1f_floor(vec1f a) { return floorf(a); }

/* vec4f -- NEON/ARM64 *****************************************************/

FLINT_FORCE_INLINE vec4f vec4f_load(const float* a) {
    return vld1q_f32(a);
}

FLINT_FORCE_INLINE vec4f vec4f_load_aligned(const float* a) {
    return vld1q_f32(a);
}

FLINT_FORCE_INLINE vec4f vec4f_load_unaligned(const float* a) {
    return vld1q_f32(a);
}

FLINT_FORCE_INLINE void vec4f_store(float* z, vec4f a) {
    vst1q_f32(z, a);
}

FLINT_FORCE_INLINE void vec4f_store_aligned(float* z, vec4f a) {
    vst1q_f32(z, a);
}

FLINT_FORCE_INLINE void vec4f_store_unaligned(float* z, vec4f a) {
    vst1q_f32(z, a);
}

FLINT_FORCE_INLINE vec4f vec4f_zero(void) {
    return vdupq_n_f32(0.0f);
}

FLINT_FORCE_INLINE vec4f vec4f_set_f(float a) {
    return vdupq_n_f32(a);
}

FLINT_FORCE_INLINE vec4f vec4f_add(vec4f a, vec4f b) {
    return vaddq_f32(a, b);
}

FLINT_FORCE_INLINE vec4f vec4f_sub(vec4f a, vec4f b) {
    return vsubq_f32(a, b);
}

FLINT_FORCE_INLINE vec4f vec4f_mul(vec4f a, vec4f b) {
    return vmulq_f32(a, b);
}

FLINT_FORCE_INLINE vec4f vec4f_fmadd(vec4f a, vec4f b, vec4f c) {
    return vfmaq_f32(c, a, b);
}

FLINT_FORCE_INLINE vec4f vec4f_fnmadd(vec4f a, vec4f b, vec4f c) {
    return vfmsq_f32(c, a, b);
}

FLINT_FORCE_INLINE vec4f vec4f_floor(vec4f a) {
    return vrndmq_f32(a);
}

/* floor for the double types -- NEON/ARM64 ********************************/

FLINT_FORCE_INLINE vec1d vec1d_floor(vec1d a) {
    return floor(a);
}

FLINT_FORCE_INLINE vec2d vec2d_floor(vec2d a) {
    return vrndmq_f64(a);
}

EXTEND_VEC_DEF1(vec2d, vec4d, _floor)

/* vec8f -- NEON/ARM64 (pair of vec4f) *************************************/

EXTEND_VEC_DEF0(vec4f, vec8f, _zero)
EXTEND_VEC_DEF1(vec4f, vec8f, _floor)
EXTEND_VEC_DEF2(vec4f, vec8f, _add)
EXTEND_VEC_DEF2(vec4f, vec8f, _sub)
EXTEND_VEC_DEF2(vec4f, vec8f, _mul)
EXTEND_VEC_DEF3(vec4f, vec8f, _fmadd)
EXTEND_VEC_DEF3(vec4f, vec8f, _fnmadd)

FLINT_FORCE_INLINE vec8f vec8f_set_f(float a) {
    vec8f z = {vec4f_set_f(a), vec4f_set_f(a)};
    return z;
}

FLINT_FORCE_INLINE vec8f vec8f_load_unaligned(const float* a) {
    vec8f z = {vec4f_load_unaligned(a), vec4f_load_unaligned(a + 4)};
    return z;
}

FLINT_FORCE_INLINE vec8f vec8f_load_aligned(const float* a) {
    vec8f z = {vec4f_load_aligned(a), vec4f_load_aligned(a + 4)};
    return z;
}

FLINT_FORCE_INLINE vec8f vec8f_load(const float* a) {
    return vec8f_load_aligned(a);
}

FLINT_FORCE_INLINE void vec8f_store_unaligned(float* z, vec8f a) {
    vec4f_store_unaligned(z, a.e1);
    vec4f_store_unaligned(z + 4, a.e2);
}

FLINT_FORCE_INLINE void vec8f_store_aligned(float* z, vec8f a) {
    vec4f_store_aligned(z, a.e1);
    vec4f_store_aligned(z + 4, a.e2);
}

FLINT_FORCE_INLINE void vec8f_store(float* z, vec8f a) {
    vec8f_store_aligned(z, a);
}

#undef EXTEND_VEC_DEF4
#undef EXTEND_VEC_DEF3
#undef EXTEND_VEC_DEF2
#undef EXTEND_VEC_DEF1
#undef EXTEND_VEC_DEF0

FLINT_MV_MULADD_IS_FMADD(vec1d)
FLINT_MV_MULADD_IS_FMADD(vec2d)
FLINT_MV_MULADD_IS_FMADD(vec4d)
FLINT_MV_MULADD_IS_FMADD(vec8d)
FLINT_MV_MULADD_IS_FMADD(vec1f)
FLINT_MV_MULADD_IS_FMADD(vec4f)
FLINT_MV_MULADD_IS_FMADD(vec8f)


#else

/*
    Generic backends, so that this header is usable on every platform rather
    than only AVX2 and NEON. Two tiers:

    (a) GNU vector extensions (GCC/Clang on any architecture: RISC-V, POWER,
        s390x, ARM without NEON, ...). These are compiler extensions rather
        than target intrinsics, so one source maps onto whatever SIMD the
        target actually has, and -- importantly -- the operations are already
        vector operations, so the compiler does not try to auto-vectorize
        loops over them in unprofitable ways.

    (b) Strict ISO C structs, for any other compiler. Correct everywhere;
        quality of codegen is up to the compiler's own auto-vectorizer.
        Define FLINT_MACHINE_VECTORS_STRICT_C to force this tier.

    These tiers currently implement the subset of the interface needed by
    flint_sgemm/flint_dgemm: load/store (plain, aligned, unaligned), zero,
    set_d/set_f, add, sub, mul, muladd, fmadd, fnmadd, floor, for
    vec1d/vec2d/vec4d/vec8d and vec1f/vec4f/vec8f/vec16f, and for vec4d
    also the operations used by dfloat (masks, bitwise operations,
    integer lanes, fused multiply-adds, permutes, gathers; see the AVX2
    section). Other operations are deliberately absent rather than
    emulated badly; add them here as callers need them.

    fmadd, fnmadd and vec4d_fmsub round once, as on the other backends:
    code written for AVX2 or NEON, such as the error-free product
    h = a*b, l = fmsub(a, b, h) of the modular arithmetic, relies on it,
    and the same code must not silently compute something else when it
    is compiled for another target. They are computed lane by lane with
    fma and fmaf, which is slow where the target has no FMA instruction.
    muladd computes a * b + c, which the compiler may or may not contract
    into a single FMA (see the comment on muladd at the top).
*/

typedef double vec1d;
typedef float vec1f;

#if defined(__GNUC__) && !defined(FLINT_MACHINE_VECTORS_STRICT_C)

# define FLINT_MACHINE_VECTORS_GNU_VECTOR_EXTENSIONS 1

/*
    These vectors may be wider than the target's native SIMD width, which
    is intentional (extra instruction level parallelism, and the compiler
    splits them). All functions here are force-inlined, so the psabi
    warning about passing such types across function boundaries does not
    apply to any code we actually generate.
*/
# if defined(__clang__)
#  if defined(__has_warning)
#   if __has_warning("-Wpsabi")
#    define FLINT_MACHINE_VECTORS_CLANG_PSABI 1
#    pragma clang diagnostic push
#    pragma clang diagnostic ignored "-Wpsabi"
#   endif
#  endif
# elif defined(__GNUC__)
#  pragma GCC diagnostic push
#  pragma GCC diagnostic ignored "-Wpsabi"
# endif

typedef double vec2d __attribute__((vector_size(16)));
typedef double vec4d __attribute__((vector_size(32)));
typedef float vec4f __attribute__((vector_size(16)));
typedef float vec8f __attribute__((vector_size(32)));

# define VEC_GENERIC_DEF(V, S, N, SUF, FLOOR1, FMA1) \
FLINT_FORCE_INLINE V V##_load_unaligned(const S* a) { \
    V z; memcpy(&z, a, sizeof(z)); return z; \
} \
FLINT_FORCE_INLINE V V##_load_aligned(const S* a) { \
    V z; memcpy(&z, a, sizeof(z)); return z; \
} \
FLINT_FORCE_INLINE V V##_load(const S* a) { \
    return V##_load_aligned(a); \
} \
FLINT_FORCE_INLINE void V##_store_unaligned(S* z, V a) { \
    memcpy(z, &a, sizeof(a)); \
} \
FLINT_FORCE_INLINE void V##_store_aligned(S* z, V a) { \
    memcpy(z, &a, sizeof(a)); \
} \
FLINT_FORCE_INLINE void V##_store(S* z, V a) { \
    V##_store_aligned(z, a); \
} \
FLINT_FORCE_INLINE V V##_zero(void) { V z = {0}; return z; } \
FLINT_FORCE_INLINE V V##_set_##SUF(S a) { \
    V z = {0}; int i; for (i = 0; i < N; i++) z[i] = a; return z; \
} \
FLINT_FORCE_INLINE V V##_add(V a, V b) { return a + b; } \
FLINT_FORCE_INLINE V V##_sub(V a, V b) { return a - b; } \
FLINT_FORCE_INLINE V V##_mul(V a, V b) { return a * b; } \
FLINT_FORCE_INLINE V V##_muladd(V a, V b, V c) { return a * b + c; } \
FLINT_FORCE_INLINE V V##_fmadd(V a, V b, V c) { \
    for (int i = 0; i < N; i++) a[i] = FMA1(a[i], b[i], c[i]); \
    return a; \
} \
FLINT_FORCE_INLINE V V##_fnmadd(V a, V b, V c) { \
    for (int i = 0; i < N; i++) a[i] = FMA1(-a[i], b[i], c[i]); \
    return a; \
} \
FLINT_FORCE_INLINE V V##_floor(V a) { \
    for (int i = 0; i < N; i++) a[i] = FLOOR1(a[i]); \
    return a; \
}

#else

typedef struct {double v[2];} vec2d;
typedef struct {double v[4];} vec4d;
typedef struct {float v[4];} vec4f;
typedef struct {float v[8];} vec8f;

/*
    The elementwise operations are written as straight-line code rather
    than loops: whether they become SIMD instructions is up to the
    compiler's SLP vectorizer, and an unrolled basic block is
    considerably more reliable across compilers and versions than a loop
    the vectorizer must first unroll. This tier is only reached on
    compilers without GNU vector extensions, so the generated code is
    otherwise outside our control.
*/

# define VEC_SC_EACH2(F) F(0) F(1)
# define VEC_SC_EACH4(F) F(0) F(1) F(2) F(3)
# define VEC_SC_EACH8(F) F(0) F(1) F(2) F(3) F(4) F(5) F(6) F(7)

# define VEC_SC_LOAD(i) z.v[i] = a[i];
# define VEC_SC_STORE(i) z[i] = a.v[i];
# define VEC_SC_ZERO(i) z.v[i] = 0;
# define VEC_SC_SET1(i) z.v[i] = a;
# define VEC_SC_ADD(i) z.v[i] = a.v[i] + b.v[i];
# define VEC_SC_SUB(i) z.v[i] = a.v[i] - b.v[i];
# define VEC_SC_MUL(i) z.v[i] = a.v[i] * b.v[i];
# define VEC_SC_MULADD(i) z.v[i] = a.v[i] * b.v[i] + c.v[i];

# define VEC_GENERIC_DEF(V, S, N, SUF, FLOOR1, FMA1) \
FLINT_FORCE_INLINE V V##_load_unaligned(const S* a) { \
    V z; VEC_SC_EACH##N(VEC_SC_LOAD) return z; \
} \
FLINT_FORCE_INLINE V V##_load_aligned(const S* a) { \
    return V##_load_unaligned(a); \
} \
FLINT_FORCE_INLINE V V##_load(const S* a) { \
    return V##_load_unaligned(a); \
} \
FLINT_FORCE_INLINE void V##_store_unaligned(S* z, V a) { \
    VEC_SC_EACH##N(VEC_SC_STORE) \
} \
FLINT_FORCE_INLINE void V##_store_aligned(S* z, V a) { \
    V##_store_unaligned(z, a); \
} \
FLINT_FORCE_INLINE void V##_store(S* z, V a) { \
    V##_store_unaligned(z, a); \
} \
FLINT_FORCE_INLINE V V##_zero(void) { \
    V z; VEC_SC_EACH##N(VEC_SC_ZERO) return z; \
} \
FLINT_FORCE_INLINE V V##_set_##SUF(S a) { \
    V z; VEC_SC_EACH##N(VEC_SC_SET1) return z; \
} \
FLINT_FORCE_INLINE V V##_add(V a, V b) { \
    V z; VEC_SC_EACH##N(VEC_SC_ADD) return z; \
} \
FLINT_FORCE_INLINE V V##_sub(V a, V b) { \
    V z; VEC_SC_EACH##N(VEC_SC_SUB) return z; \
} \
FLINT_FORCE_INLINE V V##_mul(V a, V b) { \
    V z; VEC_SC_EACH##N(VEC_SC_MUL) return z; \
} \
FLINT_FORCE_INLINE V V##_muladd(V a, V b, V c) { \
    V z; VEC_SC_EACH##N(VEC_SC_MULADD) return z; \
} \
FLINT_FORCE_INLINE V V##_fmadd(V a, V b, V c) { \
    int i; \
    for (i = 0; i < N; i++) \
        a.v[i] = FMA1(a.v[i], b.v[i], c.v[i]); \
    return a; \
} \
FLINT_FORCE_INLINE V V##_fnmadd(V a, V b, V c) { \
    int i; \
    for (i = 0; i < N; i++) \
        a.v[i] = FMA1(-a.v[i], b.v[i], c.v[i]); \
    return a; \
} \
FLINT_FORCE_INLINE V V##_floor(V a) { \
    int i; \
    for (i = 0; i < N; i++) \
        a.v[i] = FLOOR1(a.v[i]); \
    return a; \
}

#endif

typedef struct {vec4d e1, e2;} vec8d;
typedef struct {vec8f e1, e2;} vec16f;

/* vec1d, vec1f -- generic *************************************************/

FLINT_FORCE_INLINE vec1d vec1d_load(const double* a) { return a[0]; }
FLINT_FORCE_INLINE vec1d vec1d_load_aligned(const double* a) { return a[0]; }
FLINT_FORCE_INLINE vec1d vec1d_load_unaligned(const double* a) { return a[0]; }
FLINT_FORCE_INLINE void vec1d_store(double* z, vec1d a) { z[0] = a; }
FLINT_FORCE_INLINE void vec1d_store_aligned(double* z, vec1d a) { z[0] = a; }
FLINT_FORCE_INLINE void vec1d_store_unaligned(double* z, vec1d a) { z[0] = a; }
FLINT_FORCE_INLINE vec1d vec1d_zero(void) { return 0.0; }
FLINT_FORCE_INLINE vec1d vec1d_set_d(double a) { return a; }
FLINT_FORCE_INLINE vec1d vec1d_add(vec1d a, vec1d b) { return a + b; }
FLINT_FORCE_INLINE vec1d vec1d_sub(vec1d a, vec1d b) { return a - b; }
FLINT_FORCE_INLINE vec1d vec1d_mul(vec1d a, vec1d b) { return a * b; }
FLINT_FORCE_INLINE vec1d vec1d_muladd(vec1d a, vec1d b, vec1d c) {
    return a * b + c;
}
FLINT_FORCE_INLINE vec1d vec1d_fmadd(vec1d a, vec1d b, vec1d c) {
    return fma(a, b, c);
}
FLINT_FORCE_INLINE vec1d vec1d_fnmadd(vec1d a, vec1d b, vec1d c) {
    return fma(-a, b, c);
}
FLINT_FORCE_INLINE vec1d vec1d_floor(vec1d a) { return floor(a); }

FLINT_FORCE_INLINE vec1f vec1f_load(const float* a) { return a[0]; }
FLINT_FORCE_INLINE vec1f vec1f_load_aligned(const float* a) { return a[0]; }
FLINT_FORCE_INLINE vec1f vec1f_load_unaligned(const float* a) { return a[0]; }
FLINT_FORCE_INLINE void vec1f_store(float* z, vec1f a) { z[0] = a; }
FLINT_FORCE_INLINE void vec1f_store_aligned(float* z, vec1f a) { z[0] = a; }
FLINT_FORCE_INLINE void vec1f_store_unaligned(float* z, vec1f a) { z[0] = a; }
FLINT_FORCE_INLINE vec1f vec1f_zero(void) { return 0.0f; }
FLINT_FORCE_INLINE vec1f vec1f_set_f(float a) { return a; }
FLINT_FORCE_INLINE vec1f vec1f_add(vec1f a, vec1f b) { return a + b; }
FLINT_FORCE_INLINE vec1f vec1f_sub(vec1f a, vec1f b) { return a - b; }
FLINT_FORCE_INLINE vec1f vec1f_mul(vec1f a, vec1f b) { return a * b; }
FLINT_FORCE_INLINE vec1f vec1f_muladd(vec1f a, vec1f b, vec1f c) {
    return a * b + c;
}
FLINT_FORCE_INLINE vec1f vec1f_fmadd(vec1f a, vec1f b, vec1f c) {
    return fmaf(a, b, c);
}
FLINT_FORCE_INLINE vec1f vec1f_fnmadd(vec1f a, vec1f b, vec1f c) {
    return fmaf(-a, b, c);
}
FLINT_FORCE_INLINE vec1f vec1f_floor(vec1f a) { return floorf(a); }

/* vec4d, vec4f, vec8f -- generic ******************************************/

VEC_GENERIC_DEF(vec2d, double, 2, d, floor, fma)
VEC_GENERIC_DEF(vec4d, double, 4, d, floor, fma)
VEC_GENERIC_DEF(vec4f, float, 4, f, floorf, fmaf)
VEC_GENERIC_DEF(vec8f, float, 8, f, floorf, fmaf)

#undef VEC_GENERIC_DEF

/* vec8d, vec16f -- generic (pairs) ****************************************/

#define VEC_GENERIC_PAIR_DEF(U, V, S, SUF) \
FLINT_FORCE_INLINE V V##_load_unaligned(const S* a) { \
    V z = {U##_load_unaligned(a), U##_load_unaligned(a + sizeof(U)/sizeof(S))}; \
    return z; \
} \
FLINT_FORCE_INLINE V V##_load_aligned(const S* a) { \
    V z = {U##_load_aligned(a), U##_load_aligned(a + sizeof(U)/sizeof(S))}; \
    return z; \
} \
FLINT_FORCE_INLINE V V##_load(const S* a) { return V##_load_aligned(a); } \
FLINT_FORCE_INLINE void V##_store_unaligned(S* z, V a) { \
    U##_store_unaligned(z, a.e1); \
    U##_store_unaligned(z + sizeof(U)/sizeof(S), a.e2); \
} \
FLINT_FORCE_INLINE void V##_store_aligned(S* z, V a) { \
    U##_store_aligned(z, a.e1); \
    U##_store_aligned(z + sizeof(U)/sizeof(S), a.e2); \
} \
FLINT_FORCE_INLINE void V##_store(S* z, V a) { V##_store_aligned(z, a); } \
FLINT_FORCE_INLINE V V##_zero(void) { \
    V z = {U##_zero(), U##_zero()}; return z; \
} \
FLINT_FORCE_INLINE V V##_set_##SUF(S a) { \
    V z = {U##_set_##SUF(a), U##_set_##SUF(a)}; return z; \
} \
FLINT_FORCE_INLINE V V##_add(V a, V b) { \
    V z = {U##_add(a.e1, b.e1), U##_add(a.e2, b.e2)}; return z; \
} \
FLINT_FORCE_INLINE V V##_sub(V a, V b) { \
    V z = {U##_sub(a.e1, b.e1), U##_sub(a.e2, b.e2)}; return z; \
} \
FLINT_FORCE_INLINE V V##_mul(V a, V b) { \
    V z = {U##_mul(a.e1, b.e1), U##_mul(a.e2, b.e2)}; return z; \
} \
FLINT_FORCE_INLINE V V##_muladd(V a, V b, V c) { \
    V z = {U##_muladd(a.e1, b.e1, c.e1), U##_muladd(a.e2, b.e2, c.e2)}; \
    return z; \
} \
FLINT_FORCE_INLINE V V##_fmadd(V a, V b, V c) { \
    V z = {U##_fmadd(a.e1, b.e1, c.e1), U##_fmadd(a.e2, b.e2, c.e2)}; \
    return z; \
} \
FLINT_FORCE_INLINE V V##_fnmadd(V a, V b, V c) { \
    V z = {U##_fnmadd(a.e1, b.e1, c.e1), U##_fnmadd(a.e2, b.e2, c.e2)}; \
    return z; \
} \
FLINT_FORCE_INLINE V V##_floor(V a) { \
    V z = {U##_floor(a.e1), U##_floor(a.e2)}; return z; \
}

VEC_GENERIC_PAIR_DEF(vec4d, vec8d, double, d)
VEC_GENERIC_PAIR_DEF(vec8f, vec16f, float, f)

#undef VEC_GENERIC_PAIR_DEF

/* vec4d, further operations -- generic ************************************/

/*
    The rest of the vec4d interface used outside gemm (by dfloat), with the
    semantics documented in the AVX2 section, written lane by lane. Where
    a lane holds a mask or an integer, its bits are accessed with memcpy.
    min and max follow the AVX2 convention of returning b when a lane is
    unordered, and round rounds to nearest with ties to even (in the
    default rounding mode).
*/

# if defined(FLINT_MACHINE_VECTORS_GNU_VECTOR_EXTENSIONS)
#  define VEC4D_LANE(a, i) ((a)[i])
# else
#  define VEC4D_LANE(a, i) ((a).v[i])
# endif

# define VEC4D_GEN1(name, expr) \
FLINT_FORCE_INLINE vec4d vec4d_##name(vec4d a) { \
    vec4d z; int i; \
    for (i = 0; i < 4; i++) { \
        double x = VEC4D_LANE(a, i); \
        VEC4D_LANE(z, i) = (expr); \
    } \
    return z; \
}

# define VEC4D_GEN2(name, expr) \
FLINT_FORCE_INLINE vec4d vec4d_##name(vec4d a, vec4d b) { \
    vec4d z; int i; \
    for (i = 0; i < 4; i++) { \
        double x = VEC4D_LANE(a, i), y = VEC4D_LANE(b, i); \
        VEC4D_LANE(z, i) = (expr); \
    } \
    return z; \
}

# define VEC4D_GEN3(name, expr) \
FLINT_FORCE_INLINE vec4d vec4d_##name(vec4d a, vec4d b, vec4d c) { \
    vec4d z; int i; \
    for (i = 0; i < 4; i++) { \
        double x = VEC4D_LANE(a, i), y = VEC4D_LANE(b, i), w = VEC4D_LANE(c, i); \
        VEC4D_LANE(z, i) = (expr); \
    } \
    return z; \
}

FLINT_FORCE_INLINE uint64_t _vec4d_d2u(double x) {
    uint64_t u; memcpy(&u, &x, sizeof(u)); return u;
}

FLINT_FORCE_INLINE double _vec4d_u2d(uint64_t u) {
    double x; memcpy(&x, &u, sizeof(x)); return x;
}

# define VEC4D_TRUE _vec4d_u2d(~UINT64_C(0))

FLINT_FORCE_INLINE vec4d vec4d_set_d4(double a0, double a1, double a2, double a3) {
    vec4d z;
    VEC4D_LANE(z, 0) = a0; VEC4D_LANE(z, 1) = a1;
    VEC4D_LANE(z, 2) = a2; VEC4D_LANE(z, 3) = a3;
    return z;
}

FLINT_FORCE_INLINE double vec4d_get_index(vec4d a, int i) {
    return VEC4D_LANE(a, i);
}

FLINT_FORCE_INLINE vec4d vec4d_one(void) {
    return vec4d_set_d(1.0);
}

VEC4D_GEN1(neg, -x)
VEC4D_GEN1(abs, fabs(x))
VEC4D_GEN1(sqrt, sqrt(x))
VEC4D_GEN1(round, nearbyint(x))
VEC4D_GEN2(div, x / y)
VEC4D_GEN2(min, x < y ? x : y)
VEC4D_GEN2(max, x > y ? x : y)
VEC4D_GEN3(fmsub, fma(x, y, -w))
VEC4D_GEN3(blendv, (_vec4d_d2u(w) >> 63) ? y : x)

VEC4D_GEN2(cmp_eq, x == y ? VEC4D_TRUE : 0.0)
VEC4D_GEN2(cmp_ne, !(x == y) ? VEC4D_TRUE : 0.0)
VEC4D_GEN2(cmp_lt, x < y ? VEC4D_TRUE : 0.0)
VEC4D_GEN2(cmp_le, x <= y ? VEC4D_TRUE : 0.0)
VEC4D_GEN2(cmp_gt, x > y ? VEC4D_TRUE : 0.0)
VEC4D_GEN2(cmp_ge, x >= y ? VEC4D_TRUE : 0.0)
VEC4D_GEN2(cmp_nlt, !(x < y) ? VEC4D_TRUE : 0.0)
VEC4D_GEN2(cmp_nle, !(x <= y) ? VEC4D_TRUE : 0.0)
VEC4D_GEN2(cmp_ngt, !(x > y) ? VEC4D_TRUE : 0.0)
VEC4D_GEN2(cmp_nge, !(x >= y) ? VEC4D_TRUE : 0.0)

VEC4D_GEN2(bit_and, _vec4d_u2d(_vec4d_d2u(x) & _vec4d_d2u(y)))
VEC4D_GEN2(bit_or, _vec4d_u2d(_vec4d_d2u(x) | _vec4d_d2u(y)))
VEC4D_GEN2(bit_xor, _vec4d_u2d(_vec4d_d2u(x) ^ _vec4d_d2u(y)))
VEC4D_GEN2(bit_andnot, _vec4d_u2d(~_vec4d_d2u(x) & _vec4d_d2u(y)))
VEC4D_GEN2(bits_add, _vec4d_u2d(_vec4d_d2u(x) + _vec4d_d2u(y)))
VEC4D_GEN2(bits_sub, _vec4d_u2d(_vec4d_d2u(x) - _vec4d_d2u(y)))

FLINT_FORCE_INLINE vec4d vec4d_bits_set_u64(uint64_t a) {
    return vec4d_set_d(_vec4d_u2d(a));
}

FLINT_FORCE_INLINE vec4d vec4d_bits_shl(vec4d a, int n) {
    vec4d z; int i;
    for (i = 0; i < 4; i++)
        VEC4D_LANE(z, i) = _vec4d_u2d(_vec4d_d2u(VEC4D_LANE(a, i)) << n);
    return z;
}

FLINT_FORCE_INLINE vec4d vec4d_bits_shr(vec4d a, int n) {
    vec4d z; int i;
    for (i = 0; i < 4; i++)
        VEC4D_LANE(z, i) = _vec4d_u2d(_vec4d_d2u(VEC4D_LANE(a, i)) >> n);
    return z;
}

FLINT_FORCE_INLINE int vec4d_movemask(vec4d a) {
    int i, m = 0;
    for (i = 0; i < 4; i++)
        m |= (int) (_vec4d_d2u(VEC4D_LANE(a, i)) >> 63) << i;
    return m;
}

/* {a[i0], a[i1], a[i2], a[i3]} */
# define VEC4D_GEN_PERMUTE(i0, i1, i2, i3) \
FLINT_FORCE_INLINE vec4d vec4d_permute_##i0##_##i1##_##i2##_##i3(vec4d a) { \
    return vec4d_set_d4(VEC4D_LANE(a, i0), VEC4D_LANE(a, i1), \
                        VEC4D_LANE(a, i2), VEC4D_LANE(a, i3)); \
}
VEC4D_GEN_PERMUTE(0, 1, 1, 0)
VEC4D_GEN_PERMUTE(0, 2, 0, 2)
VEC4D_GEN_PERMUTE(0, 2, 1, 3)
VEC4D_GEN_PERMUTE(1, 3, 1, 3)
VEC4D_GEN_PERMUTE(3, 1, 2, 0)
VEC4D_GEN_PERMUTE(3, 2, 1, 0)
# undef VEC4D_GEN_PERMUTE

FLINT_FORCE_INLINE vec4d vec4d_permute2_0_2(vec4d a, vec4d b) {
    return vec4d_set_d4(VEC4D_LANE(a, 0), VEC4D_LANE(a, 1),
                        VEC4D_LANE(b, 0), VEC4D_LANE(b, 1));
}

FLINT_FORCE_INLINE vec4d vec4d_permute2_1_3(vec4d a, vec4d b) {
    return vec4d_set_d4(VEC4D_LANE(a, 2), VEC4D_LANE(a, 3),
                        VEC4D_LANE(b, 2), VEC4D_LANE(b, 3));
}

FLINT_FORCE_INLINE vec4d vec4d_unpacklo(vec4d a, vec4d b) {
    return vec4d_set_d4(VEC4D_LANE(a, 0), VEC4D_LANE(b, 0),
                        VEC4D_LANE(a, 2), VEC4D_LANE(b, 2));
}

FLINT_FORCE_INLINE vec4d vec4d_unpackhi(vec4d a, vec4d b) {
    return vec4d_set_d4(VEC4D_LANE(a, 1), VEC4D_LANE(b, 1),
                        VEC4D_LANE(a, 3), VEC4D_LANE(b, 3));
}

typedef struct {int v[4];} vec4di;

FLINT_FORCE_INLINE vec4di vec4d_to_index(vec4d a) {
    vec4di z; int i;
    for (i = 0; i < 4; i++)
        z.v[i] = (int) VEC4D_LANE(a, i);
    return z;
}

FLINT_FORCE_INLINE vec4d vec4d_gather(const double * t, vec4di i) {
    return vec4d_set_d4(t[i.v[0]], t[i.v[1]], t[i.v[2]], t[i.v[3]]);
}

/*
    vec4n: four ulong lanes, with the operations used by the radix-2^52
    shift-and-add loops of mp_real (load/store, add, sub, bitwise and/or,
    shifts by a common count, lane shift).
*/
# if defined(FLINT_MACHINE_VECTORS_GNU_VECTOR_EXTENSIONS)
typedef ulong vec4n __attribute__((vector_size(4 * sizeof(ulong))));
#  define VEC4N_LANE(a, i) ((a)[i])
FLINT_FORCE_INLINE vec4n vec4n_set_n4(ulong a0, ulong a1, ulong a2, ulong a3) {
    vec4n z = {a0, a1, a2, a3}; return z;
}
FLINT_FORCE_INLINE vec4n vec4n_add(vec4n a, vec4n b) { return a + b; }
FLINT_FORCE_INLINE vec4n vec4n_sub(vec4n a, vec4n b) { return a - b; }
FLINT_FORCE_INLINE vec4n vec4n_bit_and(vec4n a, vec4n b) { return a & b; }
FLINT_FORCE_INLINE vec4n vec4n_bit_or(vec4n a, vec4n b) { return a | b; }
FLINT_FORCE_INLINE vec4n vec4n_bit_shift_right(vec4n a, ulong b) { return a >> b; }
FLINT_FORCE_INLINE vec4n vec4n_bit_shift_left(vec4n a, ulong b) { return a << b; }
# else
typedef struct {ulong v[4];} vec4n;
#  define VEC4N_LANE(a, i) ((a).v[i])
FLINT_FORCE_INLINE vec4n vec4n_set_n4(ulong a0, ulong a1, ulong a2, ulong a3) {
    vec4n z; z.v[0] = a0; z.v[1] = a1; z.v[2] = a2; z.v[3] = a3; return z;
}
#  define VEC4N_GEN2(NAME, OP) \
FLINT_FORCE_INLINE vec4n vec4n_##NAME(vec4n a, vec4n b) { \
    vec4n z; \
    z.v[0] = a.v[0] OP b.v[0]; z.v[1] = a.v[1] OP b.v[1]; \
    z.v[2] = a.v[2] OP b.v[2]; z.v[3] = a.v[3] OP b.v[3]; \
    return z; \
}
#  define VEC4N_GENS(NAME, OP) \
FLINT_FORCE_INLINE vec4n vec4n_##NAME(vec4n a, ulong b) { \
    vec4n z; \
    z.v[0] = a.v[0] OP b; z.v[1] = a.v[1] OP b; \
    z.v[2] = a.v[2] OP b; z.v[3] = a.v[3] OP b; \
    return z; \
}
VEC4N_GEN2(add, +)
VEC4N_GEN2(sub, -)
VEC4N_GEN2(bit_and, &)
VEC4N_GEN2(bit_or, |)
VEC4N_GENS(bit_shift_right, >>)
VEC4N_GENS(bit_shift_left, <<)
#  undef VEC4N_GEN2
#  undef VEC4N_GENS
# endif

FLINT_FORCE_INLINE vec4n vec4n_load_unaligned(const ulong* a) {
    vec4n z; memcpy(&z, a, sizeof(z)); return z;
}
FLINT_FORCE_INLINE vec4n vec4n_load_aligned(const ulong* a) {
    return vec4n_load_unaligned(a);
}
FLINT_FORCE_INLINE void vec4n_store_unaligned(ulong* z, vec4n a) {
    memcpy(z, &a, sizeof(a));
}
FLINT_FORCE_INLINE void vec4n_store_aligned(ulong* z, vec4n a) {
    vec4n_store_unaligned(z, a);
}
FLINT_FORCE_INLINE vec4n vec4n_set_n(ulong a) {
    return vec4n_set_n4(a, a, a, a);
}
FLINT_FORCE_INLINE vec4n vec4n_zero(void) {
    return vec4n_set_n(0);
}
/* return {b[3], a[0], a[1], a[2]} */
FLINT_FORCE_INLINE vec4n vec4n_shift_lanes_up(vec4n a, vec4n b) {
    return vec4n_set_n4(VEC4N_LANE(b, 3), VEC4N_LANE(a, 0),
                        VEC4N_LANE(a, 1), VEC4N_LANE(a, 2));
}
# undef VEC4N_LANE

# undef VEC4D_GEN1
# undef VEC4D_GEN2
# undef VEC4D_GEN3
# undef VEC4D_TRUE

#if defined(FLINT_MACHINE_VECTORS_GNU_VECTOR_EXTENSIONS) \
        && defined(__GNUC__) && !defined(__clang__)
# pragma GCC diagnostic pop
#endif
#if defined(FLINT_MACHINE_VECTORS_CLANG_PSABI)
# pragma clang diagnostic pop
# undef FLINT_MACHINE_VECTORS_CLANG_PSABI
#endif

#endif



/* gemm ********************************************************************/

/*
    C = A * B for row-major matrices with no transposes and no
    accumulation: C is m x n, A is m x k, B is k x n, with leading
    dimensions ldc, lda, ldb. Equivalent to cblas_sgemm/cblas_dgemm with
    CblasRowMajor, CblasNoTrans, CblasNoTrans, alpha = 1, beta = 0.
    These are always available; they use FLINT's thread pool according to
    flint_get_num_threads().
*/
/*
    Three interchangeable implementations of each. The _blas versions
    call cblas (and abort if FLINT was built without BLAS); the
    _fallback versions are FLINT's own kernels, always available. The
    unsuffixed versions dispatch on flint_gemm_use_blas, which is
    initialized to FLINT_USES_BLAS and may be set at runtime.
*/
FLINT_DLL extern int flint_gemm_use_blas;

void flint_sgemm(slong m, slong k, slong n,
                 const float * A, slong lda,
                 const float * B, slong ldb,
                 float * C, slong ldc);

void flint_dgemm(slong m, slong k, slong n,
                 const double * A, slong lda,
                 const double * B, slong ldb,
                 double * C, slong ldc);

void flint_sgemm_blas(slong m, slong k, slong n,
                      const float * A, slong lda,
                      const float * B, slong ldb,
                      float * C, slong ldc);

void flint_dgemm_blas(slong m, slong k, slong n,
                      const double * A, slong lda,
                      const double * B, slong ldb,
                      double * C, slong ldc);

void flint_sgemm_fallback(slong m, slong k, slong n,
                          const float * A, slong lda,
                          const float * B, slong ldb,
                          float * C, slong ldc);

void flint_dgemm_fallback(slong m, slong k, slong n,
                          const double * A, slong lda,
                          const double * B, slong ldb,
                          double * C, slong ldc);

#undef FLINT_MV_MULADD_IS_FMADD

#ifdef __cplusplus
}
#endif

#endif
