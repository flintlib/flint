/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_MAT_MUL_U64_VEC_H
#define NMOD_MAT_MUL_U64_VEC_H

/*
    Vectors of 64-bit integer lanes with 32 x 32 -> 64-bit products, shared
    by the row kernels of nmod_vec_mul.c (x86) and by mul_tiles.c (x86 and
    NEON).
*/

#include "nmod_mat/impl.h"

#if FLINT_BITS == 64 && (NMOD_MAT_HAVE_VECMAT_U32 || NMOD_MAT_HAVE_VECMAT_U64)

#include <immintrin.h>

/* the shift counts of vmu_srli / vmu_slli are constants, those of vmu_srlv /
   vmu_sllv vectors (a count of 64 or more gives 0) */
#if defined(__AVX512F__)
# define VMU_VL 8
typedef __m512i vmu_t;
typedef __mmask8 vmu_mask_t;
# define vmu_zero()        _mm512_setzero_si512()
# define vmu_set1(x)       _mm512_set1_epi64(x)
# define vmu_loadu(p)      _mm512_loadu_si512((const void *) (p))
# define vmu_storeu(p, x)  _mm512_storeu_si512((void *) (p), x)
# define vmu_mul(x, y)     _mm512_mul_epu32(x, y)
# define vmu_add(x, y)     _mm512_add_epi64(x, y)
# define vmu_sub(x, y)     _mm512_sub_epi64(x, y)
# define vmu_and(x, y)     _mm512_and_si512(x, y)
# define vmu_or(x, y)      _mm512_or_si512(x, y)
# define vmu_srli(x, c)    _mm512_srli_epi64(x, c)
# define vmu_slli(x, c)    _mm512_slli_epi64(x, c)
# define vmu_srlv(x, c)    _mm512_srlv_epi64(x, c)
# define vmu_sllv(x, c)    _mm512_sllv_epi64(x, c)
/* the first w lanes (0 < w <= VMU_VL), and a load of them (zero above) */
# define vmu_mask(w)       ((__mmask8) ((1 << (w)) - 1))
# define vmu_loadu_mask(p, m) _mm512_maskz_loadu_epi64(m, (const void *) (p))
/* the same lanes, from a load of the whole vector (all of it must be
   readable) */
# define vmu_loadu_clear(p, m) _mm512_maskz_mov_epi64(m, vmu_loadu(p))
/* the first w < 2 VMU_VL uint32 entries from p (zero above) */
# define vmu_loadu32_first(p, w) \
    _mm512_maskz_loadu_epi32((__mmask16) ((1u << (w)) - 1), (const void *) (p))
#else
# define VMU_VL 4
typedef __m256i vmu_t;
typedef __m256i vmu_mask_t;
# define vmu_zero()        _mm256_setzero_si256()
# define vmu_set1(x)       _mm256_set1_epi64x(x)
# define vmu_loadu(p)      _mm256_loadu_si256((const __m256i *) (p))
# define vmu_storeu(p, x)  _mm256_storeu_si256((__m256i *) (p), x)
# define vmu_mul(x, y)     _mm256_mul_epu32(x, y)
# define vmu_add(x, y)     _mm256_add_epi64(x, y)
# define vmu_sub(x, y)     _mm256_sub_epi64(x, y)
# define vmu_and(x, y)     _mm256_and_si256(x, y)
# define vmu_or(x, y)      _mm256_or_si256(x, y)
# define vmu_srli(x, c)    _mm256_srli_epi64(x, c)
# define vmu_slli(x, c)    _mm256_slli_epi64(x, c)
# define vmu_srlv(x, c)    _mm256_srlv_epi64(x, c)
# define vmu_sllv(x, c)    _mm256_sllv_epi64(x, c)
# define vmu_mask(w)       _mm256_cmpgt_epi64(_mm256_set1_epi64x(w), \
                                              _mm256_set_epi64x(3, 2, 1, 0))
# define vmu_loadu_mask(p, m) _mm256_maskload_epi64((const long long *) (p), m)
# define vmu_loadu_clear(p, m) _mm256_and_si256(vmu_loadu(p), m)
# define vmu_loadu32_first(p, w) \
    _mm256_maskload_epi32((const int *) (p), _mm256_cmpgt_epi32( \
        _mm256_set1_epi32(w), _mm256_set_epi32(7, 6, 5, 4, 3, 2, 1, 0)))
#endif

/*
    For mul_tiles.c. vmu_op holds the 32-bit operands of the products (the
    low halves of the lanes on x86), vmu_op_load1 being one word of memory
    in all lanes, and vmu_mullo has the low 32 bits of the products right.
    vmu_narrow_hi is the operand made of the high halves of the lanes.
    vmu_csub is x - y if x >= y, else x (below 2^63 with 256-bit vectors).
    The _32 forms work on 32-bit lanes.
*/
typedef vmu_t vmu_op;
#define vmu_narrow(x)     (x)
#define vmu_narrow_hi(x)  vmu_srli(x, 32)
#define vmu_op_set1(x)    vmu_set1(x)
#define vmu_op_load1(p)   vmu_set1(*(p))
#define vmu_mullo(x, y)   vmu_mul(x, y)
#if defined(__clang__)
/* clang (18) writes vpmuludq as a 64-bit product of masked operands, and may
   move the mask of an operand out of a loop, then make three products */
FLINT_FORCE_INLINE vmu_t
vmu_mla(vmu_t s, vmu_t x, vmu_t y)
{
    vmu_t p;
    __asm__ ("vpmuludq %2, %1, %0" : "=v" (p) : "v" (x), "v" (y));
    return vmu_add(s, p);
}
#else
# define vmu_mla(s, x, y) vmu_add(s, vmu_mul(x, y))
#endif
#define vmu_op_widen(x)   (x)
#if VMU_VL == 8
# define vmu_add32(x, y)  _mm512_add_epi32(x, y)
# define vmu_sub32(x, y)  _mm512_sub_epi32(x, y)
# define vmu_min32(x, y)  _mm512_min_epu32(x, y)
# define vmu_csub(x, y)   _mm512_min_epu64(x, _mm512_sub_epi64(x, y))
#else
# define vmu_add32(x, y)  _mm256_add_epi32(x, y)
# define vmu_sub32(x, y)  _mm256_sub_epi32(x, y)
# define vmu_min32(x, y)  _mm256_min_epu32(x, y)
FLINT_FORCE_INLINE vmu_t
vmu_csub(vmu_t x, vmu_t y)
{
    const vmu_t d = _mm256_sub_epi64(x, y);
    return _mm256_castpd_si256(_mm256_blendv_pd(_mm256_castsi256_pd(d),
                _mm256_castsi256_pd(x), _mm256_castsi256_pd(d)));
}
#endif

#elif NMOD_MAT_HAVE_VECMAT_NEON

#include <arm_neon.h>

/* the part of the above that mul_tiles.c uses */
#define VMU_VL 2
typedef uint64x2_t vmu_t;
typedef uint32x2_t vmu_op;
#define vmu_zero()        vdupq_n_u64(0)
#define vmu_set1(x)       vdupq_n_u64(x)
#define vmu_loadu(p)      vld1q_u64((const uint64_t *) (p))
#define vmu_storeu(p, x)  vst1q_u64((uint64_t *) (p), x)
#define vmu_mask(w)       (w)
#define vmu_loadu_mask(p, w) \
    ((w) == 2 ? vmu_loadu(p) : vcombine_u64(vld1_u64((const uint64_t *) (p)), \
                                            vdup_n_u64(0)))
#define vmu_add(x, y)     vaddq_u64(x, y)
#define vmu_sub(x, y)     vsubq_u64(x, y)
#define vmu_and(x, y)     vandq_u64(x, y)
#define vmu_srli(x, c)    vshrq_n_u64(x, c)
#define vmu_slli(x, c)    vshlq_n_u64(x, c)
#define vmu_srlv(x, c)    vshlq_u64(x, vnegq_s64(vreinterpretq_s64_u64(c)))
#define vmu_sllv(x, c)    vshlq_u64(x, vreinterpretq_s64_u64(c))
#define vmu_narrow(x)     vmovn_u64(x)
#define vmu_narrow_hi(x)  vshrn_n_u64(x, 32)
#define vmu_op_set1(x)    vdup_n_u32((uint32_t) (x))
#define vmu_op_load1(p)   vmovn_u64(vld1q_dup_u64((const uint64_t *) (p)))
#define vmu_mul(x, y)     vmull_u32(x, y)
#define vmu_mullo(x, y)   vmul_u32(x, y)
#define vmu_mla(s, x, y)  vmlal_u32(s, x, y)
#define vmu_op_widen(x)   vmovl_u32(x)
#define _vmu_32(f, x, y)  vreinterpretq_u64_u32( \
        f(vreinterpretq_u32_u64(x), vreinterpretq_u32_u64(y)))
#define vmu_add32(x, y)   _vmu_32(vaddq_u32, x, y)
#define vmu_sub32(x, y)   _vmu_32(vsubq_u32, x, y)
#define vmu_min32(x, y)   _vmu_32(vminq_u32, x, y)
#define vmu_csub(x, y) \
    vsubq_u64(x, vandq_u64(y, vcgeq_u64(x, y)))

#endif

#endif
