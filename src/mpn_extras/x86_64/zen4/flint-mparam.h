/*
    Copyright (C) 2024 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* parameters found for AMD Ryzen 7 PRO 7840U */

#ifndef FLINT_MPARAM_H
#define FLINT_MPARAM_H

/* TODO these were taken directly from zen3 flint-mparam.h  ----> */
#define FLINT_FFT_SMALL_MUL_THRESHOLD            240
#define FLINT_FFT_SMALL_SQR_THRESHOLD            400

#define FLINT_FFT_MUL_THRESHOLD                32000
#define FLINT_FFT_SQR_THRESHOLD                32000
/* <---- these were taken directly from zen3 flint-mparam.h  */

#define FFT_TAB \
   { { 4, 4 }, { 4, 3 }, { 3, 2 }, { 2, 2 }, { 2, 0 } }

#define MULMOD_TAB \
   { 4, 4, 4, 4, 4, 3, 3, 3, 3, 2, 2, 3, 3, 2, 2, 2, 2, 1, 1 }

#define FFT_N_NUM 19
#define FFT_MULMOD_2EXPP1_CUTOFF 128

#define FLINT_PREINVERT_LIMB_USE_NATIVE 1

/* fft_small: round quotients with the hardware round instruction (1),
   or with the magic constant fmadd(x, y, 1.5*2^52) - 1.5*2^52 (0), which
   is faster where vroundpd is 2 uops with 8 cycle latency (Intel since
   Skylake) but slower on Zen 2-5 where it is 1 uop with 3 cycle latency */
#define FLINT_FFT_SMALL_ROUND_USE_NATIVE 1

#define FLINT_MULMOD_SHOUP_THRESHOLD 0

/* Shoup precomputation floor(a 2^FLINT_BITS / n) with the hardware division:
   it is fast here and runs in parallel with the multiplications, which makes
   it better for short calls than the division-free precomputation.
   FLINT_MULMOD_SHOUP_THRESHOLD above is the crossover for this precomputation. */
#define FLINT_MULMOD_SHOUP_PRECOMP_PREINV 0

#define FLINT_MPN_MULHIGH_FFT_SMALL_CUTOFF 300

#define FLINT_MPN_SQRHIGH_FFT_SMALL_CUTOFF 470

/* Newton division, Newton Hensel (exact) division and Newton square root
   replace the divide and conquer code from these limb counts (divisor /
   quotient limbs for the first two, divisor limbs for the next two with
   a quotient at least as long, respectively at least four times as long,
   input limbs for the square root). Not tuned on this target: Zen 3
   values from src/mpn_extras/tune/tune-div.c. */
#define FLINT_MPN_TDIV_QR_NEWTON_CUTOFF 760
#define FLINT_MPN_TDIV_QR_NEWTON_LONG_CUTOFF 487
#define FLINT_MPN_DIVEXACT_NEWTON_CUTOFF 950
#define FLINT_MPN_DIVEXACT_UNBALANCED_CUTOFF 340
#define FLINT_MPN_SQRTREM_NEWTON_CUTOFF 5155

/* division cutoffs (Zen 3 values, not tuned on this target) */
#define FLINT_MPN_DIV_DC_CUTOFF 20
#define FLINT_MPN_DIVAPPR_DC_CUTOFF 64
#define FLINT_MPN_DIVAPPROX_SHORT_CUTOFF 80
#define FLINT_MPN_TDIV_Q_DC_CUTOFF 112
#define FLINT_MPN_DIVAPPROX_NEWTON_CUTOFF 737
#define FLINT_MPN_INV_NEWTON_CUTOFF 71
#define FLINT_MPN_INV_NEWTON_LONG_CUTOFF 37
#define FLINT_MPN_INV_NEWTON_VERYLONG_CUTOFF 137
#define FLINT_MPN_DC_BDIV_QR_CUTOFF 36
#define FLINT_MPN_DC_BDIV_Q_CUTOFF 120

/* one-limb division by a chain of hardware divisions below these dividend
   lengths (unnormalized / normalized divisor) */
#define FLINT_MPN_DIVREM_1_HW_CUTOFF 28
#define FLINT_MPN_DIVREM_1_NORM_HW_CUTOFF 6

/* two-limb divisors by hardware 2/1 divisions without an inverse below this
   dividend length */
#define FLINT_MPN_DIV_2_HW_CUTOFF 21

/* 3- to 7-limb divisors by hardware 2/1 divisions without an inverse for
   quotients shorter than this */
#define FLINT_MPN_DIV_SMALL_HW_QN_CUTOFF 6

/* two-limb divisors by GMP's assembly mpn_divrem_2 (when available) from
   this dividend length (1000000: never) */
#define FLINT_MPN_DIV_2_GMP_CUTOFF 21


/*
    nmod_mat_mul: dispatch of the SIMD kernels nmod_mat_mul_u32 (moduli
    below 2^32), nmod_mat_mul_u52 (AVX512-IFMA, moduli up to 2^52) and,
    without IFMA, nmod_mat_mul_k52 / nmod_mat_mul_fp50 (moduli up to 2^52
    / below 2^50); see src/nmod_mat/mul.c and the profile p-mul_tune.c
    (measured on AMD Zen 4 (AVX512-IFMA), with an external BLAS (AOCL/BLIS)).
      SIMD_MIN_DIM         use the SIMD kernels when B has at least this
                           many columns and A this many rows (or half as
                           many if B has 4x as many columns), for any inner
                           dimension
      SIMD_STRASSEN_CUTOFF single-threaded, Strassen is put on top of the
                           SIMD kernels from this dimension on (0: never;
                           values 1 to 4 also mean never)
      BLAS_1PASS_CUTOFF    when one dgemm pass suffices (k*(n/2)^2 < 2^53),
                           nmod_mat_mul_blas is preferred to u32 from this
                           dimension on and, with an external BLAS, also to
                           the single-IFMA mode of u52 (0: never)
      BLAS_1PASS_CUTOFF_MT the same with 3 threads or more (measured with
                           4; with 2 threads: the geometric mean)
      U52_MIN_BITS         u52 is preferred to u32 from this modulus bit
                           size on (through 52 bits)
      U52_LO_MAX_BITS      u52 in its single-IFMA mode is preferred to u32
                           up to this modulus bit size (0: never)
      K52_MIN_BITS         without IFMA, from this modulus bit size on
                           (through 52 bits) the two-limb integer kernel
                           nmod_mat_mul_k52 replaces blas + CRT (0: never)
      FP50_MAX_BITS        in that range, the floating point kernel
                           nmod_mat_mul_fp50 is preferred to k52 up to
                           this modulus bit size (through 50; 0: never)
      K52_BLAS_CUTOFF      in that range and with an external BLAS,
                           nmod_mat_mul_blas and its CRT are preferred to
                           k52 / fp50 from this dimension on (0: never).
                           The crossover grows with the modulus size, since
                           blas needs more primes; the value is the one for
                           the bottom of the range.
*/
#define FLINT_NMOD_MAT_MUL_SIMD_MIN_DIM 8
#define FLINT_NMOD_MAT_MUL_BLAS_1PASS_CUTOFF 0
#define FLINT_NMOD_MAT_MUL_BLAS_1PASS_CUTOFF_MT 0
#define FLINT_NMOD_MAT_MUL_SIMD_STRASSEN_CUTOFF 320
#define FLINT_NMOD_MAT_MUL_U52_MIN_BITS 32
#define FLINT_NMOD_MAT_MUL_U52_LO_MAX_BITS 26
#define FLINT_NMOD_MAT_MUL_K52_MIN_BITS 33
#define FLINT_NMOD_MAT_MUL_FP50_MAX_BITS 50
#define FLINT_NMOD_MAT_MUL_K52_BLAS_CUTOFF 0

/*
    nmod_mat_mul: for moduli up to 2^32, fp50 is preferred to u32 for these
    inner dimensions (default: k = 1..3 on AVX2, k = 1 with AVX-512); see
    src/nmod_mat/impl.h.
    fp50 / u32 at k = 1, 2, 3: 0.61, 0.79, 0.94 on AMD Ryzen 7 PRO 7840U
*/
#define FLINT_NMOD_MAT_MUL_FP50_U32_MIN_K 1
#define FLINT_NMOD_MAT_MUL_FP50_U32_MAX_K 3

/*
    nmod_mat_mul: inner dimension from which u52 is preferred to fp50
    (33-50 bits) and, in its single-IFMA mode, to u32 (only used with
    AVX512-IFMA); see src/nmod_mat/mul.c (not measured on this target:
    default)
*/
#define FLINT_NMOD_MAT_MUL_U52_MIN_K 12

/*
    nmod_vec_dot: the split-limbs SIMD dot product (AVX2 / AVX-512, moduli
    above 2^32) is used from this length on (0: never); see src/nmod_vec.h
    (measured on AMD Ryzen 7 PRO 7840U (Zen 4))
*/
#define FLINT_NMOD_VEC_DOT_SPLIT_LIMBS_MIN_LEN 48

/*
    nmod_vec_dot: with AVX512-IFMA, the u52 SIMD dot product (moduli above
    2^32 up to 2^52) is used from this length on; see src/nmod_vec.h
    (measured on AMD Ryzen 7 PRO 7840U (Zen 4))
*/
#define FLINT_NMOD_VEC_DOT_U52_MIN_LEN 40

/*
    nmod_vec: the 512-bit kernels of _nmod_vec_reduce, _mul,
    _scalar_mul_nmod and _scalar_addmul_nmod run from this length on
    (NMOD_VEC_SIMD_MIN_LEN in src/nmod_vec.h)
*/
#define FLINT_NMOD_VEC_AVX512_MIN_LEN 8

/*
    nmod_vec_dot: split limbs are used for moduli up to 2^this; see
    src/nmod_vec.h (not measured on this target: default; with
    AVX512-IFMA, u64 takes over above)
*/
#define FLINT_NMOD_VEC_DOT_SPLIT_LIMBS_MAX_BITS 60

/*
    radix_mulmid: with fft_small, the classical algorithm is used below this
    many limb products per limb of the convolution that fft_small computes;
    see src/radix.h (measured on Zen 4)
*/
#define FLINT_RADIX_MULMID_FFT_SMALL_CUTOFF_RATIO 50

/*
    nmod_poly: with AVX512-IFMA, the classical kernel of mul, mullow and
    mulmid takes a shorter operand of up to FLINT_NMOD_POLY_IFMA_MAX_LEN(b)
    coefficients for b-bit moduli, ..._MAX_LEN_FFT_PRIME modulo the primes
    of fft_small; low products up to ..._LOW_MAX_LEN(b) coefficients (by
    pieces of at most 511 coefficients of the shorter operand beyond 511),
    ..._LOW_MAX_LEN_FFT_PRIME modulo these primes, ..._LOW_MAX_LEN_DIRECT(b)
    modulo the other primes that fft_small transforms directly; above,
    fft_small; for
    53- to 63-bit moduli, from ..._MIN_LEN_ABOVE_52 coefficients; for
    n > 2^52, the variant by CRT from ..._CRT_MIN_LEN (0: never); for
    balanced shapes (full products of len1 <= 2 len2 + 1, middle products
    of at most 3 len2 outputs), up to ..._BALANCED_MAX_LEN(b); see
    src/nmod_poly/impl.h
    (measured on Zen 4)
*/
#define FLINT_NMOD_POLY_IFMA_MAX_LEN(bits) \
    ((bits) <= 20 ? 192 : (bits) <= 26 ? 384 : (bits) <= 45 ? 192 \
     : (bits) <= 52 ? 384 : 128)
#define FLINT_NMOD_POLY_IFMA_MAX_LEN_FFT_PRIME 64
#define FLINT_NMOD_POLY_IFMA_LOW_MAX_LEN(bits) \
    ((bits) <= 20 ? 672 : (bits) <= 26 ? 928 : (bits) <= 45 ? 704 \
     : (bits) <= 49 ? 736 : (bits) <= 51 ? 832 : (bits) == 52 ? 896 : 511)
#define FLINT_NMOD_POLY_IFMA_LOW_MAX_LEN_FFT_PRIME 320
#define FLINT_NMOD_POLY_IFMA_LOW_MAX_LEN_DIRECT(bits) 416
#define FLINT_NMOD_POLY_IFMA_CRT_MIN_LEN 64
#define FLINT_NMOD_POLY_IFMA_MIN_LEN_ABOVE_52 12
#define FLINT_NMOD_POLY_IFMA_BALANCED_MAX_LEN(bits) \
    ((bits) <= 26 || (bits) > 45 ? FLINT_NMOD_POLY_IFMA_MAX_LEN(bits) : 256)

/*
    nmod_poly, Karatsuba (see src/nmod_poly/impl.h):
    - with AVX512-IFMA, full and middle products of blocks (the shorter
      operand, or the outputs of a middle product if fewer) of at least
      FLINT_NMOD_POLY_IFMA_KARA_MIN_LEN(b) coefficients go to the
      Karatsuba rather than to the IFMA kernel; so do, with one block,
      balanced full products and squares from ..._KARA_BLOCK_MIN_LEN(b)
      coefficients and middle products by 16 coefficients if that bound is
      at most 16 (17: never), and low products from blocks of
      ..._KARA_LOW_MIN_LEN(b) (0: never); middle products from
      ..._KARA_MID_MIN_LEN(b) coefficients. The Karatsuba runs IFMA's code,
      or the one-word code where ..._KARA_ONE_WORD(b) (27-29 bits on cores
      of one 512-bit IFMA unit, see impl.h), up to blocks of
      ..._KARA_ONE_PRIME_MAX_LEN where fft_small needs one prime (half of
      it for squares), ..._KARA_MUL_MAX_LEN(b) and, for squares and low
      products, ..._KARA_SQR_MAX_LEN(b) and ..._KARA_LOW_MAX_LEN(b)
      otherwise, ..._KARA_MAX_LEN_FFT_PRIME for the
      50-bit primes of fft_small;
    - FLINT_NMOD_POLY_KARA_AVX512_RULES: 1 for the rules of the doubles
      measured with AVX-512 (on Cascade Lake), where the rows and the
      classical code have 512-bit kernels, 0 for those measured with AVX2
      (on Comet Lake).
    - without AVX512-IFMA, the longest blocks of the one-word Karatsuba
      where fft_small needs one prime, from 12 bits (above, fft_small):
      FLINT_NMOD_POLY_KARA_ONE_PRIME_MAX_LEN, and where it needs two:
      FLINT_NMOD_POLY_KARA_TWO_PRIMES_MAX_LEN (half of it for squares);
      320 and 1024 by default (measured on Meteor Lake), 544 and 2048 on
      Broadwell and Skylake-family cores (measured on Comet Lake and
      Cascade Lake), 640 and 2048 on aarch64 (measured on the M4).
    (measured on Zen 4)
*/
#define FLINT_NMOD_POLY_IFMA_KARA_MIN_LEN(bits) \
    ((bits) <= 26 ? 224 : (bits) <= 29 ? 25 : 128)
#define FLINT_NMOD_POLY_IFMA_KARA_BLOCK_MIN_LEN(bits) ((bits) >= 27 ? 15 : 17)
#define FLINT_NMOD_POLY_IFMA_KARA_MID_MIN_LEN(bits) \
    ((bits) <= 26 ? 224 : (bits) <= 29 ? 25 : 64)
#define FLINT_NMOD_POLY_IFMA_KARA_LOW_MIN_LEN(bits) \
    ((bits) >= 27 && (bits) <= 29 ? 64 : 0)
#define FLINT_NMOD_POLY_IFMA_KARA_ONE_WORD(bits) ((bits) >= 27 && (bits) <= 29)
#define FLINT_NMOD_POLY_IFMA_KARA_ONE_PRIME_MAX_LEN 512
#define FLINT_NMOD_POLY_IFMA_KARA_MUL_MAX_LEN(bits) \
    ((bits) <= 26 || (bits) > 45 ? 2048 : 1024)
#define FLINT_NMOD_POLY_IFMA_KARA_SQR_MAX_LEN(bits) \
    ((bits) <= 29 || (bits) > 45 ? 1024 : 512)
#define FLINT_NMOD_POLY_IFMA_KARA_LOW_MAX_LEN(bits) \
    ((bits) >= 51 ? 1248 : (bits) >= 30 && (bits) <= 45 ? 704 \
     : FLINT_NMOD_POLY_IFMA_KARA_MUL_MAX_LEN(bits))
#define FLINT_NMOD_POLY_IFMA_KARA_MAX_LEN_FFT_PRIME 128
#if defined(__AVX512F__)
# define FLINT_NMOD_POLY_KARA_AVX512_RULES 1
#else
# define FLINT_NMOD_POLY_KARA_AVX512_RULES 0
#endif

#define FLINT_NMOD_POLY_KARA_ONE_PRIME_MAX_LEN 320
#define FLINT_NMOD_POLY_KARA_TWO_PRIMES_MAX_LEN 1024

#endif
