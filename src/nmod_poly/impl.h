/*
    Copyright (C) 2025 Albin Ahlbäck
    Copyright (C) 2026 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_POLY_IMPL_H
#define NMOD_POLY_IMPL_H

#include "nmod_types.h"
#include "ulong_extras.h"  /* n_mulhi */
#include "nmod_vec.h"
#include "flint-mparam.h"  /* FLINT_NMOD_POLY_IFMA_* */
#if FLINT_HAVE_FFT_SMALL
# include "fft_small.h"    /* _nmod_poly_should_directly_fft */
#endif

/*
    Products with a short operand by rows (_nmod_poly_mulmid_rows): one
    _nmod_vec_scalar_addmul_nmod of the longer operand per coefficient of
    the shorter one, of length len2 from 3 to _NMOD_POLY_ROWS_MAX_LEN2,
    rather than one dot product of at most len2 terms per output coefficient
    as in the classical code. _nmod_poly_mul, _nmod_poly_mullow and
    _nmod_poly_mulmid use them in place of the classical code and of KS when
    these scalar products have a vector kernel for the modulus and every row
    is long enough: the shortest row, of length row_len, reaches the length
    of the kernels and ratio * len2, since a row costs a few times more than
    a dot product on top of their common arithmetic. For powers of 2, whose
    dot products need no reduction, only up to 2^31 (2^48 with the 512-bit
    kernels) and with rows twice as long, 2 ratio len2: there the rows are
    1.1-4x faster than the classical code, which wins on shorter rows and
    from 2^32 with AVX2 (the fp50 kernel) or 2^50 with AVX-512 (measured Nov
    2026).

    _NMOD_POLY_ROWS_RATIO: the ratio for full and low products, 4 with the
    AVX2 kernels above 32 bits (doubles, peeling to an aligned address,
    scalar tails), 2 with the 512-bit kernels (the only ones above 50 bits,
    masked tails) and up to 32 bits.

    _NMOD_POLY_ROWS_MAX_LEN2: the largest len2, 12 with the NEON kernels
    (on the M4, at 31-32 bits, where the classical code does not
    accumulate in one word, the rows are 1.2-1.6x faster up to len2 =
    12-13, measured Nov 2026).

    _NMOD_POLY_NEON: 1 with the NEON kernels (aarch64), where KS compares
    better with the classical code in one word (on the M4, see mul.c,
    mullow.c and _nmod_poly_mulmid_want_one_word).
*/
#define _NMOD_POLY_ROWS_RATIO(mod) \
    ((NMOD_VEC_SIMD_SCALAR_MAX_BITS(1) > 50 || NMOD_BITS(mod) <= 32) ? 2 : 4)

#if defined(__ARM_NEON) && defined(__aarch64__)
# define _NMOD_POLY_NEON 1
# define _NMOD_POLY_ROWS_MAX_LEN2 12
#else
# define _NMOD_POLY_NEON 0
# define _NMOD_POLY_ROWS_MAX_LEN2 16
#endif

static inline int
_nmod_poly_want_rows(slong row_len, slong len2, slong ratio, nmod_t mod)
{
    return len2 >= 3 && len2 <= _NMOD_POLY_ROWS_MAX_LEN2
        && NMOD_BITS(mod) <= NMOD_VEC_SIMD_SCALAR_MAX_BITS(1)
        && row_len >= FLINT_MAX(NMOD_VEC_SIMD_MIN_LEN, ratio * len2)
        && ((mod.n & (mod.n - 1)) != 0
            || (NMOD_BITS(mod) <= (NMOD_VEC_SIMD_SCALAR_MAX_BITS(1) > 50 ? 49 : 32)
                && row_len >= 2 * ratio * len2));
}

void _nmod_poly_mulmid_rows(nn_ptr res, nn_srcptr poly1, slong len1, nn_srcptr poly2, slong len2, slong nlo, slong nhi, nmod_t mod);

/* whether sums of len2 products of coefficients fit in one word: (n - 1)^2
   len2 < 2^64, which implies n <= 2^32 for len2 >= 2 */
static inline int
_nmod_poly_one_word(slong len2, nmod_t mod)
{
    return NMOD_BITS(mod) <= FLINT_BITS / 2
        && n_mulhi((mod.n - 1) * (mod.n - 1), len2) == 0;
}

/*
    Without NEON, the classical code accumulating in one word beats KS (or
    KS2, KS4) for a shorter operand of len2 < c(b) coefficients, b the
    number of bits of n, when the longer one has at least 2 len2 (full
    products, _nmod_poly_mul) or is cut to n >= 2 len2 (low products): c(b)
    = max(12, 2b) below 22 bits, 4b - 24 from 22 bits (fft_small takes
    over at cutoff_len 80-100 up to 21 bits, about 300 above). Measured
    crossovers on a Cascade Lake, gcc / clang, len1 >= 4 len2 (Nov 2026):
    12 / 9 at 4 bits, 16 / 12 at 8 bits, 18-32 / 18-20 at 12 bits, up to
    fft_small at 18-20 bits with gcc, 72-112 / 36-96 at 22-28 bits; Ice
    Lake and Zen 4 (without their IFMA kernel) and low products n x n/4 at
    least as far.
*/
static inline slong
_nmod_poly_one_word_cutoff(slong bits)
{
    return (bits < 22) ? FLINT_MAX(12, 2 * bits) : 4 * bits - 24;
}

/*
    Middle products by rows accumulating in one word
    (_nmod_poly_mulmid_rows_one_word): _nmod_poly_mulmid uses them for m
    output coefficients and len2 = 3 to 16 below 6 bits, 32 below 10 bits
    and 64 above, when m >= max(8, len2), in place of the rows (from len2 =
    6; below, only where the rows do not apply), of the classical code (one
    dot product per output, which has no one-word path), of KS and of
    fft_small; not for full products, which go to _nmod_poly_mul, nor for
    squares, where the classical code computes half of the products. With
    NEON, for m >= 16 and len2 up to 10 below 14 bits, 64 above, and before
    the rows. Measured (Nov 2026): within 3% of the best of the other
    algorithms from 8 outputs for len2 = 5 to 14 with gcc, 10 to 16 with
    clang, from about len2 outputs above (Cascade Lake, Ice Lake, Zen 4);
    on the M4 from 16 outputs, and KS faster for len2 >= 12 below 14 bits.
*/
static inline int
_nmod_poly_mulmid_want_one_word(slong len2, slong m, nmod_t mod)
{
    slong bits = NMOD_BITS(mod);

    if (_NMOD_POLY_NEON)
        return m >= 16 && len2 >= 3 && len2 <= (bits < 14 ? 10 : 64)
            && _nmod_poly_one_word(len2, mod);

    return m >= FLINT_MAX(8, len2) && len2 >= 3
        && len2 <= (bits < 6 ? 16 : bits < 10 ? 32 : 64)
        && _nmod_poly_one_word(len2, mod);
}

void _nmod_poly_mulmid_rows_one_word(nn_ptr res, nn_srcptr poly1, slong len1, nn_srcptr poly2, slong len2, slong nlo, slong nhi, nmod_t mod);

/* the shortest row of _nmod_poly_mulmid_rows: the row length is a concave
   function of the index of the coefficient of poly2, so it is that of the
   first or the last coefficient used */
static inline slong
_nmod_poly_mulmid_rows_min_len(slong len1, slong len2, slong nlo, slong nhi)
{
    slong j0 = FLINT_MAX(0, nlo - len1 + 1);
    slong j1 = FLINT_MIN(len2, nhi) - 1;

    return FLINT_MIN(FLINT_MIN(j0 + len1, nhi) - FLINT_MAX(j0, nlo),
                     FLINT_MIN(j1 + len1, nhi) - FLINT_MAX(j1, nlo));
}

/*
    Classical products with AVX512-IFMA (_nmod_poly_mulmid_ifma, any window
    of the product, any n): for a shorter operand of
    _NMOD_POLY_IFMA_MIN_LEN(bits) to 511 coefficients (beyond, by pieces of
    at most 511), used in place of the rows, of the classical code, of KS
    and of fft_small. The
    function exists in every build (it runs the classical code without
    IFMA), the dispatchers only call it when NMOD_POLY_HAVE_IFMA.
    _nmod_poly_mulmid_ifma_crt is the same, but takes the variant by CRT
    for n > 2^52 whatever the lengths (for the tests), and
    _nmod_poly_mulmid_ifma_ptr takes mod by pointer (for the dispatchers,
    see below).

    _NMOD_POLY_IFMA_MIN_LEN: below 8 coefficients the rows are faster
    (rows / kernel 0.82-0.86 at 7 on Ice Lake, 31 to 50 bits), except for
    52-bit moduli, where the rows run the slower scalar products of 51 to
    63 bits: the kernel from 4 (1.05-1.22x faster at 4, 1.5-1.9x at 6 and
    7; Zen 4 and Ice Lake, Nov 2026), on the long by short shapes of the
    rows only; _nmod_poly_ifma_min_len adjusts it by kind and shape. Above
    52 bits the kernel has larger
    fixed costs (the shorter operand split or reduced, the two-limb REDC):
    it starts from FLINT_NMOD_POLY_IFMA_MIN_LEN_ABOVE_52 coefficients for
    53- to 63-bit moduli (Ice Lake 8, at least 0.99x the dispatchers
    without it; Zen 4 12: 0.93-0.95x at 10, 0.99-1.00x at 12), from 4 for
    64-bit moduli, which have no rows (1.5x or more at 4 on both), and is
    used for odd n and powers of 2 (for even n, the scalar reduction of
    each output, NMOD_RED3, makes it 0.1-0.75x the dispatchers without it
    up to 16 coefficients), from 16 output coefficients (nout) and for the
    shorter shapes of _nmod_poly_ifma_above_52_in_range.

    The largest len2 (above, fft_small) comes from flint-mparam.h:
    FLINT_NMOD_POLY_IFMA_MAX_LEN(bits) for full and middle products, the
    crossover with the dispatchers without the kernel on products of
    lengths L and L, 4L and L, 16L and L (the unbalanced ones cross first).
    It follows the number of 50-bit primes fft_small needs: one up to 20
    bits, two up to 45 bits (the kernel takes one IFMA per product up to 26
    bits, two above), three above (seven IFMA above 52 bits, or the CRT);
    Zen 4 crosses about twice as early as Ice Lake from 21 bits on. Modulo
    the 50-bit primes of fft_small, which need no CRT,
    FLINT_NMOD_POLY_IFMA_MAX_LEN_FFT_PRIME. Low products cross later: up to
    FLINT_NMOD_POLY_IFMA_LOW_MAX_LEN(bits) coefficients, 511 by default
    (672-1536 on Zen 4 and Ice Lake, where the kernel still beats the
    Karatsuba beyond 511, for balanced low products, less far for
    unbalanced ones (_nmod_poly_ifma_low_in_range), and 511 below 5 bits,
    where KS is fast; at the primes of fft_small,
    FLINT_NMOD_POLY_IFMA_LOW_MAX_LEN_FFT_PRIME, 320 on Zen 4 and 704 on Ice
    Lake; at the other primes that fft_small transforms directly,
    FLINT_NMOD_POLY_IFMA_LOW_MAX_LEN_DIRECT, 416 on Zen 4 and at most 832
    on Ice Lake, where fft_small is faster beyond). Above 52 bits, the CRT
    variant from FLINT_NMOD_POLY_IFMA_CRT_MIN_LEN (0: never): on Zen 4,
    where vpmullq is fast, it is 1.25-1.5x faster than seven IFMA from 64
    coefficients; on Ice Lake, 1.3-2x slower. The bound above 52 bits is
    256 on Ice Lake (448 for balanced products) and 128 on Zen 4 (with the
    CRT; 192 for balanced products).

    For balanced shapes (full products of len1 <= 2 len2 + 1, middle
    products of at most 3 len2 outputs), the bound is
    FLINT_NMOD_POLY_IFMA_BALANCED_MAX_LEN(bits), at least the one above (on
    Zen 4, 256 instead of 192 at 27-45 bits), but beyond
    FLINT_NMOD_POLY_IFMA_MAX_LEN(bits) not modulo the primes that fft_small
    transforms directly (_nmod_poly_fft_small_direct).

    With the Karatsuba (see below), from flint-mparam.h: full products of
    blocks (the shorter operand) of at least
    FLINT_NMOD_POLY_IFMA_KARA_MIN_LEN(bits) coefficients, and middle
    products of blocks (the shorter operand, or the outputs if fewer) of
    at least FLINT_NMOD_POLY_IFMA_KARA_MID_MIN_LEN(bits), go to the
    Karatsuba, which is faster there, if they fill their blocks
    (_nmod_poly_karatsuba_ifma_from_bits). Low products only
    from blocks of FLINT_NMOD_POLY_IFMA_KARA_LOW_MIN_LEN, unbalanced, or
    balanced from 4 times that: the kernel computes only the terms of the
    outputs. At 27-30 bits, where the kernel takes two IFMA per product,
    one block of FLINT_NMOD_POLY_IFMA_KARA_BLOCK_MIN_LEN to 16 coefficients
    too, for balanced full products and squares, and middle products by 16
    coefficients of fewer than 128 outputs (if that bound is at most 16).
*/
#if FLINT_BITS == 64 && defined(__AVX512F__) && defined(__AVX512DQ__) \
        && defined(__AVX512IFMA__) \
        && !defined(FLINT_MACHINE_VECTORS_FORCE_GENERIC) \
        && !defined(FLINT_MACHINE_VECTORS_STRICT_C)
# define NMOD_POLY_HAVE_IFMA 1
#else
# define NMOD_POLY_HAVE_IFMA 0
#endif

/*
    The parameters from flint-mparam.h (b: the bit size of n). Every file
    defines all of them (checked below), those of AVX512-IFMA too, and
    says where its values were measured ("default": the values of
    src/mpn_extras/generic).

    The IFMA kernel:
    - FLINT_NMOD_POLY_IFMA_MAX_LEN(b): the longest shorter operand of full
      and middle products (above, the Karatsuba or fft_small);
      ..._BALANCED_MAX_LEN(b) for balanced shapes (full products of
      len1 <= 2 len2 + 1, middle products of at most 3 len2 outputs),
      ..._MID_MAX_LEN(b) and ..._SQR_MAX_LEN(b) for balanced middle
      products and squares; ..._MAX_LEN_FFT_PRIME modulo the 50-bit primes
      of fft_small;
    - ..._LOW_MAX_LEN(b) for low products (at least 511, by pieces of at
      most 511 coefficients beyond), ..._LOW_MAX_LEN_FFT_PRIME modulo the
      primes of fft_small, ..._LOW_MAX_LEN_DIRECT(b) (at least 256) modulo
      the other primes that fft_small transforms directly;
    - ..._PAD_MAX_LEN(b): balanced shapes of 257-352 coefficients that
      IFMA's Karatsuba would pad badly stay with the kernel up to this
      length (0: none);
    - ..._LOWSQR_MIN_LEN: the shortest low squares below 21 bits;
    - ..._MIN_LEN_ABOVE_52: the shortest operand for 53- to 63-bit moduli,
      ..._MIN_LEN_ABOVE_52_UNB on long by short shapes (nout >= 4 len2);
      ..._CRT_MIN_LEN: from there, the variant by CRT for n > 2^52 (0:
      never).
    The Karatsuba with IFMA (_nmod_poly_karatsuba_ifma_from_bits below,
    _want_ifma in mulmid_karatsuba.c):
    - FLINT_NMOD_POLY_IFMA_KARA_MIN_LEN(b), ..._MID_MIN_LEN(b) (at least
      25): the shortest blocks it takes from the kernel for full and middle
      products; ..._LOW_MIN_LEN(b) for low products (0: never, else at
      least 64); ..._BLOCK_MIN_LEN(b): one block from that length to 16
      coefficients, up to 30 bits (17: never);
    - ..._ONE_WORD(b): the one-word code instead of IFMA's at these bit
      sizes (_nmod_poly_ifma_kara_one_word);
    - the longest blocks: ..._ONE_PRIME_MAX_LEN where fft_small needs one
      prime (half of it for squares), else ..._MUL_MAX_LEN(b), and
      ..._SQR_MAX_LEN(b), ..._LOW_MAX_LEN(b) for squares and low products;
      ..._MAX_LEN_FFT_PRIME for the primes of fft_small.
    The Karatsuba without IFMA:
    - FLINT_NMOD_POLY_KARA_AVX512_RULES: 1 for the rules of the doubles
      measured with AVX-512 (on Cascade Lake), where the rows and the
      classical code have 512-bit kernels, 0 for those measured with AVX2
      (on Comet Lake);
    - FLINT_NMOD_POLY_KARA_ONE_PRIME_MAX_LEN, ..._TWO_PRIMES_MAX_LEN: the
      longest blocks of the one-word Karatsuba from 12 bits where fft_small
      needs one or two primes (less for squares,
      _nmod_poly_want_karatsuba_one_word): 320 and 1024 by default
      (measured on Meteor Lake), 544 and 2048 on Broadwell and
      Skylake-family cores (Comet Lake, Cascade Lake), 1024 and 2048 on
      aarch64 (the M4; there one prime from 8 bits,
      _nmod_poly_karatsuba_one_prime_max).
    Every Karatsuba:
    - FLINT_NMOD_POLY_KARA_PEEL_MAX(bits, blk, b), ..._PEEL_SQR_MAX(bits,
      blk, b) for squares: the most trailing coefficients r >= 2 that the
      Karatsuba computes by scalar addmuls rather than pad a block more, on
      operands of blk b + r coefficients, b a power of 2 (blk: 32 with
      IFMA, else 16; _kara_peel in mulmid_karatsuba.c); 0: none.
    fft_small:
    - FLINT_NMOD_POLY_FFT_SMALL_MUL_MIN_LEN(bits), ..._SQR_MIN_LEN(bits),
      ..._MULLOW_MIN_LEN(bits), ..._MULMID_MIN_LEN(bits),
      ..._MULMID_UNB_MIN_LEN(bits) (middle products whose longer side is
      at least 3 times the shorter one): where not 0, the lengths from
      which fft_small takes these products from the classical code and KS,
      in place of the generic tables.
    - FLINT_NMOD_POLY_FFT_SMALL_STEP_LEN(bits, k, p): fft_small's transform
      doubles past p = 128, 256 and 512; balanced products (k = 0),
      squares (k = 1), middle products (k = 2) and, at 31-50 bits without
      IFMA, low squares (k = 3) of p + 1 to p + w coefficients, w the value
      of this macro, go to the other algorithms
      (_nmod_poly_fft_small_step, _nmod_poly_lowsqr_classical).
    The other algorithms:
    - FLINT_NMOD_POLY_MUL_CLASSICAL_MAX_LEN(bits, sqr): where not 0, the
      longest full products (squares for sqr), by min(len1, 2 len2), that
      _nmod_poly_mul_other gives the classical code, in place of its rule
      3 min(len1, 2 len2) < 2 max(bits, 10).
    - FLINT_NMOD_POLY_LOWSQR_CLASSICAL_MAX_LEN(bits),
      ..._LOWSQR_FFT_SMALL_MIN_LEN(bits): low squares at 31-50 bits without
      IFMA go to the classical code up to the first, to fft_small from the
      second.
*/
#if !defined(FLINT_NMOD_POLY_IFMA_MAX_LEN) \
    || !defined(FLINT_NMOD_POLY_IFMA_MAX_LEN_FFT_PRIME) \
    || !defined(FLINT_NMOD_POLY_IFMA_LOW_MAX_LEN_FFT_PRIME) \
    || !defined(FLINT_NMOD_POLY_IFMA_LOW_MAX_LEN) \
    || !defined(FLINT_NMOD_POLY_IFMA_LOW_MAX_LEN_DIRECT) \
    || !defined(FLINT_NMOD_POLY_IFMA_CRT_MIN_LEN) \
    || !defined(FLINT_NMOD_POLY_IFMA_MIN_LEN_ABOVE_52) \
    || !defined(FLINT_NMOD_POLY_IFMA_MIN_LEN_ABOVE_52_UNB) \
    || !defined(FLINT_NMOD_POLY_IFMA_BALANCED_MAX_LEN) \
    || !defined(FLINT_NMOD_POLY_IFMA_MID_MAX_LEN) \
    || !defined(FLINT_NMOD_POLY_IFMA_SQR_MAX_LEN) \
    || !defined(FLINT_NMOD_POLY_IFMA_PAD_MAX_LEN) \
    || !defined(FLINT_NMOD_POLY_IFMA_LOWSQR_MIN_LEN) \
    || !defined(FLINT_NMOD_POLY_IFMA_KARA_MIN_LEN) \
    || !defined(FLINT_NMOD_POLY_IFMA_KARA_BLOCK_MIN_LEN) \
    || !defined(FLINT_NMOD_POLY_IFMA_KARA_LOW_MIN_LEN) \
    || !defined(FLINT_NMOD_POLY_IFMA_KARA_MID_MIN_LEN) \
    || !defined(FLINT_NMOD_POLY_IFMA_KARA_ONE_WORD) \
    || !defined(FLINT_NMOD_POLY_IFMA_KARA_ONE_PRIME_MAX_LEN) \
    || !defined(FLINT_NMOD_POLY_IFMA_KARA_MUL_MAX_LEN) \
    || !defined(FLINT_NMOD_POLY_IFMA_KARA_SQR_MAX_LEN) \
    || !defined(FLINT_NMOD_POLY_IFMA_KARA_LOW_MAX_LEN) \
    || !defined(FLINT_NMOD_POLY_IFMA_KARA_MAX_LEN_FFT_PRIME) \
    || !defined(FLINT_NMOD_POLY_KARA_AVX512_RULES) \
    || !defined(FLINT_NMOD_POLY_KARA_ONE_PRIME_MAX_LEN) \
    || !defined(FLINT_NMOD_POLY_KARA_TWO_PRIMES_MAX_LEN) \
    || !defined(FLINT_NMOD_POLY_KARA_PEEL_MAX) \
    || !defined(FLINT_NMOD_POLY_KARA_PEEL_SQR_MAX) \
    || !defined(FLINT_NMOD_POLY_FFT_SMALL_MUL_MIN_LEN) \
    || !defined(FLINT_NMOD_POLY_FFT_SMALL_SQR_MIN_LEN) \
    || !defined(FLINT_NMOD_POLY_FFT_SMALL_MULLOW_MIN_LEN) \
    || !defined(FLINT_NMOD_POLY_FFT_SMALL_MULMID_MIN_LEN) \
    || !defined(FLINT_NMOD_POLY_FFT_SMALL_MULMID_UNB_MIN_LEN) \
    || !defined(FLINT_NMOD_POLY_FFT_SMALL_STEP_LEN) \
    || !defined(FLINT_NMOD_POLY_MUL_CLASSICAL_MAX_LEN) \
    || !defined(FLINT_NMOD_POLY_LOWSQR_CLASSICAL_MAX_LEN) \
    || !defined(FLINT_NMOD_POLY_LOWSQR_FFT_SMALL_MIN_LEN)
# error "flint-mparam.h must define all the FLINT_NMOD_POLY_ parameters checked here"
#endif

#define _NMOD_POLY_IFMA_MIN_LEN(bits) \
    ((bits) < 52 ? 8 : (bits) == 52 || (bits) == 64 ? 4 \
     : FLINT_NMOD_POLY_IFMA_MIN_LEN_ABOVE_52)

/* whether n is one of the primes of the default fft_small context */
int _nmod_poly_is_fft_small_prime(ulong n);

/*
    Whether fft_small computes the product of operands of lengths
    len1 >= len2 modulo the prime n itself, with one transform and no CRT
    (fft_small's own test, with its cache of the last prime and the last
    composite; the depth is that of a full product).
*/
static inline int
_nmod_poly_fft_small_direct(slong len1, slong len2, ulong n)
{
#if FLINT_HAVE_FFT_SMALL
    return _nmod_poly_should_directly_fft(len1,
                                    FLINT_BIT_COUNT(len1 + len2 - 2), n);
#else
    (void) len1;
    (void) len2;
    (void) n;
    return 0;
#endif
}

/* the rule of FLINT_NMOD_POLY_FFT_SMALL_STEP_LEN for a balanced shape of
   shorter side s (k: 0 full product, 1 square, 2 middle product) */
static inline int
_nmod_poly_fft_small_step(slong len1, slong len2, slong s, int k,
                          slong bits, ulong n)
{
    slong p = (s > 512) ? 512 : (s > 256) ? 256 : 128;

    (void) k;   /* unused where flint-mparam.h sets no window */

    return s > 128 && s <= p + FLINT_NMOD_POLY_FFT_SMALL_STEP_LEN(bits, k, p)
        && (bits > 50 || (!_nmod_poly_is_fft_small_prime(n)
                          && !_nmod_poly_fft_small_direct(len1, len2, n)));
}

/*
    Above 52 bits, the shapes where the kernel takes odd n and powers of 2:
    from 16 output coefficients; middle products from 8 outputs of a
    shorter operand of at least 12; low products from 14; from 62 bits,
    every kind from 11 (low products from 12). They depend on the lengths
    and the bit size only: the dispatchers send the other shapes to the
    other algorithms at once.
*/
/*
    The kinds of products: full products, squares, low products (nlo = 0)
    and middle products. The rules below describe a product of operands of
    lengths len1 >= len2 (after the trimming of a middle product) with m
    output coefficients by its block length s (len2, or min(len2, m) for a
    middle product) and the other dimension l (len1, m for a low product,
    max(len2, m) for a middle product); the shape is unbalanced if l >= 2s.
*/
#define _NMOD_POLY_KIND_MUL 0
#define _NMOD_POLY_KIND_SQR 1
#define _NMOD_POLY_KIND_LOW 2
#define _NMOD_POLY_KIND_MID 3

static inline int
_nmod_poly_ifma_above_52_in_range(slong len2, slong nout, slong bits,
                                  int low, int mid)
{
    return nout >= 16 || (mid && nout >= 8 && len2 >= 12)
        || (low && nout >= 14) || (bits >= 62 && nout >= (low ? 12 : 11));
}

/* nout: the number of output coefficients; low: whether the product is a
   low product (mullow). _nmod_poly_ifma_in_range: the conditions on the
   lengths, which depend on the bit size of n only (see the dispatchers).
   Middle products of few outputs (len2 >= 4 nout) go up to 511: the
   kernel costs nout len2 products there, and for 48-96 outputs by
   4 nout + r it was 1.25-5.4x faster than the Karatsuba or fft_small on
   Zen 4 and Ice Lake (Nov 2026). Low products go up to
   FLINT_NMOD_POLY_IFMA_LOW_MAX_LEN(bits), beyond 511 by pieces of the
   shorter operand (see mulmid_ifma.c), and less far for more outputs: the
   pieces cost len2 (2 nout - len2) / 2 products, 2 nout / len2 - 1 times
   a balanced low product of len2, while what takes over (fft_small, or
   IFMA's Karatsuba) costs about (nout + len2) / (2 len2) times as much, so
   the kernel goes by pieces while len2 (4 nout - 2 len2) / (nout + len2)
   is within the bound. With the bound alone, low products of 512-768 by
   1.5 to 4 times more outputs were 1.1-3.2x slower than with fft_small or
   IFMA's Karatsuba on Zen 4 and Ice Lake (Dec 2026). */
static inline int
_nmod_poly_ifma_low_in_range(slong len2, slong nout, slong bits)
{
#if NMOD_POLY_HAVE_IFMA
    slong hi;

    /* FLINT_NMOD_POLY_IFMA_LOW_MAX_LEN(bits) >= 511 (the tests check it):
       short low products skip the bound */
    if (len2 <= 511)
        return 1;

    /* most flint-mparam.h define the bound as a constant */
    (void) bits;
    hi = FLINT_NMOD_POLY_IFMA_LOW_MAX_LEN(bits);

    return len2 <= hi && nout <= 8 * len2
        && len2 * (4 * nout - 2 * len2) <= hi * (nout + len2);
#else
    (void) len2;
    (void) nout;
    (void) bits;
    return 0;
#endif
}

/* the shortest operand of the kernel for nout output coefficients (kind:
   _NMOD_POLY_KIND_MUL, ...). On long by short shapes (nout >= 4 len2),
   _NMOD_POLY_IFMA_MIN_LEN(bits), but 2 at 64 bits and
   FLINT_NMOD_POLY_IFMA_MIN_LEN_ABOVE_52_UNB at 53-63 bits. With fewer
   outputs the kernel replaces the classical code, which is faster on the
   shortest operands, so the bound depends on the kind at 52 bits (where
   the rows run the slower scalar products of 51 to 63 bits) and below 21
   bits (where the kernel needs one IFMA per product). */
static inline slong
_nmod_poly_ifma_min_len(slong len2, slong nout, slong bits, int kind)
{
    if (nout >= 4 * len2)
        return (bits == 64) ? 2 : (bits > 52)
            ? FLINT_NMOD_POLY_IFMA_MIN_LEN_ABOVE_52_UNB
            : _NMOD_POLY_IFMA_MIN_LEN(bits);

    if (bits == 52)
        return (nout > len2) ? ((kind == _NMOD_POLY_KIND_SQR) ? 6 : 7)
             : (kind == _NMOD_POLY_KIND_LOW) ? 11
             : (kind == _NMOD_POLY_KIND_MID) ? 8 : 7;

    if (bits <= 20)
        return (kind == _NMOD_POLY_KIND_MUL) ? 4
             : (kind == _NMOD_POLY_KIND_MID) ? 7 : 6;

    return _NMOD_POLY_IFMA_MIN_LEN(bits);
}

/* the shortest operand that _nmod_poly_ifma_min_len allows for some kind
   and shape (for the gates before the dispatchers) */
#define _NMOD_POLY_IFMA_MIN_LEN_ANY(bits) \
    ((bits) <= 20 ? 4 : (bits) == 64 ? 2 : (bits) > 52 \
     ? FLINT_MIN(FLINT_NMOD_POLY_IFMA_MIN_LEN_ABOVE_52, \
                 FLINT_NMOD_POLY_IFMA_MIN_LEN_ABOVE_52_UNB) \
     : _NMOD_POLY_IFMA_MIN_LEN(bits))

static inline int
_nmod_poly_ifma_in_range(slong len2, slong nout, slong bits, int kind)
{
#if NMOD_POLY_HAVE_IFMA
    if (kind == _NMOD_POLY_KIND_LOW)
        return len2 >= _nmod_poly_ifma_min_len(len2, nout, bits, kind)
            && _nmod_poly_ifma_low_in_range(len2, nout, bits);

    if (len2 < _nmod_poly_ifma_min_len(len2, nout, bits, kind))
        return 0;

    if (len2 <= ((4 * nout <= len2) ? 511
                 : (kind == _NMOD_POLY_KIND_SQR)
                 ? FLINT_NMOD_POLY_IFMA_SQR_MAX_LEN(bits)
                 : (nout <= 3 * len2)
                 ? ((kind == _NMOD_POLY_KIND_MID)
                    ? FLINT_NMOD_POLY_IFMA_MID_MAX_LEN(bits)
                    : FLINT_NMOD_POLY_IFMA_BALANCED_MAX_LEN(bits))
                 : FLINT_NMOD_POLY_IFMA_MAX_LEN(bits)))
        return 1;

    /* beyond, up to FLINT_NMOD_POLY_IFMA_PAD_MAX_LEN(bits), balanced shapes
       that IFMA's Karatsuba would pad to blocks of 32 filled below 92% */
    return nout <= 3 * len2 && 4 * nout > len2
        && len2 <= FLINT_NMOD_POLY_IFMA_PAD_MAX_LEN(bits)
        && len2 > 256 && len2 <= 352 && 25 * len2 < 23 * 32 * ((len2 + 31) / 32);
#else
    (void) len2;
    (void) nout;
    (void) bits;
    (void) kind;
    return 0;
#endif
}

static inline int
_nmod_poly_want_ifma(slong len1, slong len2, slong nout, nmod_t mod, int kind)
{
#if NMOD_POLY_HAVE_IFMA
    slong bits = NMOD_BITS(mod);
    int low = (kind == _NMOD_POLY_KIND_LOW);

    if (!_nmod_poly_ifma_in_range(len2, nout, bits, kind))
        return 0;

    /* the longer balanced shapes (but middle products of fewer outputs
       than len2): not where fft_small transforms n directly */
    if (!low && nout >= len2 && len2 > FLINT_NMOD_POLY_IFMA_MAX_LEN(bits)
            && _nmod_poly_fft_small_direct(len1, len2, mod.n))
        return 0;

    /* the longer low products: not where fft_small transforms n directly,
       on the cores where it is then faster */
    if (low && len2 > FLINT_NMOD_POLY_IFMA_LOW_MAX_LEN_DIRECT(bits)
            && _nmod_poly_fft_small_direct(len1, len2, mod.n))
        return 0;

    /* bits > 52 rather than n > 2^52, as in _nmod_poly_dispatch: for
       n = 2^52 the kernel takes its 52-bit path anyway */
    if (bits > 52)
        return _nmod_poly_ifma_above_52_in_range(len2, nout, bits, low,
                                        !low && nout < len1 + len2 - 1)
            && ((mod.n & 1) || (mod.n & (mod.n - 1)) == 0);

    return len2 <= (low ? FLINT_NMOD_POLY_IFMA_LOW_MAX_LEN_FFT_PRIME
                        : FLINT_NMOD_POLY_IFMA_MAX_LEN_FFT_PRIME)
        || bits != 50 || !_nmod_poly_is_fft_small_prime(mod.n);
#else
    /* no kernel (and 2^52 does not fit in a 32-bit word) */
    (void) len1;
    (void) len2;
    (void) nout;
    (void) mod;
    (void) kind;
    return 0;
#endif
}

void _nmod_poly_mulmid_ifma(nn_ptr res, nn_srcptr poly1, slong len1, nn_srcptr poly2, slong len2, slong nlo, slong nhi, nmod_t mod);
void _nmod_poly_mulmid_ifma_crt(nn_ptr res, nn_srcptr poly1, slong len1, nn_srcptr poly2, slong len2, slong nlo, slong nhi, nmod_t mod);
void _nmod_poly_mulmid_ifma_ptr(nn_ptr res, nn_srcptr poly1, slong len1, nn_srcptr poly2, slong len2, slong nlo, slong nhi, const nmod_t * mod);

/*
    Karatsuba with AVX2 or NEON (_nmod_poly_mulmid_karatsuba, any window of
    the product, see mulmid_karatsuba.c). It runs one of several engines,
    by n and the lengths, as described at _kara_engine there: one word
    where its sums fit, one word with reduced upper levels, IFMA's code
    with AVX512-IFMA, or doubles. The function exists in every build:
    without AVX2 or NEON, or where no engine holds, it runs the classical
    code. _nmod_poly_mulmid_karatsuba_fp50,
    _nmod_poly_mulmid_karatsuba_reduced and _nmod_poly_mulmid_karatsuba_ifma
    force the doubles, the reduced levels and IFMA's code where they hold
    (for the tests).
*/
#if FLINT_BITS == 64 && (defined(__AVX2__) \
        || (defined(__aarch64__) && defined(__ARM_NEON))) \
        && !defined(FLINT_MACHINE_VECTORS_FORCE_GENERIC) \
        && !defined(FLINT_MACHINE_VECTORS_STRICT_C)
# define NMOD_POLY_HAVE_KARATSUBA 1
#else
# define NMOD_POLY_HAVE_KARATSUBA 0
#endif

/* MSVC does not define __FMA__ but /arch:AVX2 has FMA (as in
   machine_vectors.h); not on aarch64, where the doubles bring almost no
   gain over the other algorithms (M4, Nov 2026) */
#if NMOD_POLY_HAVE_KARATSUBA && !defined(__aarch64__) \
        && (defined(__FMA__) || defined(_MSC_VER))
# define NMOD_POLY_HAVE_KARATSUBA_FP50 1
#else
# define NMOD_POLY_HAVE_KARATSUBA_FP50 0
#endif

/* on 16-bit limbs beyond 2^30: with NEON; on x86-64, the doubles or IFMA
   do better there */
#if NMOD_POLY_HAVE_KARATSUBA && defined(__aarch64__)
# define NMOD_POLY_HAVE_KARATSUBA_LIMBS 1
#else
# define NMOD_POLY_HAVE_KARATSUBA_LIMBS 0
#endif

void _nmod_poly_mulmid_karatsuba(nn_ptr res, nn_srcptr poly1, slong len1, nn_srcptr poly2, slong len2, slong nlo, slong nhi, nmod_t mod);
void _nmod_poly_mulmid_karatsuba_fp50(nn_ptr res, nn_srcptr poly1, slong len1, nn_srcptr poly2, slong len2, slong nlo, slong nhi, nmod_t mod);
void _nmod_poly_mulmid_karatsuba_reduced(nn_ptr res, nn_srcptr poly1, slong len1, nn_srcptr poly2, slong len2, slong nlo, slong nhi, nmod_t mod);
void _nmod_poly_mulmid_karatsuba_ifma(nn_ptr res, nn_srcptr poly1, slong len1, nn_srcptr poly2, slong len2, slong nlo, slong nhi, nmod_t mod);

/*
    Whether the one-word arithmetic is exact for blocks of len coefficients
    (padded to a multiple of 16) and output coefficients of at most terms
    products. After d halvings of the blocks down to 16 coefficients, the
    operands are sums of up to 2^d coefficients, which must stay below 2^32
    (2^31 in absolute value for the signed middle products); the output
    coefficients, at most terms (n - 1)^2, must stay below 2^64. This gives
    n up to 2^26 for 1024 coefficients, 2^28 for 256 and 2^30 for 16 (up to
    one bit less for middle products, beyond 64 coefficients).
*/
static inline int
_nmod_poly_karatsuba_one_word(ulong n, slong len, slong terms, int mid)
{
    /* the number of halvings of the (len + 15) / 16 blocks */
    slong d = FLINT_BIT_COUNT((len + 15) / 16 - 1);

    return n <= ((UWORD(1) << (mid ? 31 : 32)) >> d)
        && n_mulhi((n - 1) * (n - 1), (ulong) terms) == 0;
}

/* the kind of the product of coefficients nlo to nhi (squares: the same
   operand twice, as in _nmod_poly_mul) */
FLINT_FORCE_INLINE int
_nmod_poly_product_kind(nn_srcptr poly1, slong len1, nn_srcptr poly2,
                        slong len2, slong nlo, slong nhi)
{
    return (nlo > 0) ? _NMOD_POLY_KIND_MID
        : (nhi < len1 + len2 - 1) ? _NMOD_POLY_KIND_LOW
        : (poly1 == poly2 && len1 == len2) ? _NMOD_POLY_KIND_SQR
        : _NMOD_POLY_KIND_MUL;
}

/* the window [nlo, nhi) of a product: drop the coefficients of the
   operands that no output coefficient uses, and put the longer operand
   first (for _nmod_poly_mulmid and the Karatsuba) */
FLINT_FORCE_INLINE void
_nmod_poly_mulmid_trim(nn_srcptr * poly1, slong * len1, nn_srcptr * poly2,
                       slong * len2, slong * nlo, slong * nhi)
{
    slong t;

    *len1 = FLINT_MIN(*len1, *nhi);
    *len2 = FLINT_MIN(*len2, *nhi);

    t = *nlo - (*len2 - 1);
    if (t > 0)
    {
        *poly1 += t;
        *len1 -= t;
        *nlo -= t;
        *nhi -= t;
    }

    t = *nlo - (*len1 - 1);
    if (t > 0)
    {
        *poly2 += t;
        *len2 -= t;
        *nlo -= t;
        *nhi -= t;
    }

    if (*len1 < *len2)
    {
        FLINT_SWAP(nn_srcptr, *poly1, *poly2);
        FLINT_SWAP(slong, *len1, *len2);
    }
}

/* fft_small's tests without the crossovers of flint-mparam.h (the tables
   alone), for the stored transforms of geometric_progression.c */
int _nmod_poly_mullow_want_fft_small_generic(slong len1, slong len2, slong n,
                                             int squaring, nmod_t mod);
int _nmod_poly_mulmid_want_fft_small_generic(slong len2, slong m, nmod_t mod);

/* the rule of the Karatsuba (mulmid_karatsuba.c), up to 50 bits */
int _nmod_poly_want_karatsuba(slong len1, slong len2, slong m, int kind, ulong n);

/*
    The Karatsuba from 8 coefficients rather than 12: the doubles for 33 to
    50 bits, with the AVX2 rules and without IFMA, for unbalanced full and
    low products and squares (at 8, the Karatsuba was 1.4-2.2x faster than
    the other algorithms on Comet Lake, Nov 2026); with NEON, the one word
    at 8 to 30 bits for middle products of 8 to 11 outputs from 24
    coefficients, of 7 from 32 (48 at 29-30 bits), of 6 at 32 and from 48
    (from 64 at 30 bits), and of 32 or more outputs from 9 to 11
    coefficients (on the M4, Dec 2026, 1.1-2.6x faster than the classical
    code; 6 outputs of 36-44 coefficients 0.80-0.92x, 7 about even); and
    in one word at 8 to 30 bits, long by short full products (len1 >=
    2 len2): with NEON from 7 coefficients (from 6 for len1 >= 8 len2),
    without IFMA from 11, and with the AVX-512 rules also from 10 for
    len1 >= 8 len2 and from 9 for len1 >= 16 len2.
    The dispatchers pass these shapes on at once.
*/
#if NMOD_POLY_HAVE_KARATSUBA_FP50 && !NMOD_POLY_HAVE_IFMA \
        && !FLINT_NMOD_POLY_KARA_AVX512_RULES
# define _NMOD_POLY_KARATSUBA_HAVE_FROM_8 1
#else
# define _NMOD_POLY_KARATSUBA_HAVE_FROM_8 0
#endif

static inline int
_nmod_poly_karatsuba_from_8(slong len2, slong m, int kind, slong bits)
{
    /* long by short full products in one word (8 to 30 bits) */
    if (kind == _NMOD_POLY_KIND_MUL && bits >= 8 && bits <= 30
            && m >= 3 * len2 - 1
            && (_NMOD_POLY_NEON ? (len2 >= 7 || (len2 == 6 && m >= 9 * len2 - 1))
                : (!NMOD_POLY_HAVE_IFMA && NMOD_POLY_HAVE_KARATSUBA
                   && (len2 >= 11 || (FLINT_NMOD_POLY_KARA_AVX512_RULES
                                      && (len2 == 10 ? m >= 9 * len2 - 1
                                          : len2 == 9 && m >= 17 * len2 - 1))))))
        return 1;

    if (_NMOD_POLY_NEON)
        return kind == _NMOD_POLY_KIND_MID && bits >= 8 && bits <= 30
            && ((m >= 8 && len2 >= 24)
                || (m >= 7 && len2 >= (bits >= 29 ? 48 : 32))
                || (m == 6 && (bits < 29 ? (len2 == 32 || len2 >= 48)
                               : len2 >= (bits == 30 ? 64 : 48)))
                || (len2 >= 9 && len2 <= 11 && m >= 32));

    return _NMOD_POLY_KARATSUBA_HAVE_FROM_8 && len2 >= 8
        && bits > 32 && bits <= 50
        && ((kind == _NMOD_POLY_KIND_MUL && m >= 3 * len2 - 1)
            || (kind == _NMOD_POLY_KIND_LOW && m >= 2 * len2)
            || kind == _NMOD_POLY_KIND_SQR);
}

/*
    Necessary conditions for the rule, from the lengths and the bit size of
    n only: the dispatchers check them first, and the tests check that they
    never decline a product that the rule takes. They are the shortest
    lengths of the rules:
    - from 12 coefficients (fewer for the shapes of
      _nmod_poly_karatsuba_from_8), up to 50 bits (52 with IFMA);
    - two blocks only from 20 coefficients for squares and low products
      (with NEON, from 14 bits, from 17), and above 30 bits for every kind,
      but 17, which the Karatsuba peels to 16 (with NEON, only for full
      products);
    - squares from 13 below 12 bits (with NEON below 8 bits), not at 20-23
      above 32 bits;
    - at 31-32 bits, unbalanced shapes from 16 (24 with the AVX-512 rules),
      balanced low products not at 18-27 (with the AVX-512 rules 13-17 and
      from 32); with NEON, the shapes of the limbs' rule;
    - above 32 bits, balanced low products at 16 and from 28 (from 31 with
      the AVX-512 rules), middle products of few outputs (len2 >= 4m)
      from 16.
    Inlined by force: clang left it out of line in mul.c and mullow.c.
*/
FLINT_FORCE_INLINE int
_nmod_poly_karatsuba_in_range(slong len2, slong m, int kind, slong bits)
{
#if NMOD_POLY_HAVE_KARATSUBA
    slong s;
    int low = (kind == _NMOD_POLY_KIND_LOW), unbalanced;

    if (len2 < 12 || m < 12 || bits > (NMOD_POLY_HAVE_IFMA ? 52 : 50))
        return _nmod_poly_karatsuba_from_8(len2, m, kind, bits);

    s = (kind == _NMOD_POLY_KIND_MID) ? FLINT_MIN(len2, m) : len2;

#if _NMOD_POLY_NEON
    if (s > 16 && s < 20 && bits >= 14 && bits <= 30)
        return 1;
#endif

    /* (17: a full product, square or low product whose shorter operand
       _mulmid_karatsuba peels to 16, which the rule decides; with NEON,
       full products only) */
    if (s > 16 && s < 20
            && !(s == 17 && kind != _NMOD_POLY_KIND_MID
                 && (kind == _NMOD_POLY_KIND_MUL || !_NMOD_POLY_NEON))
            && (bits > 30 || kind == _NMOD_POLY_KIND_SQR || low))
        return 0;

    if (kind == _NMOD_POLY_KIND_SQR)
        return (bits >= (_NMOD_POLY_NEON ? 8 : 12) || s >= 13)
            && (bits <= 32 || s < 20 || s >= 24);

    if (bits <= 30)
        return 1;

    unbalanced = (kind == _NMOD_POLY_KIND_MID) ? FLINT_MAX(len2, m) >= 2 * s
               : low ? m >= 2 * len2 : m >= 3 * len2 - 1;

    if (bits <= 32)
    {
#if _NMOD_POLY_NEON
        /* the necessary conditions of the rule of the 16-bit limbs
           (_want_limbs in mulmid_karatsuba.c), so that the dispatchers skip
           its call on the shapes it declines */
        int mid = (kind == _NMOD_POLY_KIND_MID);

        if (bits == 31)
            return unbalanced ? (s == 16 || s >= 24)
                 : mid ? ((s >= 13 && s <= 16) || s >= 27)
                 : low ? s >= 32 : (s >= 13 && (s <= 17 || s > 19));

        if (mid)
            return 0;

        if (s <= 16)
            return s >= 13 && !low && (s == 16 || !unbalanced);

        return unbalanced ? s <= 128 : (!low || s >= 112);
#else
        /* with the AVX-512 rules of the doubles, balanced low products of
           13-16 and from 32 (_fp_lo and _fp_left_out in mulmid_karatsuba.c,
           which take them from 104 above 2^30.5; with IFMA, its own rule
           decides for odd n) */
        if (low && !unbalanced && FLINT_NMOD_POLY_KARA_AVX512_RULES
                && !NMOD_POLY_HAVE_IFMA)
            return s >= 13 && (s <= 17 || s >= 32);

        return unbalanced ? s >= (FLINT_NMOD_POLY_KARA_AVX512_RULES ? 24 : 16)
                          : (!low || s <= 17 || s >= 28);
#endif
    }

    if (low && !unbalanced)
        return FLINT_NMOD_POLY_KARA_AVX512_RULES ? (s == 16 || s >= 31)
                                                 : (s == 16 || s >= 28);

    if (kind == _NMOD_POLY_KIND_MID && len2 >= 4 * m)
        return s >= 16;

    return 1;
#else
    (void) len2;
    (void) m;
    (void) kind;
    (void) bits;
    return 0;
#endif
}

/*
    With IFMA, the Karatsuba runs IFMA's code (odd n from 2^11, blocks of
    32), but the one-word code below 12 bits and where
    FLINT_NMOD_POLY_IFMA_KARA_ONE_WORD(bits) (_nmod_poly_ifma_kara_one_word):
    above 2^26 the leaves of IFMA's code compute both 52-bit planes of each
    product, and on cores with one 512-bit IFMA unit (Zen 4, the client
    cores of Intel) the one-word code is then faster at 27-29 bits, and at
    30 bits where it is exact (_nmod_poly_karatsuba_exact_30). The cores
    with two units (Ice Lake server, Sapphire Rapids) keep IFMA's code.

    Before the kernel, from the lengths and the bit size of n:
    _nmod_poly_karatsuba_one_block_bits takes one block of at most 16
    coefficients up to 30 bits; _nmod_poly_karatsuba_ifma_from_bits lets
    the rule of the Karatsuba (_nmod_poly_want_karatsuba) decide for longer
    blocks, from FLINT_NMOD_POLY_IFMA_KARA_MIN_LEN(bits)
    (..._MID_MIN_LEN(bits) for middle products), where they nearly fill
    their blocks, whose padding is computed: blocks of 32 filled to 95%
    (85% from 8 blocks, 92% for 9 to 11, which cost about as much as 12;
    middle products 88%), products not on 3 or 5 blocks, 2 blocks (middle
    products 2 or 3) only for balanced shapes, and below 8 blocks not when
    a partial last block of the longer side costs more than 10% over whole
    blocks (_nmod_poly_karatsuba_ifma_leaves); with the one-word code,
    blocks of 16, 3 of them filled to 90%. Low products: unbalanced from
    FLINT_NMOD_POLY_IFMA_KARA_LOW_MIN_LEN(bits), balanced from 4 times
    that, not of 257-383 coefficients. Measured on Zen 4, Ice Lake and a
    Sapphire Rapids VM (Nov-Dec 2026).
*/
static inline int
_nmod_poly_ifma_kara_one_word(slong bits)
{
    return bits < 12 || FLINT_NMOD_POLY_IFMA_KARA_ONE_WORD(bits);
}

/* the leaves of the Karatsuba on b blocks (of 16 or 32 coefficients) */
static inline slong
_nmod_poly_karatsuba_leaves(slong b)
{
    return (b <= 1) ? 1 : 2 * _nmod_poly_karatsuba_leaves((b + 1) / 2)
                          + _nmod_poly_karatsuba_leaves(b / 2);
}

/* the leaves of IFMA's Karatsuba on a longer side of l coefficients cut
   into blocks of 32 b = PAD32(s), a partial last block padded or split
   over the other side, whichever costs less (as _mulmid_karatsuba does) */
static inline slong
_nmod_poly_karatsuba_ifma_leaves(slong l, slong s)
{
    slong b = (s + 31) / 32, q = l / (32 * b);
    slong rb = (l - 32 * b * q + 31) / 32;
    slong full = _nmod_poly_karatsuba_leaves(b), last = full;

    if (rb == 0)
        return q * full;
    if (q > 0 && rb < b)
        last = FLINT_MIN(full, ((s + 32 * rb - 1) / (32 * rb))
                               * _nmod_poly_karatsuba_leaves(rb));
    return q * full + last;
}

static inline int
_nmod_poly_karatsuba_one_block_bits(slong len1, slong len2, slong m,
                                    int kind, slong bits)
{
#if NMOD_POLY_HAVE_IFMA && NMOD_POLY_HAVE_KARATSUBA
    slong s = (kind == _NMOD_POLY_KIND_MID) ? FLINT_MIN(len2, m) : len2;

    if (bits > 30 || s > 16)
        return 0;

    /* balanced full products and squares, middle products by 16
       coefficients of fewer than 128 outputs */
    return (kind == _NMOD_POLY_KIND_MID)
        ? (len2 == 16 && m < 8 * 16
           && FLINT_NMOD_POLY_IFMA_KARA_BLOCK_MIN_LEN(bits) <= 16)
        : (kind != _NMOD_POLY_KIND_LOW && len1 < 2 * len2
           && s >= FLINT_NMOD_POLY_IFMA_KARA_BLOCK_MIN_LEN(bits));
#else
    (void) len1;
    (void) len2;
    (void) m;
    (void) kind;
    (void) bits;
    return 0;
#endif
}

static inline int
_nmod_poly_karatsuba_ifma_from_bits_rule(slong len1, slong len2, slong m,
                                         int kind, slong bits)
{
#if NMOD_POLY_HAVE_IFMA && NMOD_POLY_HAVE_KARATSUBA
    int mid = (kind == _NMOD_POLY_KIND_MID);
    slong s = mid ? FLINT_MIN(len2, m) : len2;
    slong l = mid ? FLINT_MAX(len2, m) : len1;
    slong lo, b;

    if (bits > 52 || s <= 16)
        return 0;

    /* low products: unbalanced, or balanced from 4 times the bound but
       not of 257-383 coefficients */
    if (kind == _NMOD_POLY_KIND_LOW)
    {
        lo = FLINT_NMOD_POLY_IFMA_KARA_LOW_MIN_LEN(bits);
        return lo > 0 && s >= lo && (m >= 2 * s
                    || (s >= 4 * lo && (s <= 256 || s >= 384)));
    }

    /* full products and squares of a shorter operand of 32 b + 1, b >= 4,
       that the Karatsuba peels to 32 b (_kara_peel in mulmid_karatsuba.c:
       with a longer operand of the same length but for b = 7, 15, ...,
       else for b a power of 2) cost what 32 b costs: the rule judges 32 b */
    if (!mid && (s & 31) == 1 && s > 128)
    {
        b = (s - 1) >> 5;

        if (l == s ? (b < 7 || ((b + 1) & b) != 0)
                   : (b & (b - 1)) == 0)
        {
            if (l == s)
                l--;
            s--;
        }
    }

    /* below 12 bits, without IFMA's code, from 193 */
    if (s < ((bits < 12) ? 193
             : mid ? FLINT_NMOD_POLY_IFMA_KARA_MID_MIN_LEN(bits)
                   : FLINT_NMOD_POLY_IFMA_KARA_MIN_LEN(bits)))
        return 0;

    if (_nmod_poly_ifma_kara_one_word(bits))
    {
        b = (s + 15) / 16;
        return b != 3 || 10 * s >= 9 * 48;
    }

    b = (s + 31) / 32;

    /* below 8 blocks, a partial last block of the longer side, which IFMA's
       code pads to 32 coefficients or splits: not with 2 or 3 blocks, and
       not if it costs more than 10% over whole blocks */
    if (b < 8 && l > 32 * b && l % (32 * b) != 0
            && (b <= 3 || 10 * 32 * b * _nmod_poly_karatsuba_ifma_leaves(l, s)
                          > 11 * l * _nmod_poly_karatsuba_leaves(b)))
        return 0;

    /* middle products: blocks filled to 88%, 3 and 5 of them too (2 and 3
       only for balanced shapes) */
    if (mid)
        return 25 * s >= 22 * 32 * b
            && ((b != 2 && b != 3) || l < 2 * s);

    /* 9 to 11 blocks pad about as 12: the kernel stays faster until they
       are nearly filled */
    return 20 * s >= ((b < 8) ? 19 : 17) * 32 * b && b != 3 && b != 5
        && (b < 9 || b > 11 || 25 * s >= 23 * 32 * b)
        && (b != 2 || l < 2 * s);
#else
    (void) len1;
    (void) len2;
    (void) m;
    (void) kind;
    (void) bits;
    return 0;
#endif
}

/* the rule of the Karatsuba with IFMA. The dispatchers ask it for every
   shape of the kernel's range from 25 coefficients, and the rule does not
   stay inlined in every build: the tests of the shortest lengths are
   inlined by force */
FLINT_FORCE_INLINE int
_nmod_poly_karatsuba_ifma_from_bits(slong len1, slong len2, slong m,
                                    int kind, slong bits)
{
#if NMOD_POLY_HAVE_IFMA && NMOD_POLY_HAVE_KARATSUBA
    slong s = (kind == _NMOD_POLY_KIND_MID) ? FLINT_MIN(len2, m) : len2;

    if (bits > 52 || s <= 16)
        return 0;

    /* the peel of 32 b + 1 shortens s by 1 at most */
    if (kind == _NMOD_POLY_KIND_LOW
            ? (FLINT_NMOD_POLY_IFMA_KARA_LOW_MIN_LEN(bits) <= 0
               || s < FLINT_NMOD_POLY_IFMA_KARA_LOW_MIN_LEN(bits))
            : s < ((bits < 12) ? 193 : (kind == _NMOD_POLY_KIND_MID)
                   ? FLINT_NMOD_POLY_IFMA_KARA_MID_MIN_LEN(bits)
                   : FLINT_NMOD_POLY_IFMA_KARA_MIN_LEN(bits)))
        return 0;

    return _nmod_poly_karatsuba_ifma_from_bits_rule(len1, len2, m, kind,
                                                    bits);
#else
    (void) len1;
    (void) len2;
    (void) m;
    (void) kind;
    (void) bits;
    return 0;
#endif
}

/*
    The padding check of the rules. Both engines pad s to b = ceil(s/16)
    blocks of 16 and split them in halves, so that 5, 7 or 9-11 blocks cost
    about as much as the next power of 2 or 3 times a power of 2, and
    nearly empty blocks waste their padding. A block count is filled if
    s >= 0.9 (16 b). One block passes, two from 20 coefficients; then
    - _LOOSE: anything but low products of 3 or 5 blocks not filled;
    - _STRICT: filled blocks, b in {3, 4, 6, 8, 12, 16, 24, 32} ({3, 4, 8}
      for squares).
*/
#define _NMOD_POLY_KARATSUBA_PAD_LOOSE 0
#define _NMOD_POLY_KARATSUBA_PAD_STRICT 1

static inline int
_nmod_poly_karatsuba_blocks_ok(slong s, int kind, int pad)
{
    slong b = (s + 15) / 16;
    int full = (10 * s >= 9 * 16 * b);

    if (b <= 1)
        return 1;
    if (b == 2)
        return s >= 20;
    if (pad == _NMOD_POLY_KARATSUBA_PAD_LOOSE)
        return kind != _NMOD_POLY_KIND_LOW || full || (b != 3 && b != 5);
    if (kind == _NMOD_POLY_KIND_SQR)
        return full && (b == 3 || b == 4 || b == 8);
    return full && (b == 3 || b == 4 || b == 6 || b == 8 || b == 12
                    || b == 16 || b == 24 || b == 32);
}

/*
    In one word, below 14 bits, where KS packs several coefficients per
    word and is fast, the Karatsuba takes mostly lengths that pad well:
    - squares below 12 bits only with filled blocks (with NEON, any from 8
      bits, up to 1.7x faster than KS on the M4, Dec 2026, but at 8 bits not
      on 9-11 or 18-22 blocks, 5-16% slower); at 12-13 bits
      not with a last block filled below 3/4 (from 33 coefficients), and
      with IFMA, beyond 192, only with the filled blocks of the products;
    - below 8 bits, beyond 64 coefficients only filled blocks (but middle
      products from 4 bits: any);
    - below 8 bits, squares, low products and unbalanced shapes only with
      one block, two filled blocks (28-32) or four (58-64, squares 60-64);
      from 6 bits also squares from 116, balanced low products of 97-128
      and unbalanced shapes with filled blocks;
    - with NEON below 5 bits, only one block of 13-16 or 2, 4, 8 or 16
      filled blocks, but for unbalanced middle products.
    The rules for 2 to 7 bits are rough: there KS depends on the lengths
    and on the processor more than a rule on the bit size can follow.
*/
static inline int
_nmod_poly_karatsuba_small_moduli_ok(slong s, int kind, slong bits,
                                     int unbalanced)
{
    const int strict = _NMOD_POLY_KARATSUBA_PAD_STRICT;

    /* with NEON below 5 bits, only one block of 13-16 or 2, 4, 8 or 16
       filled blocks (unbalanced middle products: any but 6 blocks); the
       others were up to 1.6x slower than the other algorithms on the M4
       (Dec 2026) */
    if (_NMOD_POLY_NEON && bits < 5)
    {
        slong b = (s + 15) / 16;

        if ((kind == _NMOD_POLY_KIND_MID && unbalanced) ? (b == 6)
                : !((s >= 13 && s <= 16) || (10 * s >= 9 * 16 * b
                        && (b == 2 || b == 4 || b == 8 || b == 16))))
            return 0;
    }

    if (kind == _NMOD_POLY_KIND_SQR && bits >= 12)
        return (NMOD_POLY_HAVE_IFMA && s > 192)
            ? _nmod_poly_karatsuba_blocks_ok(s, _NMOD_POLY_KIND_MUL, strict)
            : !(s > 32 && 4 * s < 3 * 16 * ((s + 15) / 16));

    if (kind == _NMOD_POLY_KIND_SQR && !(_NMOD_POLY_NEON && bits >= 8)
            && !_nmod_poly_karatsuba_blocks_ok(s, kind, strict))
        return 0;

    if (_NMOD_POLY_NEON && kind == _NMOD_POLY_KIND_SQR && bits == 8)
    {
        slong b = (s + 15) / 16;

        if ((b >= 9 && b <= 11) || (b >= 18 && b <= 22))
            return 0;
    }

    if (bits >= 8)
        return 1;

    if (s > 64 && (kind != _NMOD_POLY_KIND_MID || bits < 4)
            && !_nmod_poly_karatsuba_blocks_ok(s, kind, strict))
        return 0;

    if (s <= 16 || kind == _NMOD_POLY_KIND_MID)
        return 1;

    if (kind == _NMOD_POLY_KIND_SQR)
        return (s >= 28 && s <= 32) || (s >= 60 && s <= 64)
            || (bits >= 6 && s >= 116);

    if (kind == _NMOD_POLY_KIND_LOW || unbalanced)
        return (s >= 28 && s <= 32) || (s >= 58 && s <= 64)
            || (bits >= 6 && (unbalanced
                    ? _nmod_poly_karatsuba_blocks_ok(s, kind, strict)
                    : (s >= 97 && s <= 128)));

    return 1;
}

/*
    In one word, the longest blocks when fft_small needs one prime, by kind
    and bit size: shorter below 14 bits, where KS is fast; from 12 bits,
    320 (fft_small steps up at 257). Without IFMA, when one prime holds by
    the sizes (2b + log2(len2) <= 50), FLINT_NMOD_POLY_KARA_ONE_PRIME_MAX_LEN
    from 12 bits: 320 by default; 544 on Broadwell and Skylake-family
    cores, past the next step of fft_small at 513 (but 448 for middle
    products of 449-512); half of it for squares from 14 bits. With NEON,
    from 8 bits: 1024; three quarters of it for middle products (no 448);
    17/32 for squares (on the M4, Dec 2026, against fft_small, KS and the
    classical code: products and low products of 288-640 at 8-11 bits up
    to 2.2x faster, of 672-1024 at 12-20 bits 1.03-1.17x; middle products
    of 480-512 1.23-1.42x, of 641-768 1.00-1.06x; squares 1.03-1.54x up to
    512, 1.10x at 513-544, 0.96x at 576).
*/
static inline slong
_nmod_poly_karatsuba_one_prime_max(int kind, slong bits, slong s, int sizes)
{
    /* 0: the default top */
    static const short tab[7][4] = {
        /*                   mul   sqr   low   mid */
        /* bits < 4  */   {   64,   64,   64,  192 },
        /*      < 6  */   {  128,   64,   64,  192 },
        /*      < 8  */   {    0,  128,    0,  512 },
        /*      < 10 */   {    0,  128,    0,    0 },
        /*      < 12 */   {    0,  256,    0,    0 },
        /*      < 14 */   {    0,  256,    0,    0 },
        /*     >= 14 */   {    0,  192,    0,    0 }
    };
    slong r = (bits < 4) ? 0 : (bits < 14) ? (bits - 2) / 2 : 6;
    slong top = (bits < 12) ? 256 : 320;

#if !NMOD_POLY_HAVE_IFMA
    if (bits >= (_NMOD_POLY_NEON ? 8 : 12) && sizes)
    {
        top = FLINT_NMOD_POLY_KARA_ONE_PRIME_MAX_LEN;
        if (kind == _NMOD_POLY_KIND_SQR && bits >= (_NMOD_POLY_NEON ? 8 : 14))
            return _NMOD_POLY_NEON ? 17 * top / 32 : top / 2;
        if (_NMOD_POLY_NEON && kind == _NMOD_POLY_KIND_MID)
            return 3 * top / 4;
        if (top > 448 && kind == _NMOD_POLY_KIND_MID && s > 448 && s <= 512)
            top = 448;
    }
#else
    (void) s;
    (void) sizes;
#endif

    return tab[r][kind] ? tab[r][kind] : top;
}

/*
    The rule in one word (n < 2^30, exact or with reduced levels); the
    dispatchers call it with n = 0, and then it returns -1 where the answer
    depends on n.
    - Shortest blocks: 12 (13 for squares below 12 bits, with NEON below 8
      bits; 6 for the middle products of _nmod_poly_karatsuba_from_8); below
      4 bits, only balanced full products and middle products, no squares.
    - Below 14 bits: _nmod_poly_karatsuba_small_moduli_ok.
    - Two blocks only from 20 for squares and low products (with NEON, from
      14 bits, from 17: 1.2-1.5x faster than the other algorithms at 17 on
      the M4, Dec 2026), but 17 from 14 bits, which the Karatsuba peels to
      16.
    - With IFMA, up to the longest lengths of the kernel, only filled blocks
      (squares with the blocks of the products).
    - Longest blocks: where fft_small takes over. With one prime by the
      sizes, _nmod_poly_karatsuba_one_prime_max; for a prime n that it
      transforms directly (from 20 bits and 100 coefficients), 512 for
      every kind (measured when it set that transform up at each product,
      as it still does when the prime changes); with two
      primes, with IFMA 2048 for full products and 1024 for the others,
      without IFMA FLINT_NMOD_POLY_KARA_TWO_PRIMES_MAX_LEN (half of it for
      squares; with NEON, all of it up to 28 bits and five eighths above).
      Two thirds of that for unbalanced shapes, but half of it with the
      reduced levels (27 to 30 bits) and, with NEON, where fft_small needs
      one prime (4L x L at L = 384 lost 10-25% on the M4, and at 27-29 bits
      4L x L of 530-682 lost 6-23% on Meteor Lake, Cascade Lake and the
      M4, Dec 2026); with NEON and two primes, all of it up to 28 bits
      (4L x L 1.04-1.32x faster than fft_small up to L = 2048 on the M4)
      and half at 29-30 bits, but for the primes transformed directly. At
      30 bits, where the reduced levels run over nodes of 16 coefficients,
      512, 256 for the primes transformed directly, and a quarter of
      FLINT_NMOD_POLY_KARA_TWO_PRIMES_MAX_LEN for squares; with NEON, as at
      29 bits where the nodes of 32 are exact (n below 2^29.5: 1.03-1.85x
      faster than fft_small beyond 1024 on the M4), else 9/16 of it, 5/8
      for middle products and 5/16 for squares (above 2^29.5, fft_small
      took over at about 1200, 1300 and 700 on the M4, Dec 2026). With NEON
      where fft_small needs one prime, beyond 5/8 of
      FLINT_NMOD_POLY_KARA_ONE_PRIME_MAX_LEN, blocks of L only with a longer
      side l = L, or of L + 2 to L + L/32: products, low and middle products
      with a remainder of 1 or of L/16 and more lost 5-29% to fft_small,
      whose cost steps with the output length while the Karatsuba's grows
      with the remainder (704 + 44 to 1024 + 768 at 12-20 bits on the M4,
      Dec 2026); not where fft_small takes two primes after all, at 20 bits
      beyond 1008 coefficients (it takes one while len2 2^(2 bits) is at
      most its first prime, 0x0003f00000000001, which the test of the sizes
      rounds up to 2^50).
    Measured in Nov 2026 on Cascade Lake, Comet Lake, Ice Lake, Meteor Lake,
    Zen 4, the M4 and a Sapphire Rapids VM.
*/
static inline int
_nmod_poly_want_karatsuba_one_word(slong len1, slong len2, slong m,
                                   int kind, slong bits, ulong n)
{
    int mid = (kind == _NMOD_POLY_KIND_MID), unknown = 0;
    slong s = mid ? FLINT_MIN(len2, m) : len2;
    slong l = mid ? FLINT_MAX(len2, m)
                  : (kind == _NMOD_POLY_KIND_LOW) ? m : len1;
    int unbalanced = (l >= 2 * s);
    int sizes = (2 * bits + FLINT_BIT_COUNT(len2) <= 50), direct = 0;
    slong lo, hi;

    if (kind == _NMOD_POLY_KIND_SQR)
        lo = (bits < 4) ? WORD_MAX
           : (bits < (_NMOD_POLY_NEON ? 8 : 12)) ? 13 : 12;
    else
        lo = (bits < 4 && (kind == _NMOD_POLY_KIND_LOW
                           || (kind == _NMOD_POLY_KIND_MUL && unbalanced)))
            ? WORD_MAX : 12;

    /* the shapes of _nmod_poly_karatsuba_from_8 from 6 (only tested where
       they change the answer) */
    if (s < lo && (s < 6 || !_nmod_poly_karatsuba_from_8(len2, m, kind, bits)))
        return 0;

    if (bits < 14 && !_nmod_poly_karatsuba_small_moduli_ok(s, kind, bits,
                                                           unbalanced))
        return 0;

    /* (17 from 14 bits: the Karatsuba peels it to 16) */
    if ((kind == _NMOD_POLY_KIND_SQR || kind == _NMOD_POLY_KIND_LOW)
            && s > 16 && s < 20 && (!_NMOD_POLY_NEON || bits < 14)
            && !(s == 17 && bits >= 14))
        return 0;

#if NMOD_POLY_HAVE_IFMA
    if (len2 <= FLINT_MAX(FLINT_NMOD_POLY_IFMA_MAX_LEN(bits),
                          FLINT_NMOD_POLY_IFMA_BALANCED_MAX_LEN(bits))
            && !_nmod_poly_karatsuba_blocks_ok(s,
                    (kind == _NMOD_POLY_KIND_SQR)
                    ? _NMOD_POLY_KIND_MUL : kind,
                    _NMOD_POLY_KARATSUBA_PAD_STRICT))
        return 0;
#endif

    if (!sizes && bits >= 20 && len1 >= 100)
    {
        /* with n unknown, the smaller of the two bounds */
        unknown = (n == 0);
        direct = unknown || _nmod_poly_fft_small_direct(len1, len2, n);
    }

    if (sizes)
        hi = _nmod_poly_karatsuba_one_prime_max(kind, bits, s, sizes);
    else if (direct)
        hi = (bits == 30) ? 256 : 512;
#if _NMOD_POLY_NEON
    else
    {
        hi = FLINT_NMOD_POLY_KARA_TWO_PRIMES_MAX_LEN;
        if (kind == _NMOD_POLY_KIND_SQR && bits > 28)
            hi = 5 * hi / 8;
        /* at 30 bits, nodes of 32 not exact (n above 2^29.5) */
        if (bits == 30 && !_nmod_poly_karatsuba_one_word(n, 32, 32, mid))
            hi = (kind == _NMOD_POLY_KIND_SQR) ? hi / 2
               : mid ? 5 * hi / 8 : 9 * hi / 16;
    }

    if (unbalanced)
    {
        /* where fft_small needs one prime, middle products keep 5/16 of
           the bound (the balanced ones take 3/4 of it) */
        if (sizes && mid && bits >= 8)
            hi = 5 * FLINT_NMOD_POLY_KARA_ONE_PRIME_MAX_LEN / 16;
        else if (sizes ? (bits >= 8) : (bits >= (direct ? 27 : 29)))
            hi /= 2;
        else if (sizes || direct)
            hi = 2 * hi / 3;
    }
    else if (sizes && l > s
             && s > 5 * FLINT_NMOD_POLY_KARA_ONE_PRIME_MAX_LEN / 8
             && (ulong) len2 <= (UWORD(0x0003f00000000001) >> (2 * bits))
             && (l - s == 1 || 32 * (l - s) > s))
        return 0;
#else
    else if (bits == 30)
        hi = (kind == _NMOD_POLY_KIND_SQR)
            ? FLINT_NMOD_POLY_KARA_TWO_PRIMES_MAX_LEN / 2
            : _NMOD_POLY_NEON ? 1024 : 512;
    else
    {
#if NMOD_POLY_HAVE_IFMA
        hi = (kind == _NMOD_POLY_KIND_MUL) ? 2048 : 1024;
#else
        hi = FLINT_NMOD_POLY_KARA_TWO_PRIMES_MAX_LEN;
        if (kind == _NMOD_POLY_KIND_SQR)
            hi = !_NMOD_POLY_NEON ? hi / 2 : (bits <= 27) ? hi : 5 * hi / 8;
#endif
    }

    if ((bits == 30 && !sizes && kind == _NMOD_POLY_KIND_SQR)
            || (unbalanced && ((bits >= 27 && !sizes)
                               || (_NMOD_POLY_NEON && sizes && bits >= 12))))
        hi /= 2;
    else if (unbalanced)
        hi = 2 * hi / 3;
#endif

    return (s <= hi) ? 1 : unknown ? -1 : 0;
}

/*
    At 30 bits, on the cores where the one-word code takes 27-29 bits
    (FLINT_NMOD_POLY_IFMA_KARA_ONE_WORD, one 512-bit IFMA unit), full and
    middle products and squares of blocks of 25 to 63 coefficients go to
    the one-word Karatsuba where it is exact for n
    (_nmod_poly_karatsuba_one_word: (n - 1)^2 len2 < 2^64, so n below about
    2^29.3 at 32 coefficients) and its rule takes them, rather than to the
    kernel, which computes both 52-bit planes of each product at 30 bits.
    With the kernel, mulmod, fq_nmod_mul and nmod_poly_mat_mul of length 32
    were 7-10% slower than with this route (that of #2975) at the 30-bit
    prime 657134581 on Zen 4 (Dec 2026).
    _nmod_poly_karatsuba_exact_30_bits: from the lengths and the bit size
    (the dispatchers then let n decide); _nmod_poly_karatsuba_exact_30:
    from n, for the dispatchers and the choice of the engine.
*/
static inline int
_nmod_poly_karatsuba_exact_30_bits(slong len1, slong len2, slong m,
                                   int kind, slong bits)
{
#if NMOD_POLY_HAVE_IFMA && NMOD_POLY_HAVE_KARATSUBA
    slong s = (kind == _NMOD_POLY_KIND_MID) ? FLINT_MIN(len2, m) : len2;

    return bits == 30 && FLINT_NMOD_POLY_IFMA_KARA_ONE_WORD(29)
        && s >= 25 && len2 < 64 && kind != _NMOD_POLY_KIND_LOW
        && _nmod_poly_want_karatsuba_one_word(len1, len2, m, kind, 30, 0);
#else
    (void) len1;
    (void) len2;
    (void) m;
    (void) kind;
    (void) bits;
    return 0;
#endif
}

static inline int
_nmod_poly_karatsuba_exact_30(slong len1, slong len2, slong m, int kind,
                              ulong n)
{
    int mid = (kind == _NMOD_POLY_KIND_MID);

    return _nmod_poly_karatsuba_exact_30_bits(len1, len2, m, kind,
                                              FLINT_BIT_COUNT(n))
        && _nmod_poly_karatsuba_one_word(n, mid ? FLINT_MIN(len2, m) : len2,
                                         len2, mid)
        && _nmod_poly_want_karatsuba_one_word(len1, len2, m, kind, 30, n) > 0;
}

/*
    The dispatchers (_nmod_poly_mul, _nmod_poly_mullow, _nmod_poly_mulmid)
    work in three steps. Each step calls the next one, an out-of-line function
    as its last action (so that the compiler can make the call a jump, a tail
    call: no new stack frame, and the arguments stay where they are).
    Short products thus pay for one test:
    1. operands shorter than _NMOD_POLY_DISPATCH_MIN_LEN(bits) (and few
       outputs) go to the other algorithms (the functions _other), and so
       do all products in a build without kernels (_NMOD_POLY_HAVE_KERNELS);
    2. _nmod_poly_dispatch decides from the lengths and the bit size of n:
       the other algorithms, the IFMA kernel, the Karatsuba, or "n decides"
       (the functions _kernels);
    3. then _nmod_poly_dispatch_n decides from n: the parity above 52 bits,
       the primes of fft_small, the rule of the Karatsuba with IFMA (odd n,
       the primes that fft_small transforms directly) and the rule of the
       doubles, which changes at n = 1515531528 (the functions _kernels_n).
    The tests check that steps 2 and 3 agree where step 2 decides. In step
    3 the IFMA kernel is called through _nmod_poly_mulmid_ifma_ptr, with mod
    by pointer: with mod by value, gcc 14 and 15 store n and ninv separately
    before jumping to the kernel, which reloads them with one 16-byte load,
    a store-forwarding stall of 5-15 ns. With plain calls instead of these
    jumps, products of 4 to 9 coefficients were 3-10% slower (gcc 13 to 15,
    Nov 2026).
*/
#define _NMOD_POLY_DISPATCH_MIN_LEN(bits) \
    (NMOD_POLY_HAVE_IFMA ? _NMOD_POLY_IFMA_MIN_LEN_ANY(bits) : 12)

/* the classical code before the rules (_nmod_poly_mullow, _nmod_poly_mulmid,
   beyond the exits for 2 to 5 coefficients): balanced low products
   (n <= len2) of up to _NMOD_POLY_LOW_CLASSICAL_MAX_LEN(bits) coefficients
   and middle products of up to _NMOD_POLY_MID_CLASSICAL_MAX_OUT(bits)
   outputs whose shorter operand has at most 16 coefficients. With IFMA the
   kernel takes over earlier (_nmod_poly_ifma_min_len), and low squares
   take no exit. */
#define _NMOD_POLY_LOW_CLASSICAL_MAX_LEN(bits) \
    (!NMOD_POLY_HAVE_IFMA ? (!_NMOD_POLY_NEON ? 11 : (bits) < 12 ? 9 \
                            : (bits) > 30 ? 24 : 11) \
     : (bits) <= 30 ? 5 : (bits) == 52 ? 10 : 8)
#define _NMOD_POLY_MID_CLASSICAL_MAX_OUT(bits) \
    (!NMOD_POLY_HAVE_IFMA ? 11 : (bits) <= 20 ? 5 \
     : ((bits) >= 25 && (bits) <= 30) ? 10 : 7)

/*
    Low squares (_nmod_poly_mullow of an operand by itself, see mullow.c).
    The classical code squares with about half the products and fft_small
    with one transform less, while the Karatsuba computes them as products.
    So without IFMA at 31-50 bits the classical code takes them (from 33 at
    31-32 bits; with the AVX2 rules not at 64-65 and 128-129) and fft_small
    after it (FLINT_NMOD_POLY_LOWSQR_*, FLINT_NMOD_POLY_FFT_SMALL_STEP_LEN
    with k = 3). At any bit size, a low square of l coefficients that
    fft_small would take as a full square goes to the other algorithms if
    the kernels take neither the full square of l nor that of 3l/4 (the
    rules are not monotonic). Neither diverts l = 2^k + 1 up to 1025, which
    the low Karatsuba peels to 2^k.
*/
static inline int
_nmod_poly_lowsqr_classical(slong len, slong bits)
{
#if NMOD_POLY_HAVE_IFMA || !NMOD_POLY_HAVE_KARATSUBA
    (void) len;
    (void) bits;
    return 0;
#else
    slong p = (len > 512) ? 512 : (len > 256) ? 256 : 128;

    if (bits <= 30 || bits > 50 || (bits <= 32 && len <= 32))
        return 0;

    /* the doubles with the AVX2 rules above 32 bits: not 64-65 and 128-129,
       where the Karatsuba is faster */
    if (NMOD_POLY_HAVE_KARATSUBA_FP50 && !FLINT_NMOD_POLY_KARA_AVX512_RULES
            && bits > 32 && len >= 64 && len <= 129
            && ((len & (len - 1)) == 0 || ((len - 1) & (len - 2)) == 0))
        return 0;

    return len <= FLINT_NMOD_POLY_LOWSQR_CLASSICAL_MAX_LEN(bits)
        || (len > 128
            && len <= p + FLINT_NMOD_POLY_FFT_SMALL_STEP_LEN(bits, 3, p));
#endif
}

static inline int
_nmod_poly_lowsqr_fft_small(slong len, slong bits)
{
#if NMOD_POLY_HAVE_IFMA || !NMOD_POLY_HAVE_KARATSUBA || !FLINT_HAVE_FFT_SMALL
    (void) len;
    (void) bits;
    return 0;
#else
    return bits > 30 && bits <= 50
        && len > FLINT_NMOD_POLY_LOWSQR_CLASSICAL_MAX_LEN(bits)
        && len >= FLINT_NMOD_POLY_LOWSQR_FFT_SMALL_MIN_LEN(bits)
        && (((len - 1) & (len - 2)) != 0 || len > 1025)
        && !_nmod_poly_lowsqr_classical(len, bits);
#endif
}

/* without the IFMA kernel and the Karatsuba (no AVX2), every product goes
   to the other algorithms at once */
#define _NMOD_POLY_HAVE_KERNELS \
    (NMOD_POLY_HAVE_IFMA || NMOD_POLY_HAVE_KARATSUBA)

#define _NMOD_POLY_DISPATCH_OTHER 0
#define _NMOD_POLY_DISPATCH_IFMA 1
#define _NMOD_POLY_DISPATCH_KARATSUBA 2
#define _NMOD_POLY_DISPATCH_BY_N 3

/* the one-word Karatsuba from the bit size of n: 1, 0, or -1 if n
   decides */
static inline int
_nmod_poly_dispatch_one_word(slong len1, slong len2, slong m, int kind,
                             slong bits)
{
    if (!_nmod_poly_karatsuba_in_range(len2, m, kind, bits))
        return 0;

    return _nmod_poly_want_karatsuba_one_word(len1, len2, m, kind, bits, 0);
}

static inline int
_nmod_poly_dispatch(slong len1, slong len2, slong m, int kind, slong bits)
{
    int r;

#if NMOD_POLY_HAVE_IFMA
    int low = (kind == _NMOD_POLY_KIND_LOW);
    int mid = (kind == _NMOD_POLY_KIND_MID);

    if (_nmod_poly_ifma_in_range(len2, m, bits, kind))
    {
        if (bits > 52)
            return _nmod_poly_ifma_above_52_in_range(len2, m, bits, low, mid)
                ? _NMOD_POLY_DISPATCH_BY_N : _NMOD_POLY_DISPATCH_OTHER;

        if (bits == 50 && len2 > (low
                ? FLINT_NMOD_POLY_IFMA_LOW_MAX_LEN_FFT_PRIME
                : FLINT_NMOD_POLY_IFMA_MAX_LEN_FFT_PRIME))
            return _NMOD_POLY_DISPATCH_BY_N;

        /* the Karatsuba first: one block at once, longer blocks if its
           rule takes them (from n), which none of the parameters allows
           for low products below 64 and the others below 25 (the tests
           check it): short shapes skip those tests */
        if ((mid ? FLINT_MIN(len2, m) : len2) <= 16)
        {
            if (_nmod_poly_karatsuba_one_block_bits(len1, len2, m, kind,
                                                    bits))
                return _NMOD_POLY_DISPATCH_KARATSUBA;
        }
        else if (len2 >= (low ? 64 : 25) && m >= 25
                 && (_nmod_poly_karatsuba_ifma_from_bits(len1, len2, m, kind,
                                                         bits)
                     || _nmod_poly_karatsuba_exact_30_bits(len1, len2, m,
                                                           kind, bits)))
            return _NMOD_POLY_DISPATCH_BY_N;

        /* beyond FLINT_NMOD_POLY_IFMA_MAX_LEN (balanced shapes) and
           FLINT_NMOD_POLY_IFMA_LOW_MAX_LEN_DIRECT (low products), n decides
           (_nmod_poly_want_ifma) */
        return ((!low && m >= len2 && len2 > FLINT_NMOD_POLY_IFMA_MAX_LEN(bits))
                || (low && len2 > 256
                    && len2 > FLINT_NMOD_POLY_IFMA_LOW_MAX_LEN_DIRECT(bits)))
            ? _NMOD_POLY_DISPATCH_BY_N : _NMOD_POLY_DISPATCH_IFMA;
    }

    /* beyond the kernel, from 12 bits, the rule of the Karatsuba with IFMA
       (_nmod_poly_want_karatsuba) decides from n */
    if (bits >= 12)
        return _nmod_poly_karatsuba_in_range(len2, m, kind, bits)
            ? _NMOD_POLY_DISPATCH_BY_N : _NMOD_POLY_DISPATCH_OTHER;
#endif

    /* without the doubles, n decides only at 31 bits (n = 2^30), or up to
       32 bits with the limbs */
    if (bits > 30)
        return ((NMOD_POLY_HAVE_KARATSUBA_FP50 || bits == 31
                 || (NMOD_POLY_HAVE_KARATSUBA_LIMBS && bits == 32))
                && _nmod_poly_karatsuba_in_range(len2, m, kind, bits))
            ? _NMOD_POLY_DISPATCH_BY_N : _NMOD_POLY_DISPATCH_OTHER;

    r = _nmod_poly_dispatch_one_word(len1, len2, m, kind, bits);

    return (r > 0) ? _NMOD_POLY_DISPATCH_KARATSUBA
         : (r == 0) ? _NMOD_POLY_DISPATCH_OTHER : _NMOD_POLY_DISPATCH_BY_N;
}

/* where n decides: the IFMA kernel, with the Karatsuba before it as in
   _nmod_poly_dispatch (for even n, which IFMA's Karatsuba does not take,
   the kernel first, unless the Karatsuba runs one word for every n
   there), else the Karatsuba if its rule takes the product, else the
   other algorithms */
static inline int
_nmod_poly_dispatch_n(slong len1, slong len2, slong m, int kind, nmod_t mod)
{
    slong bits = NMOD_BITS(mod);
    int ifma = _nmod_poly_want_ifma(len1, len2, m, mod, kind);

    if (ifma && (_nmod_poly_karatsuba_one_block_bits(len1, len2, m, kind,
                                                     bits)
                 || _nmod_poly_karatsuba_exact_30(len1, len2, m, kind,
                                                  mod.n)))
        return _NMOD_POLY_DISPATCH_KARATSUBA;

    if ((!ifma || (((mod.n & 1) || _nmod_poly_ifma_kara_one_word(bits))
                   && _nmod_poly_karatsuba_ifma_from_bits(len1, len2, m,
                                                          kind, bits)))
            && _nmod_poly_karatsuba_in_range(len2, m, kind, bits)
            && _nmod_poly_want_karatsuba(len1, len2, m, kind, mod.n))
        return _NMOD_POLY_DISPATCH_KARATSUBA;

    return ifma ? _NMOD_POLY_DISPATCH_IFMA : _NMOD_POLY_DISPATCH_OTHER;
}

/* whether the dispatchers run a kernel (IFMA or the Karatsuba) on this
   shape, for callers that choose between a product and another method
   (geometric_progression.c); out of line, so that the dispatchers keep a
   single inlined copy of the rules */
int _nmod_poly_kernels_take(slong len1, slong len2, slong m, int kind, nmod_t mod);

void _nmod_poly_inv_series_basecase_preinv1(nn_ptr Qinv, nn_srcptr Q, slong Qlen, slong n, ulong q, nmod_t mod);
void _nmod_poly_div_series_basecase_preinv1(nn_ptr Qinv, nn_srcptr P, slong Plen, nn_srcptr Q, slong Qlen, slong n, ulong q, nmod_t mod);
int nmod_poly_irreducible_binomial(nmod_poly_t res, ulong n);
int nmod_poly_irreducible_trinomial(nmod_poly_t res, ulong n);
int nmod_poly_irreducible_tetranomial(nmod_poly_t res, ulong n);
int nmod_poly_irreducible_pentanomial(nmod_poly_t res, ulong n);
void _nmod_poly_divrem_q0_preinv1(nn_ptr Q, nn_ptr R, nn_srcptr A, nn_srcptr B, slong lenA, ulong invL, nmod_t mod);

/* product with a precomputed transform, see geometric_progression.c */
struct mul_precomp_struct;
int _nmod_geometric_progression_mulmid_fft(nn_ptr z, slong zl, slong zh,
        nn_srcptr a, slong an, const struct mul_precomp_struct * F,
        slong s, slong bn, nmod_t mod);

#endif
