/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* REDC in radix 2^52 with AVX512-IFMA, for the IFMA kernel
   (mulmid_ifma.c) and the IFMA Karatsuba (mulmid_karatsuba.c); include
   only when NMOD_POLY_HAVE_IFMA */

#ifndef NMOD_POLY_IMPL_IFMA_H
#define NMOD_POLY_IMPL_IFMA_H

#include <immintrin.h>
#include "ulong_extras.h"

#define IFMA_LO(acc, x, y) _mm512_madd52lo_epu64(acc, x, y)
#define IFMA_HI(acc, x, y) _mm512_madd52hi_epu64(acc, x, y)

/*
    REDC in radix 2^52, n odd: a step maps X = x0 + 2^52 x1 (x0 < 2^52) to
    (X + m n) / 2^52 with m = x0 n' mod 2^52 and n' = -1/n mod 2^52, that is
    to x1 + hi52(m n) + [x0 != 0], since x0 + lo52(m n) is 0 or 2^52.
    For X = lo + 2^52 hi, lo, hi < 2^62, a first step gives Y < 2^63, and a
    second one a result below 2^11 + n <= 2n (n >= 2^11).
*/
typedef struct
{
    __m512i n;
    __m512i nprime;     /* -1/n mod 2^52 */
    __m512i mask52;
    __m512i one;
}
redc52_consts;

static inline void
redc52_consts_init(redc52_consts * C, ulong n)
{
    C->n = _mm512_set1_epi64(n);
    C->nprime = _mm512_set1_epi64((-n_binvert(n)) & ((UWORD(1) << 52) - 1));
    C->mask52 = _mm512_set1_epi64((UWORD(1) << 52) - 1);
    C->one = _mm512_set1_epi64(1);
}

FLINT_FORCE_INLINE __m512i
redc52_step(__m512i x, __m512i x1, const redc52_consts * C)
{
    const __m512i zero = _mm512_setzero_si512();
    __m512i x0 = _mm512_and_si512(x, C->mask52);
    __m512i m = IFMA_LO(zero, x0, C->nprime);
    __m512i r = IFMA_HI(x1, m, C->n);

    return _mm512_mask_add_epi64(r, _mm512_test_epi64_mask(x0, x0), r, C->one);
}

/* (lo + 2^52 hi) 2^-104 mod n, canonical */
FLINT_FORCE_INLINE __m512i
redc52_2(__m512i lo, __m512i hi, const redc52_consts * C)
{
    __m512i r = redc52_step(lo, _mm512_add_epi64(hi, _mm512_srli_epi64(lo, 52)), C);

    r = redc52_step(r, _mm512_srli_epi64(r, 52), C);

    return _mm512_mask_sub_epi64(r, _mm512_cmpge_epu64_mask(r, C->n), r, C->n);
}

/* as redc52_2 for signed planes: lo + 2^52 hi with |hi| < 2^61 (lo any
   word, read as signed); the shifts are arithmetic, and the result of the
   second step, in (-2^10, n + 2^10), gets one correction either way
   (n >= 2^11) */
FLINT_FORCE_INLINE __m512i
redc52_2_signed(__m512i lo, __m512i hi, const redc52_consts * C)
{
    __m512i r = redc52_step(lo, _mm512_add_epi64(hi, _mm512_srai_epi64(lo, 52)), C);

    r = redc52_step(r, _mm512_srai_epi64(r, 52), C);
    r = _mm512_mask_add_epi64(r, _mm512_movepi64_mask(r), r, C->n);

    return _mm512_mask_sub_epi64(r, _mm512_cmpge_epu64_mask(r, C->n), r, C->n);
}

#endif
