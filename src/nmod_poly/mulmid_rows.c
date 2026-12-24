/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "nmod_vec.h"
#include "nmod_poly.h"
#include "impl.h"

/*
    Lazy rows: on NEON, and on AVX2 without AVX-512 above 32 bits, rows of
    at least _NMOD_POLY_ROWS_LAZY_MIN_LEN coefficients accumulate with the
    lazy products by a scalar, in [0, 2n) (n < 2^(FLINT_BITS - 2)), and the
    outputs are corrected once at the end. Against the exact products, 3 to
    16 rows of 128 coefficients or more (Dec 2026): Apple M4
    1.01-1.40x, Meteor Lake 1.07-1.35x above 32 bits (one reading at 0.59)
    and 0.90-1.26x at 31-32 bits; shorter rows gave 0.71-1.48x on x86,
    mostly below 1 up to 50 bits. With AVX-512 the exact products stay:
    0.77-1.07x on Ice Lake, 0.83-1.13x on Cascade Lake, 0.92-1.25x on Zen 4.
    NMOD_VEC_SIMD_SCALAR_MAX_BITS(1) is 32 with the NEON kernels and 50 with
    the AVX2 ones without AVX-512 (nmod_vec.h).
*/
#define _NMOD_POLY_ROWS_LAZY_MIN_LEN 128

#if NMOD_VEC_SIMD_SCALAR_MAX_BITS(1) == 32
# define _NMOD_POLY_ROWS_LAZY(row_len, mod) \
    ((row_len) >= _NMOD_POLY_ROWS_LAZY_MIN_LEN && NMOD_BITS(mod) <= FLINT_BITS - 2)
#elif NMOD_VEC_SIMD_SCALAR_MAX_BITS(1) == 50
# define _NMOD_POLY_ROWS_LAZY(row_len, mod) \
    ((row_len) >= _NMOD_POLY_ROWS_LAZY_MIN_LEN && NMOD_BITS(mod) > 32 \
     && NMOD_BITS(mod) <= FLINT_BITS - 2)
#else
# define _NMOD_POLY_ROWS_LAZY(row_len, mod) 0
#endif

FLINT_FORCE_INLINE void
_mulmid_rows(nn_ptr res, nn_srcptr poly1, slong len1, nn_srcptr poly2,
             slong len2, slong nlo, slong nhi, nmod_t mod, int lazy)
{
    slong i, j, lo, hi;

    /* the first coefficient of poly2 whose row reaches coefficient nlo */
    j = FLINT_MAX(0, nlo - len1 + 1);
    hi = FLINT_MIN(j + len1, nhi);
    if (lazy)
        _nmod_vec_scalar_mul_nmod_lazy(res, poly1 + nlo - j, hi - nlo, poly2[j], mod);
    else
        _nmod_vec_scalar_mul_nmod(res, poly1 + nlo - j, hi - nlo, poly2[j], mod);
    _nmod_vec_zero(res + hi - nlo, nhi - hi);

    for (j++; j < FLINT_MIN(len2, nhi); j++)
    {
        lo = FLINT_MAX(j, nlo);
        hi = FLINT_MIN(j + len1, nhi);
        if (lazy)
            _nmod_vec_scalar_addmul_nmod_lazy(res + lo - nlo, poly1 + lo - j,
                                              hi - lo, poly2[j], mod);
        else
            _nmod_vec_scalar_addmul_nmod(res + lo - nlo, poly1 + lo - j,
                                         hi - lo, poly2[j], mod);
    }

    /* [0, 2n) to [0, n): one correction, cheaper than _nmod_vec_reduce */
    if (lazy)
        for (i = 0; i < nhi - nlo; i++)
            res[i] = (res[i] >= mod.n) ? res[i] - mod.n : res[i];
}

/*
    Coefficients nlo to nhi - 1 of the product, one scalar product of poly1
    per coefficient of poly2 (see _nmod_poly_want_rows in impl.h), lazy as
    above. Assumes len1, len2 >= 1 and 0 <= nlo < nhi <= len1 + len2 - 1,
    does not allow aliasing.
*/
void
_nmod_poly_mulmid_rows(nn_ptr res, nn_srcptr poly1, slong len1,
                       nn_srcptr poly2, slong len2, slong nlo, slong nhi, nmod_t mod)
{
    if (_NMOD_POLY_ROWS_LAZY(_nmod_poly_mulmid_rows_min_len(len1, len2, nlo, nhi), mod))
        _mulmid_rows(res, poly1, len1, poly2, len2, nlo, nhi, mod, 1);
    else
        _mulmid_rows(res, poly1, len1, poly2, len2, nlo, nhi, mod, 0);
}

/*
    The same when the sums of len2 products fit in one word
    (_nmod_poly_one_word): the rows accumulate without reduction, with
    _nmod_vec_nored_scalar_addmul_halflimb, and the outputs are reduced once
    at the end.
*/
void
_nmod_poly_mulmid_rows_one_word(nn_ptr res, nn_srcptr poly1, slong len1,
                       nn_srcptr poly2, slong len2, slong nlo, slong nhi, nmod_t mod)
{
    slong j, lo, hi;

    _nmod_vec_zero(res, nhi - nlo);

    for (j = FLINT_MAX(0, nlo - len1 + 1); j < FLINT_MIN(len2, nhi); j++)
    {
        lo = FLINT_MAX(j, nlo);
        hi = FLINT_MIN(j + len1, nhi);
        _nmod_vec_nored_scalar_addmul_halflimb(res + lo - nlo, poly1 + lo - j,
                                               hi - lo, poly2[j]);
    }

    _nmod_vec_reduce(res, res, nhi - nlo, mod);
}
