/*
    Copyright (C) 2010 William Hart
    Copyright (C) 2021 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "nmod.h"
#include "nmod_vec.h"
#include "nmod_poly.h"
#include "impl.h"

/* the dispatch after the IFMA kernel and the Karatsuba (see impl.h) */
FLINT_STATIC_NOINLINE void
_nmod_poly_mullow_other(nn_ptr res, nn_srcptr poly1, slong len1,
                             nn_srcptr poly2, slong len2, slong n, nmod_t mod)
{
    slong bits;
    int squaring, rows, one_word;

    len1 = FLINT_MIN(len1, n);
    len2 = FLINT_MIN(len2, n);

    squaring = (poly1 == poly2 && len1 == len2);

    /* rows of length len1 down to n - len2 + 1 (see impl.h); when the
       classical code accumulates in one word, only for len2 <= 4, as in
       _nmod_poly_mul */
    one_word = 2 * NMOD_BITS(mod) + FLINT_BIT_COUNT(len2) <= FLINT_BITS;
    rows = _nmod_poly_want_rows(n - len2 + 1, len2, _NMOD_POLY_ROWS_RATIO(mod), mod)
                && !squaring && (!one_word || len2 <= 4);

    if (len2 <= 5)
    {
        if (rows)
            _nmod_poly_mulmid_rows(res, poly1, len1, poly2, len2, 0, n, mod);
        else
            _nmod_poly_mullow_classical(res, poly1, len1, poly2, len2, n, mod);
        return;
    }

    if (n == len1 + len2 - 1)
    {
        _nmod_poly_mul(res, poly1, len1, poly2, len2, mod);
        return;
    }

    /* as in _nmod_poly_mul, fft_small needs at least 12 coefficients */
    if (FLINT_MIN(len1, len2) >= 12
            && _nmod_poly_mullow_want_fft_small(len1, len2, n, squaring, mod))
    {
        _nmod_poly_mullow_fft_small(res, poly1, len1, poly2, len2, n, mod);
        return;
    }

    bits = NMOD_BITS(mod);

    /* the classical code below n = 10 + b^2/10, and when it accumulates
       in one word, from 16 bits at any length below fft_small (KS computes
       the whole product; 1.3-2.5x from 20 bits) and below for len2 < c(b)
       (see _nmod_poly_one_word_cutoff). With NEON, on the M4 KS wins from
       n = 8-14 below 24 bits, and for len2 from 6 below 16 bits, from 7
       above (Nov 2026): there the classical code only for n < 10, or
       len2 < 6 below 16 bits and len2 < 7 from 16 bits; above 32 bits
       always, up to fft_small */
    if (rows)
        _nmod_poly_mulmid_rows(res, poly1, len1, poly2, len2, 0, n, mod);
    else if (_NMOD_POLY_NEON
             ? (bits > 32 || n < (bits < 24 ? 10 : 10 + bits * bits / 10)
                || (bits < 24 && len2 < (bits < 16 ? 6 : 7)))
             : (n < 10 + bits * bits / 10
                || (one_word && (bits >= 16
                                 || len2 < _nmod_poly_one_word_cutoff(bits)))))
        _nmod_poly_mullow_classical(res, poly1, len1, poly2, len2, n, mod);
    else
        _nmod_poly_mullow_KS(res, poly1, len1, poly2, len2, n, mod);
}

/* as in _nmod_poly_mul, for len1, len2 <= n */
FLINT_STATIC_NOINLINE void
_nmod_poly_mullow_kernels_n(nn_ptr res, nn_srcptr poly1, slong len1,
                            nn_srcptr poly2, slong len2, slong n, nmod_t mod)
{
    int kind = _nmod_poly_product_kind(poly1, len1, poly2, len2, 0, n);

    switch (_nmod_poly_dispatch_n(len1, len2, n, kind, mod))
    {
        case _NMOD_POLY_DISPATCH_KARATSUBA:
            _nmod_poly_mulmid_karatsuba(res, poly1, len1, poly2, len2, 0, n, mod);
            break;
        case _NMOD_POLY_DISPATCH_IFMA:
            _nmod_poly_mulmid_ifma_ptr(res, poly1, len1, poly2, len2, 0, n, &mod);
            break;
        default:
            _nmod_poly_mullow_other(res, poly1, len1, poly2, len2, n, mod);
    }
}

FLINT_STATIC_NOINLINE void
_nmod_poly_mullow_kernels(nn_ptr res, nn_srcptr poly1, slong len1,
                          nn_srcptr poly2, slong len2, slong n, nmod_t mod)
{
    int kind = _nmod_poly_product_kind(poly1, len1, poly2, len2, 0, n);

    switch (_nmod_poly_dispatch(len1, len2, n, kind, NMOD_BITS(mod)))
    {
        case _NMOD_POLY_DISPATCH_IFMA:
            _nmod_poly_mulmid_ifma(res, poly1, len1, poly2, len2, 0, n, mod);
            break;
        case _NMOD_POLY_DISPATCH_KARATSUBA:
            _nmod_poly_mulmid_karatsuba(res, poly1, len1, poly2, len2, 0, n, mod);
            break;
        case _NMOD_POLY_DISPATCH_BY_N:
            _nmod_poly_mullow_kernels_n(res, poly1, len1, poly2, len2, n, mod);
            break;
        default:
            _nmod_poly_mullow_other(res, poly1, len1, poly2, len2, n, mod);
    }
}

void _nmod_poly_mullow(nn_ptr res, nn_srcptr poly1, slong len1,
                             nn_srcptr poly2, slong len2, slong n, nmod_t mod)
{
    slong s = FLINT_MIN(len2, n);

    /* the shortest products at once to the classical code, as in
       _nmod_poly_mul: the rows need rows of 2 len2 coefficients (here
       n - len2 + 1); and the balanced low products of up to 5-11
       coefficients, but low squares with IFMA, and with NEON of 11 below
       21 bits (see impl.h) */
    if (s <= 2 || (s <= 5 && n < 3 * s - 1
                   && (s < 4 || NMOD_BITS(mod) < FLINT_BITS))
            || (n <= len2 && n <= _NMOD_POLY_LOW_CLASSICAL_MAX_LEN(NMOD_BITS(mod))
                && !((NMOD_POLY_HAVE_IFMA
                      || (_NMOD_POLY_NEON && n == 11 && NMOD_BITS(mod) <= 20))
                     && poly1 == poly2 && len1 == len2)))
    {
        _nmod_poly_mullow_classical(res, poly1, FLINT_MIN(len1, n), poly2,
                                    s, n, mod);
        return;
    }

    /* low squares (see impl.h) */
    if (poly1 == poly2 && len1 == len2)
    {
        slong l = FLINT_MIN(len1, n), bits = NMOD_BITS(mod);
        int ks = (!NMOD_POLY_HAVE_IFMA && !_NMOD_POLY_NEON && bits <= 12);

        if (_nmod_poly_lowsqr_classical(l, bits))
        {
            _nmod_poly_mullow_classical(res, poly1, l, poly1, l, n, mod);
            return;
        }
#if FLINT_HAVE_FFT_SMALL
        if (_nmod_poly_lowsqr_fft_small(l, bits))
        {
            _nmod_poly_mullow_fft_small(res, poly1, l, poly1, l, n, mod);
            return;
        }
#endif
#if NMOD_POLY_HAVE_IFMA
        if (bits <= 20 && l < FLINT_NMOD_POLY_IFMA_LOWSQR_MIN_LEN
                && n < 2 * l - 1)
        {
            _nmod_poly_mullow_classical(res, poly1, l, poly1, l, n, mod);
            return;
        }
        if (bits == 52 && l >= 6 && n < 2 * l - 1
                && l < _nmod_poly_ifma_min_len(l, n, bits, _NMOD_POLY_KIND_LOW))
        {
            _nmod_poly_mulmid_ifma_ptr(res, poly1, l, poly1, l, 0, n, &mod);
            return;
        }
#else
        if (FLINT_NMOD_POLY_KARA_AVX512_RULES && !_NMOD_POLY_NEON
                && (bits == 31 || bits == 32) && l >= 12 && l <= 13
                && n < 2 * l - 1)
        {
            _nmod_poly_mullow_KS(res, poly1, l, poly1, l, n, mod);
            return;
        }
        if (ks && l >= 20 && n < 2 * l - 1
                && l <= (FLINT_NMOD_POLY_KARA_AVX512_RULES
                         ? ((bits <= 8) ? 28 : 24) : (bits <= 8) ? 25 : 0))
        {
            _nmod_poly_mullow_KS(res, poly1, l, poly1, l, n, mod);
            return;
        }
        if (FLINT_NMOD_POLY_KARA_AVX512_RULES && !_NMOD_POLY_NEON
                && l == 17 && bits >= 14 && bits <= 30 && n < 2 * l - 1)
        {
            _nmod_poly_mullow_classical(res, poly1, l, poly1, l, n, mod);
            return;
        }
#if _NMOD_POLY_NEON
        if (bits >= 8 && bits <= 20 && l >= 11 && l <= 17 && n < 2 * l - 1)
        {
            _nmod_poly_mulmid_karatsuba(res, poly1, l, poly1, l, 0, n, mod);
            return;
        }
#endif
#endif
        /* from 128 (see impl.h; with KS, from 33), and not for
           l = 2^k + 1 up to 1025 (with KS, up to 513) */
        if (l >= (ks ? 33 : 128) && (((l - 1) & (l - 2)) != 0
                                     || l > (ks ? 513 : 1025))
                && _NMOD_POLY_HAVE_KERNELS
                && (!NMOD_POLY_HAVE_IFMA
                    || l > FLINT_NMOD_POLY_IFMA_LOW_MAX_LEN(bits))
                && (ks || _nmod_poly_mullow_want_fft_small(l, l, 2 * l - 1, 1, mod)))
        {
            slong q = (3 * l) / 4;

            if (!_nmod_poly_kernels_take(l, l, 2 * l - 1,
                                         _NMOD_POLY_KIND_SQR, mod)
                    && (ks || !_nmod_poly_kernels_take(q, q, 2 * q - 1,
                                                 _NMOD_POLY_KIND_SQR, mod)))
            {
                _nmod_poly_mullow_other(res, poly1, l, poly1, l, n, mod);
                return;
            }
        }
    }

    /* as in _nmod_poly_mul */
    if (!_NMOD_POLY_HAVE_KERNELS
            || (s < _NMOD_POLY_DISPATCH_MIN_LEN(NMOD_BITS(mod))
                && !_nmod_poly_karatsuba_from_8(s, n,
                    _nmod_poly_product_kind(poly1, len1, poly2, len2, 0, n),
                    NMOD_BITS(mod))))
        _nmod_poly_mullow_other(res, poly1, len1, poly2, len2, n, mod);
    else
        _nmod_poly_mullow_kernels(res, poly1, FLINT_MIN(len1, n), poly2,
                                  FLINT_MIN(len2, n), n, mod);
}

void nmod_poly_mullow(nmod_poly_t res,
              const nmod_poly_t poly1, const nmod_poly_t poly2, slong trunc)
{
    slong len1, len2, len_out;

    len1 = poly1->length;
    len2 = poly2->length;

    len_out = poly1->length + poly2->length - 1;
    if (trunc > len_out)
        trunc = len_out;

    if (len1 == 0 || len2 == 0 || trunc == 0)
    {
        nmod_poly_zero(res);
        return;
    }

    if (res == poly1 || res == poly2)
    {
        nmod_poly_t temp;

        nmod_poly_init2(temp, poly1->mod.n, trunc);

        if (len1 >= len2)
            _nmod_poly_mullow(temp->coeffs, poly1->coeffs, len1,
                           poly2->coeffs, len2, trunc, poly1->mod);
        else
            _nmod_poly_mullow(temp->coeffs, poly2->coeffs, len2,
                           poly1->coeffs, len1, trunc, poly1->mod);

        nmod_poly_swap(temp, res);
        nmod_poly_clear(temp);
    } else
    {
        nmod_poly_fit_length(res, trunc);

        if (len1 >= len2)
            _nmod_poly_mullow(res->coeffs, poly1->coeffs, len1,
                           poly2->coeffs, len2, trunc, poly1->mod);
        else
            _nmod_poly_mullow(res->coeffs, poly2->coeffs, len2,
                           poly1->coeffs, len1, trunc, poly1->mod);
    }

    res->length = trunc;
    _nmod_poly_normalise(res);
}
