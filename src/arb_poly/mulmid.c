/*
    Copyright (C) 2012, 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "arb_poly.h"

/* Largest midpoint bit size (at most cap) of a vector, and its relative
   accuracy: the exponent of the largest midpoint minus the exponent of
   the largest radius (ARF_PREC_EXACT if all entries are exact). */
static void
_arb_vec_bits_acc(slong * bits, slong * acc, arb_srcptr x, slong len, slong cap)
{
    slong i, b = 0, t;
    arf_srcptr mmax = NULL;
    mag_srcptr rmax = NULL;

    for (i = 0; i < len; i++)
    {
        t = arf_bits(arb_midref(x + i));
        b = FLINT_MAX(b, t);

        if (!arf_is_zero(arb_midref(x + i)) &&
            (mmax == NULL || arf_cmpabs(arb_midref(x + i), mmax) > 0))
            mmax = arb_midref(x + i);

        if (!mag_is_zero(arb_radref(x + i)) &&
            (rmax == NULL || mag_cmp(arb_radref(x + i), rmax) > 0))
            rmax = arb_radref(x + i);
    }

    *bits = FLINT_MIN(b, cap);

    if (rmax == NULL)
        *acc = ARF_PREC_EXACT;
    else if (mmax == NULL || !arf_is_finite(mmax) || mag_is_inf(rmax))
        *acc = 0;
    else
        *acc = arf_abs_bound_lt_2exp_si(mmax) - (slong) mag_get_d_log2_approx(rmax);
}

/*
    Whether the block algorithm (fmpz_poly: Karatsuba, Toom, Kronecker
    substitution, FFT) should be used instead of the classical product
    for the coefficients nlo <= k < nhi of a product, for prec > 2 limbs.
    Cost model, with T the number of coefficient products of the classical
    algorithm (the pairs i + j in [nlo, nhi)) and L = len1 + len2 (the
    lengths reduced to nhi):

      classical ~ T M(lo', hi') ~ T hi' sqrt(lo'),
      block     ~ L (B1 + B2)  (well-scaled input; see below otherwise),

    where B1, B2 are the largest midpoint sizes of the inputs (at most
    prec) and lo' <= hi' are B1, B2 further capped at the relative
    accuracy of the less accurate input (largest midpoint against largest
    radius) plus 64 bits, since the classical algorithm (arb_dot) skips
    the bits that are below the radii while the block algorithm multiplies
    the full midpoints. The block algorithm is used when
    (T hi')^2 lo' >= (C L (B1 + B2))^2, with C = 96 for products and
    squares; for full-size inputs this reduces to T sqrt(prec) >= 2 C L.
    For input that the block algorithm splits into several blocks (poorly
    scaled coefficients), L (B1 + B2) is replaced by the sum over pairs of
    blocks computed from the same decomposition, which is larger, and the
    classical cost is divided by 1 + log2(nb) / 2 for nb blocks, as
    measured for piecewise-scaled input (arb_dot skips the products that
    are negligible against the largest ones).
    Fitted to the measured crossovers of balanced, truncated,
    len x 4 len and squared products with lengths 2 to 4096 and precisions
    from 192 to 2^18 bits, with full-size coefficients (uniform and
    geometrically spread magnitudes), exact small-integer coefficients of
    64 to 16384 bits in one or both inputs, and small coefficients with
    radii: on these shapes the choice is 2.2% slower than the faster
    method on average (worst 3.9 times, near a crossover), against 2.1
    times on average for the previous rule, which depended only on prec
    (q prec^0.57 >= 330 with q = T / L). On 495 random validation shapes
    (lengths 2 to 300, precisions 192 to 2^17 bits, all coefficient
    kinds) it is 2.6% slower than the faster method on average (worst
    2.7 times) and 0.5% slower in total time, against 30%, 53 times and
    15% for the previous rule. Since
    hi' sqrt(lo') / (B1 + B2) < sqrt(prec), products with
    T^2 prec < (C L)^2 are classical without scanning the inputs.
*/
/* the number of pairs (i, j), i < a, j < b, a <= b, with i + j < k */
static double
_mul_pairs_below(slong a, slong b, slong k)
{
    double t;

    if (k <= 0)
        return 0.0;
    if (k <= a)
        return 0.5 * (double) k * (double) (k + 1);
    if (k <= b)
        return 0.5 * (double) a * (double) (a + 1) + (double) (k - a) * (double) a;
    if (k >= a + b - 1)
        return (double) a * (double) b;
    t = (double) (a + b - 1 - k);
    return (double) a * (double) b - 0.5 * t * (t + 1.0);
}

int
_arb_poly_mulmid_use_block(arb_srcptr poly1, slong len1,
    arb_srcptr poly2, slong len2, slong nlo, slong nhi, slong prec)
{
    double T, L, t, C = 96.0;
    slong B1, B2, a1, a2, pa, lo, hi;

    len1 = FLINT_MIN(len1, nhi);
    len2 = FLINT_MIN(len2, nhi);
    nhi = FLINT_MIN(nhi, len1 + len2 - 1);

    if (len1 <= 1 || len2 <= 1 || nlo >= nhi)
        return 0;

    T = _mul_pairs_below(FLINT_MIN(len1, len2), FLINT_MAX(len1, len2), nhi)
      - _mul_pairs_below(FLINT_MIN(len1, len2), FLINT_MAX(len1, len2), nlo);
    L = (double) (len1 + len2);

    if (T * T * (double) prec < (C * L) * (C * L))
        return 0;

    _arb_vec_bits_acc(&B1, &a1, poly1, len1, prec);
    if (poly1 == poly2)
    {
        B2 = B1;
        a2 = a1;
    }
    else
    {
        _arb_vec_bits_acc(&B2, &a2, poly2, len2, prec);
    }

    if (B1 == 0 || B2 == 0)
        return 0;

    pa = FLINT_MIN(a1, a2);
    pa = (pa >= prec - 64) ? prec : FLINT_MAX(pa, 0) + 64;
    /* (a classical coefficient product costs at least one limb) */
    lo = FLINT_MAX(FLINT_MIN(FLINT_MIN(B1, B2), pa), FLINT_BITS);
    hi = FLINT_MAX(FLINT_MIN(FLINT_MAX(B1, B2), pa), FLINT_BITS);

    /* the block algorithm multiplies all pairs of blocks: with blocks of
       lengths l_u, l_v and heights H_u, H_v, the cost is about
       sum (l_u + l_v)(H_u + H_v), which is L (B1 + B2) for well-scaled
       input (one block each, heights about B1, B2) */
    {
        fmpz_t scale;
        slong nb1, nb2;
        double H1, H2, lH1, lH2;

        fmpz_init(scale);
        _arb_poly_get_scale(scale, poly1, len1, poly2, len2);
        _arb_vec_block_stats(&nb1, &H1, &lH1, poly1, len1, scale, prec);
        if (poly1 == poly2)
        {
            nb2 = nb1; H2 = H1; lH2 = lH1;
        }
        else
        {
            _arb_vec_block_stats(&nb2, &H2, &lH2, poly2, len2, scale, prec);
        }
        fmpz_clear(scale);

        t = C * ((double) nb2 * lH1 + (double) len1 * H2
               + H1 * (double) len2 + (double) nb1 * lH2);

        /* the classical algorithm in turn skips most products between
           blocks of very different magnitudes: measured, its cost drops
           by about 1 + log2(nb) / 2 */
        t *= 1.0 + 0.5 * (FLINT_BIT_COUNT(FLINT_MAX(nb1, nb2)) - 1);
    }

    return (T * (double) hi) * (T * (double) hi) * (double) lo >= t * t;
}

void
_arb_poly_mulmid(arb_ptr res,
    arb_srcptr poly1, slong len1,
    arb_srcptr poly2, slong len2, slong nlo, slong nhi, slong prec)
{
    /* coefficients beyond nhi do not contribute */
    len1 = FLINT_MIN(len1, nhi);
    len2 = FLINT_MIN(len2, nhi);

    if (prec > 2 * FLINT_BITS)
    {
        if (_arb_poly_mulmid_use_block(poly1, len1, poly2, len2, nlo, nhi, prec))
            _arb_poly_mulmid_block(res, poly1, len1, poly2, len2, nlo, nhi, prec);
        else
            _arb_poly_mulmid_classical(res, poly1, len1, poly2, len2, nlo, nhi, prec);
    }
    else if (2 * FLINT_MIN(len1, len2) <= 110 || nhi <= 110)
    {
        /* prec <= 2 limbs */
        _arb_poly_mulmid_classical(res, poly1, len1, poly2, len2, nlo, nhi, prec);
    }
    else
    {
        _arb_poly_mulmid_block(res, poly1, len1, poly2, len2, nlo, nhi, prec);
    }
}

void
arb_poly_mulmid(arb_poly_t res, const arb_poly_t poly1,
              const arb_poly_t poly2, slong nlo, slong nhi, slong prec)
{
    slong xlen, ylen, zlen;

    xlen = poly1->length;
    ylen = poly2->length;

    if (xlen == 0 || ylen == 0 || nlo >= FLINT_MIN(nhi, xlen + ylen - 1))
    {
        arb_poly_zero(res);
        return;
    }

    nhi = FLINT_MIN(nhi, xlen + ylen - 1);
    zlen = nhi - nlo;

    if (res == poly1 || res == poly2)
    {
        arb_poly_t tmp;
        arb_poly_init2(tmp, zlen);
        _arb_poly_mulmid(tmp->coeffs, poly1->coeffs, xlen,
            poly2->coeffs, ylen, nlo, nhi, prec);
        arb_poly_swap(res, tmp);
        arb_poly_clear(tmp);
    }
    else
    {
        arb_poly_fit_length(res, zlen);
        _arb_poly_mulmid(res->coeffs, poly1->coeffs, xlen,
            poly2->coeffs, ylen, nlo, nhi, prec);
    }

    _arb_poly_set_length(res, zlen);
    _arb_poly_normalise(res);
}
