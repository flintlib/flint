/*
    Copyright (C) 2012 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "acb_poly.h"

/* Largest midpoint bit size of the parts (at most cap) of a vector, and
   its relative accuracy: the exponent of the largest midpoint part minus
   the exponent of the largest radius (ARF_PREC_EXACT if exact). */
static void
_acb_vec_bits_acc(slong * bits, slong * acc, acb_srcptr x, slong len, slong cap)
{
    slong i, j, b = 0, t;
    arf_srcptr mmax = NULL;
    mag_srcptr rmax = NULL;

    for (i = 0; i < len; i++)
    {
        for (j = 0; j < 2; j++)
        {
            arb_srcptr y = j ? acb_imagref(x + i) : acb_realref(x + i);

            t = arf_bits(arb_midref(y));
            b = FLINT_MAX(b, t);

            if (!arf_is_zero(arb_midref(y)) &&
                (mmax == NULL || arf_cmpabs(arb_midref(y), mmax) > 0))
                mmax = arb_midref(y);

            if (!mag_is_zero(arb_radref(y)) &&
                (rmax == NULL || mag_cmp(arb_radref(y), rmax) > 0))
                rmax = arb_radref(y);
        }
    }

    *bits = FLINT_MIN(b, cap);

    if (rmax == NULL)
        *acc = ARF_PREC_EXACT;
    else if (mmax == NULL || !arf_is_finite(mmax) || mag_is_inf(rmax))
        *acc = 0;
    else
        *acc = arf_abs_bound_lt_2exp_si(mmax) - (slong) mag_get_d_log2_approx(rmax);
}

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

/*
    Chooses the algorithm for the coefficients nlo <= k < nhi of a
    product: ACB_POLY_MULMID_FMPZI (one Gaussian integer product, which
    refuses poorly scaled input, in which case *fallback is the method
    to use instead), ACB_POLY_MULMID_TRANSPOSE (four real products, each
    dispatched by _arb_poly_mulmid) or ACB_POLY_MULMID_CLASSICAL. Cost
    model as for _arb_poly_mulmid_use_block: with T the number of
    coefficient products of the classical algorithm in the window,

      classical ~ T hi' sqrt(lo'),
      fmpzi, transpose ~ K = sum over pairs of blocks (l_u + l_v)(H_u + H_v),

    where lo' <= hi' are the largest midpoint sizes of the inputs (both
    parts, at most prec), capped at the relative accuracy of the less
    accurate input plus 64 bits and floored at one limb, and the blocks of
    lengths l and heights H are those of the common-exponent decomposition
    of the midpoints (one block of height about the coefficient size for
    well-scaled input, where K = (len1 + len2)(B1 + B2)); the classical
    cost is divided by 1 + log2(nb) / 2 for nb blocks. fmpzi is used
    for single blocks when (T hi')^2 lo' >= (C_f K)^2, otherwise the
    transposed algorithm when (T hi')^2 lo' >= (C_t K)^2.

    Fitted constants: C_f = 63, C_t = 126, on 2200 random shapes
    (balanced, low, len x 4 len, square and middle products, lengths 2 to
    256, precisions 32 to 2^18 bits, with full-size, real-only, exact
    small Gaussian integer, low-accuracy, geometrically and randomly
    scaled coefficients): the choice is 3.3% slower than the fastest of
    the three algorithms on average (worst 4.4 times, near a crossover)
    and 1.7% slower in total time, against 19%, 464 times and 15% above
    192 bits, and 8%, 3.7 times and 12% below, for the previous rule
    (fmpzi when q prec^0.57 >= 240 with q = T / L, otherwise length
    cutoffs between classical and transposed multiplication).
*/
int
_acb_poly_mulmid_method(int * fallback, acb_srcptr poly1, slong len1,
    acb_srcptr poly2, slong len2, slong nlo, slong nhi, slong prec)
{
    double T, L, t, X, Cf = 63.0, Ct = 126.0;
    slong B1, B2, a1, a2, pa, lo, hi, nb1, nb2;
    double H1, H2, lH1, lH2;
    fmpz_t scale;

    *fallback = ACB_POLY_MULMID_CLASSICAL;

    len1 = FLINT_MIN(len1, nhi);
    len2 = FLINT_MIN(len2, nhi);
    nhi = FLINT_MIN(nhi, len1 + len2 - 1);

    if (len1 <= 1 || len2 <= 1 || nlo >= nhi)
        return ACB_POLY_MULMID_CLASSICAL;

    T = _mul_pairs_below(FLINT_MIN(len1, len2), FLINT_MAX(len1, len2), nhi)
      - _mul_pairs_below(FLINT_MIN(len1, len2), FLINT_MAX(len1, len2), nlo);
    L = (double) (len1 + len2);

    /* the cost ratio is below T sqrt(prec) / L */
    if (T * T * (double) FLINT_MAX(prec, FLINT_BITS) < (FLINT_MIN(Cf, Ct) * L) * (FLINT_MIN(Cf, Ct) * L))
        return ACB_POLY_MULMID_CLASSICAL;

    _acb_vec_bits_acc(&B1, &a1, poly1, len1, prec);
    if (poly1 == poly2)
    {
        B2 = B1;
        a2 = a1;
    }
    else
    {
        _acb_vec_bits_acc(&B2, &a2, poly2, len2, prec);
    }

    if (B1 == 0 || B2 == 0)
        return ACB_POLY_MULMID_CLASSICAL;

    pa = FLINT_MIN(a1, a2);
    pa = (pa >= prec - 64) ? prec : FLINT_MAX(pa, 0) + 64;
    lo = FLINT_MAX(FLINT_MIN(FLINT_MIN(B1, B2), pa), FLINT_BITS);
    hi = FLINT_MAX(FLINT_MIN(FLINT_MAX(B1, B2), pa), FLINT_BITS);
    X = (T * (double) hi) * (T * (double) hi) * (double) lo;

    fmpz_init(scale);
    _acb_poly_get_scale(scale, poly1, len1, poly2, len2);
    _acb_vec_block_stats(&nb1, &H1, &lH1, poly1, len1, scale, prec);
    if (poly1 == poly2)
    {
        nb2 = nb1; H2 = H1; lH2 = lH1;
    }
    else
    {
        _acb_vec_block_stats(&nb2, &H2, &lH2, poly2, len2, scale, prec);
    }
    fmpz_clear(scale);

    t = (double) nb2 * lH1 + (double) len1 * H2 + H1 * (double) len2 + (double) nb1 * lH2;
    t *= 1.0 + 0.5 * (FLINT_BIT_COUNT(FLINT_MAX(nb1, nb2)) - 1);

    if (X >= (Ct * t) * (Ct * t))
        *fallback = ACB_POLY_MULMID_TRANSPOSE;

    if (nb1 == 1 && nb2 == 1 && X >= (Cf * t) * (Cf * t))
        return ACB_POLY_MULMID_FMPZI;

    return *fallback;
}

void
_acb_poly_mulmid(acb_ptr res,
    acb_srcptr poly1, slong len1,
    acb_srcptr poly2, slong len2, slong nlo, slong nhi, slong prec)
{
    int method, fallback;

    /* coefficients beyond nhi do not contribute */
    len1 = FLINT_MIN(len1, nhi);
    len2 = FLINT_MIN(len2, nhi);

    method = _acb_poly_mulmid_method(&fallback, poly1, len1, poly2, len2, nlo, nhi, prec);

    if (method == ACB_POLY_MULMID_FMPZI)
    {
        if (_acb_poly_mulmid_fmpzi(res, poly1, len1, poly2, len2, nlo, nhi, prec))
            return;
        method = fallback;
    }

    if (method == ACB_POLY_MULMID_TRANSPOSE)
        _acb_poly_mulmid_transpose(res, poly1, len1, poly2, len2, nlo, nhi, prec);
    else
        _acb_poly_mulmid_classical(res, poly1, len1, poly2, len2, nlo, nhi, prec);
}

void
acb_poly_mulmid(acb_poly_t res, const acb_poly_t poly1,
              const acb_poly_t poly2, slong nlo, slong nhi, slong prec)
{
    slong xlen, ylen, zlen;

    xlen = poly1->length;
    ylen = poly2->length;

    if (xlen == 0 || ylen == 0 || nlo >= FLINT_MIN(nhi, xlen + ylen - 1))
    {
        acb_poly_zero(res);
        return;
    }

    nhi = FLINT_MIN(nhi, xlen + ylen - 1);
    zlen = nhi - nlo;

    if (res == poly1 || res == poly2)
    {
        acb_poly_t tmp;
        acb_poly_init2(tmp, zlen);
        _acb_poly_mulmid(tmp->coeffs, poly1->coeffs, xlen,
            poly2->coeffs, ylen, nlo, nhi, prec);
        acb_poly_swap(res, tmp);
        acb_poly_clear(tmp);
    }
    else
    {
        acb_poly_fit_length(res, zlen);
        _acb_poly_mulmid(res->coeffs, poly1->coeffs, xlen,
            poly2->coeffs, ylen, nlo, nhi, prec);
    }

    _acb_poly_set_length(res, zlen);
    _acb_poly_normalise(res);
}
