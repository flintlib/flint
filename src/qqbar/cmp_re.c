/*
    Copyright (C) 2020 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpq.h"
#include "fmpz_poly.h"
#include "qqbar.h"
#include "qqbar/impl.h"

/*
    The number whose part is the exact midpoint of p (imaginary if imag).
    p may be a part of the stored enclosure of d: the midpoint is read into
    integers before d is written.
*/
void
_qqbar_from_exact_part(qqbar_t d, const arb_t p, int imag)
{
    fmpz_t m, k;

    fmpz_init(m);
    fmpz_init(k);
    arf_get_fmpz_2exp(m, k, arb_midref(p));
    if (imag)
    {
        qqbar_i(d);
        qqbar_mul_fmpz(d, d, m);
    }
    else
    {
        qqbar_set_fmpz(d, m);
    }
    qqbar_mul_2exp_si(d, d, fmpz_get_si(k));
    fmpz_clear(m);
    fmpz_clear(k);
}

/*
    Returns 1 and sets res to the comparison of the part of x with that of y
    when one of the two parts p1, p2 (of enclosures of x and y) is found
    exact, and 0 otherwise. An exact part of an enclosure is the part of the
    number, so the comparison is the sign of the part of the other number
    minus a dyadic: a subtraction of degree at most twice the degree of that
    number, where the subtraction of the two numbers has up to the product of
    the degrees.
*/
int
_qqbar_cmp_detect_dyadic(int * res, const qqbar_t x, const qqbar_t y, arb_t p1, arb_t p2, slong wp, int imag)
{
    qqbar_t d, u;
    int found = 0;

    _qqbar_enclosure_detect_dyadic(p1, x, wp, QQBAR_DEFAULT_PREC, imag);
    if (arb_is_exact(p1))
    {
        qqbar_init(d);
        qqbar_init(u);
        _qqbar_from_exact_part(d, p1, imag);
        qqbar_sub(u, d, y);
        *res = imag ? qqbar_sgn_im(u) : qqbar_sgn_re(u);
        qqbar_clear(d);
        qqbar_clear(u);
        return 1;
    }

    _qqbar_enclosure_detect_dyadic(p2, y, wp, QQBAR_DEFAULT_PREC, imag);
    if (arb_is_exact(p2))
    {
        qqbar_init(d);
        qqbar_init(u);
        _qqbar_from_exact_part(d, p2, imag);
        qqbar_sub(u, x, d);
        *res = imag ? qqbar_sgn_im(u) : qqbar_sgn_re(u);
        qqbar_clear(d);
        qqbar_clear(u);
        found = 1;
    }

    return found;
}

int
qqbar_cmp_re(const qqbar_t x, const qqbar_t y)
{
    slong prec;
    acb_t z1, z2;
    int res, both_real;

    /* An exact part of an enclosure is the part of the number, and two
       equal points never separate by refinement. */
    if (!arb_overlaps(acb_realref(QQBAR_ENCLOSURE(x)), acb_realref(QQBAR_ENCLOSURE(y))) ||
        (arb_is_exact(acb_realref(QQBAR_ENCLOSURE(x))) &&
         arb_is_exact(acb_realref(QQBAR_ENCLOSURE(y)))))
    {
        return arf_cmp(arb_midref(acb_realref(QQBAR_ENCLOSURE(x))),
                       arb_midref(acb_realref(QQBAR_ENCLOSURE(y))));
    }

    if (qqbar_sgn_re(y) == 0)
        return qqbar_sgn_re(x);

    if (qqbar_sgn_re(x) == 0)
        return -qqbar_sgn_re(y);

    if (qqbar_degree(x) == 1 && qqbar_degree(y) == 1)
    {
        /* Reversed order since the signs are reversed */
        return _fmpq_cmp(QQBAR_COEFFS(y), QQBAR_COEFFS(y) + 1,
                         QQBAR_COEFFS(x), QQBAR_COEFFS(x) + 1);
    }

    /* Likely complex conjugates */
    if (fmpz_poly_equal(QQBAR_POLY(x), QQBAR_POLY(y)))
    {
        qqbar_t t;

        /* Complex conjugate quadratics */
        if (qqbar_degree(x) == 2 &&
            !arb_overlaps(acb_imagref(QQBAR_ENCLOSURE(x)), acb_imagref(QQBAR_ENCLOSURE(y))))
            return 0;

        qqbar_init(t);
        qqbar_conj(t, y);
        res = qqbar_equal(x, t);
        qqbar_clear(t);
        if (res == 1)
            return 0;
    }

    /* Subtraction is a scalar operation and will be quick */
    if ((qqbar_degree(x) == 1 || qqbar_degree(y) == 1))
    {
        qqbar_t t;
        qqbar_init(t);
        qqbar_sub(t, x, y);

        res = qqbar_sgn_re(t);

        qqbar_clear(t);
        return res;
    }

    acb_init(z1);
    acb_init(z2);

    acb_set(z1, QQBAR_ENCLOSURE(x));
    acb_set(z2, QQBAR_ENCLOSURE(y));

    both_real = -1;
    res = 0;
    for (prec = QQBAR_DEFAULT_PREC; ; prec *= 2)
    {
        _qqbar_enclosure_raw(z1, QQBAR_POLY(x), z1, prec);
        _qqbar_enclosure_raw(z2, QQBAR_POLY(y), z2, prec);

        if (!arb_overlaps(acb_realref(z1), acb_realref(z2)))
        {
            res = arf_cmp(arb_midref(acb_realref(z1)), arb_midref(acb_realref(z2)));
            break;
        }

        if (both_real == -1)
            both_real = qqbar_is_real(x) && qqbar_is_real(y);

        /* Force an exact computation (may be slow) */
        /* Todo: tune the cutoff based on degrees, bit sizes. */
        /* Todo: use the improved closures we have computed. */
        /* Todo: when is it better to compute and compare the real
           parts?  */
        if (!both_real && prec >= 4 * QQBAR_DEFAULT_PREC)
        {
            if (!_qqbar_cmp_detect_dyadic(&res, x, y, acb_realref(z1), acb_realref(z2), prec, 0))
            {
                qqbar_t t;
                qqbar_init(t);
                qqbar_sub(t, x, y);
                res = qqbar_sgn_re(t);
                qqbar_clear(t);
            }
            break;
        }
    }

    acb_clear(z1);
    acb_clear(z2);

    return res;
}
