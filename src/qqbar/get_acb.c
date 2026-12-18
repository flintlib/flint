/*
    Copyright (C) 2020 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "qqbar.h"
#include "qqbar/impl.h"

/*
    Replaces the part p of an enclosure of x (the imaginary part if imag
    is set, otherwise the real part) by its exact value when that value is
    n 2^(-e) with n the only integer of p 2^e. The radius of p is below
    2^b, so with e <= -b - 2 the scaled ball has a radius below 1/4 and
    holds at most one integer; a dyadic value with denominator dividing
    2^e is then that integer. The candidate is checked by an exact
    subtraction, run only when n has at most prec significant bits, the
    number of significant bits a caller keeps (the rounding of
    qqbar_get_acb, the gate of the comparisons).
*/
void
_qqbar_enclosure_detect_dyadic(arb_t p, const qqbar_t x, slong wp, slong prec, int imag)
{
    arb_t t;
    arf_t r;
    fmpz_t n;
    slong b, e;

    if (arb_is_exact(p))
        return;

    arf_init_set_mag_shallow(r, arb_radref(p));
    b = arf_abs_bound_lt_2exp_si(r);
    e = FLINT_MIN(wp, -b - 2);

    arb_init(t);
    fmpz_init(n);

    arb_mul_2exp_si(t, p, e);
    if (arb_get_unique_fmpz(n, t) && !fmpz_is_zero(n) &&
        (slong) fmpz_bits(n) - (slong) fmpz_val2(n) <= prec)
    {
        qqbar_t u;
        qqbar_init(u);
        if (imag)
        {
            qqbar_i(u);
            qqbar_mul_fmpz(u, u, n);
        }
        else
        {
            qqbar_set_fmpz(u, n);
        }
        qqbar_mul_2exp_si(u, u, -e);
        qqbar_sub(u, x, u);
        if ((imag ? qqbar_sgn_im(u) : qqbar_sgn_re(u)) == 0)
        {
            arb_set_fmpz(p, n);
            arb_mul_2exp_si(p, p, -e);
        }
        qqbar_clear(u);
    }

    arb_clear(t);
    fmpz_clear(n);
}

/* Todo: could special-case quadratics, in particular Gaussian rationals */
void
qqbar_get_acb(acb_t res, const qqbar_t x, slong prec)
{
    if (qqbar_degree(x) == 1)
    {
        arb_set_fmpz(acb_realref(res), QQBAR_COEFFS(x));
        arb_div_fmpz(acb_realref(res), acb_realref(res), QQBAR_COEFFS(x) + 1, prec);
        arb_neg(acb_realref(res), acb_realref(res));
        arb_zero(acb_imagref(res));
    }
    else
    {
        slong wp;
        int imag_zero, real_zero;

        imag_zero = (qqbar_sgn_im(x) == 0);
        real_zero = (qqbar_sgn_re(x) == 0);

        acb_set(res, QQBAR_ENCLOSURE(x));

        for (wp = prec + 30; ; wp *= 2)
        {
            _qqbar_enclosure_raw(res, QQBAR_POLY(x), res, wp);

            if (imag_zero)
                arb_zero(acb_imagref(res));
            if (real_zero)
                arb_zero(acb_realref(res));

            if (arb_rel_accuracy_bits(acb_realref(res)) > prec + 5 &&
                arb_rel_accuracy_bits(acb_imagref(res)) > prec + 5)
                break;
        }

        /* Detect exact (dyadic real/imag parts) */
        _qqbar_enclosure_detect_dyadic(acb_realref(res), x, wp, prec, 0);
        _qqbar_enclosure_detect_dyadic(acb_imagref(res), x, wp, prec, 1);

        acb_set_round(res, res, prec);
    }
}
