/*
    Copyright (C) 2026 Vincent Delecroix

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_poly.h"
#include "fmpz_poly_factor.h"
#include "arb.h"
#include "acb.h"
#include "arb_fmpz_poly.h"

void
_arb_fmpz_poly_mahler_measure_roots(arb_t res, const fmpz_t lc,
    acb_srcptr roots, slong d, slong prec)
{
    arb_t t, one;
    slong i;

    arb_init(t);
    arb_init(one);
    arb_one(one);

    arb_set_fmpz(res, lc);
    arb_abs(res, res);

    for (i = 0; i < d; i++)
    {
        acb_abs(t, roots + i, prec);
        arb_max(t, t, one, prec);
        arb_mul(res, res, t, prec);
    }

    arb_clear(t);
    arb_clear(one);
}

void
arb_fmpz_poly_mahler_measure(arb_t res, const fmpz_poly_t f, slong prec)
{
    fmpz_poly_factor_t fac;
    arb_t m, p;
    acb_ptr roots;
    slong i, w, d, deg;

    if (fmpz_poly_is_zero(f))
    {
        arb_zero(res);
        return;
    }

    d = fmpz_poly_degree(f);

    if (d == 0)
    {
        arb_set_fmpz(res, f->coeffs);
        arb_abs(res, res);
        return;
    }

    fmpz_poly_factor_init(fac);
    fmpz_poly_factor_squarefree(fac, f);
    arb_init(m);
    arb_init(p);

    w = prec + 2 * FLINT_BIT_COUNT(d) + 10;

    /* Each factor max(1, |r|) is at least 1 and the map t -> max(1, t) is
       1-Lipschitz, so its relative error is at most the absolute error of
       |r|, which the root isolation makes arbitrarily small (a root of
       modulus 1 needs no special treatment); |c| >= 1 and every factor is
       at least 1, so the relative accuracy of the product grows with w and
       the loop ends. */
    for (;;)
    {
        arb_set_fmpz(res, &fac->c);
        arb_abs(res, res);

        for (i = 0; i < fac->num; i++)
        {
            deg = fmpz_poly_degree(fac->p + i);
            roots = _acb_vec_init(deg);
            arb_fmpz_poly_complex_roots(roots, fac->p + i, 0, w);
            _arb_fmpz_poly_mahler_measure_roots(m,
                fac->p[i].coeffs + deg, roots, deg, w);
            arb_pow_ui(p, m, fac->exp[i], w);
            arb_mul(res, res, p, w);
            _acb_vec_clear(roots, deg);
        }

        if (arb_rel_accuracy_bits(res) >= prec)
            break;

        w *= 2;
    }

    arb_clear(m);
    arb_clear(p);
    fmpz_poly_factor_clear(fac);
}
