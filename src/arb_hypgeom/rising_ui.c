/*
    Copyright (C) 2014 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "arb.h"
#include "arb_hypgeom.h"

/* Whether to compute the rising factorial directly rather than as
   a quotient of gamma functions. Above about 20000 bits, the BSGS
   algorithm used by arb_hypgeom_rising_ui_rec beats two Stirling series
   evaluations up to n of a few times prec (when x is not already large,
   so that the gamma functions do not themselves need argument
   reduction). */
static int
_rising_use_rec(const arb_t x, ulong n, slong prec)
{
    double c;

    if (n < FLINT_MAX(prec, 100))
        return 1;

    if (prec < 40000 || arf_cmpabs_ui(arb_midref(x), prec / 4) >= 0)
        return 0;

    c = FLINT_MIN(prec / 20000.0, 4.0);
    return n < c * prec;
}

void
arb_hypgeom_rising_ui(arb_t y, const arb_t x, ulong n, slong prec)
{
    if (_rising_use_rec(x, n, prec))
    {
        arb_hypgeom_rising_ui_rec(y, x, n, prec);
    }
    else
    {
        arb_t t;
        arb_init(t);
        arb_add_ui(t, x, n, prec);
        arb_gamma(t, t, prec);
        arb_rgamma(y, x, prec);
        arb_mul(y, y, t, prec);
        arb_clear(t);
    }
}

void
arb_hypgeom_rising(arb_t y, const arb_t x, const arb_t n, slong prec)
{
    if (arb_is_int(n) && arf_sgn(arb_midref(n)) >= 0 &&
        arf_cmpabs_ui(arb_midref(n), FLINT_MAX(prec, 100)) < 0)
    {
        arb_hypgeom_rising_ui_rec(y, x,
            arf_get_si(arb_midref(n), ARF_RND_DOWN), prec);
    }
    else
    {
        arb_t t;
        arb_init(t);
        arb_add(t, x, n, prec);
        arb_gamma(t, t, prec);
        arb_rgamma(y, x, prec);
        arb_mul(y, y, t, prec);
        arb_clear(t);
    }
}
