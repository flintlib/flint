/*
    Copyright (C) 2014 Fredrik Johansson
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5 (BSGS dispatch)

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "acb.h"
#include "acb_hypgeom.h"

/* Whether to compute the rising factorial directly rather than as
   a quotient of gamma functions. From about 16000 bits, the BSGS
   algorithm used by acb_hypgeom_rising_ui_rec beats two Stirling series
   evaluations up to n of 1.7 prec at 20000 bits and 2.8 prec at 65536
   bits (when x is not already large, so that the gamma functions do not
   themselves need argument reduction). */
static int
_rising_use_rec(const acb_t x, ulong n, slong prec)
{
    double c;

    if (n < FLINT_MAX(prec, 100))
        return 1;

    if (prec < 16000 || arf_cmpabs_ui(arb_midref(acb_realref(x)), prec / 4) >= 0 ||
        arf_cmpabs_ui(arb_midref(acb_imagref(x)), prec / 4) >= 0)
        return 0;

    c = FLINT_MIN(1.0 + prec / 30000.0, 3.0);
    return n < c * prec;
}

void
acb_hypgeom_rising_ui(acb_t y, const acb_t x, ulong n, slong prec)
{
    if (_rising_use_rec(x, n, prec))
    {
        acb_hypgeom_rising_ui_rec(y, x, n, prec);
    }
    else
    {
        acb_t t;
        acb_init(t);
        acb_add_ui(t, x, n, prec);
        acb_gamma(t, t, prec);
        acb_rgamma(y, x, prec);
        acb_mul(y, y, t, prec);
        acb_clear(t);
    }
}

void
acb_hypgeom_rising(acb_t y, const acb_t x, const acb_t n, slong prec)
{
    if (acb_is_int(n) && arf_sgn(arb_midref(acb_realref(n))) >= 0 &&
        arf_cmpabs_ui(arb_midref(acb_realref(n)), FLINT_MAX(prec, 100)) < 0)
    {
        acb_hypgeom_rising_ui_rec(y, x,
            arf_get_si(arb_midref(acb_realref(n)), ARF_RND_DOWN), prec);
    }
    else
    {
        acb_t t;
        acb_init(t);
        acb_add(t, x, n, prec);
        acb_gamma(t, t, prec);
        acb_rgamma(y, x, prec);
        acb_mul(y, y, t, prec);
        acb_clear(t);
    }
}
