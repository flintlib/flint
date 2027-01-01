/*
    Copyright (C) 2020 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "qqbar.h"

void
qqbar_sin_pi(qqbar_t res, slong p, ulong q)
{
    ulong g;

    if (q == 0)
        flint_throw(FLINT_ERROR, "qqbar_sin_pi: q = 0\n");

    /* write p/q in lowest terms first, so that 2 q below does not
       overflow when a large q has a common factor with p */
    g = n_gcd((p >= 0) ? (ulong) p : -(ulong) p, q);
    if (g != 1)
    {
        p = (p >= 0) ? (slong) ((ulong) p / g) : -(slong) ((-(ulong) p) / g);
        q /= g;
    }

    p = p % (2 * (slong) q);
    qqbar_cos_pi(res, (slong) q - 2 * p, 2 * q);
}
