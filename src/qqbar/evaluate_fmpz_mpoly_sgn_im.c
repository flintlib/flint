/*
    Copyright (C) 2026 Vincent Delecroix

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz_mpoly.h"
#include "acb.h"
#include "qqbar.h"

int
qqbar_evaluate_fmpz_mpoly_sgn_im(int * sgn, const fmpz_mpoly_t f,
    qqbar_srcptr x, slong D, slong prec_max, const fmpz_mpoly_ctx_t ctx)
{
    qqbar_t y;
    acb_t v;
    truth_t r;
    int exact, decided;

    if (D < 0)
        flint_throw(FLINT_ERROR, "(%s): negative degree bound D = %wd\n",
            __func__, D);

    qqbar_init(y);
    acb_init(v);

    /* by enclosures, v contains f(x) - f(conj x) = 2i Im E */
    r = _qqbar_evaluate_fmpz_mpoly_dispatch(&exact, y, v, f, x, -1, D,
        prec_max, ctx);

    if (exact)
    {
        *sgn = qqbar_sgn_im(y);
        decided = 1;
    }
    else
    {
        /* On T_FALSE the ball v excludes 0 while its real part contains the
           real part 0 of the purely imaginary value 2i Im E: its imaginary
           part excludes 0. */
        *sgn = (r == T_FALSE) ? arb_sgn_nonzero(acb_imagref(v)) : 0;
        FLINT_ASSERT(r != T_FALSE || *sgn != 0);
        decided = (r != T_UNKNOWN);
    }

    acb_clear(v);
    qqbar_clear(y);

    return decided;
}
