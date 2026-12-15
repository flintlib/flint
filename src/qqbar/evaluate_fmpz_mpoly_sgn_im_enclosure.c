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
qqbar_evaluate_fmpz_mpoly_sgn_im_enclosure(int * sgn, const fmpz_mpoly_t f,
    qqbar_srcptr x, slong D, slong prec_max, const fmpz_mpoly_ctx_t ctx)
{
    acb_t v;
    truth_t r;

    if (D < 0)
        flint_throw(FLINT_ERROR, "(%s): negative degree bound D = %wd\n",
            __func__, D);

    acb_init(v);

    /* v contains f(x) - f(conj x) = 2i Im E */
    r = _qqbar_evaluate_fmpz_mpoly_conjugate_enclosure(v, f, x, -1, D,
        prec_max, ctx);

    /* On T_FALSE the ball v excludes 0 while its real part contains the real
       part 0 of the purely imaginary value 2i Im E: its imaginary part
       excludes 0. */
    *sgn = (r == T_FALSE) ? arb_sgn_nonzero(acb_imagref(v)) : 0;
    FLINT_ASSERT(r != T_FALSE || *sgn != 0);

    acb_clear(v);

    return r != T_UNKNOWN;
}
