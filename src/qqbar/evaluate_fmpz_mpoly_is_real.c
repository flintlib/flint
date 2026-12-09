/*
    Copyright (C) 2026 Vincent Delecroix

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz_mpoly.h"
#include "qqbar.h"

truth_t
qqbar_evaluate_fmpz_mpoly_is_real(const fmpz_mpoly_t f, qqbar_srcptr x,
    slong D, slong prec_max, const fmpz_mpoly_ctx_t ctx)
{
    qqbar_t y;
    truth_t r;
    int exact;

    if (D < 0)
        flint_throw(FLINT_ERROR, "(%s): negative degree bound D = %wd\n",
            __func__, D);

    qqbar_init(y);

    /* by enclosures, E is real exactly when f(x) - f(conj x) = 2i Im E
       vanishes */
    r = _qqbar_evaluate_fmpz_mpoly_dispatch(&exact, y, NULL, f, x, -1, D,
        prec_max, ctx);
    if (exact)
        r = qqbar_is_real(y) ? T_TRUE : T_FALSE;

    qqbar_clear(y);

    return r;
}
