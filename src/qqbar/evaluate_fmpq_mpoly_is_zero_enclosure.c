/*
    Copyright (C) 2026 Vincent Delecroix

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpq_mpoly.h"
#include "qqbar.h"

truth_t
qqbar_evaluate_fmpq_mpoly_is_zero_enclosure(const fmpq_mpoly_t f,
    qqbar_srcptr x, slong D, slong prec_max, const fmpq_mpoly_ctx_t ctx)
{
    if (D < 0)
        flint_throw(FLINT_ERROR, "(%s): negative degree bound D = %wd\n",
            __func__, D);

    if (fmpq_mpoly_is_zero(f, ctx))
        return T_TRUE;

    /* f = content * zpoly with a nonzero content, so f vanishes at x
       exactly when zpoly does */
    return qqbar_evaluate_fmpz_mpoly_is_zero_enclosure(f->zpoly, x, D,
        prec_max, ctx->zctx);
}
