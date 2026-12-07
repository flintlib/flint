/*
    Copyright (C) 2026 Vincent Delecroix

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpq.h"
#include "fmpq_mpoly.h"
#include "qqbar.h"

int
qqbar_evaluate_fmpq_mpoly_sgn_im_enclosure(int * sgn, const fmpq_mpoly_t f,
    qqbar_srcptr x, slong D, slong prec_max, const fmpq_mpoly_ctx_t ctx)
{
    int decided;

    if (D < 0)
        flint_throw(FLINT_ERROR, "(%s): negative degree bound D = %wd\n",
            __func__, D);

    if (fmpq_mpoly_is_zero(f, ctx))
    {
        *sgn = 0;
        return 1;
    }

    /* f = content * zpoly with a nonzero rational content */
    decided = qqbar_evaluate_fmpz_mpoly_sgn_im_enclosure(sgn, f->zpoly, x, D,
        prec_max, ctx->zctx);
    *sgn *= fmpq_sgn(f->content);

    return decided;
}
