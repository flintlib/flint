/*
    Copyright (C) 2014 Abhinav Baid

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_lll.h"

/* With newd equal to the number of rows, the removal version runs exactly
   the same checks as a plain reducedness check and never looks at gs_B. */
int
fmpz_lll_is_reduced_d(const fmpz_mat_t B, const fmpz_lll_t fl)
{
    fmpz_t gs_B;
    int res;

    fmpz_init(gs_B);
    res = fmpz_lll_is_reduced_d_with_removal(B, fl, gs_B, B->r);
    fmpz_clear(gs_B);

    return res;
}
