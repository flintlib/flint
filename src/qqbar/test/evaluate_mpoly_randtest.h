/*
    Copyright (C) 2026 Vincent Delecroix

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#ifndef QQBAR_TEST_EVALUATE_MPOLY_RANDTEST_H
#define QQBAR_TEST_EVALUATE_MPOLY_RANDTEST_H

#include "fmpz_poly.h"
#include "qqbar.h"

/* Entries drawn from a small pool, with repeats, negations and complex
   conjugates, so that some of them are equal, opposite or conjugate. */
static void
_qqbar_vec_randtest_pool_sgn(qqbar_ptr x, slong n, flint_rand_t state)
{
    slong i, pool_len, deg;
    qqbar_ptr pool;
    fmpz_poly_t p;

    fmpz_poly_init(p);
    do {
        fmpz_poly_randtest_irreducible(p, state, 2 + n_randint(state, 4), 4);
    } while (fmpz_poly_degree(p) < 1);

    deg = fmpz_poly_degree(p);
    pool_len = deg + 2;
    pool = _qqbar_vec_init(pool_len);

    qqbar_roots_fmpz_poly(pool, p, 0);
    qqbar_randtest(pool + deg, state, 1 + n_randint(state, 3), 4);
    qqbar_randtest(pool + deg + 1, state, 1 + n_randint(state, 3), 4);

    for (i = 0; i < n; i++)
    {
        if (i > 0 && n_randint(state, 4) == 0)
            qqbar_conj(x + i, x + n_randint(state, i));
        else
            qqbar_set(x + i, pool + n_randint(state, pool_len));

        if (n_randint(state, 3) == 0)
            qqbar_neg(x + i, x + i);
    }

    _qqbar_vec_clear(pool, pool_len);
    fmpz_poly_clear(p);
}

#endif
