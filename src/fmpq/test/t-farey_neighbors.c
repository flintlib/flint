/*
    Copyright (C) 2019 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "fmpq.h"

TEST_FUNCTION_START(fmpq_farey_neighbors, state)
{
    slong i, q, steps;

    /* walk from -2 to 2 with a known number of steps */

    for (q = 1; q <= 4 * flint_test_multiplier(); q++)
    {
        fmpq_t s, t, cur, left, right;
        fmpz_t Q;

        fmpq_init(s);
        fmpq_init(t);
        fmpq_init(cur);
        fmpq_init(left);
        fmpq_init(right);

        steps = 0;
        for (i = 1; i <= q; i++)
            steps += 4*n_euler_phi(i);

        fmpz_init_set_ui(Q, q);

        fmpq_set_si(cur, -2, 1);

        for (i = 0; i < steps; i++)
        {
            fmpq_farey_neighbors(left, right, cur, Q);

            fmpq_sub(t, cur, left);
            fmpz_one(fmpq_numref(s));
            fmpz_mul(fmpq_denref(s), fmpq_denref(left), fmpq_denref(cur));
            if (!fmpq_equal(s, t))
            {
                flint_printf("FAIL:\n");
                flint_printf("check left neighbor i = %wd, q = %wd\n", i, q);
                fflush(stdout);
                flint_abort();
            }

            fmpq_sub(t, right, cur);
            fmpz_one(fmpq_numref(s));
            fmpz_mul(fmpq_denref(s), fmpq_denref(right), fmpq_denref(cur));
            if (!fmpq_equal(s, t))
            {
                flint_printf("FAIL:\n");
                flint_printf("check right neighbor i = %wd, q = %wd\n", i, q);
                fflush(stdout);
                flint_abort();
            }

            fmpq_swap(cur, right);
        }

        fmpq_set_si(right, 2, 1);
        if (!fmpq_equal(cur, right))
        {
            flint_printf("FAIL:\n");
            flint_printf("check end q = %wd\n", q);
            fflush(stdout);
            flint_abort();
        }

        fmpz_clear(Q);

        fmpq_clear(s);
        fmpq_clear(t);
        fmpq_clear(cur);
        fmpq_clear(left);
        fmpq_clear(right);
    }

    /* aliasing of the output with the input */
    for (i = 0; i < 1000 * flint_test_multiplier(); i++)
    {
        fmpq_t x, left, right, left2, right2;
        fmpz_t Q;

        fmpq_init(x);
        fmpq_init(left);
        fmpq_init(right);
        fmpq_init(left2);
        fmpq_init(right2);
        fmpz_init(Q);

        fmpq_randtest(x, state, 100);
        fmpz_randtest_unsigned(Q, state, 100);
        fmpz_add(Q, Q, fmpq_denref(x));

        fmpq_farey_neighbors(left, right, x, Q);

        if (n_randint(state, 2))
        {
            fmpq_set(left2, x);
            fmpq_farey_neighbors(left2, right2, left2, Q);
        }
        else
        {
            fmpq_set(right2, x);
            fmpq_farey_neighbors(left2, right2, right2, Q);
        }

        if (!fmpq_equal(left, left2) || !fmpq_equal(right, right2))
        {
            flint_printf("FAIL (aliasing):\n");
            flint_printf("x = "); fmpq_print(x);
            flint_printf("\nQ = "); fmpz_print(Q);
            flint_printf("\nleft = "); fmpq_print(left);
            flint_printf(", right = "); fmpq_print(right);
            flint_printf("\nleft2 = "); fmpq_print(left2);
            flint_printf(", right2 = "); fmpq_print(right2);
            flint_printf("\n");
            fflush(stdout);
            flint_abort();
        }

        fmpq_clear(x);
        fmpq_clear(left);
        fmpq_clear(right);
        fmpq_clear(left2);
        fmpq_clear(right2);
        fmpz_clear(Q);
    }

    TEST_FUNCTION_END(state);
}
