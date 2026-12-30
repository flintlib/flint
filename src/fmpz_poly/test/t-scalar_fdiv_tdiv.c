/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "fmpz.h"
#include "fmpz_poly.h"

TEST_FUNCTION_START(fmpz_poly_scalar_fdiv_tdiv, state)
{
    int i, op;

    /* Compare with coefficientwise division; the results must be
       normalised */
    for (i = 0; i < 1000 * flint_test_multiplier(); i++)
    {
        fmpz_poly_t a, b, c;
        fmpz_t x, t;
        slong j, xs;
        ulong xu, e;

        fmpz_poly_init(a);
        fmpz_poly_init(b);
        fmpz_poly_init(c);
        fmpz_init(x);
        fmpz_init(t);

        fmpz_poly_randtest(a, state, n_randint(state, 10), 200);
        fmpz_randtest_not_zero(x, state, 1 + n_randint(state, 200));
        xs = z_randtest(state);
        if (xs == 0)
            xs = 1;
        xu = n_randtest_not_zero(state);
        e = n_randint(state, 250);

        /* make a small leading coefficient likely */
        if (a->length > 0 && n_randint(state, 2))
        {
            fmpz_randtest(a->coeffs + a->length - 1, state, 10);
            if (fmpz_is_zero(a->coeffs + a->length - 1))
                fmpz_one(a->coeffs + a->length - 1);
        }

        for (op = 0; op < 8; op++)
        {
            fmpz_poly_randtest(b, state, n_randint(state, 10), 200);

            switch (op)
            {
                case 0: fmpz_poly_scalar_fdiv_fmpz(b, a, x); break;
                case 1: fmpz_poly_scalar_fdiv_si(b, a, xs); break;
                case 2: fmpz_poly_scalar_fdiv_ui(b, a, xu); break;
                case 3: fmpz_poly_scalar_fdiv_2exp(b, a, e); break;
                case 4: fmpz_poly_scalar_tdiv_fmpz(b, a, x); break;
                case 5: fmpz_poly_scalar_tdiv_si(b, a, xs); break;
                case 6: fmpz_poly_scalar_tdiv_ui(b, a, xu); break;
                default: fmpz_poly_scalar_tdiv_2exp(b, a, e); break;
            }

            fmpz_poly_zero(c);
            for (j = 0; j < a->length; j++)
            {
                switch (op)
                {
                    case 0: fmpz_fdiv_q(t, a->coeffs + j, x); break;
                    case 1: fmpz_fdiv_q_si(t, a->coeffs + j, xs); break;
                    case 2: fmpz_fdiv_q_ui(t, a->coeffs + j, xu); break;
                    case 3: fmpz_fdiv_q_2exp(t, a->coeffs + j, e); break;
                    case 4: fmpz_tdiv_q(t, a->coeffs + j, x); break;
                    case 5: fmpz_tdiv_q_si(t, a->coeffs + j, xs); break;
                    case 6: fmpz_tdiv_q_ui(t, a->coeffs + j, xu); break;
                    default: fmpz_tdiv_q_2exp(t, a->coeffs + j, e); break;
                }
                fmpz_poly_set_coeff_fmpz(c, j, t);
            }

            if (!fmpz_poly_equal(b, c) || (b->length > 0 &&
                    fmpz_is_zero(b->coeffs + b->length - 1)))
                TEST_FUNCTION_FAIL("op = %d\na = %{fmpz_poly}\n"
                    "b = %{fmpz_poly}\nc = %{fmpz_poly}\n", op, a, b, c);

            /* aliasing */
            fmpz_poly_set(b, a);
            switch (op)
            {
                case 0: fmpz_poly_scalar_fdiv_fmpz(b, b, x); break;
                case 1: fmpz_poly_scalar_fdiv_si(b, b, xs); break;
                case 2: fmpz_poly_scalar_fdiv_ui(b, b, xu); break;
                case 3: fmpz_poly_scalar_fdiv_2exp(b, b, e); break;
                case 4: fmpz_poly_scalar_tdiv_fmpz(b, b, x); break;
                case 5: fmpz_poly_scalar_tdiv_si(b, b, xs); break;
                case 6: fmpz_poly_scalar_tdiv_ui(b, b, xu); break;
                default: fmpz_poly_scalar_tdiv_2exp(b, b, e); break;
            }

            if (!fmpz_poly_equal(b, c))
                TEST_FUNCTION_FAIL("aliasing, op = %d\na = %{fmpz_poly}\n"
                    "b = %{fmpz_poly}\nc = %{fmpz_poly}\n", op, a, b, c);
        }

        fmpz_poly_clear(a);
        fmpz_poly_clear(b);
        fmpz_poly_clear(c);
        fmpz_clear(x);
        fmpz_clear(t);
    }

    TEST_FUNCTION_END(state);
}
