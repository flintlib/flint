/*
    Copyright (C) 2020 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "qqbar.h"

TEST_FUNCTION_START(qqbar_re_im, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        qqbar_t x, y, z, t;

        qqbar_init(x);
        qqbar_init(y);
        qqbar_init(z);
        qqbar_init(t);

        qqbar_randtest(x, state, 4, 10);

        qqbar_re(y, x);
        qqbar_im(z, x);

        if (n_randint(state, 2))
        {
            qqbar_set_re_im(t, y, z);
        }
        else
        {
            qqbar_i(t);
            qqbar_mul(t, t, z);
            qqbar_add(t, t, y);
        }

        if (!qqbar_equal(t, x) || !qqbar_is_real(y) || !qqbar_is_real(z))
        {
            flint_printf("FAIL!\n");
            flint_printf("x = "); qqbar_print(x); flint_printf("\n\n");
            flint_printf("y = "); qqbar_print(y); flint_printf("\n\n");
            flint_printf("z = "); qqbar_print(z); flint_printf("\n\n");
            flint_printf("t = "); qqbar_print(t); flint_printf("\n\n");
            flint_abort();
        }

        qqbar_clear(x);
        qqbar_clear(y);
        qqbar_clear(z);
        qqbar_clear(t);
    }

    /* aliasing, and numbers of larger degree whose conjugate lies in
       the field they generate (sums of roots of unity plus a rational
       number), for which qqbar_im computes im(x)^2 first */
    for (iter = 0; iter < 100 * 0.1 * flint_test_multiplier(); iter++)
    {
        qqbar_t x, y, z, t;
        ulong q;
        slong k;

        qqbar_init(x);
        qqbar_init(y);
        qqbar_init(z);
        qqbar_init(t);

        if (n_randint(state, 2))
        {
            qqbar_randtest(x, state, 4, 10);
        }
        else
        {
            q = 11 + n_randint(state, 20);
            qqbar_set_si(x, n_randint(state, 5));
            qqbar_div_ui(x, x, 1 + n_randint(state, 3));
            for (k = 1 + n_randint(state, 2); k > 0; k--)
            {
                qqbar_root_of_unity(t, n_randint(state, q), q);
                if (n_randint(state, 2))
                    qqbar_add(x, x, t);
                else
                    qqbar_sub(x, x, t);
            }
        }

        qqbar_re(y, x);
        qqbar_im(z, x);

        qqbar_set(t, x);
        qqbar_re(t, t);
        if (!qqbar_equal(t, y))
        {
            flint_printf("FAIL (aliasing, re)\n");
            flint_printf("x = "); qqbar_print(x); flint_printf("\n\n");
            flint_abort();
        }

        qqbar_set(t, x);
        qqbar_im(t, t);
        if (!qqbar_equal(t, z))
        {
            flint_printf("FAIL (aliasing, im)\n");
            flint_printf("x = "); qqbar_print(x); flint_printf("\n\n");
            flint_printf("z = "); qqbar_print(z); flint_printf("\n\n");
            flint_printf("t = "); qqbar_print(t); flint_printf("\n\n");
            flint_abort();
        }

        qqbar_set_re_im(t, y, z);
        if (!qqbar_equal(t, x) || !qqbar_is_real(y) || !qqbar_is_real(z))
        {
            flint_printf("FAIL (larger degree)\n");
            flint_printf("x = "); qqbar_print(x); flint_printf("\n\n");
            flint_printf("y = "); qqbar_print(y); flint_printf("\n\n");
            flint_printf("z = "); qqbar_print(z); flint_printf("\n\n");
            flint_abort();
        }

        qqbar_clear(x);
        qqbar_clear(y);
        qqbar_clear(z);
        qqbar_clear(t);
    }

    TEST_FUNCTION_END(state);
}
