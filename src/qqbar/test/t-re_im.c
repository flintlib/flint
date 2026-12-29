/*
    Copyright (C) 2020 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpq.h"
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

    /*
        An exact part of the stored enclosure, or a dyadic imaginary part
        found by the detection, gives the rational result.
    */
    {
        slong exact_count = 0;

        for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
        {
            qqbar_t a, x, y, r, s, qa;
            fmpq_t q;
            fmpz_t m, d;
            slong k;
            int imag_q, ok;
            ulong kind;

            qqbar_init(a);
            qqbar_init(x);
            qqbar_init(y);
            qqbar_init(r);
            qqbar_init(s);
            qqbar_init(qa);
            fmpq_init(q);
            fmpz_init(m);
            fmpz_init(d);

            do
            {
                qqbar_randtest_real(a, state, 2, 10);
            } while (qqbar_degree(a) == 1);

            kind = n_randint(state, 4);
            if (kind == 3)
            {
                fmpz_randtest_not_zero(m, state, 30);
                fmpz_set_ui(d, 3);
                fmpq_set_fmpz_frac(q, m, d);
            }
            else
            {
                if (kind == 2)
                {
                    fmpz_randtest_not_zero(m, state, 1 + n_randint(state, 200));
                    k = n_randint(state, 60) + 500;
                }
                else
                {
                    fmpz_randtest_not_zero(m, state, 1 + n_randint(state, 60));
                    k = n_randint(state, 60);
                }
                fmpz_one(d);
                fmpz_mul_2exp(d, d, k);
                fmpq_set_fmpz_frac(q, m, d);
            }

            qqbar_set_fmpq(qa, q);

            imag_q = n_randint(state, 2);
            if (imag_q)
            {
                /* x = a + i q */
                qqbar_i(x);
                qqbar_mul(x, x, qa);
                qqbar_add(x, x, a);
            }
            else
            {
                /* x = q + i a */
                qqbar_i(x);
                qqbar_mul(x, x, a);
                qqbar_add(x, x, qa);
            }

            if (n_randint(state, 2))
                qqbar_cache_enclosure(x, 64 + n_randint(state, 200));

            if (imag_q)
                exact_count += arb_is_exact(acb_imagref(QQBAR_ENCLOSURE(x)));
            else
                exact_count += arb_is_exact(acb_realref(QQBAR_ENCLOSURE(x)));

            qqbar_re(r, x);
            qqbar_im(s, x);

            ok = qqbar_equal(r, imag_q ? a : qa) && qqbar_equal(s, imag_q ? qa : a);

            qqbar_set(y, x);
            qqbar_re(y, y);
            ok = ok && qqbar_equal(y, imag_q ? a : qa);

            qqbar_set(y, x);
            qqbar_im(y, y);
            ok = ok && qqbar_equal(y, imag_q ? qa : a);

            if (!ok)
            {
                flint_printf("FAIL!\n");
                flint_printf("x = "); qqbar_print(x); flint_printf("\n\n");
                flint_printf("re = "); qqbar_print(r); flint_printf("\n\n");
                flint_printf("im = "); qqbar_print(s); flint_printf("\n\n");
                flint_printf("y = "); qqbar_print(y); flint_printf("\n\n");
                flint_printf("expected re = "); qqbar_print(imag_q ? a : qa); flint_printf("\n\n");
                flint_printf("expected im = "); qqbar_print(imag_q ? qa : a); flint_printf("\n\n");
                flint_abort();
            }

            qqbar_clear(a);
            qqbar_clear(x);
            qqbar_clear(y);
            qqbar_clear(r);
            qqbar_clear(s);
            qqbar_clear(qa);
            fmpq_clear(q);
            fmpz_clear(m);
            fmpz_clear(d);
        }

        if (exact_count == 0)
        {
            flint_printf("FAIL!\n");
            flint_printf("no stored exact part was met\n");
            flint_abort();
        }
    }

    TEST_FUNCTION_END(state);
}
