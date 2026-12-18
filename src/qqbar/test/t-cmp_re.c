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

TEST_FUNCTION_START(qqbar_cmp_re, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        qqbar_t x, y, xr, yr, t, u;
        int c1, c2;

        qqbar_init(x);
        qqbar_init(y);
        qqbar_init(xr);
        qqbar_init(yr);
        qqbar_init(t);
        qqbar_init(u);

        qqbar_randtest(x, state, 3, 100);
        if (n_randint(state, 2))
            qqbar_set(y, x);
        else
            qqbar_randtest(y, state, 3, 10);
        if (n_randint(state, 2))
            qqbar_conj(y, y);

        qqbar_randtest_real(t, state, 1, 100);
        qqbar_i(u);
        qqbar_mul(t, t, u);
        qqbar_add(x, x, t);

        qqbar_re(xr, x);
        qqbar_re(yr, y);
        qqbar_sub(t, xr, yr);

        c1 = qqbar_cmp_re(x, y);
        c2 = qqbar_sgn_re(t);

        if (c1 != c2)
        {
            flint_printf("FAIL!\n");
            flint_printf("x = "); qqbar_print(x); flint_printf("\n\n");
            flint_printf("y = "); qqbar_print(y); flint_printf("\n\n");
            flint_printf("%d\n\n", c1);
            flint_printf("%d\n\n", c2);
            flint_abort();
        }

        qqbar_clear(x);
        qqbar_clear(y);
        qqbar_clear(xr);
        qqbar_clear(yr);
        qqbar_clear(t);
        qqbar_clear(u);
    }

    /* Two exact stored parts are compared without refinement. */
    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        qqbar_t x, y, a, b, d1, d2, i;
        arb_t v1, v2;
        fmpz_t m1, m2;
        slong k1, k2;
        int c[3], want;

        qqbar_init(x);
        qqbar_init(y);
        qqbar_init(a);
        qqbar_init(b);
        qqbar_init(d1);
        qqbar_init(d2);
        qqbar_init(i);
        arb_init(v1);
        arb_init(v2);
        fmpz_init(m1);
        fmpz_init(m2);

        do { qqbar_randtest_real(a, state, 2, 10); } while (qqbar_degree(a) == 1);
        do { qqbar_randtest_real(b, state, 2, 10); } while (qqbar_degree(b) == 1);

        fmpz_randtest_not_zero(m1, state, 30);
        k1 = n_randint(state, 40);
        if (n_randint(state, 2))
        {
            fmpz_set(m2, m1);
            k2 = k1;
        }
        else
        {
            fmpz_randtest_not_zero(m2, state, 30);
            k2 = n_randint(state, 40);
        }

        qqbar_set_fmpz(d1, m1);
        qqbar_mul_2exp_si(d1, d1, -k1);
        qqbar_set_fmpz(d2, m2);
        qqbar_mul_2exp_si(d2, d2, -k2);
        arb_set_fmpz(v1, m1);
        arb_mul_2exp_si(v1, v1, -k1);
        arb_set_fmpz(v2, m2);
        arb_mul_2exp_si(v2, v2, -k2);

        qqbar_i(i);
        qqbar_mul(x, a, i);
        qqbar_add(x, x, d1);
        qqbar_mul(y, b, i);
        qqbar_add(y, y, d2);

        want = arf_cmp(arb_midref(v1), arb_midref(v2));

        c[0] = qqbar_cmp_re(x, y);

        qqbar_cache_enclosure(x, 2 + n_randint(state, 300));
        qqbar_cache_enclosure(y, 2 + n_randint(state, 300));
        c[1] = qqbar_cmp_re(x, y);

        arb_set(acb_realref(QQBAR_ENCLOSURE(x)), v1);
        arb_set(acb_realref(QQBAR_ENCLOSURE(y)), v2);
        c[2] = qqbar_cmp_re(x, y);

        if (c[0] != want || c[1] != want || c[2] != want)
        {
            flint_printf("FAIL! exact parts\n");
            flint_printf("x = "); qqbar_print(x); flint_printf("\n\n");
            flint_printf("y = "); qqbar_print(y); flint_printf("\n\n");
            flint_printf("%d %d %d\n\n", c[0], c[1], c[2]);
            flint_printf("%d\n\n", want);
            flint_abort();
        }

        qqbar_clear(x);
        qqbar_clear(y);
        qqbar_clear(a);
        qqbar_clear(b);
        qqbar_clear(d1);
        qqbar_clear(d2);
        qqbar_clear(i);
        arb_clear(v1);
        arb_clear(v2);
        fmpz_clear(m1);
        fmpz_clear(m2);
    }

    /* A dyadic part is detected at the cutoff of the comparison, or the
       two numbers are subtracted. */
    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        qqbar_t x, y, a, b, t;
        fmpq_t q1, q2;
        fmpz_t m1, m2;
        slong k1, k2 = 0;
        int c[4], want;

        qqbar_init(x);
        qqbar_init(y);
        qqbar_init(a);
        qqbar_init(b);
        qqbar_init(t);
        fmpq_init(q1);
        fmpq_init(q2);
        fmpz_init(m1);
        fmpz_init(m2);

        do { qqbar_randtest_real(a, state, 2, 10); } while (qqbar_degree(a) == 1);
        do { qqbar_randtest_real(b, state, 2, 10); } while (qqbar_degree(b) == 1);

        fmpz_randtest_not_zero(m1, state, 1 + n_randint(state, 200));
        k1 = n_randint(state, 150) + (n_randint(state, 20) == 0 ? 500 : 0);
        fmpz_set(fmpq_numref(q1), m1);
        fmpz_one(fmpq_denref(q1));
        fmpq_div_2exp(q1, q1, k1);

        fmpz_randtest_not_zero(m2, state, 30);

        switch (n_randint(state, 4))
        {
            case 0:
                fmpq_set(q2, q1);
                break;
            case 1:
                fmpz_randtest_not_zero(fmpq_numref(q2), state, 1 + n_randint(state, 200));
                fmpz_one(fmpq_denref(q2));
                k2 = n_randint(state, 150) + (n_randint(state, 20) == 0 ? 500 : 0);
                fmpq_div_2exp(q2, q2, k2);
                break;
            case 2:
                fmpz_set(fmpq_numref(q2), m2);
                fmpz_set_ui(fmpq_denref(q2), 3);
                fmpq_canonicalise(q2);
                break;
            default:
                fmpz_set(fmpq_numref(q1), m2);
                fmpz_set_ui(fmpq_denref(q1), 3);
                fmpq_canonicalise(q1);
                fmpq_set(q2, q1);
                break;
        }

        qqbar_set_fmpq(t, q1);
        qqbar_i(x);
        qqbar_mul(x, x, a);
        qqbar_add(x, x, t);
        qqbar_set_fmpq(t, q2);
        qqbar_i(y);
        qqbar_mul(y, y, b);
        qqbar_add(y, y, t);

        want = fmpq_cmp(q1, q2);

        c[0] = qqbar_cmp_re(x, y);
        c[1] = qqbar_cmp_re(y, x);
        qqbar_cache_enclosure(x, 2 + n_randint(state, 300));
        c[2] = qqbar_cmp_re(x, y);
        c[3] = qqbar_cmp_re(y, x);

        if (c[0] != want || c[1] != -want || c[2] != want || c[3] != -want)
        {
            flint_printf("FAIL! dyadic detection\n");
            flint_printf("x = "); qqbar_print(x); flint_printf("\n\n");
            flint_printf("y = "); qqbar_print(y); flint_printf("\n\n");
            flint_printf("%d %d %d %d\n\n", c[0], c[1], c[2], c[3]);
            flint_printf("%d\n\n", want);
            flint_abort();
        }

        qqbar_clear(x);
        qqbar_clear(y);
        qqbar_clear(a);
        qqbar_clear(b);
        qqbar_clear(t);
        fmpq_clear(q1);
        fmpq_clear(q2);
        fmpz_clear(m1);
        fmpz_clear(m2);
    }

    TEST_FUNCTION_END(state);
}
