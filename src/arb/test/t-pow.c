/*
    Copyright (C) 2012, 2013 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "arb.h"
#include "double_extras.h"

TEST_FUNCTION_START(arb_pow, state)
{
    slong iter;

    /* check exponent aliasing with a zero endpoint */
    {
        arb_t a, b, c;

        arb_init(a);
        arb_init(b);
        arb_init(c);

        arb_one(a);
        mag_one(arb_radref(a));       /* [0,2] */
        arb_set_ui(b, 2);
        mag_one(arb_radref(b));       /* [1,3] */

        arb_pow(c, a, b, 64);
        arb_pow(b, a, b, 64);

        if (!arb_contains_si(b, 8) || !arb_equal(b, c))
        {
            flint_printf("FAIL: interval from zero; exponent aliasing\n\n");
            flint_printf("b = "); arb_print(b); flint_printf("\n\n");
            flint_printf("c = "); arb_print(c); flint_printf("\n\n");
            flint_abort();
        }

        arb_clear(a);
        arb_clear(b);
        arb_clear(c);
    }

    /* check a base with an infinite upper endpoint containing zero
       (used to recurse infinitely) */
    {
        arb_t a, b, c;

        arb_init(a);
        arb_init(b);
        arb_init(c);

        for (iter = 0; iter < 4; iter++)
        {
            arb_set_si(a, iter % 2);
            mag_inf(arb_radref(a));   /* [0 +/- inf], [1 +/- inf] */
            arb_set_ui(b, 1);
            arb_mul_2exp_si(b, b, -1);
            if (iter >= 2)
                mag_set_ui_2exp_si(arb_radref(b), 1, -2);

            arb_pow(c, a, b, 64);

            if (arb_is_finite(c))
            {
                flint_printf("FAIL: infinite base\n\n");
                flint_printf("a = "); arb_print(a); flint_printf("\n\n");
                flint_printf("b = "); arb_print(b); flint_printf("\n\n");
                flint_printf("c = "); arb_print(c); flint_printf("\n\n");
                flint_abort();
            }
        }

        arb_clear(a);
        arb_clear(b);
        arb_clear(c);
    }

    /* check large arguments */
    for (iter = 0; iter < 20000 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t a, b, c, d, e, f;
        slong prec1, prec2;

        prec1 = 2 + n_randint(state, 1000);
        prec2 = prec1 + 30;

        arb_init(a);
        arb_init(b);
        arb_init(c);
        arb_init(d);
        arb_init(e);
        arb_init(f);

        arb_randtest(a, state, 1 + n_randint(state, 1000), 200);
        arb_randtest(b, state, 1 + n_randint(state, 1000), 200);

        arb_pow(c, a, b, prec1);
        arb_pow(d, a, b, prec2);

        if (!arb_overlaps(c, d))
        {
            flint_printf("FAIL: overlap\n\n");
            flint_printf("a = "); arb_print(a); flint_printf("\n\n");
            flint_printf("b = "); arb_print(b); flint_printf("\n\n");
            flint_printf("c = "); arb_print(c); flint_printf("\n\n");
            flint_printf("d = "); arb_print(d); flint_printf("\n\n");
            flint_abort();
        }

        arb_randtest(c, state, 1 + n_randint(state, 1000), 200);

        /* check a^(b+c) = a^b*a^c */
        arb_add(e, b, c, prec1);
        arb_pow(d, a, e, prec1);

        arb_pow(e, a, b, prec1);
        arb_pow(f, a, c, prec1);
        arb_mul(e, e, f, prec1);

        if (!arb_overlaps(d, e))
        {
            flint_printf("FAIL: functional equation\n\n");
            flint_printf("a = "); arb_print(a); flint_printf("\n\n");
            flint_printf("b = "); arb_print(b); flint_printf("\n\n");
            flint_printf("c = "); arb_print(c); flint_printf("\n\n");
            flint_printf("d = "); arb_print(d); flint_printf("\n\n");
            flint_printf("e = "); arb_print(e); flint_printf("\n\n");
            flint_abort();
        }

        arb_pow(c, a, b, prec1);
        arb_set(d, a);
        arb_pow(d, d, b, prec2);

        if (!arb_overlaps(c, d))
        {
            flint_printf("FAIL: aliasing 1\n\n");
            flint_printf("a = "); arb_print(a); flint_printf("\n\n");
            flint_printf("b = "); arb_print(b); flint_printf("\n\n");
            flint_printf("c = "); arb_print(c); flint_printf("\n\n");
            flint_printf("d = "); arb_print(d); flint_printf("\n\n");
            flint_abort();
        }

        arb_set(d, b);
        arb_pow(d, a, d, prec2);

        if (!arb_overlaps(c, d))
        {
            flint_printf("FAIL: aliasing 2\n\n");
            flint_printf("a = "); arb_print(a); flint_printf("\n\n");
            flint_printf("b = "); arb_print(b); flint_printf("\n\n");
            flint_printf("c = "); arb_print(c); flint_printf("\n\n");
            flint_printf("d = "); arb_print(d); flint_printf("\n\n");
            flint_abort();
        }

        arb_clear(a);
        arb_clear(b);
        arb_clear(c);
        arb_clear(d);
        arb_clear(e);
        arb_clear(f);
    }

    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        ulong n, prec;
        double epsilon, delta;
        arb_t a, b, c, d;

        arb_init(a);
        arb_init(b);
        arb_init(c);
        arb_init(d);

        prec = 2 + n_randint(state, 100);

        mag_randtest(arb_radref(a), state, 1 + n_randint(state, 1000));
        arf_set_mag(arb_midref(a), arb_radref(a));

        n = 1 + n_randint(state, 100);
        epsilon = d_randtest(state) / 16; /* 1/32 <= epsilon < 1/16 */
        if (n_randint(state, 2))
            epsilon = -epsilon;
        delta = d_randtest(state) / 4; /* 1/8 <= delta < 1/4 */
        arf_set_d(arb_midref(b), n + epsilon);
        mag_set_d(arb_radref(b), delta);

        arb_pow(c, a, b, prec);
        arb_pow_ui(d, a, n, prec);

        if (!arb_overlaps(c, d))
        {
            flint_printf("FAIL: interval from zero\n\n");
            flint_printf("a = "); arb_print(a); flint_printf("\n\n");
            flint_printf("n = %d\n\n", n);
            flint_printf("b = "); arb_print(b); flint_printf("\n\n");
            flint_printf("c = "); arb_print(c); flint_printf("\n\n");
            flint_printf("d = "); arb_print(d); flint_printf("\n\n");
            flint_abort();
        }

        arb_set(c, a);
        arb_pow(c, c, b, prec);

        if (!arb_overlaps(c, d))
        {
            flint_printf("FAIL: interval from zero; alias 1\n\n");
            flint_printf("a = "); arb_print(a); flint_printf("\n\n");
            flint_printf("n = %d\n\n", n);
            flint_printf("b = "); arb_print(b); flint_printf("\n\n");
            flint_printf("c = "); arb_print(c); flint_printf("\n\n");
            flint_printf("d = "); arb_print(d); flint_printf("\n\n");
            flint_abort();
        }

        arb_set(c, b);
        arb_pow(c, a, c, prec);

        if (!arb_overlaps(c, d))
        {
            flint_printf("FAIL: interval from zero; alias 2\n\n");
            flint_printf("a = "); arb_print(a); flint_printf("\n\n");
            flint_printf("n = %d\n\n", n);
            flint_printf("b = "); arb_print(b); flint_printf("\n\n");
            flint_printf("c = "); arb_print(c); flint_printf("\n\n");
            flint_printf("d = "); arb_print(d); flint_printf("\n\n");
            flint_abort();
        }

        arb_clear(d);
        arb_clear(c);
        arb_clear(b);
        arb_clear(a);
    }

    /* a zero midpoint with a nonzero radius must not give nan for an exact integer exponent */
    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        ulong n, prec;
        arb_t a, b, c, d;

        arb_init(a);
        arb_init(b);
        arb_init(c);
        arb_init(d);

        prec = 2 + n_randint(state, 100);

        arf_zero(arb_midref(a));
        mag_randtest(arb_radref(a), state, 1 + n_randint(state, 100));
        if (mag_is_zero(arb_radref(a)))
            mag_one(arb_radref(a));

        n = 1 + n_randint(state, 100);
        arb_set_ui(b, n);

        arb_pow(c, a, b, prec);
        arb_pow_ui(d, a, n, prec);

        if (!arb_is_finite(c) || !arb_overlaps(c, d))
        {
            flint_printf("FAIL: zero midpoint, exact integer exponent\n\n");
            flint_printf("a = "); arb_print(a); flint_printf("\n\n");
            flint_printf("n = %wu\n\n", n);
            flint_printf("c = "); arb_print(c); flint_printf("\n\n");
            flint_printf("d = "); arb_print(d); flint_printf("\n\n");
            flint_abort();
        }

        arb_clear(a);
        arb_clear(b);
        arb_clear(c);
        arb_clear(d);
    }

    /* wide bases (integer, half-integer and other exponents, bases
       reaching into the negative numbers): the result contains the
       powers of points of the base, and a zero midpoint with a large
       integer exponent gives a finite result */
    for (iter = 0; iter < 2000 * flint_test_multiplier(); iter++)
    {
        arb_t x, y, z, p, q;
        slong prec, k;

        arb_init(x);
        arb_init(y);
        arb_init(z);
        arb_init(p);
        arb_init(q);

        prec = 2 + n_randint(state, 200);

        arb_randtest(x, state, 1 + n_randint(state, 100), 3);
        mag_randtest(arb_radref(x), state, 3);
        if (n_randint(state, 4) == 0)
            arf_zero(arb_midref(x));

        switch (n_randint(state, 4))
        {
            case 0:
                arb_set_si(y, (slong) n_randint(state, 40) - 20);
                break;
            case 1:
                arb_set_si(y, (slong) n_randint(state, 40) - 20);
                arb_mul_2exp_si(y, y, -1);
                break;
            case 2:
                arb_set_ui(y, n_randint(state, 1000));
                arb_mul_2exp_si(y, y, 60 + n_randint(state, 40));
                arb_add_ui(y, y, n_randint(state, 2), ARF_PREC_EXACT);
                break;
            default:
                arb_randtest(y, state, 1 + n_randint(state, 50), 2);
                break;
        }

        arb_pow(z, x, y, prec);

        for (k = 0; k < 5; k++)
        {
            /* a point of the base, and a point of the exponent */
            {
                arf_t t, u;
                arf_init(t);
                arf_init(u);
                arf_set_mag(t, arb_radref(x));
                arf_set_d(u, 2.0 * n_randint(state, 1001) / 1000.0 - 1.0);
                arf_mul(t, t, u, ARF_PREC_EXACT, ARF_RND_DOWN);
                arf_add(arb_midref(p), arb_midref(x), t, ARF_PREC_EXACT, ARF_RND_DOWN);
                mag_zero(arb_radref(p));
                arf_set_mag(t, arb_radref(y));
                arf_set_d(u, 2.0 * n_randint(state, 1001) / 1000.0 - 1.0);
                arf_mul(t, t, u, ARF_PREC_EXACT, ARF_RND_DOWN);
                arf_add(arb_midref(q), arb_midref(y), t, ARF_PREC_EXACT, ARF_RND_DOWN);
                mag_zero(arb_radref(q));
                arf_clear(t);
                arf_clear(u);
            }

            arb_pow(p, p, q, prec + 30);

            if (arb_is_finite(p) && !arb_overlaps(z, p))
            {
                flint_printf("FAIL: wide base (point not contained)\n\n");
                flint_printf("x = "); arb_printd(x, 15); flint_printf("\n");
                flint_printf("y = "); arb_printd(y, 15); flint_printf("\n");
                flint_printf("z = "); arb_printd(z, 15); flint_printf("\n");
                flint_printf("p = "); arb_printd(p, 15); flint_printf("\n");
                flint_abort();
            }
        }

        /* a zero midpoint with a positive integer exponent is finite */
        if (arf_is_zero(arb_midref(x)) && arb_is_int(y) && arb_is_positive(y) && !arb_is_finite(z))
        {
            flint_printf("FAIL: zero midpoint, integer exponent: not finite\n\n");
            flint_printf("x = "); arb_printd(x, 15); flint_printf("\n");
            flint_printf("y = "); arb_printd(y, 15); flint_printf("\n");
            flint_abort();
        }

        arb_clear(x);
        arb_clear(y);
        arb_clear(z);
        arb_clear(p);
        arb_clear(q);
    }

    TEST_FUNCTION_END(state);
}
