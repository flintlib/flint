/*
    Copyright (C) 2013 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpq.h"
#include "acb.h"

TEST_FUNCTION_START(acb_sqrt, state)
{
    slong iter;

    /* check (a^(1/2))^2 = a */
    for (iter = 0; iter < 10000 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t a, b, c;
        slong prec;

        acb_init(a);
        acb_init(b);
        acb_init(c);

        acb_randtest(a, state, 1 + n_randint(state, 2000), 10);
        acb_randtest(b, state, 1 + n_randint(state, 2000), 10);

        prec = 2 + n_randint(state, 2000);

        acb_sqrt(b, a, prec);
        acb_mul(c, b, b, prec);

        if (!acb_contains(c, a))
        {
            flint_printf("FAIL: containment\n\n");
            flint_printf("a = "); acb_print(a); flint_printf("\n\n");
            flint_printf("b = "); acb_print(b); flint_printf("\n\n");
            flint_printf("c = "); acb_print(c); flint_printf("\n\n");
            flint_abort();
        }

        acb_sqrt(a, a, prec);
        if (!acb_equal(a, b))
        {
            flint_printf("FAIL: aliasing\n\n");
            flint_printf("a = "); acb_print(a); flint_printf("\n\n");
            flint_printf("b = "); acb_print(b); flint_printf("\n\n");
            flint_abort();
        }

        acb_clear(a);
        acb_clear(b);
        acb_clear(c);
    }

    /* check that a^(1/2) encloses the square root of a point in a */
    for (iter = 0; iter < 10000 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t a, b, c, d;
        fmpq_t q;

        acb_init(a);
        acb_init(b);
        acb_init(c);
        acb_init(d);
        fmpq_init(q);

        acb_randtest(a, state, 1 + n_randint(state, 200), 10);

        /* let a touch the real axis from below or above, or cross it */
        if (n_randint(state, 2))
        {
            arf_set_mag(arb_midref(acb_imagref(a)),
                arb_radref(acb_imagref(a)));
            arf_mul_si(arb_midref(acb_imagref(a)), arb_midref(acb_imagref(a)),
                (slong) n_randint(state, 3) - 1, ARF_PREC_EXACT, ARF_RND_DOWN);
        }

        arb_get_rand_fmpq(q, state, acb_realref(a), 10);
        arb_set_fmpq(acb_realref(b), q, 200);
        arb_get_rand_fmpq(q, state, acb_imagref(a), 10);
        arb_set_fmpq(acb_imagref(b), q, 200);

        if (n_randint(state, 2))
        {
            acb_sqrt(c, a, 2 + n_randint(state, 200));
        }
        else
        {
            acb_set(c, a);  /* test aliasing */
            acb_sqrt(c, c, 2 + n_randint(state, 200));
        }

        acb_sqrt(d, b, 200);

        if (!acb_overlaps(c, d))
        {
            flint_printf("FAIL: enclosure\n\n");
            flint_printf("a = "); acb_printd(a, 30); flint_printf("\n\n");
            flint_printf("b = "); acb_printd(b, 30); flint_printf("\n\n");
            flint_printf("c = "); acb_printd(c, 30); flint_printf("\n\n");
            flint_printf("d = "); acb_printd(d, 30); flint_printf("\n\n");
            flint_abort();
        }

        acb_clear(a);
        acb_clear(b);
        acb_clear(c);
        acb_clear(d);
        fmpq_clear(q);
    }

    TEST_FUNCTION_END(state);
}
