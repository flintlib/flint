/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "radix.h"

TEST_FUNCTION_START(radix_set_mpn, state)
{
    slong iter;

    /* short inputs: digits are reduced and the conversion round-trips */
    for (iter = 0; iter < 10000 * flint_test_multiplier(); iter++)
    {
        radix_t radix;
        ulong a[3], b[3 * FLINT_BITS], c[4];
        slong n, l1, l2, i;

        radix_init_randtest(radix, state);
        n = n_randint(state, 4);
        for (i = 0; i < n; i++)
            a[i] = n_randtest(state);
        while (n > 0 && a[n - 1] == 0)
            n--;

        l1 = radix_set_mpn(b, a, n, radix);

        for (i = 0; i < l1; i++)
        {
            if (b[i] >= LIMB_RADIX(radix) || (i == l1 - 1 && b[i] == 0))
            {
                flint_printf("FAIL (short, digits)\n");
                flint_printf("%{ulong*}\n%{ulong*}\n", a, n, b, l1);
                flint_abort();
            }
        }

        l2 = (l1 == 0) ? 0 : radix_get_mpn(c, b, l1, radix);
        if (l2 != n || (n != 0 && mpn_cmp(a, c, n) != 0))
        {
            flint_printf("FAIL (short, roundtrip)\n");
            flint_printf("%{ulong*}\n%{ulong*}\n", a, n, b, l1);
            flint_abort();
        }

        radix_clear(radix);
    }

    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        radix_t radix;
        nn_ptr a, b, c;
        slong n, l1, n2;
        ulong h1, h2, p = 1932735323;

        radix_init_randtest(radix, state);

        do {
            n = n_randint(state, 4000);
            n2 = radix_set_mpn_need_alloc(n, radix);
        } while (n2 > 8000);

        if (iter % 8 == 0)
            flint_set_num_threads(1 + n_randint(state, 8));
        a = flint_malloc(n * sizeof(ulong));
        b = flint_malloc(n2 * sizeof(ulong));
        c = flint_malloc(n2 * sizeof(ulong));

        if (n != 0)
            flint_mpn_rrandom(a, state, n);

        l1 = radix_set_mpn(b, a, n, radix);

        h1 = (n == 0) ? 0 : mpn_divrem_1(c, 0, a, n, p);
        h2 = (l1 == 0) ? 0 : radix_divrem_1(c, b, l1, p, radix);

        if (h1 != h2)
        {
            flint_printf("FAIL (hash)\n");
            flint_printf("%{ulong*}\n", a, n);
            flint_printf("%{ulong*}\n", b, l1);
            flint_printf("h1 = %wu, h2 = %wu\n", h1, h2);
            flint_abort();
        }

        radix_clear(radix);

        flint_free(a);
        flint_free(b);
        flint_free(c);
    }

    for (iter = 0; iter < 10000 * flint_test_multiplier(); iter++)
    {
        radix_t radix;
        nn_ptr a, b, c, d;
        slong n, n2, n3, l1, l2, l3;

        radix_init_randtest(radix, state);

        do {
            n = n_randint(state, 100);
            n2 = radix_set_mpn_need_alloc(n, radix);
        } while (n2 > 500);
        n3 = n + 1;

        a = flint_malloc(n * sizeof(ulong));
        b = flint_malloc(n2 * sizeof(ulong));
        c = flint_malloc(n3 * sizeof(ulong));
        d = flint_malloc(n2 * sizeof(ulong));

        if (n != 0)
            flint_mpn_rrandom(a, state, n);

        radix_randtest_limbs(b, state, n2, radix);
        radix_randtest_limbs(d, state, n2, radix);

        if (n3 != 0)
            flint_mpn_rrandom(c, state, n3);

        l1 = radix_set_mpn_basecase(b, a, n, radix);
        l2 = radix_get_mpn(c, b, l1, radix);

        if (l2 > n || (l2 > 0 && mpn_cmp(a, c, l2) != 0) || (n > l2 && !mpn_zero_p(a + l2, n - l2)))
        {
            flint_printf("FAIL set_mpn\n");
            flint_printf("%{ulong*}\n", a, n);
            flint_printf("%{ulong*}\n", b, l1);
            flint_printf("%{ulong*}\n", c, l2);
            flint_abort();
        }

        l3 = radix_set_mpn(d, a, n, radix);

        if (l3 != l1 || (l1 > 0 && mpn_cmp(b, d, l1) != 0))
        {
            flint_printf("FAIL set_mpn\n");
            flint_printf("%{ulong*}\n", a, n);
            flint_printf("set_mpn_basecase:\n");
            flint_printf("%{ulong*}\n", b, l1);
            flint_printf("set_mpn:\n");
            flint_printf("%{ulong*}\n", d, l3);
            flint_abort();
        }

        radix_clear(radix);

        flint_free(a);
        flint_free(b);
        flint_free(c);
        flint_free(d);
    }

    TEST_FUNCTION_END(state);
}
