/*
    Copyright (C) 2026 Vincent Delecroix

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "qqbar.h"

/* Set the real part (real_part nonzero) or the imaginary part of the stored
   enclosure of a copy of x0 to the exact value m 2^-k, which must be that
   part of x0, and refine it at prec: the part stays exact, the result
   overlaps the refinement of x0, and it has the accuracy asked for. */
static void
check_exact_part(const qqbar_t x0, int real_part, const fmpz_t m, slong k, slong prec)
{
    qqbar_t x, y;
    acb_t z, w;
    arb_t d;
    arb_ptr zpart;
    int fail;

    qqbar_init(x);
    qqbar_init(y);
    acb_init(z);
    acb_init(w);
    arb_init(d);

    qqbar_set(x, x0);
    qqbar_set(y, x0);

    arb_set_fmpz(d, m);
    arb_mul_2exp_si(d, d, -k);

    if (real_part)
        arb_set(acb_realref(QQBAR_ENCLOSURE(x)), d);
    else
        arb_set(acb_imagref(QQBAR_ENCLOSURE(x)), d);

    qqbar_enclosure_raw(z, x, prec);
    qqbar_enclosure_raw(w, y, prec);

    zpart = real_part ? acb_realref(z) : acb_imagref(z);

    fail = 0;
    if (!arb_equal(zpart, d))
    {
        flint_printf("FAIL (the %s part is not kept exact)\n", real_part ? "real" : "imaginary");
        fail = 1;
    }
    else if (!acb_overlaps(z, w))
    {
        flint_printf("FAIL (overlap)\n");
        fail = 1;
    }
    else if (acb_rel_accuracy_bits(z) < prec - 3)
    {
        flint_printf("FAIL (accuracy %wd)\n", acb_rel_accuracy_bits(z));
        fail = 1;
    }

    if (fail)
    {
        flint_printf("x = "); qqbar_print(x); flint_printf("\n\n");
        flint_printf("prec = %wd\n\n", prec);
        flint_printf("d = "); arb_print(d); flint_printf("\n\n");
        flint_printf("z re = "); arb_print(acb_realref(z)); flint_printf("\n\n");
        flint_printf("z im = "); arb_print(acb_imagref(z)); flint_printf("\n\n");
        flint_printf("w re = "); arb_print(acb_realref(w)); flint_printf("\n\n");
        flint_printf("w im = "); arb_print(acb_imagref(w)); flint_printf("\n\n");
        flint_abort();
    }

    qqbar_clear(x);
    qqbar_clear(y);
    acb_clear(z);
    acb_clear(w);
    arb_clear(d);
}

TEST_FUNCTION_START(qqbar_enclosure_raw, state)
{
    slong iter;

    /* a + i d or d + i a, a real of degree above 1, d a nonzero dyadic */
    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        qqbar_t a, b, x;
        fmpz_t m;
        slong k, prec;
        int real_part;

        qqbar_init(a);
        qqbar_init(b);
        qqbar_init(x);
        fmpz_init(m);

        do {
            qqbar_randtest_real(a, state, 3, 10);
        } while (qqbar_degree(a) == 1);

        fmpz_randtest_not_zero(m, state, 30);
        k = n_randint(state, 40);
        qqbar_set_fmpz(b, m);
        qqbar_mul_2exp_si(b, b, -k);

        real_part = n_randint(state, 2);
        qqbar_i(x);
        if (real_part)
        {
            qqbar_mul(x, x, a);
            qqbar_add(x, x, b);
        }
        else
        {
            qqbar_mul(x, x, b);
            qqbar_add(x, x, a);
        }

        prec = 2 + n_randint(state, 1500);

        check_exact_part(x, real_part, m, k, prec);

        qqbar_clear(a);
        qqbar_clear(b);
        qqbar_clear(x);
        fmpz_clear(m);
    }

    /* An exact part stored by qqbar_cache_enclosure is the part of the
       number: the cached number equals the number as built, and a second
       cache keeps the part. A number as built may already store an
       enclosure more accurate than asked, which the cache then leaves, so
       the part is checked only when it is exact. */
    {
        slong nexact = 0;

        for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
        {
            qqbar_t a, b, x, y, u, v;
            fmpz_t m;
            arb_t d;
            arb_ptr p;
            slong k, prec;
            int real_part, exact, which;

            qqbar_init(a);
            qqbar_init(b);
            qqbar_init(x);
            qqbar_init(y);
            qqbar_init(u);
            qqbar_init(v);
            fmpz_init(m);
            arb_init(d);

            do {
                qqbar_randtest_real(a, state, 3, 10);
            } while (qqbar_degree(a) == 1);

            fmpz_randtest_not_zero(m, state, 30);
            k = n_randint(state, 40);
            qqbar_set_fmpz(b, m);
            qqbar_mul_2exp_si(b, b, -k);

            real_part = n_randint(state, 2);
            qqbar_i(x);
            if (real_part)
            {
                qqbar_mul(x, x, a);
                qqbar_add(x, x, b);
            }
            else
            {
                qqbar_mul(x, x, b);
                qqbar_add(x, x, a);
            }

            arb_set_fmpz(d, m);
            arb_mul_2exp_si(d, d, -k);

            prec = 64 + n_randint(state, 200);
            qqbar_set(y, x);
            qqbar_cache_enclosure(y, prec);

            p = real_part ? acb_realref(QQBAR_ENCLOSURE(y))
                          : acb_imagref(QQBAR_ENCLOSURE(y));
            exact = arb_is_exact(p);
            nexact += exact;

            which = 0;
            if (exact && !arb_equal(p, d))
                which = 1;
            else if (!qqbar_equal(x, y) || !qqbar_equal(y, x))
                which = 2;
            else
            {
                qqbar_root_ui(u, x, 2);
                qqbar_root_ui(v, y, 2);
                if (!qqbar_equal(u, v))
                    which = 3;
            }

            if (!which)
            {
                qqbar_cache_enclosure(y, prec + 1 + n_randint(state, 300));
                p = real_part ? acb_realref(QQBAR_ENCLOSURE(y))
                              : acb_imagref(QQBAR_ENCLOSURE(y));

                if (exact && !arb_equal(p, d))
                    which = 4;
                else if (!qqbar_equal(x, y) || !qqbar_equal(y, x))
                    which = 5;
            }

            if (which)
            {
                flint_printf("FAIL: exact part, check %d\n\n", which);
                flint_printf("x = "); qqbar_print(x); flint_printf("\n\n");
                flint_printf("prec = %wd\n\n", prec);
                flint_printf("d = "); arb_print(d); flint_printf("\n\n");
                flint_printf("y re = "); arb_print(acb_realref(QQBAR_ENCLOSURE(y))); flint_printf("\n\n");
                flint_printf("y im = "); arb_print(acb_imagref(QQBAR_ENCLOSURE(y))); flint_printf("\n\n");
                flint_abort();
            }

            qqbar_clear(a);
            qqbar_clear(b);
            qqbar_clear(x);
            qqbar_clear(y);
            qqbar_clear(u);
            qqbar_clear(v);
            fmpz_clear(m);
            arb_clear(d);
        }

        if (nexact == 0)
        {
            flint_printf("FAIL: no stored exact part was met\n");
            flint_abort();
        }
    }

    /* 2^(1/10) + i with the imaginary part 1, 1/2 + i 3^(1/3) with the
       real part 1/2, at precisions above the stored accuracy */
    {
        qqbar_t a, x;
        fmpz_t m;
        slong precs[3] = {300, 1000, 4000};
        slong j;

        qqbar_init(a);
        qqbar_init(x);
        fmpz_init(m);
        fmpz_one(m);

        for (j = 0; j < 3; j++)
        {
            qqbar_set_ui(a, 2);
            qqbar_root_ui(a, a, 10);
            qqbar_i(x);
            qqbar_add(x, x, a);
            check_exact_part(x, 0, m, 0, precs[j]);

            qqbar_set_ui(a, 3);
            qqbar_root_ui(a, a, 3);
            qqbar_i(x);
            qqbar_mul(x, x, a);
            qqbar_set_ui(a, 1);
            qqbar_mul_2exp_si(a, a, -1);
            qqbar_add(x, x, a);
            check_exact_part(x, 1, m, 1, precs[j]);
        }

        qqbar_clear(a);
        qqbar_clear(x);
        fmpz_clear(m);
    }

    TEST_FUNCTION_END(state);
}
