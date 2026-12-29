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

/* Whether the part of z given by imag equals d and the other part is
   not exact. */
static int
dyadic_part_ok(const acb_t z, const arb_t d, int imag)
{
    if (imag)
        return arb_equal(acb_imagref(z), d) && !arb_is_exact(acb_realref(z));
    else
        return arb_equal(acb_realref(z), d) && !arb_is_exact(acb_imagref(z));
}

TEST_FUNCTION_START(qqbar_get_acb, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        qqbar_t x;
        acb_t z, w;
        slong prec1, prec2, acc1, acc2;

        qqbar_init(x);
        acb_init(z);
        acb_init(w);

        qqbar_randtest(x, state, 3, 400);
        prec1 = 2 + n_randint(state, 800);
        prec2 = prec1 + 2 + n_randint(state, 400);

        qqbar_get_acb(z, x, prec1);
        qqbar_get_acb(w, x, prec2);

        acc1 = arb_rel_accuracy_bits(acb_realref(z));
        acc2 = arb_rel_accuracy_bits(acb_imagref(z));

        if (acc1 < prec1 - 2 || acc2 < prec1 - 2)
        {
            flint_printf("FAIL!\n");
            flint_printf("x = "); qqbar_print(x); flint_printf("\n\n");
            flint_printf("z = "); acb_printn(z, 1000, ARB_STR_CONDENSE * 30); flint_printf("\n\n");
            flint_printf("prec1 = %wd, acc1 = %wd, acc2 = %wd\n\n", prec1, acc1, acc2);
            flint_abort();
        }

        acc1 = arb_rel_accuracy_bits(acb_realref(w));
        acc2 = arb_rel_accuracy_bits(acb_imagref(w));

        if (acc1 < prec2 - 2 || acc2 < prec2 - 2)
        {
            flint_printf("FAIL!\n");
            flint_printf("x = "); qqbar_print(x); flint_printf("\n\n");
            flint_printf("w = "); acb_printn(w, 1000, ARB_STR_CONDENSE * 30); flint_printf("\n\n");
            flint_printf("prec2 = %wd, acc1 = %wd, acc2 = %wd\n\n", prec2, acc1, acc2);
            flint_abort();
        }

        if (!acb_overlaps(z, w))
        {
            flint_printf("FAIL!\n");
            flint_printf("x = "); qqbar_print(x); flint_printf("\n\n");
            flint_printf("z re = "); arb_printn(acb_realref(z), 1000, 0); flint_printf("\n\n");
            flint_printf("z im = "); arb_printn(acb_imagref(z), 1000, 0); flint_printf("\n\n");
            flint_printf("w re = "); arb_printn(acb_realref(w), 1000, 0); flint_printf("\n\n");
            flint_printf("w im = "); arb_printn(acb_imagref(w), 1000, 0); flint_printf("\n\n");
            flint_printf("z re = "); arb_print(acb_realref(z)); flint_printf("\n\n");
            flint_printf("z im = "); arb_print(acb_imagref(z)); flint_printf("\n\n");
            flint_printf("w re = "); arb_print(acb_realref(w)); flint_printf("\n\n");
            flint_printf("w im = "); arb_print(acb_imagref(w)); flint_printf("\n\n");
            flint_printf("prec1 = %wd, prec2 = %wd\n\n", prec1, prec2);
            flint_abort();
        }

        qqbar_clear(x);
        acb_clear(z);
        acb_clear(w);
    }

    /* A dyadic part m 2^(-k) with m of at most prec bits and
       k <= prec + 30 is returned exact. */
    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        qqbar_t x, a, d, u;
        acb_t z, w;
        arb_t v;
        fmpz_t m;
        slong prec, k;
        int imag;

        qqbar_init(x);
        qqbar_init(a);
        qqbar_init(d);
        qqbar_init(u);
        acb_init(z);
        acb_init(w);
        arb_init(v);
        fmpz_init(m);

        do {
            qqbar_randtest_real(a, state, 3, 10);
        } while (qqbar_degree(a) == 1);

        prec = 2 + n_randint(state, 800);
        fmpz_randtest_not_zero(m, state, FLINT_MIN(prec, 200));
        k = n_randint(state, prec + 31);
        imag = n_randint(state, 2);

        qqbar_set_fmpz(d, m);
        qqbar_mul_2exp_si(d, d, -k);
        arb_set_fmpz(v, m);
        arb_mul_2exp_si(v, v, -k);

        qqbar_i(u);
        if (imag)
        {
            qqbar_mul(u, u, d);
            qqbar_add(x, a, u);
        }
        else
        {
            qqbar_mul(u, u, a);
            qqbar_add(x, d, u);
        }

        qqbar_get_acb(z, x, prec);

        qqbar_cache_enclosure(x, 2 + n_randint(state, 800));
        qqbar_get_acb(w, x, prec);

        if (!dyadic_part_ok(z, v, imag) || !dyadic_part_ok(w, v, imag) ||
            !acb_overlaps(z, w))
        {
            flint_printf("FAIL (dyadic part)\n");
            flint_printf("x = "); qqbar_print(x); flint_printf("\n\n");
            flint_printf("m = "); fmpz_print(m); flint_printf("\n\n");
            flint_printf("k = %wd, prec = %wd, imag = %d\n\n", k, prec, imag);
            flint_printf("z = "); acb_print(z); flint_printf("\n\n");
            flint_printf("w = "); acb_print(w); flint_printf("\n\n");
            flint_abort();
        }

        qqbar_clear(x);
        qqbar_clear(a);
        qqbar_clear(d);
        qqbar_clear(u);
        acb_clear(z);
        acb_clear(w);
        arb_clear(v);
        fmpz_clear(m);
    }

    /* A dyadic part m 2^(-k) with m of more than prec significant bits is
       enclosed, to the accuracy of any other part. */
    for (iter = 0; iter < 30 * flint_test_multiplier(); iter++)
    {
        qqbar_t x, a, d, u;
        acb_t z;
        arb_t v;
        const arb_struct * part;
        fmpz_t m;
        slong prec, k;
        int imag;

        qqbar_init(x);
        qqbar_init(a);
        qqbar_init(d);
        qqbar_init(u);
        acb_init(z);
        arb_init(v);
        fmpz_init(m);

        do {
            qqbar_randtest_real(a, state, 3, 10);
        } while (qqbar_degree(a) == 1);

        prec = 2 + n_randint(state, 200);
        fmpz_randtest(m, state, prec);
        fmpz_abs(m, m);
        fmpz_setbit(m, prec + 1 + n_randint(state, 60));
        fmpz_setbit(m, 0);
        if (n_randint(state, 2))
            fmpz_neg(m, m);
        k = n_randint(state, prec + 31);
        imag = n_randint(state, 2);

        qqbar_set_fmpz(d, m);
        qqbar_mul_2exp_si(d, d, -k);
        arb_set_fmpz(v, m);
        arb_mul_2exp_si(v, v, -k);

        qqbar_i(u);
        if (imag)
        {
            qqbar_mul(u, u, d);
            qqbar_add(x, a, u);
        }
        else
        {
            qqbar_mul(u, u, a);
            qqbar_add(x, d, u);
        }

        qqbar_get_acb(z, x, prec);

        part = imag ? acb_imagref(z) : acb_realref(z);

        if (!arb_contains(part, v) || arb_is_exact(part) ||
            arb_rel_accuracy_bits(part) < prec - 2)
        {
            flint_printf("FAIL (dyadic part beyond prec bits)\n");
            flint_printf("x = "); qqbar_print(x); flint_printf("\n\n");
            flint_printf("m = "); fmpz_print(m); flint_printf("\n\n");
            flint_printf("k = %wd, prec = %wd, imag = %d\n\n", k, prec, imag);
            flint_printf("z = "); acb_print(z); flint_printf("\n\n");
            flint_abort();
        }

        qqbar_clear(x);
        qqbar_clear(a);
        qqbar_clear(d);
        qqbar_clear(u);
        acb_clear(z);
        arb_clear(v);
        fmpz_clear(m);
    }

    /* 1/2 + sqrt(3)/2 i and 2^(1/10) + i */
    {
        qqbar_t x, u;
        acb_t z;
        arb_t v;
        slong prec;

        qqbar_init(x);
        qqbar_init(u);
        acb_init(z);
        arb_init(v);

        qqbar_exp_pi_i(x, 1, 3);
        qqbar_get_acb(z, x, 64);
        arb_one(v);
        arb_mul_2exp_si(v, v, -1);

        if (!dyadic_part_ok(z, v, 0))
        {
            flint_printf("FAIL (exp(pi i/3))\n");
            flint_printf("z = "); acb_print(z); flint_printf("\n\n");
            flint_abort();
        }

        qqbar_set_ui(x, 2);
        qqbar_root_ui(x, x, 10);
        qqbar_i(u);
        qqbar_add(x, x, u);
        arb_one(v);

        for (prec = 2; prec <= 140; prec++)
        {
            qqbar_get_acb(z, x, prec);

            if (!dyadic_part_ok(z, v, 1))
            {
                flint_printf("FAIL (2^(1/10) + i)\n");
                flint_printf("prec = %wd\n\n", prec);
                flint_printf("z = "); acb_print(z); flint_printf("\n\n");
                flint_abort();
            }
        }

        qqbar_clear(x);
        qqbar_clear(u);
        acb_clear(z);
        arb_clear(v);
    }

    TEST_FUNCTION_END(state);
}
