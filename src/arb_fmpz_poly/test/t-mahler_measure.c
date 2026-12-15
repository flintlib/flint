/*
    Copyright (C) 2026 Vincent Delecroix

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz_poly.h"
#include "arb.h"
#include "acb.h"
#include "arb_fmpz_poly.h"

static void
mahler_fail(const char * msg, const fmpz_poly_t f, slong prec,
    const arb_t a, const arb_t b)
{
    flint_printf("FAIL: %s\n", msg);
    flint_printf("f = "); fmpz_poly_print_pretty(f, "x"); flint_printf("\n");
    flint_printf("prec = %wd\n", prec);
    flint_printf("a = "); arb_printn(a, 30, 0); flint_printf("\n");
    flint_printf("b = "); arb_printn(b, 30, 0); flint_printf("\n");
    flint_abort();
}

/* exact: the exact value if it is an integer, or decimal: a 34-digit value */
static void
check_value(const fmpz_poly_t f, slong exact, const char * decimal)
{
    static const slong precs[] = {2, 30, 53, 100};
    arb_t r, v;
    slong k;

    arb_init(r);
    arb_init(v);

    if (decimal != NULL)
    {
        char * s = flint_malloc(strlen(decimal) + 32);
        sprintf(s, "[%s +/- 1e-34]", decimal);
        if (arb_set_str(v, s, 200) != 0)
            flint_abort();
        flint_free(s);
    }
    else
        arb_set_si(v, exact);

    for (k = 0; k < 4; k++)
    {
        arb_fmpz_poly_mahler_measure(r, f, precs[k]);

        if (decimal == NULL && !arb_contains_si(r, exact))
            mahler_fail("exact value not contained", f, precs[k], r, v);

        if (!arb_overlaps(r, v))
            mahler_fail("no overlap with the decimal value", f, precs[k], r, v);

        if (exact == 0 && decimal == NULL)
        {
            if (!arb_is_zero(r))
                mahler_fail("zero is not exact", f, precs[k], r, v);
        }
        else if (arb_rel_accuracy_bits(r) < precs[k])
            mahler_fail("accuracy", f, precs[k], r, v);
    }

    arb_clear(r);
    arb_clear(v);
}

static void
check_fixed_values(void)
{
    fmpz_poly_t f, g;
    slong n;

    fmpz_poly_init(f);
    fmpz_poly_init(g);

    fmpz_poly_set_str(f, "4  -1 -1 0 1");
    check_value(f, 0, "1.3247179572447460259609088544780973");

    fmpz_poly_set_str(f, "11  1 1 0 -1 -1 -1 -1 -1 0 1 1");
    check_value(f, 0, "1.1762808182599175065440703384740350");

    fmpz_poly_set_str(f, "11  2 0 0 0 5 0 0 0 0 0 1");
    check_value(f, 0, "5.0250008742387935286872786007639613");

    fmpz_poly_set_str(f, "6  -1 -1 0 0 0 1");
    check_value(f, 0, "1.4098717208302613338696888506791483");

    fmpz_poly_set_str(f, "3  -3 0 2");
    check_value(f, 3, NULL);

    fmpz_poly_set_str(f, "3  -2 0 1");
    check_value(f, 2, NULL);
    fmpz_poly_set_str(f, "3  2 0 -1");
    check_value(f, 2, NULL);

    /* (x - 3)(x + 5)(2x - 1) */
    fmpz_poly_set_str(f, "2  -3 1");
    fmpz_poly_set_str(g, "2  5 1");
    fmpz_poly_mul(f, f, g);
    fmpz_poly_set_str(g, "2  -1 2");
    fmpz_poly_mul(f, f, g);
    check_value(f, 30, NULL);

    /* (x^2 - 2)^3 */
    fmpz_poly_set_str(f, "3  -2 0 1");
    fmpz_poly_pow(f, f, 3);
    check_value(f, 8, NULL);

    fmpz_poly_set_str(f, "6  0 0 0 0 -3 1");
    check_value(f, 3, NULL);

    for (n = 1; n <= 30; n++)
    {
        fmpz_poly_cyclotomic(f, n);
        check_value(f, 1, NULL);
    }

    fmpz_poly_set_str(f, "1  -7");
    check_value(f, 7, NULL);

    fmpz_poly_zero(f);
    check_value(f, 0, NULL);

    fmpz_poly_clear(f);
    fmpz_poly_clear(g);
}

static void
randpoly(fmpz_poly_t f, flint_rand_t state, slong maxlen)
{
    slong k, i;
    fmpz_poly_t g;

    fmpz_poly_init(g);
    fmpz_poly_one(f);

    k = 1 + n_randint(state, 3);
    for (i = 0; i < k; i++)
    {
        fmpz_poly_randtest_not_zero(g, state, 1 + n_randint(state, maxlen), 20);
        if (n_randint(state, 4) == 0)
            fmpz_poly_mul(g, g, g);
        fmpz_poly_mul(f, f, g);
    }

    fmpz_poly_clear(g);
}

TEST_FUNCTION_START(arb_fmpz_poly_mahler_measure, state)
{
    slong iter;

    check_fixed_values();

    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        fmpz_poly_t f, g, h;
        arb_t a, b, c, lc, norm;
        acb_ptr roots;
        slong prec, i, deg;
        fmpz_t s;

        fmpz_poly_init(f);
        fmpz_poly_init(g);
        fmpz_poly_init(h);
        arb_init(a);
        arb_init(b);
        arb_init(c);
        arb_init(lc);
        arb_init(norm);
        fmpz_init(s);

        prec = 2 + n_randint(state, 299);
        randpoly(f, state, 6);
        randpoly(g, state, 6);
        if (n_randint(state, 4) == 0)
            fmpz_poly_randtest_not_zero(f, state, 1 + n_randint(state, 12), 20);

        arb_fmpz_poly_mahler_measure(a, f, prec);

        if (arb_rel_accuracy_bits(a) < prec)
            mahler_fail("accuracy", f, prec, a, a);

        arb_set_fmpz(lc, fmpz_poly_lead(f));
        arb_abs(lc, lc);
        if (arb_lt(a, lc))
            mahler_fail("M(f) < |lc(f)|", f, prec, a, lc);

        fmpz_zero(s);
        for (i = 0; i < f->length; i++)
            fmpz_addmul(s, f->coeffs + i, f->coeffs + i);
        arb_set_fmpz(norm, s);
        arb_sqrt(norm, norm, 64);
        if (arb_gt(a, norm))
            mahler_fail("M(f) > ||f||_2", f, prec, a, norm);

        /* multiplicativity */
        fmpz_poly_mul(h, f, g);
        arb_fmpz_poly_mahler_measure(b, h, prec);
        arb_fmpz_poly_mahler_measure(c, g, prec);
        arb_mul(c, c, a, 2 * prec + 10);
        if (!arb_overlaps(b, c))
            mahler_fail("M(fg) != M(f) M(g)", h, prec, b, c);

        /* reversal */
        if (!fmpz_is_zero(f->coeffs))
        {
            fmpz_poly_reverse(h, f, f->length);
            arb_fmpz_poly_mahler_measure(b, h, prec);
            if (!arb_overlaps(a, b))
                mahler_fail("M(reverse f) != M(f)", f, prec, a, b);
        }

        /* from the roots */
        deg = fmpz_poly_degree(f);
        if (deg >= 1 && fmpz_poly_is_squarefree(f))
        {
            roots = _acb_vec_init(deg);
            arb_fmpz_poly_complex_roots(roots, f, 0, prec);
            _arb_fmpz_poly_mahler_measure_roots(b, fmpz_poly_lead(f),
                roots, deg, prec + 10);
            if (!arb_overlaps(a, b))
                mahler_fail("roots version", f, prec, a, b);
            _acb_vec_clear(roots, deg);
        }

        fmpz_poly_clear(f);
        fmpz_poly_clear(g);
        fmpz_poly_clear(h);
        arb_clear(a);
        arb_clear(b);
        arb_clear(c);
        arb_clear(lc);
        arb_clear(norm);
        fmpz_clear(s);
    }

    TEST_FUNCTION_END(state);
}
