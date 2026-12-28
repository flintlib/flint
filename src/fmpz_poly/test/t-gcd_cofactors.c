/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz.h"
#include "fmpz_poly.h"
#include "ulong_extras.h"

static void
_gcd_cofactors_check(const fmpz_poly_t G, const fmpz_poly_t Abar,
                     const fmpz_poly_t Bbar, const fmpz_poly_t A,
                     const fmpz_poly_t B, const char * what)
{
    fmpz_poly_t g, t;
    int ok;

    fmpz_poly_init(g);
    fmpz_poly_init(t);

    fmpz_poly_gcd(g, A, B);
    ok = fmpz_poly_equal(g, G);

    fmpz_poly_mul(t, G, Abar);
    ok = ok && fmpz_poly_equal(t, A);
    fmpz_poly_mul(t, G, Bbar);
    ok = ok && fmpz_poly_equal(t, B);

    /* gcd(0, 0) = 0 with zero cofactors */
    if (fmpz_poly_is_zero(A) && fmpz_poly_is_zero(B))
        ok = ok && fmpz_poly_is_zero(Abar) && fmpz_poly_is_zero(Bbar);

    if (!ok)
    {
        flint_printf("FAIL (%s)\n", what);
        flint_printf("A = "); fmpz_poly_print(A); flint_printf("\n");
        flint_printf("B = "); fmpz_poly_print(B); flint_printf("\n");
        flint_printf("G = "); fmpz_poly_print(G); flint_printf("\n");
        flint_printf("gcd = "); fmpz_poly_print(g); flint_printf("\n");
        flint_printf("Abar = "); fmpz_poly_print(Abar); flint_printf("\n");
        flint_printf("Bbar = "); fmpz_poly_print(Bbar); flint_printf("\n");
        fflush(stdout);
        flint_abort();
    }

    fmpz_poly_clear(g);
    fmpz_poly_clear(t);
}

TEST_FUNCTION_START(fmpz_poly_gcd_cofactors, state)
{
    slong iter;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        fmpz_poly_t A, B, G, Abar, Bbar, g, s;
        flint_bitcnt_t bits;
        slong len, k;

        fmpz_poly_init(A);
        fmpz_poly_init(B);
        fmpz_poly_init(G);
        fmpz_poly_init(Abar);
        fmpz_poly_init(Bbar);
        fmpz_poly_init(g);
        fmpz_poly_init(s);

        /* small coefficients (heuristic gcd), large ones (modular gcd),
           and short inputs (subresultant gcd) */
        switch (n_randint(state, 4))
        {
            case 0: bits = 1 + n_randint(state, 12); break;
            case 1: bits = 1 + n_randint(state, 64); break;
            case 2: bits = 1 + n_randint(state, 400); break;
            default: bits = 1 + n_randint(state, 30); break;
        }
        len = n_randint(state, 4) == 0 ? n_randint(state, 7) : n_randint(state, 80);
        if (n_randint(state, 10) == 0)
            len = n_randint(state, 300);

        fmpz_poly_randtest(A, state, len, bits);
        fmpz_poly_randtest(B, state, n_randint(state, len + 20), bits);

        /* a common factor, often */
        if (n_randint(state, 4) != 0)
        {
            fmpz_poly_randtest_not_zero(g, state, 1 + n_randint(state, len < 80 ? 40 : 200), bits);
            fmpz_poly_mul(A, A, g);
            fmpz_poly_mul(B, B, g);
        }

        /* B dividing A, or equal to it up to sign */
        if (n_randint(state, 10) == 0)
        {
            fmpz_poly_mul(A, A, B);
            if (n_randint(state, 2))
                fmpz_poly_neg(A, A);
        }

        /* powers of x, contents and signs */
        if (n_randint(state, 4) == 0)
            fmpz_poly_shift_left(A, A, n_randint(state, 5));
        if (n_randint(state, 4) == 0)
            fmpz_poly_shift_left(B, B, n_randint(state, 5));
        if (n_randint(state, 4) == 0)
        {
            fmpz_poly_set_si(s, (slong) n_randint(state, 1000) - 500);
            fmpz_poly_mul(A, A, s);
        }
        if (n_randint(state, 4) == 0)
        {
            fmpz_poly_set_si(s, (slong) n_randint(state, 1000) - 500);
            fmpz_poly_mul(B, B, s);
        }

        fmpz_poly_gcd_cofactors(G, Abar, Bbar, A, B);
        _gcd_cofactors_check(G, Abar, Bbar, A, B, "no aliasing");

        /* aliasing of each output with each input */
        k = n_randint(state, 6);
        fmpz_poly_set(s, (k % 2 == 0) ? A : B);
        switch (k)
        {
            case 0: fmpz_poly_gcd_cofactors(s, Abar, Bbar, s, B); break;
            case 1: fmpz_poly_gcd_cofactors(s, Abar, Bbar, A, s); break;
            case 2: fmpz_poly_gcd_cofactors(G, s, Bbar, s, B); break;
            case 3: fmpz_poly_gcd_cofactors(G, s, Bbar, A, s); break;
            case 4: fmpz_poly_gcd_cofactors(G, Abar, s, s, B); break;
            default: fmpz_poly_gcd_cofactors(G, Abar, s, A, s); break;
        }
        if (k <= 1)
            _gcd_cofactors_check(s, Abar, Bbar, A, B, "aliasing G");
        else if (k <= 3)
            _gcd_cofactors_check(G, s, Bbar, A, B, "aliasing Abar");
        else
            _gcd_cofactors_check(G, Abar, s, A, B, "aliasing Bbar");

        /* both inputs the same object */
        fmpz_poly_set(s, A);
        fmpz_poly_gcd_cofactors(G, Abar, Bbar, s, s);
        _gcd_cofactors_check(G, Abar, Bbar, A, A, "A = B");

        fmpz_poly_clear(A);
        fmpz_poly_clear(B);
        fmpz_poly_clear(G);
        fmpz_poly_clear(Abar);
        fmpz_poly_clear(Bbar);
        fmpz_poly_clear(g);
        fmpz_poly_clear(s);
    }

    TEST_FUNCTION_END(state);
}
