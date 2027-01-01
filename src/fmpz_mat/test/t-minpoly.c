/*
    Copyright (C) 2011 Fredrik Johansson
    Copyright (C) 2012 Sebastian Pancratz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz.h"
#include "fmpz_mat.h"
#include "ulong_extras.h"
#include "fmpz_poly.h"

/* NOTE: Clang >= 18 cannot compile this on x86 systems for some reason.
 * Therefore, push this to a separate function to avoid segfaults during
 * compilation. */
FLINT_STATIC_NOINLINE void set_matrix(fmpz_mat_t am, slong n)
{
    slong ix, jx;

    for (ix = 0; ix < n/2; ix++)
        for (jx = 0; jx < n/2; jx++)
        {
            fmpz_zero(fmpz_mat_entry(am, ix + n/2, jx));
            fmpz_zero(fmpz_mat_entry(am, ix, jx + n/2));
            fmpz_set(fmpz_mat_entry(am, ix + n/2, jx + n/2), fmpz_mat_entry(am, ix, jx));
        }
}

TEST_FUNCTION_START(fmpz_mat_minpoly, state)
{
    slong n, rep;

    for (rep = 0; rep < 1000 * flint_test_multiplier(); rep++)
    {
        fmpz_t c;
        fmpz_mat_t A;
        fmpz_poly_t f, g, q, r;
        slong ix;

        n = n_randint(state, 10);

        fmpz_init(c);
        fmpz_mat_init(A, n, n);
        fmpz_poly_init(f);
        fmpz_poly_init(g);
        fmpz_poly_init(q);
        fmpz_poly_init(r);

        if (n_randint(state, 50) == 0)
            fmpz_mat_randtest(A, state, 10000);
        else
            fmpz_mat_randtest(A, state, 10);

        set_matrix(A, n);

        for (ix = 0; ix < 10; ix++)
        {
           fmpz_randtest(c, state, 5);
           fmpz_mat_similarity(A, n_randint(state, n), c);
        }

        /* the old value of the output must not matter */
        fmpz_poly_randtest(f, state, 20, 200);
        fmpz_mat_minpoly(f, A);
        fmpz_mat_charpoly(g, A);

        fmpz_poly_divrem(q, r, g, f);

        if (!fmpz_poly_is_zero(r))
        {
            flint_printf("FAIL: minpoly(A) doesn't divide charpoly(A).\n");
            flint_printf("Matrix A:\n"), fmpz_mat_print(A), flint_printf("\n");
            flint_printf("mp(A) = "), fmpz_poly_print_pretty(f, "X"), flint_printf("\n");
            flint_printf("cp(A) = "), fmpz_poly_print_pretty(g, "X"), flint_printf("\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_clear(c);
        fmpz_mat_clear(A);
        fmpz_poly_clear(f);
        fmpz_poly_clear(g);
        fmpz_poly_clear(q);
        fmpz_poly_clear(r);
    }

    for (rep = 0; rep < 1000 * flint_test_multiplier(); rep++)
    {
        fmpz_t c;
        fmpz_mat_t A, B;
        fmpz_poly_t f, g;
        slong ix;

        n = n_randint(state, 10);

        fmpz_init(c);
        fmpz_mat_init(A, n, n);
        fmpz_mat_init(B, n, n);
        fmpz_poly_init(f);
        fmpz_poly_init(g);

        fmpz_mat_randtest(A, state, 10);

        set_matrix(A, n);

        fmpz_mat_set(B, A);

        for (ix = 0; ix < 10; ix++)
        {
           fmpz_randtest(c, state, 5);
           fmpz_mat_similarity(B, n_randint(state, n), c);
        }

        fmpz_mat_minpoly(f, A);
        fmpz_mat_minpoly(g, B);

        if (!fmpz_poly_equal(f, g))
        {
            flint_printf("FAIL: minpoly(A) != minpoly(P^{-1}AP).\n");
            flint_printf("Matrix A:\n"), fmpz_mat_print(A), flint_printf("\n");
            flint_printf("Matrix P^{-1}AP:\n"), fmpz_mat_print(B), flint_printf("\n");
            flint_printf("mp(A) = "), fmpz_poly_print_pretty(f, "X"), flint_printf("\n");
            flint_printf("mp(P^{-1}AP) = "), fmpz_poly_print_pretty(g, "X"), flint_printf("\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_clear(c);
        fmpz_mat_clear(A);
        fmpz_mat_clear(B);
        fmpz_poly_clear(f);
        fmpz_poly_clear(g);
    }

    /* lambda I + c A where c is a product of the first primes used by
       the modular algorithm, which are bad for this matrix: the minimal
       polynomial is c^d mu_A((x - lambda) / c) */
    for (rep = 0; rep < 100 * flint_test_multiplier(); rep++)
    {
        fmpz_mat_t A, B;
        fmpz_poly_t f, g, h, t;
        fmpz_t c, lambda, cp, e, u;
        ulong p;
        slong d, i, k;

        n = 1 + n_randint(state, 6);

        fmpz_mat_init(A, n, n);
        fmpz_mat_init(B, n, n);
        fmpz_poly_init(f);
        fmpz_poly_init(g);
        fmpz_poly_init(h);
        fmpz_poly_init(t);
        fmpz_init(c);
        fmpz_init(lambda);
        fmpz_init(cp);
        fmpz_init(e);
        fmpz_init(u);

        fmpz_mat_randtest(A, state, 1 + n_randint(state, 5));
        if (n_randint(state, 2))
            set_matrix(A, n);

        fmpz_one(c);
        p = UWORD(1) << (FLINT_BITS - 1);
        k = 1 + n_randint(state, 4);
        for (i = 0; i < k; i++)
        {
            p = n_nextprime(p, 0);
            fmpz_mul_ui(c, c, p);
        }

        fmpz_randtest(lambda, state, 10);

        fmpz_mat_scalar_mul_fmpz(B, A, c);
        for (i = 0; i < n; i++)
            fmpz_add(fmpz_mat_entry(B, i, i), fmpz_mat_entry(B, i, i), lambda);

        fmpz_mat_minpoly(h, A);
        d = fmpz_poly_degree(h);

        /* g = sum_i h_i c^(d - i) (x - lambda)^i, by Horner's rule */
        fmpz_poly_zero(g);
        fmpz_poly_set_coeff_si(t, 1, 1);
        fmpz_neg(e, lambda);
        fmpz_poly_set_coeff_fmpz(t, 0, e);
        fmpz_one(cp);

        for (i = d; i >= 0; i--)
        {
            fmpz_poly_mul(g, g, t);
            fmpz_poly_get_coeff_fmpz(e, h, i);
            fmpz_mul(e, e, cp);
            fmpz_poly_get_coeff_fmpz(u, g, 0);
            fmpz_add(u, u, e);
            fmpz_poly_set_coeff_fmpz(g, 0, u);
            fmpz_mul(cp, cp, c);
        }

        fmpz_mat_minpoly(f, B);

        if (!fmpz_poly_equal(f, g))
            TEST_FUNCTION_FAIL("minpoly(lambda I + c A) with bad primes\n"
                               "A = %{fmpz_mat}\nlambda = %{fmpz}\nk = %wd\n"
                               "minpoly = %{fmpz_poly}\nexpected = %{fmpz_poly}\n",
                               A, lambda, k, f, g);

        fmpz_mat_clear(A);
        fmpz_mat_clear(B);
        fmpz_poly_clear(f);
        fmpz_poly_clear(g);
        fmpz_poly_clear(h);
        fmpz_poly_clear(t);
        fmpz_clear(c);
        fmpz_clear(lambda);
        fmpz_clear(cp);
        fmpz_clear(e);
        fmpz_clear(u);
    }

    /* special case: zero matrix used to give incorrect result: constant 1 polynomial */
    {
        fmpz_mat_t A;
        fmpz_poly_t f;

        fmpz_mat_init(A, 2, 2);
        fmpz_poly_init(f);

        fmpz_mat_zero(A);
        fmpz_mat_minpoly(f, A);

        if (fmpz_poly_length(f) != 2 || f->coeffs[0] != 0 || f->coeffs[1] != 1)
            TEST_FUNCTION_FAIL("minpoly(A) != X for zero matrix A\n"
                               "minpoly(A) = %{fmpz_poly}\n",
                               f);

        fmpz_mat_clear(A);
        fmpz_poly_clear(f);
    }

    TEST_FUNCTION_END(state);
}
