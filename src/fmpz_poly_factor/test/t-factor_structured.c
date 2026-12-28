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
#include "fmpz_poly_factor.h"
#include "nmod_poly.h"
#include "nmod_poly_factor.h"

/* S(x) <- S(x + sqrt(a)) S(x - sqrt(a)) */
static void
_test_radical_step(fmpz_poly_t S, slong a)
{
    slong i;
    fmpz_poly_t A, B, T, U;
    fmpz_t c, d;

    fmpz_poly_init(A); fmpz_poly_init(B); fmpz_poly_init(T); fmpz_poly_init(U);
    fmpz_init(c); fmpz_init(d);
    for (i = fmpz_poly_degree(S); i >= 0; i--)
    {
        fmpz_poly_shift_left(T, A, 1);
        fmpz_poly_scalar_addmul_si(T, B, a);
        fmpz_poly_get_coeff_fmpz(c, S, i);
        fmpz_poly_get_coeff_fmpz(d, T, 0);
        fmpz_add(d, d, c);
        fmpz_poly_set_coeff_fmpz(T, 0, d);
        fmpz_poly_shift_left(U, B, 1);
        fmpz_poly_add(U, U, A);
        fmpz_poly_swap(A, T);
        fmpz_poly_swap(B, U);
    }
    fmpz_poly_sqr(T, A);
    fmpz_poly_sqr(U, B);
    fmpz_poly_scalar_mul_si(U, U, a);
    fmpz_poly_sub(S, T, U);
    fmpz_poly_clear(A); fmpz_poly_clear(B); fmpz_poly_clear(T); fmpz_poly_clear(U);
    fmpz_clear(c); fmpz_clear(d);
}

/* check that fac is a factorisation of f into irreducibles, using the
   independent Zassenhaus code to test each factor; return number of
   irreducible factors found by Zassenhaus for f, or -1 on failure */
static int
_check_factorisation(const fmpz_poly_t f, const fmpz_poly_factor_t fac)
{
    slong j;
    fmpz_poly_t P, t;
    int ok = 1;

    fmpz_poly_init(P);
    fmpz_poly_init(t);
    fmpz_poly_set_fmpz(P, &fac->c);
    for (j = 0; j < fac->num; j++)
    {
        fmpz_poly_factor_t g;

        fmpz_poly_pow(t, fac->p + j, fac->exp[j]);
        fmpz_poly_mul(P, P, t);

        if (fmpz_poly_degree(fac->p + j) < 1)
        {
            ok = 0;
            break;
        }

        fmpz_poly_factor_init(g);
        fmpz_poly_factor_zassenhaus(g, fac->p + j);
        if (g->num != 1 || g->exp[0] != 1 || !fmpz_is_pm1(&g->c))
            ok = 0;
        fmpz_poly_factor_clear(g);
    }
    if (!fmpz_poly_equal(P, f))
        ok = 0;
    fmpz_poly_clear(P);
    fmpz_poly_clear(t);
    return ok;
}

TEST_FUNCTION_START(fmpz_poly_factor_structured, state)
{
    slong iter;

    /* translated radical sums, possibly reducible, possibly times a factor */
    for (iter = 0; iter < 60 * flint_test_multiplier(); iter++)
    {
        fmpz_poly_t f, g, s;
        fmpz_poly_factor_t fac, fz;
        slong k = n_randint(state, 4) + 2, j, a[8];
        fmpz_t c;

        fmpz_poly_init(f); fmpz_poly_init(g); fmpz_poly_init(s);
        fmpz_poly_factor_init(fac); fmpz_poly_factor_init(fz);
        fmpz_init(c);

        for (j = 0; j < k; j++)
        {
            slong l;
            do {
                a[j] = (slong) n_randint(state, 60) + 2;
                if (n_randint(state, 4) == 0)
                    a[j] = -a[j];
                for (l = 0; l < j; l++)
                    if (a[l] == a[j])
                        break;
            } while (l < j);
        }
        /* sometimes make the radicands dependent modulo squares */
        if (k >= 3 && n_randint(state, 3) == 0)
            a[k - 1] = a[0] * a[1];
        else if (n_randint(state, 6) == 0)
        {
            slong t = (slong) n_randint(state, 6) + 2;
            a[k - 1] = t * t;     /* a perfect square */
        }

        fmpz_poly_zero(s);
        fmpz_poly_set_coeff_ui(s, 1, 1);
        for (j = 0; j < k; j++)
            _test_radical_step(s, a[j]);

        fmpz_set_si(c, (slong) n_randint(state, 21) - 10);
        fmpz_poly_taylor_shift(f, s, c);

        if (n_randint(state, 4) == 0)
        {
            fmpz_poly_randtest_not_zero(g, state, n_randint(state, 5) + 2, 10);
            fmpz_poly_mul(f, f, g);
        }

        fmpz_poly_factor(fac, f);
        fmpz_poly_factor_zassenhaus(fz, f);

        if (!_check_factorisation(f, fac) || fac->num != fz->num)
        {
            flint_printf("FAIL (radical sum):\n");
            flint_printf("k = %wd, a =", k);
            for (j = 0; j < k; j++)
                flint_printf(" %wd", a[j]);
            flint_printf("\nf = "); fmpz_poly_print(f); flint_printf("\n");
            flint_printf("num = %wd, zassenhaus num = %wd\n", fac->num, fz->num);
            fflush(stdout);
            flint_abort();
        }

        fmpz_poly_clear(f); fmpz_poly_clear(g); fmpz_poly_clear(s);
        fmpz_poly_factor_clear(fac); fmpz_poly_factor_clear(fz);
        fmpz_clear(c);
    }

    /* products of many small factors (monic or not, small or large
       coefficients): exercises the precision ladder, pair tests and the
       trace-based block search */
    for (iter = 0; iter < 60 * flint_test_multiplier(); iter++)
    {
        fmpz_poly_t f, g;
        fmpz_poly_factor_t fac;
        slong m = n_randint(state, 40) + 2, j;
        int monic = n_randint(state, 2);
        flint_bitcnt_t bits = n_randint(state, 3) == 0 ?
                    n_randint(state, 200) + 2 : n_randint(state, 12) + 2;

        fmpz_poly_init(f); fmpz_poly_init(g);
        fmpz_poly_factor_init(fac);

        fmpz_poly_one(f);
        for (j = 0; j < m && fmpz_poly_degree(f) < 120; j++)
        {
            slong d = n_randint(state, 6) + 1;
            fmpz_poly_randtest(g, state, d + 1, bits);
            if (monic || fmpz_is_zero(g->coeffs + d))
                fmpz_poly_set_coeff_ui(g, d, 1);
            if (fmpz_poly_degree(g) < 1)
                continue;
            fmpz_poly_mul(f, f, g);
            /* occasionally repeat a factor */
            if (n_randint(state, 20) == 0)
                fmpz_poly_mul(f, f, g);
        }

        fmpz_poly_factor(fac, f);

        if (!_check_factorisation(f, fac))
        {
            flint_printf("FAIL (products):\n");
            flint_printf("f = "); fmpz_poly_print(f); flint_printf("\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_poly_clear(f); fmpz_poly_clear(g);
        fmpz_poly_factor_clear(fac);
    }

    /* scaled roots: f = primitive part of F(s x) with s built from small
       primes, as for minimal polynomials of algebraic numbers with a
       denominator (root scaling) */
    for (iter = 0; iter < 30 * flint_test_multiplier(); iter++)
    {
        fmpz_poly_t f, g, S;
        fmpz_poly_factor_t fac;
        slong m = n_randint(state, 4) + 1, j;
        ulong s = UWORD(1) << n_randint(state, 6);

        if (n_randint(state, 2))
            s *= n_pow(3, n_randint(state, 4));
        if (n_randint(state, 3) == 0)
            s *= 5;
        s = FLINT_MAX(s, 2);

        fmpz_poly_init(f); fmpz_poly_init(g); fmpz_poly_init(S);
        fmpz_poly_factor_init(fac);

        fmpz_poly_one(f);
        for (j = 0; j < m; j++)
        {
            slong d = n_randint(state, 12) + 1;
            fmpz_poly_randtest(g, state, d + 1, n_randint(state, 20) + 2);
            fmpz_poly_set_coeff_ui(g, d, 1);
            fmpz_poly_mul(f, f, g);
        }
        fmpz_poly_zero(S);
        fmpz_poly_set_coeff_ui(S, 1, s);
        fmpz_poly_compose(f, f, S);
        fmpz_poly_primitive_part(f, f);

        fmpz_poly_factor(fac, f);

        if (!_check_factorisation(f, fac))
        {
            flint_printf("FAIL (scaled roots):\n");
            flint_printf("f = "); fmpz_poly_print(f); flint_printf("\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_poly_clear(f); fmpz_poly_clear(g); fmpz_poly_clear(S);
        fmpz_poly_factor_clear(fac);
    }

    /* large coefficients and few local factors, irreducible or times a
       small factor (trace certificate) */
    for (iter = 0; iter < 20 * flint_test_multiplier(); iter++)
    {
        fmpz_poly_t f, g;
        fmpz_poly_factor_t fac;
        slong d = n_randint(state, 40) + 8;

        fmpz_poly_init(f); fmpz_poly_init(g);
        fmpz_poly_factor_init(fac);

        fmpz_poly_randtest(f, state, d + 1, n_randint(state, 2000) + 200);
        if (fmpz_is_zero(f->coeffs + d))
            fmpz_poly_set_coeff_ui(f, d, 1);
        if (n_randint(state, 3) == 0)
            fmpz_poly_set_coeff_ui(f, d, 1);
        if (n_randint(state, 3) == 0)
        {
            fmpz_poly_randtest(g, state, n_randint(state, 4) + 2, 8);
            if (fmpz_poly_degree(g) >= 1)
                fmpz_poly_mul(f, f, g);
        }

        fmpz_poly_factor(fac, f);

        if (!_check_factorisation(f, fac))
        {
            flint_printf("FAIL (large coefficients):\n");
            flint_printf("f = "); fmpz_poly_print(f); flint_printf("\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_poly_clear(f); fmpz_poly_clear(g);
        fmpz_poly_factor_clear(fac);
    }

    /* S_7(x) S_7(x + 1) (degree 256, 192 local factors modulo every
       prime): the knapsack beyond 128 leaves, in dimension above 150 */
    {
        fmpz_poly_t f, g, s;
        fmpz_poly_factor_t fac;
        static const slong a[7] = {2, 3, 5, 7, 11, 13, 17};
        fmpz_t c;
        slong j;

        fmpz_poly_init(f); fmpz_poly_init(g); fmpz_poly_init(s);
        fmpz_poly_factor_init(fac);
        fmpz_init(c);

        fmpz_poly_zero(s);
        fmpz_poly_set_coeff_ui(s, 1, 1);
        for (j = 0; j < 7; j++)
            _test_radical_step(s, a[j]);
        fmpz_one(c);
        fmpz_poly_taylor_shift(g, s, c);
        fmpz_poly_mul(f, s, g);

        fmpz_poly_factor(fac, f);

        if (fac->num != 2 || !fmpz_is_one(&fac->c) ||
            !((fmpz_poly_equal(fac->p + 0, s) && fmpz_poly_equal(fac->p + 1, g)) ||
              (fmpz_poly_equal(fac->p + 0, g) && fmpz_poly_equal(fac->p + 1, s))))
        {
            flint_printf("FAIL (S_7 product)\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_poly_clear(f); fmpz_poly_clear(g); fmpz_poly_clear(s);
        fmpz_poly_factor_clear(fac);
        fmpz_clear(c);
    }

    /* leading coefficients or constant terms divisible by all small
       primes (primorials, the first one with more than 10^5 prime
       factors), which make all small primes inadmissible */
    for (iter = 0; iter < 10 * flint_test_multiplier(); iter++)
    {
        fmpz_poly_t f, g, h;
        fmpz_poly_factor_t fac;
        fmpz_t P;
        slong d1 = n_randint(state, 6) + 1, d2 = n_randint(state, 6) + 2;
        ulong B = n_randint(state, 3000) + 2;

        /* only primes above 1.3 * 10^6 are admissible: test the choice
           of the prime (factoring takes a while with such coefficients) */
        if (iter == 0)
        {
            B = 1300000;
            d1 = 2;
            d2 = 3;
        }

        fmpz_poly_init(f); fmpz_poly_init(g); fmpz_poly_init(h);
        fmpz_poly_factor_init(fac);
        fmpz_init(P);

        fmpz_primorial(P, B);
        fmpz_poly_randtest(g, state, d1 + 1, 10);
        fmpz_poly_randtest(h, state, d2 + 1, 10);
        if (iter % 2 == 0)
        {
            fmpz_poly_set_coeff_fmpz(g, d1, P);
        }
        else
        {
            fmpz_poly_set_coeff_ui(g, d1, 1);
            fmpz_poly_set_coeff_fmpz(g, 0, P);
        }
        fmpz_poly_set_coeff_ui(h, d2, 1);
        fmpz_poly_set_coeff_si(h, 0, 2 * n_randint(state, 100) + 1);
        if (fmpz_is_zero(g->coeffs + 0))
            fmpz_one(g->coeffs + 0);
        fmpz_poly_mul(f, g, h);

        /* _fmpz_poly_factor_choose_prime needs a primitive squarefree
           input with nonzero constant term */
        if (iter == 0 && fmpz_poly_is_squarefree(f))
        {
            fmpz_poly_primitive_part(f, f);
            nmod_poly_factor_t lf;
            zassenhaus_prune_t Z;
            nmod_poly_t fp, prod;
            ulong p;
            slong j;

            nmod_poly_factor_init(lf);
            zassenhaus_prune_init(Z);
            zassenhaus_prune_set_degree(Z, fmpz_poly_degree(f));

            if (!_fmpz_poly_factor_choose_prime(lf, &p, Z, f, 0))
            {
                nmod_poly_init(fp, p);
                nmod_poly_init(prod, p);
                fmpz_poly_get_nmod_poly(fp, f);
                nmod_poly_make_monic(fp, fp);
                nmod_poly_one(prod);
                for (j = 0; j < lf->num; j++)
                    nmod_poly_mul(prod, prod, lf->p + j);
                if (fmpz_fdiv_ui(P, p) == 0 || !nmod_poly_equal(prod, fp) ||
                    !nmod_poly_is_squarefree(fp))
                {
                    flint_printf("FAIL (choose_prime, primorial)\n");
                    fflush(stdout);
                    flint_abort();
                }
                nmod_poly_clear(fp);
                nmod_poly_clear(prod);
            }

            nmod_poly_factor_clear(lf);
            zassenhaus_prune_clear(Z);
        }
        else if (iter != 0)
        {
            fmpz_poly_factor(fac, f);
        }

        if (iter != 0 && !_check_factorisation(f, fac))
        {
            flint_printf("FAIL (primorial coefficients):\n");
            flint_printf("B = %wu\n", B);
            flint_printf("g = "); fmpz_poly_print(g); flint_printf("\n");
            flint_printf("h = "); fmpz_poly_print(h); flint_printf("\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_poly_clear(f); fmpz_poly_clear(g); fmpz_poly_clear(h);
        fmpz_poly_factor_clear(fac);
        fmpz_clear(P);
    }

    TEST_FUNCTION_END(state);
}
