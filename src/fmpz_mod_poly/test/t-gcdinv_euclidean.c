/*
    Copyright (C) 2012 Sebastian Pancratz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "fmpz.h"
#include "fmpz_mod.h"
#include "fmpz_mod_poly.h"

TEST_FUNCTION_START(fmpz_mod_poly_gcdinv_euclidean, state)
{
    int i, result;
    fmpz_mod_ctx_t ctx;

    fmpz_mod_ctx_init_ui(ctx, 2);

    /* Generic case, most likely co-prime arguments ******************************/

    /* Check s*a == g mod b */
    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        fmpz_t p;
        fmpz_mod_poly_t a, b, g, s, u;

        fmpz_init(p);
        fmpz_set_ui(p, n_randtest_prime(state, 0));
        fmpz_mod_ctx_set_modulus(ctx, p);

        fmpz_mod_poly_init(a, ctx);
        fmpz_mod_poly_init(b, ctx);
        fmpz_mod_poly_init(g, ctx);
        fmpz_mod_poly_init(s, ctx);
        fmpz_mod_poly_init(u, ctx);

        fmpz_mod_poly_randtest(a, state, n_randint(state, 100), ctx);
        do
            fmpz_mod_poly_randtest(b, state, n_randint(state, 100), ctx);
        while (b->length < 2);

        fmpz_mod_poly_gcdinv_euclidean(g, s, a, b, ctx);
        fmpz_mod_poly_mul(u, s, a, ctx);
        fmpz_mod_poly_rem(u, u, b, ctx);

        result = (fmpz_mod_poly_equal(g, u, ctx) || fmpz_mod_poly_is_zero(g, ctx));
        if (!result)
        {
            flint_printf("FAIL:\n");
            flint_printf("a = "), fmpz_mod_poly_print(a, ctx), flint_printf("\n\n");
            flint_printf("b = "), fmpz_mod_poly_print(b, ctx), flint_printf("\n\n");
            flint_printf("g = "), fmpz_mod_poly_print(g, ctx), flint_printf("\n\n");
            flint_printf("s = "), fmpz_mod_poly_print(s, ctx), flint_printf("\n\n");
            flint_printf("u = "), fmpz_mod_poly_print(u, ctx), flint_printf("\n\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_mod_poly_clear(a, ctx);
        fmpz_mod_poly_clear(b, ctx);
        fmpz_mod_poly_clear(g, ctx);
        fmpz_mod_poly_clear(s, ctx);
        fmpz_mod_poly_clear(u, ctx);
        fmpz_clear(p);
    }

    /* Special case, arguments share a factor ********************************/

    /* Check s*a == g mod b */
    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        fmpz_t p;
        fmpz_mod_poly_t a, b, f, g, s, u;

        fmpz_init(p);
        fmpz_set_ui(p, n_randtest_prime(state, 0));
        fmpz_mod_ctx_set_modulus(ctx, p);

        fmpz_mod_poly_init(a, ctx);
        fmpz_mod_poly_init(b, ctx);
        fmpz_mod_poly_init(f, ctx);
        fmpz_mod_poly_init(g, ctx);
        fmpz_mod_poly_init(s, ctx);
        fmpz_mod_poly_init(u, ctx);

        fmpz_mod_poly_randtest(a, state, n_randint(state, 100), ctx);
        do
            fmpz_mod_poly_randtest(b, state, n_randint(state, 100), ctx);
        while (b->length < 2);
        fmpz_mod_poly_randtest_not_zero(f, state, n_randint(state, 20) + 1, ctx);
        fmpz_mod_poly_mul(a, f, a, ctx);
        fmpz_mod_poly_mul(b, f, b, ctx);

        fmpz_mod_poly_gcdinv_euclidean(g, s, a, b, ctx);
        fmpz_mod_poly_mul(u, s, a, ctx);
        fmpz_mod_poly_rem(u, u, b, ctx);

        result = (fmpz_mod_poly_equal(u, g, ctx) || fmpz_mod_poly_is_zero(g, ctx));
        if (!result)
        {
            flint_printf("FAIL:\n");
            flint_printf("a = "), fmpz_mod_poly_print(a, ctx), flint_printf("\n\n");
            flint_printf("b = "), fmpz_mod_poly_print(b, ctx), flint_printf("\n\n");
            flint_printf("f = "), fmpz_mod_poly_print(f, ctx), flint_printf("\n\n");
            flint_printf("g = "), fmpz_mod_poly_print(g, ctx), flint_printf("\n\n");
            flint_printf("s = "), fmpz_mod_poly_print(s, ctx), flint_printf("\n\n");
            flint_printf("u = "), fmpz_mod_poly_print(u, ctx), flint_printf("\n\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_mod_poly_clear(a, ctx);
        fmpz_mod_poly_clear(b, ctx);
        fmpz_mod_poly_clear(f, ctx);
        fmpz_mod_poly_clear(g, ctx);
        fmpz_mod_poly_clear(s, ctx);
        fmpz_mod_poly_clear(u, ctx);
        fmpz_clear(p);
    }

    /* An output aliased with an input ***************************************/

    for (i = 0; i < 400 * flint_test_multiplier(); i++)
    {
        fmpz_t p, f;
        fmpz_mod_poly_t in[2], out[2], res[2];
        fmpz_mod_poly_struct * r[2];
        slong j, k;

        fmpz_init(p);
        fmpz_init(f);
        fmpz_randprime(p, state, 2 + n_randint(state, 150), 0);
        fmpz_mod_ctx_set_modulus(ctx, p);

        for (j = 0; j < 2; j++)
        {
            fmpz_mod_poly_init(in[j], ctx);
            do
                fmpz_mod_poly_randtest(in[j], state, n_randint(state, 30), ctx);
            while (j == 1 && in[j]->length < 2);
        }

        for (j = 0; j < 2; j++)
        {
            fmpz_mod_poly_init(out[j], ctx);
            fmpz_mod_poly_init(res[j], ctx);
            r[j] = res[j];
        }

        fmpz_mod_poly_gcdinv_euclidean(out[0], out[1], in[0], in[1], ctx);

        j = n_randint(state, 2);
        k = n_randint(state, 2);
        r[j] = in[k];

        if (n_randint(state, 2))
            fmpz_mod_poly_gcdinv_euclidean(r[0], r[1], in[0], in[1], ctx);
        else
            fmpz_mod_poly_gcdinv_euclidean_f(f, r[0], r[1], in[0], in[1], ctx);

        for (k = 0; k < 2; k++)
        {
            if (!fmpz_mod_poly_equal(r[k], out[k], ctx))
            {
                flint_printf("FAIL (aliasing):\n");
                fmpz_mod_poly_print(r[k], ctx), flint_printf("\n\n");
                fmpz_mod_poly_print(out[k], ctx), flint_printf("\n\n");
                fflush(stdout);
                flint_abort();
            }
        }

        for (j = 0; j < 2; j++)
            fmpz_mod_poly_clear(in[j], ctx);

        for (j = 0; j < 2; j++)
        {
            fmpz_mod_poly_clear(out[j], ctx);
            fmpz_mod_poly_clear(res[j], ctx);
        }

        fmpz_clear(p);
        fmpz_clear(f);
    }

    /* composite modulus, non-invertible leading coefficient of the modulus
       polynomial and a longer input: a factor must be found */
    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        fmpz_t p, q, n, fac, r;
        fmpz_mod_poly_t a, b, g, s;
        ulong pp, qq;
        int ans = 0;

        fmpz_init(p);
        fmpz_init(q);
        fmpz_init(n);
        fmpz_init(fac);
        fmpz_init(r);

        pp = n_randtest_prime(state, 0);
        qq = n_randtest_prime(state, 0);
        fmpz_set_ui(p, pp);
        fmpz_set_ui(q, qq);
        fmpz_mul(n, p, q);
        fmpz_mod_ctx_set_modulus(ctx, n);

        fmpz_mod_poly_init(a, ctx);
        fmpz_mod_poly_init(b, ctx);
        fmpz_mod_poly_init(g, ctx);
        fmpz_mod_poly_init(s, ctx);

        /* b = p*u*x^k + (lower terms), k >= 1, with 0 < u < q */
        fmpz_mod_poly_randtest(b, state, 1 + n_randint(state, 10), ctx);
        fmpz_mul_ui(r, p, 1 + n_randint(state, qq - 1));
        fmpz_mod_poly_set_coeff_fmpz(b, FLINT_MAX(b->length, 1), r, ctx);

        fmpz_mod_poly_randtest(a, state, n_randint(state, 10), ctx);
        fmpz_mod_poly_set_coeff_ui(a, b->length - 1 + n_randint(state, 5), 1, ctx);

        fmpz_mod_poly_gcdinv_euclidean_f(fac, g, s, a, b, ctx);
        (void) ans;

        fmpz_mod(r, n, fac);
        if (fmpz_is_one(fac) || fmpz_equal(fac, n) || !fmpz_is_zero(r))
        {
            flint_printf("FAIL (composite modulus):\n");
            fmpz_mod_poly_print(a, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(b, ctx), flint_printf("\n\n");
            flint_printf("fac = "); fmpz_print(fac); flint_printf("\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_mod_poly_clear(a, ctx);
        fmpz_mod_poly_clear(b, ctx);
        fmpz_mod_poly_clear(g, ctx);
        fmpz_mod_poly_clear(s, ctx);
        fmpz_clear(p);
        fmpz_clear(q);
        fmpz_clear(n);
        fmpz_clear(fac);
        fmpz_clear(r);
    }

    fmpz_mod_ctx_clear(ctx);

    TEST_FUNCTION_END(state);
}
