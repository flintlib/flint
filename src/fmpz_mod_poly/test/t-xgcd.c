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

TEST_FUNCTION_START(fmpz_mod_poly_xgcd, state)
{
    int i, result;
    fmpz_mod_ctx_t ctx;

    fmpz_mod_ctx_init_ui(ctx, 2);

    /* Generic case, most likely co-prime arguments ******************************/

    /* Compare with result from GCD and check correctness */
    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        fmpz_t p;
        fmpz_mod_poly_t a, b, d, g, s, t, v, w;

        fmpz_init(p);
        fmpz_set_ui(p, n_randtest_prime(state, 0));
        fmpz_mod_ctx_set_modulus(ctx, p);

        fmpz_mod_poly_init(a, ctx);
        fmpz_mod_poly_init(b, ctx);
        fmpz_mod_poly_init(d, ctx);
        fmpz_mod_poly_init(g, ctx);
        fmpz_mod_poly_init(s, ctx);
        fmpz_mod_poly_init(t, ctx);
        fmpz_mod_poly_init(v, ctx);
        fmpz_mod_poly_init(w, ctx);
        fmpz_mod_poly_randtest(a, state, n_randint(state, 100), ctx);
        fmpz_mod_poly_randtest(b, state, n_randint(state, 100), ctx);

        fmpz_mod_poly_gcd(d, a, b, ctx);
        fmpz_mod_poly_xgcd(g, s, t, a, b, ctx);

        fmpz_mod_poly_mul(v, s, a, ctx);
        fmpz_mod_poly_mul(w, t, b, ctx);
        fmpz_mod_poly_add(w, v, w, ctx);

        result = (fmpz_mod_poly_equal(d, g, ctx) && fmpz_mod_poly_equal(g, w, ctx));
        if (!result)
        {
            flint_printf("FAIL:\n");
            fmpz_mod_poly_print(a, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(b, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(d, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(g, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(s, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(t, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(v, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(w, ctx), flint_printf("\n\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_mod_poly_clear(a, ctx);
        fmpz_mod_poly_clear(b, ctx);
        fmpz_mod_poly_clear(d, ctx);
        fmpz_mod_poly_clear(g, ctx);
        fmpz_mod_poly_clear(s, ctx);
        fmpz_mod_poly_clear(t, ctx);
        fmpz_mod_poly_clear(v, ctx);
        fmpz_mod_poly_clear(w, ctx);
        fmpz_clear(p);
    }

    /* Special case, arguments share a factor ********************************/

    /* Compare with result from GCD and check correctness */
    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        fmpz_t p;
        fmpz_mod_poly_t a, b, d, f, g, s, t, v, w;

        fmpz_init(p);
        fmpz_set_ui(p, n_randtest_prime(state, 0));
        fmpz_mod_ctx_set_modulus(ctx, p);

        fmpz_mod_poly_init(a, ctx);
        fmpz_mod_poly_init(b, ctx);
        fmpz_mod_poly_init(d, ctx);
        fmpz_mod_poly_init(f, ctx);
        fmpz_mod_poly_init(g, ctx);
        fmpz_mod_poly_init(s, ctx);
        fmpz_mod_poly_init(t, ctx);
        fmpz_mod_poly_init(v, ctx);
        fmpz_mod_poly_init(w, ctx);
        fmpz_mod_poly_randtest(a, state, n_randint(state, 100), ctx);
        fmpz_mod_poly_randtest(b, state, n_randint(state, 100), ctx);
        fmpz_mod_poly_randtest(f, state, n_randint(state, 20), ctx);
        fmpz_mod_poly_mul(a, a, f, ctx);
        fmpz_mod_poly_mul(b, b, f, ctx);

        fmpz_mod_poly_gcd(d, a, b, ctx);
        fmpz_mod_poly_xgcd(g, s, t, a, b, ctx);

        fmpz_mod_poly_mul(v, s, a, ctx);
        fmpz_mod_poly_mul(w, t, b, ctx);
        fmpz_mod_poly_add(w, v, w, ctx);

        result = (fmpz_mod_poly_equal(d, g, ctx) && fmpz_mod_poly_equal(g, w, ctx));
        if (!result)
        {
            flint_printf("FAIL:\n");
            fmpz_mod_poly_print(a, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(b, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(d, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(f, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(g, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(s, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(t, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(v, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(w, ctx), flint_printf("\n\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_mod_poly_clear(a, ctx);
        fmpz_mod_poly_clear(b, ctx);
        fmpz_mod_poly_clear(d, ctx);
        fmpz_mod_poly_clear(f, ctx);
        fmpz_mod_poly_clear(g, ctx);
        fmpz_mod_poly_clear(s, ctx);
        fmpz_mod_poly_clear(t, ctx);
        fmpz_mod_poly_clear(v, ctx);
        fmpz_mod_poly_clear(w, ctx);
        fmpz_clear(p);
    }

    /* An output aliased with an input ***************************************/

    for (i = 0; i < 400 * flint_test_multiplier(); i++)
    {
        fmpz_t p, f;
        fmpz_mod_poly_t in[2], out[3], res[3];
        fmpz_mod_poly_struct * r[3];
        slong j, k;

        fmpz_init(p);
        fmpz_init(f);
        fmpz_randprime(p, state, 2 + n_randint(state, 150), 0);
        fmpz_mod_ctx_set_modulus(ctx, p);

        for (j = 0; j < 2; j++)
        {
            fmpz_mod_poly_init(in[j], ctx);
            fmpz_mod_poly_randtest(in[j], state, n_randint(state, 30), ctx);
        }

        for (j = 0; j < 3; j++)
        {
            fmpz_mod_poly_init(out[j], ctx);
            fmpz_mod_poly_init(res[j], ctx);
            r[j] = res[j];
        }

        fmpz_mod_poly_xgcd(out[0], out[1], out[2], in[0], in[1], ctx);

        j = n_randint(state, 3);
        k = n_randint(state, 2);
        r[j] = in[k];

        if (n_randint(state, 2))
            fmpz_mod_poly_xgcd(r[0], r[1], r[2], in[0], in[1], ctx);
        else
            fmpz_mod_poly_xgcd_euclidean_f(f, r[0], r[1], r[2], in[0], in[1], ctx);

        for (k = 0; k < 3; k++)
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

        for (j = 0; j < 3; j++)
        {
            fmpz_mod_poly_clear(out[j], ctx);
            fmpz_mod_poly_clear(res[j], ctx);
        }

        fmpz_clear(p);
        fmpz_clear(f);
    }

    /* Outputs with old contents, often a constant input *********************/

    for (i = 0; i < 200 * flint_test_multiplier(); i++)
    {
        fmpz_t p, f;
        fmpz_mod_poly_t a, b, g, s, t, g2, s2, t2;

        fmpz_init(p);
        fmpz_init(f);
        fmpz_randprime(p, state, 2 + n_randint(state, 100), 0);
        fmpz_mod_ctx_set_modulus(ctx, p);

        fmpz_mod_poly_init(a, ctx);
        fmpz_mod_poly_init(b, ctx);
        fmpz_mod_poly_init(g, ctx);
        fmpz_mod_poly_init(s, ctx);
        fmpz_mod_poly_init(t, ctx);
        fmpz_mod_poly_init(g2, ctx);
        fmpz_mod_poly_init(s2, ctx);
        fmpz_mod_poly_init(t2, ctx);

        fmpz_mod_poly_randtest(a, state, n_randint(state, 3), ctx);
        fmpz_mod_poly_randtest(b, state, n_randint(state, 20), ctx);
        if (n_randint(state, 2))
            fmpz_mod_poly_swap(a, b, ctx);

        fmpz_mod_poly_xgcd(g, s, t, a, b, ctx);

        fmpz_mod_poly_randtest_not_zero(g2, state, 1 + n_randint(state, 20), ctx);
        fmpz_mod_poly_randtest_not_zero(s2, state, 1 + n_randint(state, 20), ctx);
        fmpz_mod_poly_randtest_not_zero(t2, state, 1 + n_randint(state, 20), ctx);

        if (n_randint(state, 2))
            fmpz_mod_poly_xgcd(g2, s2, t2, a, b, ctx);
        else
            fmpz_mod_poly_xgcd_euclidean_f(f, g2, s2, t2, a, b, ctx);

        if (!fmpz_mod_poly_equal(g, g2, ctx) ||
            !fmpz_mod_poly_equal(s, s2, ctx) ||
            !fmpz_mod_poly_equal(t, t2, ctx))
        {
            flint_printf("FAIL (old contents):\n");
            fmpz_mod_poly_print(a, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(b, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(g, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(s, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(t, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(g2, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(s2, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(t2, ctx), flint_printf("\n\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_mod_poly_mul(s2, s2, a, ctx);
        fmpz_mod_poly_mul(t2, t2, b, ctx);
        fmpz_mod_poly_add(s2, s2, t2, ctx);

        if (!fmpz_mod_poly_equal(s2, g, ctx))
        {
            flint_printf("FAIL (S*A + T*B != G):\n");
            fmpz_mod_poly_print(a, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(b, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(g, ctx), flint_printf("\n\n");
            fmpz_mod_poly_print(s2, ctx), flint_printf("\n\n");
            fflush(stdout);
            flint_abort();
        }

        fmpz_mod_poly_clear(a, ctx);
        fmpz_mod_poly_clear(b, ctx);
        fmpz_mod_poly_clear(g, ctx);
        fmpz_mod_poly_clear(s, ctx);
        fmpz_mod_poly_clear(t, ctx);
        fmpz_mod_poly_clear(g2, ctx);
        fmpz_mod_poly_clear(s2, ctx);
        fmpz_mod_poly_clear(t2, ctx);

        fmpz_clear(p);
        fmpz_clear(f);
    }

    fmpz_mod_ctx_clear(ctx);

    TEST_FUNCTION_END(state);
}
