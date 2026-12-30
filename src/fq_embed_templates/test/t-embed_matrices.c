/*
    Copyright (C) 2017 Luca De Feo

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#ifdef T
#ifdef B

#include "test_helpers.h"
#include "ulong_extras.h"
#include "fmpz.h"
#include "templates.h"

TEST_TEMPLATE_FUNCTION_START(T, embed_matrices, state)
{
    int i, j;

    /* Check that isomorphism to self gives identity matrices */
    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        TEMPLATE(T, ctx_t) ctx;
        TEMPLATE(T, t) gen;
        const TEMPLATE(B, poly_struct) *modulus;
        TEMPLATE(B, mat_t) embed, project, one;
        slong d;

        TEMPLATE(T, ctx_init_randtest)(ctx, state, 3);
        d = TEMPLATE(T, ctx_degree)(ctx);
        modulus = TEMPLATE(T, ctx_modulus)(ctx);

        TEMPLATE(T, init)(gen, ctx);
        TEMPLATE(T, gen)(gen, ctx);
#if defined(FQ_NMOD_EMBED_H) || defined(FQ_ZECH_EMBED_H)
        TEMPLATE(T, pow_ui)(gen, gen, TEMPLATE(T, ctx_prime)(ctx), ctx);
#else
        TEMPLATE(T, pow)(gen, gen, TEMPLATE(T, ctx_prime)(ctx), ctx);
#endif

        TEMPLATE(B, mat_init)(embed, d, d, TEMPLATE(B, poly_modulus)(modulus));
        TEMPLATE(B, mat_init)(project, d, d, TEMPLATE(B, poly_modulus)(modulus));
        TEMPLATE(B, mat_init)(one, d, d, TEMPLATE(B, poly_modulus)(modulus));

        TEMPLATE(T, embed_matrices)(embed, project, gen, ctx, gen, ctx, modulus);
        TEMPLATE(B, mat_one)(one);

        if (!TEMPLATE(B, mat_equal)(embed, one) || !TEMPLATE(B, mat_equal)(project, one)) {
            flint_printf("FAIL:\n\n");
            flint_printf("CTX\n"), TEMPLATE(T, ctx_print)(ctx), flint_printf("\n");
            flint_printf("x^p: "), TEMPLATE(T, print_pretty)(gen, ctx), flint_printf("\n");
            flint_printf("Embed\n"),
                TEMPLATE(B, mat_print_pretty)(embed), flint_printf("\nProject\n"),
                TEMPLATE(B, mat_print_pretty)(project), flint_printf("\n");
            fflush(stdout);
            flint_abort();
        }

        TEMPLATE(B, mat_clear)(embed);
        TEMPLATE(B, mat_clear)(project);
        TEMPLATE(B, mat_clear)(one);
        TEMPLATE(T, clear)(gen, ctx);
        TEMPLATE(T, ctx_clear)(ctx);
    }

    /* Check random emebedding (degrees 1..5) */
    for (j = 1; j < 6; j++) {
        for (i = 0; i < (6 - j) * flint_test_multiplier(); i++)
        {
            TEMPLATE(T, ctx_t) ctx1, ctx2;
            TEMPLATE(T, t) gen1, gen2;
            TEMPLATE(B, poly_t) minpoly;
            const TEMPLATE(B, poly_struct) *modulus;
            TEMPLATE(B, poly_t) modulus2;
            TEMPLATE(B, mat_t) embed, project, comp, one;
            slong m, n;

            /* (degrees n = m j up to 150 cost seconds; up to 40 suffice) */
            while (TEMPLATE(T, ctx_init_randtest)(ctx1, state, 3),
                    m = TEMPLATE(T, ctx_degree)(ctx1),
                    m == 1 || m * j > 40)
            {
                TEMPLATE(T, ctx_clear)(ctx1);
            }

            n = m*j;

            modulus = TEMPLATE(T, ctx_modulus)(ctx1);

            TEMPLATE(B, poly_init)(modulus2, TEMPLATE(B, poly_modulus)(modulus));
            TEMPLATE(B, poly_randtest_monic_irreducible)(modulus2, state, n+1);
            TEMPLATE(T, ctx_init_modulus)(ctx2, modulus2, "X");

            TEMPLATE(T, init)(gen1, ctx1);
            TEMPLATE(T, init)(gen2, ctx2);
            TEMPLATE(B, poly_init)(minpoly, TEMPLATE(B, poly_modulus)(modulus));
            TEMPLATE(T, embed_gens)(gen1, gen2, minpoly, ctx1, ctx2);

            TEMPLATE(B, mat_init)(embed, n, m, TEMPLATE(B, poly_modulus)(modulus));
            TEMPLATE(B, mat_init)(project, m, n, TEMPLATE(B, poly_modulus)(modulus));
            TEMPLATE(B, mat_init)(comp, m, m, TEMPLATE(B, poly_modulus)(modulus));
            TEMPLATE(B, mat_init)(one, m, m, TEMPLATE(B, poly_modulus)(modulus));

            TEMPLATE(T, embed_matrices)(embed, project, gen1, ctx1, gen2, ctx2, minpoly);

            TEMPLATE(B, mat_mul)(comp, project, embed);
            TEMPLATE(B, mat_one)(one);
            if (!TEMPLATE(B, mat_equal)(comp, one)) {
                flint_printf("FAIL:\n\n");
                flint_printf("CTX 1\n"), TEMPLATE(T, ctx_print)(ctx1), flint_printf("\n");
                flint_printf("CTX 2\n"), TEMPLATE(T, ctx_print)(ctx2), flint_printf("\n");
                flint_printf("Embed\n"),
                    TEMPLATE(B, mat_print_pretty)(embed), flint_printf("\nProject\n"),
                    TEMPLATE(B, mat_print_pretty)(project), flint_printf("\nComposition\n"),
                    TEMPLATE(B, mat_print_pretty)(comp), flint_printf("\n");
                fflush(stdout);
                flint_abort();
            }

            TEMPLATE(B, mat_clear)(embed);
            TEMPLATE(B, mat_clear)(project);
            TEMPLATE(B, mat_clear)(comp);
            TEMPLATE(B, mat_clear)(one);
            TEMPLATE(B, poly_clear)(minpoly);
            TEMPLATE(B, poly_clear)(modulus2);
            TEMPLATE(T, clear)(gen1, ctx1);
            TEMPLATE(T, ctx_clear)(ctx1);
            TEMPLATE(T, clear)(gen2, ctx2);
            TEMPLATE(T, ctx_clear)(ctx2);
        }
    }

    /* Embedding of the prime field (degree 1, possibly non-monic modulus) */
    for (i = 0; i < 20 * flint_test_multiplier(); i++)
    {
        TEMPLATE(T, ctx_t) ctx1, ctx2;
        TEMPLATE(T, t) gen1, gen2, t2;
        TEMPLATE(T, poly_t) f2;
        TEMPLATE(B, poly_t) minpoly, modulus1;
        TEMPLATE(B, mat_t) embed, project, comp;
        const TEMPLATE(B, poly_struct) *modulus;
        slong n;

        TEMPLATE(T, ctx_init_randtest)(ctx2, state, 3);
        n = TEMPLATE(T, ctx_degree)(ctx2);
        modulus = TEMPLATE(T, ctx_modulus)(ctx2);

        /* the modulus e (x - c) where c = N(x) is a primitive root of GF(p)
           when x is primitive (as for fq_zech) and e != 0 is random */
        TEMPLATE(B, poly_init)(modulus1, TEMPLATE(B, poly_modulus)(modulus));
        TEMPLATE(T, init)(t2, ctx2);
        {
            fmpz_t c;
            ulong p = TEMPLATE(B, poly_modulus)(modulus);
            ulong e = 1 + n_randint(state, p - 1);

            fmpz_init(c);
            TEMPLATE(T, gen)(t2, ctx2);
            TEMPLATE(T, norm)(c, t2, ctx2);
            TEMPLATE(B, poly_set_coeff_ui)(modulus1, 1, e);
            TEMPLATE(B, poly_set_coeff_ui)(modulus1, 0,
                n_mulmod2_preinv(p - fmpz_get_ui(c), e, p, n_preinvert_limb(p)));
            fmpz_clear(c);
        }

        TEMPLATE(T, ctx_init_modulus)(ctx1, modulus1, "a");

        TEMPLATE(T, init)(gen1, ctx1);
        TEMPLATE(T, init)(gen2, ctx2);
        TEMPLATE(B, poly_init)(minpoly, TEMPLATE(B, poly_modulus)(modulus));
        TEMPLATE(T, poly_init)(f2, ctx2);

        TEMPLATE(T, embed_gens)(gen1, gen2, minpoly, ctx1, ctx2);

        /* gen2 must be a root of minpoly */
        TEMPLATE4(T, poly_set, B, poly)(f2, minpoly, ctx2);
        TEMPLATE3(T, poly_evaluate, T)(t2, f2, gen2, ctx2);
        if (TEMPLATE(B, poly_degree)(minpoly) != 1 || !TEMPLATE(T, is_zero)(t2, ctx2))
        {
            flint_printf("FAIL (degree 1 subfield):\n\n");
            flint_printf("CTX 2\n"), TEMPLATE(T, ctx_print)(ctx2), flint_printf("\n");
            flint_printf("gen2: "), TEMPLATE(T, print_pretty)(gen2, ctx2), flint_printf("\n");
            flint_printf("minpoly: "), TEMPLATE(B, poly_print)(minpoly), flint_printf("\n");
            fflush(stdout);
            flint_abort();
        }

        TEMPLATE(B, mat_init)(embed, n, 1, TEMPLATE(B, poly_modulus)(modulus));
        TEMPLATE(B, mat_init)(project, 1, n, TEMPLATE(B, poly_modulus)(modulus));
        TEMPLATE(B, mat_init)(comp, 1, 1, TEMPLATE(B, poly_modulus)(modulus));

        TEMPLATE(T, embed_matrices)(embed, project, gen1, ctx1, gen2, ctx2, minpoly);
        TEMPLATE(B, mat_mul)(comp, project, embed);
        if (!TEMPLATE(B, mat_is_one)(comp))
        {
            flint_printf("FAIL (degree 1 subfield, project * embed):\n\n");
            flint_printf("CTX 2\n"), TEMPLATE(T, ctx_print)(ctx2), flint_printf("\n");
            fflush(stdout);
            flint_abort();
        }

        TEMPLATE(B, mat_clear)(embed);
        TEMPLATE(B, mat_clear)(project);
        TEMPLATE(B, mat_clear)(comp);
        TEMPLATE(T, poly_clear)(f2, ctx2);
        TEMPLATE(B, poly_clear)(minpoly);
        TEMPLATE(B, poly_clear)(modulus1);
        TEMPLATE(T, clear)(gen1, ctx1);
        TEMPLATE(T, clear)(gen2, ctx2);
        TEMPLATE(T, clear)(t2, ctx2);
        TEMPLATE(T, ctx_clear)(ctx1);
        TEMPLATE(T, ctx_clear)(ctx2);
    }

    TEST_FUNCTION_END(state);
}
#endif
#endif
