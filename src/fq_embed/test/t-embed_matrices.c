/*
    Copyright (C) 2017 Luca De Feo

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz.h"
#include "fmpz_mod_poly.h"
#include "fmpz_mod_mat.h"
#include "fq.h"
#include "fq_poly.h"
#include "fq_embed.h"

TEST_FUNCTION_START(fq_embed_matrices, state)
{
    slong ix, jx;

    /* Check that isomorphism to self gives identity matrices */
    for (ix = 0; ix < 20 * flint_test_multiplier(); ix++)
    {
        fq_ctx_t ctx;
        fq_t gen;
        const fmpz_mod_poly_struct *modulus;
        fmpz_mod_mat_t embed, project, one;
        slong d;

        fq_ctx_init_randtest(ctx, state, 3);
        d = fq_ctx_degree(ctx);
        modulus = fq_ctx_modulus(ctx);

        fq_init(gen, ctx);
        fq_gen(gen, ctx);
        fq_pow(gen, gen, fq_ctx_prime(ctx), ctx);

        fmpz_mod_mat_init(embed, d, d, ctx->ctxp);
        fmpz_mod_mat_init(project, d, d, ctx->ctxp);
        fmpz_mod_mat_init(one, d, d, ctx->ctxp);

        fq_embed_matrices(embed, project, gen, ctx, gen, ctx, modulus);
        fmpz_mod_mat_one(one, ctx->ctxp);

        if (!fmpz_mod_mat_equal(embed, one, ctx->ctxp) || !fmpz_mod_mat_equal(project, one, ctx->ctxp)) {
            flint_printf("FAIL:\n\n");
            flint_printf("CTX\n"), fq_ctx_print(ctx), flint_printf("\n");
            flint_printf("x^p: "), fq_print_pretty(gen, ctx), flint_printf("\n");
            flint_printf("Embed\n"),
                fmpz_mod_mat_print_pretty(embed, ctx->ctxp), flint_printf("\nProject\n"),
                fmpz_mod_mat_print_pretty(project, ctx->ctxp), flint_printf("\n");
            flint_abort();
        }

        fmpz_mod_mat_clear(embed, ctx->ctxp);
        fmpz_mod_mat_clear(project, ctx->ctxp);
        fmpz_mod_mat_clear(one, ctx->ctxp);
        fq_clear(gen, ctx);
        fq_ctx_clear(ctx);
    }

    /* Check random emebedding (degrees 1..5) */
    for (ix = 1; ix < 6; ix++) {
        for (jx = 0; jx < FLINT_MAX(flint_test_multiplier(), 1); jx++)
        {
            fq_ctx_t ctx1, ctx2;
            fq_t gen1, gen2;
            fmpz_mod_poly_t minpoly;
            fmpz_mod_poly_t modulus2;
            fmpz_mod_mat_t embed, project, comp, one;
            slong m, n;

            /* (degrees n = m ix up to 150 cost seconds; up to 40 suffice) */
            while (fq_ctx_init_randtest(ctx1, state, 3),
                    m = fq_ctx_degree(ctx1),
                    m == 1 || m * ix > 40)
            {
                fq_ctx_clear(ctx1);
            }

            n = m * ix;

            fmpz_mod_poly_init(modulus2, ctx1->ctxp);
            fmpz_mod_poly_randtest_monic_irreducible(modulus2, state, n+1, ctx1->ctxp);
            fq_ctx_init_modulus(ctx2, modulus2, ctx1->ctxp, "X");

            fq_init(gen1, ctx1);
            fq_init(gen2, ctx2);
            fmpz_mod_poly_init(minpoly, ctx1->ctxp);
            fq_embed_gens(gen1, gen2, minpoly, ctx1, ctx2);

            fmpz_mod_mat_init(embed, n, m, ctx1->ctxp);
            fmpz_mod_mat_init(project, m, n, ctx1->ctxp);
            fmpz_mod_mat_init(comp, m, m, ctx1->ctxp);
            fmpz_mod_mat_init(one, m, m, ctx1->ctxp);

            fq_embed_matrices(embed, project, gen1, ctx1, gen2, ctx2, minpoly);

            fmpz_mod_mat_mul(comp, project, embed, ctx1->ctxp);
            fmpz_mod_mat_one(one, ctx1->ctxp);
            if (!fmpz_mod_mat_equal(comp, one, ctx1->ctxp)) {
                flint_printf("FAIL:\n\n");
                flint_printf("CTX 1\n"), fq_ctx_print(ctx1), flint_printf("\n");
                flint_printf("CTX 2\n"), fq_ctx_print(ctx2), flint_printf("\n");
                flint_printf("Embed\n"),
                    fmpz_mod_mat_print_pretty(embed, ctx1->ctxp), flint_printf("\nProject\n"),
                    fmpz_mod_mat_print_pretty(project, ctx1->ctxp), flint_printf("\nComposition\n"),
                    fmpz_mod_mat_print_pretty(comp, ctx1->ctxp), flint_printf("\n");
                flint_abort();
            }

            fmpz_mod_mat_clear(embed, ctx1->ctxp);
            fmpz_mod_mat_clear(project, ctx1->ctxp);
            fmpz_mod_mat_clear(comp, ctx1->ctxp);
            fmpz_mod_mat_clear(one, ctx1->ctxp);
            fmpz_mod_poly_clear(minpoly, ctx1->ctxp);
            fmpz_mod_poly_clear(modulus2, ctx1->ctxp);
            fq_clear(gen1, ctx1);
            fq_ctx_clear(ctx1);
            fq_clear(gen2, ctx2);
            fq_ctx_clear(ctx2);
        }
    }

    /* Embedding of the prime field (degree 1, possibly non-monic modulus) */
    for (ix = 0; ix < 10 * flint_test_multiplier(); ix++)
    {
        fq_ctx_t ctx1, ctx2;
        fq_t gen1, gen2, t2;
        fq_poly_t f2;
        fmpz_mod_poly_t minpoly, modulus1;
        fmpz_mod_mat_t embed, project, comp;
        fmpz_t c;
        slong n;

        fq_ctx_init_randtest(ctx2, state, 3);
        n = fq_ctx_degree(ctx2);

        fmpz_init(c);
        fmpz_mod_poly_init(modulus1, ctx2->ctxp);
        fmpz_randm(c, state, fq_ctx_prime(ctx2));
        fmpz_mod_poly_set_coeff_fmpz(modulus1, 0, c, ctx2->ctxp);
        fmpz_randm(c, state, fq_ctx_prime(ctx2));
        if (fmpz_is_zero(c))
            fmpz_one(c);
        fmpz_mod_poly_set_coeff_fmpz(modulus1, 1, c, ctx2->ctxp);
        fq_ctx_init_modulus(ctx1, modulus1, ctx2->ctxp, "a");

        fq_init(gen1, ctx1);
        fq_init(gen2, ctx2);
        fq_init(t2, ctx2);
        fq_poly_init(f2, ctx2);
        fmpz_mod_poly_init(minpoly, ctx2->ctxp);

        fq_embed_gens(gen1, gen2, minpoly, ctx1, ctx2);

        /* gen2 must be a root of minpoly */
        fq_poly_set_fmpz_mod_poly(f2, minpoly, ctx2);
        fq_poly_evaluate_fq(t2, f2, gen2, ctx2);
        if (fmpz_mod_poly_degree(minpoly, ctx2->ctxp) != 1 || !fq_is_zero(t2, ctx2))
        {
            flint_printf("FAIL (degree 1 subfield):\n\n");
            flint_printf("CTX 2\n"), fq_ctx_print(ctx2), flint_printf("\n");
            flint_printf("minpoly: "), fmpz_mod_poly_print(minpoly, ctx2->ctxp), flint_printf("\n");
            flint_abort();
        }

        fmpz_mod_mat_init(embed, n, 1, ctx2->ctxp);
        fmpz_mod_mat_init(project, 1, n, ctx2->ctxp);
        fmpz_mod_mat_init(comp, 1, 1, ctx2->ctxp);

        fq_embed_matrices(embed, project, gen1, ctx1, gen2, ctx2, minpoly);
        fmpz_mod_mat_mul(comp, project, embed, ctx2->ctxp);
        if (!fmpz_mod_mat_is_one(comp, ctx2->ctxp))
        {
            flint_printf("FAIL (degree 1 subfield, project * embed):\n\n");
            flint_printf("CTX 2\n"), fq_ctx_print(ctx2), flint_printf("\n");
            flint_abort();
        }

        fmpz_mod_mat_clear(embed, ctx2->ctxp);
        fmpz_mod_mat_clear(project, ctx2->ctxp);
        fmpz_mod_mat_clear(comp, ctx2->ctxp);
        fq_poly_clear(f2, ctx2);
        fmpz_mod_poly_clear(minpoly, ctx2->ctxp);
        fmpz_mod_poly_clear(modulus1, ctx2->ctxp);
        fq_clear(gen1, ctx1);
        fq_clear(gen2, ctx2);
        fq_clear(t2, ctx2);
        fmpz_clear(c);
        fq_ctx_clear(ctx1);
        fq_ctx_clear(ctx2);
    }

    TEST_FUNCTION_END(state);
}
