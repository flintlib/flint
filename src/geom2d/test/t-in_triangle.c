/*
    Copyright (C) 2026 Marc Mezzarobba

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* generated using Claude Code (Claude Sonnet 4.6, Claude Opus 4.8, Claude Opus 5.5) */

#include "test_helpers.h"
#include "geom2d_test_helpers.h"

TEST_GR_FUNCTION_START(geom2d_in_triangle, state, count_success, count_domain, count_unable)
{
    for (slong iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        int status = GR_SUCCESS, st, expect = 2, r1, r2, r3, r4, o;
        const char * fail = NULL;
        gr_ctx_t R;
        gr_ptr ref[4];
        int exact;
        gr_ctx_t ctx;
        gr_ptr vec, p, a, b, c, t;

        switch (n_randint(state, 20))
        {
            case 0: gr_ctx_init_random(ctx, state); break;
            case 1: gr_ctx_init_fmpzi(ctx); break;
            case 2: case 3: gr_ctx_init_complex_qqbar(ctx); break;
            case 4: gr_ctx_init_complex_algebraic_ca(ctx); break;
            case 5: gr_ctx_init_complex_ca(ctx); break;
            case 6: case 7: case 8:
                gr_ctx_init_complex_float_acf(ctx, 2 + n_randint(state, 200)); break;
            case 9: case 10: case 11: case 12:
                geom2d_test_ctx_init_dfloat(ctx, state); break;
            default: gr_ctx_init_complex_acb(ctx, 2 + n_randint(state, 200)); break;
        }
        exact = (gr_ctx_is_exact(ctx) == T_TRUE);
        vec = gr_heap_init_vec(5, ctx);
        p = GR_ENTRY(vec, 0, ctx->sizeof_elem);
        a = GR_ENTRY(vec, 1, ctx->sizeof_elem);
        b = GR_ENTRY(vec, 2, ctx->sizeof_elem);
        c = GR_ENTRY(vec, 3, ctx->sizeof_elem);
        t = GR_ENTRY(vec, 4, ctx->sizeof_elem);
        status |= geom2d_randtest(vec, 4, state, ctx);

        /* p at the centroid, or beyond vertex a as seen from the centroid,
           with the expected result over exact rings (2 = unknown) */
        if (n_randint(state, 2))
        {
            if ((gr_add(p, a, b, ctx) | gr_add(p, p, c, ctx)
                    | gr_div_si(p, p, 3, ctx)) == GR_SUCCESS
                    && exact && geom2d_orient(&o, a, b, c, ctx) == GR_SUCCESS && o != 0)
                expect = 1;
            if (n_randint(state, 2) && (gr_sub(t, a, p, ctx) | gr_mul_si(t, t, 2, ctx)
                    | gr_add(p, a, t, ctx)) == GR_SUCCESS)
                expect = (expect == 1) ? -1 : 2;
        }

        /* success where the result can always be decided, agreement with the
           result on the exact values of the points */
        st = geom2d_in_triangle(&r1, p, a, b, c, ctx);
        status |= st;

        if (st != GR_SUCCESS && (ctx->which_ring == GR_CTX_FMPZI
                || ctx->which_ring == GR_CTX_COMPLEX_ALGEBRAIC_QQBAR
                || geom2d_test_is_dyadic(vec, 4, ctx)))
            fail = "unexpected failure";

        if (st == GR_SUCCESS && geom2d_test_ref_init(R, ref, vec, 4, ctx))
        {
            if (geom2d_in_triangle(&r2, ref[0], ref[1], ref[2], ref[3], R) != GR_SUCCESS || r1 != r2)
                fail = "exact value";
            geom2d_test_ref_clear(R, ref, 4);
        }

        if (status == GR_SUCCESS && expect != 2 && r1 != expect)
            fail = "expected value";

        if (status == GR_SUCCESS
                && (geom2d_on_segment(&r2, p, a, b, ctx) | geom2d_on_segment(&r3, p, b, c, ctx)
                    | geom2d_on_segment(&r4, p, c, a, ctx)) == GR_SUCCESS
                && (r1 == 0) != (r2 >= 0 || r3 >= 0 || r4 >= 0))
            fail = "boundary";
        if (status == GR_SUCCESS && r1 == 1
                && geom2d_orient(&o, a, b, c, ctx) == GR_SUCCESS && o == 0)
            fail = "degenerate triangle";

        status |= geom2d_in_triangle(&r2, p, b, c, a, ctx);
        status |= geom2d_in_triangle(&r3, p, b, a, c, ctx);
        if (status == GR_SUCCESS && (r1 != r2 || r1 != r3))
            fail = "vertex order";

        if (fail != NULL)
        {
            flint_printf("FAIL (%s)\n\n%{gr_ctx}\n%{gr*}\n", fail, ctx, vec, (slong) 4, ctx);
            flint_abort();
        }

        count_success += (status == GR_SUCCESS);
        count_domain += ((status & GR_DOMAIN) != 0);
        count_unable += ((status & GR_UNABLE) != 0);

        gr_heap_clear_vec(vec, 5, ctx);
        gr_ctx_clear(ctx);
    }

    TEST_GR_FUNCTION_END(state, count_success, count_domain, count_unable);
}
