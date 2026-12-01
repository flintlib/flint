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

TEST_GR_FUNCTION_START(geom2d_orient, state, count_success, count_domain, count_unable)
{
    for (slong iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        int status = GR_SUCCESS, st, expect = 2, r1, r2;
        const char * fail = NULL;
        gr_ctx_t R;
        gr_ptr ref[3];
        truth_t degenerate;
        gr_ctx_t ctx;
        gr_ptr vec, a, b, c, t;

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

        vec = gr_heap_init_vec(4, ctx);
        a = GR_ENTRY(vec, 0, ctx->sizeof_elem);
        b = GR_ENTRY(vec, 1, ctx->sizeof_elem);
        c = GR_ENTRY(vec, 2, ctx->sizeof_elem);
        t = GR_ENTRY(vec, 3, ctx->sizeof_elem);
        status |= geom2d_randtest(vec, 3, state, ctx);

        /* c = a + i (b - a), counterclockwise unless a = b, with the expected
           result over exact rings (2 = unknown) */
        degenerate = gr_equal(a, b, ctx);
        if (n_randint(state, 3) == 0
                && (gr_sub(t, b, a, ctx) | gr_i(c, ctx) | gr_mul(t, t, c, ctx)
                    | gr_add(c, a, t, ctx)) == GR_SUCCESS
                && gr_ctx_is_exact(ctx) == T_TRUE && degenerate != T_UNKNOWN)
            expect = (degenerate == T_TRUE) ? 0 : 1;

        /* success where the result can always be decided, agreement with the
           underscore version (except over floating-point types) and with the
           result on the exact values of the points */
        st = geom2d_orient(&r1, a, b, c, ctx);
        status |= st;

        if (st != GR_SUCCESS && (ctx->which_ring == GR_CTX_FMPZI
                || ctx->which_ring == GR_CTX_COMPLEX_ALGEBRAIC_QQBAR
                || geom2d_test_is_dyadic(vec, 3, ctx)))
            fail = "unexpected failure";
        if (st == GR_SUCCESS && (gr_ctx_is_exact(ctx) == T_TRUE || geom2d_test_is_ball(ctx))
                && _geom2d_orient(&r2, a, b, c, ctx) == GR_SUCCESS && r1 != r2)
            fail = "underscore version";

        if (st == GR_SUCCESS && geom2d_test_ref_init(R, ref, vec, 3, ctx))
        {
            if (geom2d_orient(&r2, ref[0], ref[1], ref[2], R) != GR_SUCCESS || r1 != r2)
                fail = "exact value";
            geom2d_test_ref_clear(R, ref, 3);
        }

        status |= geom2d_orient(&r2, b, a, c, ctx);

        if (status == GR_SUCCESS && expect != 2 && r1 != expect)
            fail = "expected value";
        if (status == GR_SUCCESS && r1 != -r2)
            fail = "antisymmetry";

        if (fail != NULL)
        {
            flint_printf("FAIL (%s)\n\n%{gr_ctx}\n%{gr*}\n", fail, ctx, vec, (slong) 3, ctx);
            flint_abort();
        }

        count_success += (status == GR_SUCCESS);
        count_domain += ((status & GR_DOMAIN) != 0);
        count_unable += ((status & GR_UNABLE) != 0);

        gr_heap_clear_vec(vec, 4, ctx);
        gr_ctx_clear(ctx);
    }

    TEST_GR_FUNCTION_END(state, count_success, count_domain, count_unable);
}
