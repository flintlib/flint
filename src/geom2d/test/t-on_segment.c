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

TEST_GR_FUNCTION_START(geom2d_on_segment, state, count_success, count_domain, count_unable)
{
    for (slong iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        int status = GR_SUCCESS, st, expect = 2, r1, r2;
        const char * fail = NULL;
        gr_ctx_t R;
        gr_ptr ref[3];
        gr_ctx_t ctx;
        gr_ptr vec, p, a, b, t;
        truth_t degenerate;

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
        p = GR_ENTRY(vec, 0, ctx->sizeof_elem);
        a = GR_ENTRY(vec, 1, ctx->sizeof_elem);
        b = GR_ENTRY(vec, 2, ctx->sizeof_elem);
        t = GR_ENTRY(vec, 3, ctx->sizeof_elem);
        status |= geom2d_randtest(vec, 3, state, ctx);
        degenerate = gr_equal(a, b, ctx);

        /* p = a + (k/2) (b - a), with the expected result over exact rings
           (2 = unknown) */
        if (n_randint(state, 2) == 0)
        {
            slong k = (slong) n_randint(state, 9) - 3;

            if ((gr_sub(t, b, a, ctx) | gr_mul_si(t, t, k, ctx)
                    | gr_div_si(t, t, 2, ctx) | gr_add(p, a, t, ctx)) == GR_SUCCESS
                    && gr_ctx_is_exact(ctx) == T_TRUE && degenerate != T_UNKNOWN)
                expect = (k == 0 || k == 2 || degenerate == T_TRUE) ? 0 : (k == 1) ? 1 : -1;
        }

        /* success where the result can always be decided, agreement with the
           underscore version (except over floating-point types) and with the
           result on the exact values of the points */
        st = geom2d_on_segment(&r1, p, a, b, ctx);
        status |= st;

        if (st != GR_SUCCESS && (ctx->which_ring == GR_CTX_FMPZI
                || ctx->which_ring == GR_CTX_COMPLEX_ALGEBRAIC_QQBAR
                || geom2d_test_is_dyadic(vec, 3, ctx)))
            fail = "unexpected failure";
        if (st == GR_SUCCESS && (gr_ctx_is_exact(ctx) == T_TRUE || geom2d_test_is_ball(ctx))
                && _geom2d_on_segment(&r2, p, a, b, ctx) == GR_SUCCESS && r1 != r2)
            fail = "underscore version";

        if (st == GR_SUCCESS && geom2d_test_ref_init(R, ref, vec, 3, ctx))
        {
            if (geom2d_on_segment(&r2, ref[0], ref[1], ref[2], R) != GR_SUCCESS || r1 != r2)
                fail = "exact value";
            geom2d_test_ref_clear(R, ref, 3);
        }

        if (status == GR_SUCCESS && expect != 2 && r1 != expect)
            fail = "expected value";
        if (status == GR_SUCCESS && r1 >= 0
                && geom2d_orient(&r2, a, b, p, ctx) == GR_SUCCESS && r2 != 0)
            fail = "not collinear";

        status |= geom2d_on_segment(&r2, p, b, a, ctx);
        if (status == GR_SUCCESS && r1 != r2)
            fail = "symmetry";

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
