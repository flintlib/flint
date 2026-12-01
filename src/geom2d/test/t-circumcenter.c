/*
    Copyright (C) 2026 Marc Mezzarobba

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* generated using Claude Opus 5.5 */

#include "test_helpers.h"
#include "geom2d_test_helpers.h"

TEST_GR_FUNCTION_START(geom2d_circumcenter, state, count_success, count_domain, count_unable)
{
    for (slong iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        int status = GR_SUCCESS, st, o;
        const char * fail = NULL;
        gr_ctx_t ctx;
        gr_ptr vec, a, b, c, z, w, r1, r2, x;
        slong i;

        switch (n_randint(state, 10))
        {
            case 0: gr_ctx_init_random(ctx, state); break;
            case 1: gr_ctx_init_fmpzi(ctx); break;
            case 2: case 3: gr_ctx_init_complex_qqbar(ctx); break;
            case 4: gr_ctx_init_complex_float_acf(ctx, 2 + n_randint(state, 200)); break;
            case 5: case 6: geom2d_test_ctx_init_dfloat(ctx, state); break;
            default: gr_ctx_init_complex_acb(ctx, 2 + n_randint(state, 200)); break;
        }

        vec = gr_heap_init_vec(7, ctx);
        a = GR_ENTRY(vec, 0, ctx->sizeof_elem);
        b = GR_ENTRY(vec, 1, ctx->sizeof_elem);
        c = GR_ENTRY(vec, 2, ctx->sizeof_elem);
        z = GR_ENTRY(vec, 3, ctx->sizeof_elem);
        w = GR_ENTRY(vec, 4, ctx->sizeof_elem);
        r1 = GR_ENTRY(vec, 5, ctx->sizeof_elem);
        r2 = GR_ENTRY(vec, 6, ctx->sizeof_elem);

        status |= geom2d_randtest(vec, 3, state, ctx);
        st = geom2d_circumcenter(z, a, b, c, ctx);
        status |= st;

        if (geom2d_orient(&o, a, b, c, ctx) == GR_SUCCESS)
        {
            if (o != 0 && st != GR_SUCCESS
                    && ctx->which_ring == GR_CTX_COMPLEX_ALGEBRAIC_QQBAR)
                fail = "unexpected failure";
            if (o == 0 && st == GR_SUCCESS && gr_ctx_is_exact(ctx) == T_TRUE)
                fail = "collinear points";
        }

        if (status == GR_SUCCESS)
        {
            status |= gr_sub(w, z, a, ctx);
            status |= gr_abs2(r1, w, ctx);
            for (i = 1; i < 3 && status == GR_SUCCESS; i++)
            {
                status |= gr_sub(w, z, GR_ENTRY(vec, i, ctx->sizeof_elem), ctx);
                status |= gr_abs2(r2, w, ctx);
                if (status == GR_SUCCESS && (gr_ctx_is_exact(ctx) == T_TRUE
                                             || geom2d_test_is_ball(ctx))
                        && gr_equal(r1, r2, ctx) == T_FALSE)
                    fail = "distance";
            }
        }

        /* aliasing */
        switch (n_randint(state, 3))
        {
            case 0: st = geom2d_circumcenter(a, a, b, c, ctx); x = a; break;
            case 1: st = geom2d_circumcenter(b, a, b, c, ctx); x = b; break;
            default: st = geom2d_circumcenter(c, a, b, c, ctx); x = c; break;
        }
        if (status == GR_SUCCESS && st == GR_SUCCESS && gr_equal(x, z, ctx) == T_FALSE)
            fail = "aliasing";

        if (fail != NULL)
        {
            flint_printf("FAIL (%s)\n\n%{gr_ctx}\n%{gr*}\nz = %{gr}\n",
                         fail, ctx, vec, (slong) 3, ctx, z, ctx);
            flint_abort();
        }

        count_success += (status == GR_SUCCESS);
        count_domain += ((status & GR_DOMAIN) != 0);
        count_unable += ((status & GR_UNABLE) != 0);

        gr_heap_clear_vec(vec, 7, ctx);
        gr_ctx_clear(ctx);
    }

    TEST_GR_FUNCTION_END(state, count_success, count_domain, count_unable);
}
