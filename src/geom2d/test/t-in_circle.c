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

/* the incircle determinant is Im(|p|^2 conj(q) r + |q|^2 conj(r) p + |r|^2 conj(p) q)
   with p = a - d, q = b - d, r = c - d */
static int
in_circle_ref(int * res, gr_srcptr a, gr_srcptr b, gr_srcptr c, gr_srcptr d, gr_ctx_t ctx)
{
    int status = GR_SUCCESS;
    gr_ptr p, q, r, s, t, n;

    GR_TMP_INIT5(p, q, r, s, t, ctx);
    GR_TMP_INIT(n, ctx);

    status |= gr_sub(p, a, d, ctx);
    status |= gr_sub(q, b, d, ctx);
    status |= gr_sub(r, c, d, ctx);

    status |= gr_conj(t, q, ctx);
    status |= gr_mul(t, t, r, ctx);
    status |= gr_abs2(n, p, ctx);
    status |= gr_mul(s, t, n, ctx);

    status |= gr_conj(t, r, ctx);
    status |= gr_mul(t, t, p, ctx);
    status |= gr_abs2(n, q, ctx);
    status |= gr_addmul(s, t, n, ctx);

    status |= gr_conj(t, p, ctx);
    status |= gr_mul(t, t, q, ctx);
    status |= gr_abs2(n, r, ctx);
    status |= gr_addmul(s, t, n, ctx);

    status |= gr_im(t, s, ctx);
    status |= gr_zero(n, ctx);
    status |= gr_cmp(res, t, n, ctx);

    GR_TMP_CLEAR5(p, q, r, s, t, ctx);
    GR_TMP_CLEAR(n, ctx);

    return status;
}

TEST_GR_FUNCTION_START(geom2d_in_circle, state, count_success, count_domain, count_unable)
{
    for (slong iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        int status = GR_SUCCESS, st, expect = 2, r1, r2, o;
        const char * fail = NULL;
        gr_ctx_t R;
        gr_ptr ref[4];
        gr_ctx_t ctx;
        gr_ptr vec, a, b, c, d;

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
        d = GR_ENTRY(vec, 3, ctx->sizeof_elem);
        status |= geom2d_randtest(vec, 4, state, ctx);

        /* d at the centroid of (a, b, c), which is inside the circle when
           a, b, c are not collinear (2 = unknown) */
        if (n_randint(state, 3) == 0
                && (gr_add(d, a, b, ctx) | gr_add(d, d, c, ctx)
                    | gr_div_si(d, d, 3, ctx)) == GR_SUCCESS
                && gr_ctx_is_exact(ctx) == T_TRUE
                && geom2d_orient(&o, a, b, c, ctx) == GR_SUCCESS && o != 0)
            expect = o;

        /* success where the result can always be decided, agreement with the
           underscore version (except over floating-point types) and with the
           result on the exact values of the points */
        st = geom2d_in_circle(&r1, a, b, c, d, ctx);
        status |= st;

        if (st != GR_SUCCESS && (ctx->which_ring == GR_CTX_FMPZI
                || ctx->which_ring == GR_CTX_COMPLEX_ALGEBRAIC_QQBAR
                || geom2d_test_is_dyadic(vec, 4, ctx)))
            fail = "unexpected failure";
        if (st == GR_SUCCESS && (gr_ctx_is_exact(ctx) == T_TRUE || geom2d_test_is_ball(ctx))
                && _geom2d_in_circle(&r2, a, b, c, d, ctx) == GR_SUCCESS && r1 != r2)
            fail = "underscore version";

        if (st == GR_SUCCESS && geom2d_test_ref_init(R, ref, vec, 4, ctx))
        {
            if (geom2d_in_circle(&r2, ref[0], ref[1], ref[2], ref[3], R) != GR_SUCCESS || r1 != r2)
                fail = "exact value";
            geom2d_test_ref_clear(R, ref, 4);
        }

        if (status == GR_SUCCESS && expect != 2 && r1 != expect)
            fail = "expected value";
        if (status == GR_SUCCESS && (gr_ctx_is_exact(ctx) == T_TRUE
                                     || geom2d_test_is_ball(ctx))
                && in_circle_ref(&r2, a, b, c, d, ctx) == GR_SUCCESS && r1 != r2)
            fail = "complex formula";

        status |= geom2d_in_circle(&r2, b, a, c, d, ctx);
        if (status == GR_SUCCESS && r1 != -r2)
            fail = "antisymmetry";

        if (fail != NULL)
        {
            flint_printf("FAIL (%s)\n\n%{gr_ctx}\n%{gr*}\n", fail, ctx, vec, (slong) 4, ctx);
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
