/*
    Copyright (C) 2026 Marc Mezzarobba

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* generated using Claude Opus 5.5 */

#ifndef GEOM2D_TEST_HELPERS_H
#define GEOM2D_TEST_HELPERS_H

#include "acb.h"
#include "acf.h"
#include "fmpzi.h"
#include "geom2d.h"

/* Whether the n points of vec are exact dyadic numbers. */
static int
geom2d_test_is_dyadic(gr_srcptr vec, slong n, gr_ctx_t ctx)
{
    if (ctx->which_ring == GR_CTX_COMPLEX_FLOAT_ACF)
        return 1;

    if (ctx->which_ring != GR_CTX_CC_ACB)
        return 0;

    return _acb_vec_is_exact(vec, n);
}

/* Sets z to dyadic points scaled to Gaussian integers by a common power of
   two, which does not change the results of the predicates. */
static void
geom2d_test_get_fmpzi(fmpzi_struct * z, gr_srcptr vec, slong n, gr_ctx_t ctx)
{
    arf_srcptr x[2 * GEOM2D_MAX_PTS];
    fmpz_t e, emin;
    int have = 0;
    slong i;

    for (i = 0; i < n; i++)
    {
        if (ctx->which_ring == GR_CTX_CC_ACB)
        {
            x[2 * i] = arb_midref(acb_realref((acb_srcptr) vec + i));
            x[2 * i + 1] = arb_midref(acb_imagref((acb_srcptr) vec + i));
        }
        else
        {
            x[2 * i] = acf_realref((acf_srcptr) vec + i);
            x[2 * i + 1] = acf_imagref((acf_srcptr) vec + i);
        }
    }

    fmpz_init(e);
    fmpz_init(emin);

    for (i = 0; i < 2 * n; i++)
    {
        if (arf_is_zero(x[i]))
            continue;
        fmpz_sub_si(e, ARF_EXPREF(x[i]), arf_bits(x[i]));
        if (!have || fmpz_cmp(e, emin) < 0)
            fmpz_set(emin, e);
        have = 1;
    }

    for (i = 0; i < 2 * n; i++)
        GR_IGNORE(arf_get_fmpz_fixed_fmpz((i % 2) ? fmpzi_imagref(z + i / 2)
                                          : fmpzi_realref(z + i / 2), x[i], emin));

    fmpz_clear(e);
    fmpz_clear(emin);
}

/* Initializes R and the points ref[0], ..., ref[n - 1] in R to the exact
   values of the n points of vec (up to scaling): over Gaussian integers for
   dyadic points, over qqbar for algebraic points over ca. Returns 0 (and
   leaves R uninitialized) when no such reference is available. */
static int
geom2d_test_ref_init(gr_ctx_t R, gr_ptr * ref, gr_srcptr vec, slong n, gr_ctx_t ctx)
{
    int dyadic = geom2d_test_is_dyadic(vec, n, ctx), ok = 1;
    gr_ptr v;
    slong i;

    if (dyadic)
        gr_ctx_init_fmpzi(R);
    else if (ctx->which_ring == GR_CTX_COMPLEX_ALGEBRAIC_CA || ctx->which_ring == GR_CTX_CC_CA)
        gr_ctx_init_complex_qqbar(R);
    else
        return 0;

    v = gr_heap_init_vec(n, R);
    for (i = 0; i < n; i++)
        ref[i] = GR_ENTRY(v, i, R->sizeof_elem);

    if (dyadic)
        geom2d_test_get_fmpzi(v, vec, n, ctx);
    else
        for (i = 0; i < n && ok; i++)
            ok = (gr_set_other(ref[i], GR_ENTRY(vec, i, ctx->sizeof_elem), ctx, R) == GR_SUCCESS);

    if (!ok)
    {
        gr_heap_clear_vec(v, n, R);
        gr_ctx_clear(R);
    }

    return ok;
}

static void
geom2d_test_ref_clear(gr_ctx_t R, gr_ptr * ref, slong n)
{
    gr_heap_clear_vec(ref[0], n, R);
    gr_ctx_clear(R);
}

#endif
