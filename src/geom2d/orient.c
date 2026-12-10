/*
    Copyright (C) 2026 Marc Mezzarobba

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* generated using Claude Code (Claude Sonnet 4.6, Claude Opus 4.8, Claude Opus 5.5) */

#include "qqbar.h"
#include "geom2d.h"

int
_geom2d_orient(int * res, gr_srcptr a, gr_srcptr b, gr_srcptr c, gr_ctx_t ctx)
{
    int status = GR_SUCCESS;
    gr_ptr u, v;

    *res = 0;

    GR_TMP_INIT2(u, v, ctx);

    status |= gr_sub(u, b, a, ctx);
    status |= gr_sub(v, c, a, ctx);
    status |= gr_conj(u, u, ctx);
    status |= gr_mul(u, u, v, ctx);

    /* avoid computing the imaginary part as a separate algebraic number */
    if (ctx->which_ring == GR_CTX_REAL_ALGEBRAIC_QQBAR
            || ctx->which_ring == GR_CTX_COMPLEX_ALGEBRAIC_QQBAR)
    {
        *res = qqbar_sgn_im((qqbar_srcptr) u);
    }
    else
    {
        status |= gr_im(v, u, ctx);
        status |= gr_zero(u, ctx);
        status |= gr_cmp(res, v, u, ctx);
    }

    GR_TMP_CLEAR2(u, v, ctx);

    return status;
}

static int
orient_pts(int * res, gr_srcptr * v, gr_ctx_t ctx)
{
    return _geom2d_orient(res, v[0], v[1], v[2], ctx);
}

int
geom2d_orient(int * res, gr_srcptr a, gr_srcptr b, gr_srcptr c, gr_ctx_t ctx)
{
    gr_srcptr v[3] = {a, b, c};
    return geom2d_predicate_via_acb(res, orient_pts, v, 3, 2, ctx);
}
