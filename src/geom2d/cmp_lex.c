/*
    Copyright (C) 2026 Marc Mezzarobba

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* generated using Claude Opus 5.5 */

#include "qqbar.h"
#include "geom2d.h"

int
_geom2d_cmp_lex(int * res, gr_srcptr a, gr_srcptr b, gr_ctx_t ctx)
{
    int status = GR_SUCCESS;
    gr_ptr x, y;

    *res = 0;

    if (ctx->which_ring == GR_CTX_REAL_ALGEBRAIC_QQBAR
            || ctx->which_ring == GR_CTX_COMPLEX_ALGEBRAIC_QQBAR)
    {
        *res = qqbar_cmp_re((qqbar_srcptr) a, (qqbar_srcptr) b);
        if (*res == 0)
            *res = qqbar_cmp_im((qqbar_srcptr) a, (qqbar_srcptr) b);
        return GR_SUCCESS;
    }

    GR_TMP_INIT2(x, y, ctx);

    status |= gr_re(x, a, ctx);
    status |= gr_re(y, b, ctx);
    status |= gr_cmp(res, x, y, ctx);

    if (status == GR_SUCCESS && *res == 0)
    {
        status |= gr_im(x, a, ctx);
        status |= gr_im(y, b, ctx);
        status |= gr_cmp(res, x, y, ctx);
    }

    GR_TMP_CLEAR2(x, y, ctx);

    return status;
}

static int
cmp_lex_pts(int * res, gr_srcptr * v, gr_ctx_t ctx)
{
    return _geom2d_cmp_lex(res, v[0], v[1], ctx);
}

int
geom2d_cmp_lex(int * res, gr_srcptr a, gr_srcptr b, gr_ctx_t ctx)
{
    gr_srcptr v[2] = {a, b};
    return geom2d_predicate_via_acb(res, cmp_lex_pts, v, 2, 1, ctx);
}
