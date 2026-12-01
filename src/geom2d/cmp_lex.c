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
#include "geom2d/impl.h"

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
    d1b_struct z[4];
    /* not for acb or acf points: converting them costs more than the filter saves */
    int filtered = _geom2d_get_d1b(z, v, 2, 0, ctx);

    if (filtered && d1b_cmp(res, z, z + 2) == GR_SUCCESS
            && (*res != 0 || d1b_cmp(res, z + 1, z + 3) == GR_SUCCESS))
        return GR_SUCCESS;

    return _geom2d_predicate(res, cmp_lex_pts, v, 2, 1, filtered, ctx);
}

typedef struct
{
    gr_srcptr pts;
    gr_ctx_struct * ctx;
    int status;
}
cmp_ctx_struct;

static int
cmp_idx(const void * x, const void * y, void * data)
{
    cmp_ctx_struct * c = data;
    slong sz = c->ctx->sizeof_elem;
    int res = 0;

    if (c->status == GR_SUCCESS)
        c->status = geom2d_cmp_lex(&res, GR_ENTRY(c->pts, *(const slong *) x, sz),
                                   GR_ENTRY(c->pts, *(const slong *) y, sz), c->ctx);

    return (c->status == GR_SUCCESS) ? res : 0;
}

int
geom2d_sort_lex(slong * idx, const gr_vec_t pts, gr_ctx_t ctx)
{
    cmp_ctx_struct c = { .pts = pts->entries, .ctx = ctx, .status = GR_SUCCESS };
    slong i, len = pts->length;

    for (i = 0; i < len; i++)
        idx[i] = i;

    if (len > 1)
        flint_merge_sort(idx, len, sizeof(slong), cmp_idx, &c);

    return c.status;
}
