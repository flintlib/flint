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
#include "gr_vec.h"
#include "geom2d.h"
#include "geom2d/impl.h"

/* Each point w of pts gets a cut, the ray from w in the direction
   -1 - i eps for an infinitesimal eps > 0, so that, as for the principal
   branch of log(z - w), the points of w + (-oo, 0) count as lying above the
   cut. The cuts are disjoint, and their complement is simply connected, so
   the homotopy class of a loop is determined by the reduced word of its
   signed crossings with the cuts.

   A point z is above the line supporting the cut of w iff z > w in the
   lexicographic order on (Im z, -Re z), computed by cut_cmp. An edge
   [z0, z1] meets the cut iff its endpoints are on opposite sides of the line
   and w is on the right of the edge as seen from above, which a zero
   orientation turns into w lying on the edge. An edge that goes down meets
   the cuts in decreasing order for cut_cmp. */

static int
_cut_cmp(int * res, gr_srcptr a, gr_srcptr b, gr_ctx_t ctx)
{
    int status = GR_SUCCESS;
    gr_ptr x, y;

    *res = 0;

    if (ctx->which_ring == GR_CTX_REAL_ALGEBRAIC_QQBAR
            || ctx->which_ring == GR_CTX_COMPLEX_ALGEBRAIC_QQBAR)
    {
        *res = qqbar_cmp_im((qqbar_srcptr) a, (qqbar_srcptr) b);
        if (*res == 0)
            *res = qqbar_cmp_re((qqbar_srcptr) b, (qqbar_srcptr) a);
        return GR_SUCCESS;
    }

    GR_TMP_INIT2(x, y, ctx);

    status |= gr_im(x, a, ctx);
    status |= gr_im(y, b, ctx);
    status |= gr_cmp(res, x, y, ctx);

    if (status == GR_SUCCESS && *res == 0)
    {
        status |= gr_re(x, a, ctx);
        status |= gr_re(y, b, ctx);
        status |= gr_cmp(res, y, x, ctx);
    }

    GR_TMP_CLEAR2(x, y, ctx);

    return status;
}

static int
cut_cmp_pts(int * res, gr_srcptr * v, gr_ctx_t ctx)
{
    return _cut_cmp(res, v[0], v[1], ctx);
}

static int
cut_cmp(int * res, gr_srcptr a, gr_srcptr b, gr_ctx_t ctx)
{
    gr_srcptr v[2] = {a, b};
    d1b_struct z[4];
    /* not for acb or acf points: converting them costs more than the filter saves */
    int filtered = _geom2d_get_d1b(z, v, 2, 0, ctx);

    if (filtered && d1b_cmp(res, z + 1, z + 3) == GR_SUCCESS
            && (*res != 0 || d1b_cmp(res, z + 2, z) == GR_SUCCESS))
        return GR_SUCCESS;

    return _geom2d_predicate(res, cut_cmp_pts, v, 2, 1, filtered, ctx);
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
        c->status = cut_cmp(&res, GR_ENTRY(c->pts, *(const slong *) x, sz),
                            GR_ENTRY(c->pts, *(const slong *) y, sz), c->ctx);

    return (c->status == GR_SUCCESS) ? res : 0;
}

static int
sort_idx(slong * idx, slong len, gr_srcptr pts, gr_ctx_t ctx)
{
    cmp_ctx_struct c = { .pts = pts, .ctx = ctx, .status = GR_SUCCESS };
    flint_merge_sort(idx, len, sizeof(slong), cmp_idx, &c);
    return c.status;
}

static int
sides(int * side, gr_srcptr z, gr_srcptr pts, slong npts, gr_ctx_t ctx)
{
    int status = GR_SUCCESS;
    slong k;

    for (k = 0; k < npts && status == GR_SUCCESS; k++)
    {
        status = cut_cmp(side + k, z, GR_ENTRY(pts, k, ctx->sizeof_elem), ctx);
        if (status == GR_SUCCESS && side[k] == 0)
            status = GR_DOMAIN;
    }

    return status;
}

static int
loop_is_null_homotopic(int * res, gr_srcptr * v, slong n,
                       gr_srcptr pts, slong npts, gr_ctx_t ctx)
{
    int status = GR_SUCCESS, o;
    int * first, * prev, * cur, * t;
    slong sz = ctx->sizeof_elem, i, j, k, ncross, gen, len = 0, alloc = 16;
    slong * cross, * word;

    *res = 0;

    if (n == 0 || npts == 0)
    {
        *res = 1;
        return GR_SUCCESS;
    }

    first = flint_malloc(3 * npts * sizeof(int));
    prev = first + npts;
    cur = prev + npts;
    cross = flint_malloc(npts * sizeof(slong));
    word = flint_malloc(alloc * sizeof(slong));

    status = sides(first, v[0], pts, npts, ctx);

    for (j = 0; j < npts; j++)
        prev[j] = first[j];

    for (i = 0; i < n && status == GR_SUCCESS; i++)
    {
        if (i + 1 < n)
        {
            status = sides(cur, v[i + 1], pts, npts, ctx);
            if (status != GR_SUCCESS)
                break;
        }
        else
        {
            for (j = 0; j < npts; j++)
                cur[j] = first[j];
        }

        for (k = 0, ncross = 0; k < npts; k++)
        {
            if (prev[k] == cur[k])
                continue;

            status = geom2d_orient(&o, v[i], v[(i + 1) % n], GR_ENTRY(pts, k, sz), ctx);
            if (status == GR_SUCCESS && o == 0)
                status = GR_DOMAIN;
            if (status != GR_SUCCESS)
                break;

            if (o == prev[k])
                cross[ncross++] = k;
        }

        if (status == GR_SUCCESS && ncross > 1)
            status = sort_idx(cross, ncross, pts, ctx);
        if (status != GR_SUCCESS)
            break;

        for (j = 0; j < ncross; j++)
        {
            /* the sign of the crossing is that of prev[k] */
            k = (prev[cross[0]] > 0) ? cross[ncross - 1 - j] : cross[j];
            gen = (prev[k] > 0) ? k + 1 : -(k + 1);

            if (len > 0 && word[len - 1] == -gen)
            {
                len--;
            }
            else
            {
                if (len == alloc)
                {
                    alloc *= 2;
                    word = flint_realloc(word, alloc * sizeof(slong));
                }
                word[len++] = gen;
            }
        }

        t = prev;
        prev = cur;
        cur = t;
    }

    if (status == GR_SUCCESS)
        *res = (len == 0);

    flint_free(first);
    flint_free(cross);
    flint_free(word);

    return status;
}

int
geom2d_path_is_null_homotopic(int * res, const gr_vec_t path, const gr_vec_t pts,
                              gr_ctx_t ctx)
{
    int status;
    slong i, len = path->length;
    gr_srcptr * v;

    v = flint_malloc((len + 1) * sizeof(gr_srcptr));
    for (i = 0; i < len; i++)
        v[i] = gr_vec_entry_srcptr(path, i, ctx);

    status = loop_is_null_homotopic(res, v, len, pts->entries, pts->length, ctx);

    flint_free(v);

    return status;
}

int
geom2d_path_homotopic(int * res, const gr_vec_t path1, const gr_vec_t path2,
                      const gr_vec_t pts, gr_ctx_t ctx)
{
    int status;
    slong i, len1 = path1->length, len2 = path2->length;
    gr_srcptr * v;

    v = flint_malloc((len1 + len2 + 1) * sizeof(gr_srcptr));
    for (i = 0; i < len1; i++)
        v[i] = gr_vec_entry_srcptr(path1, i, ctx);
    for (i = 0; i < len2; i++)
        v[len1 + i] = gr_vec_entry_srcptr(path2, len2 - 1 - i, ctx);

    status = loop_is_null_homotopic(res, v, len1 + len2, pts->entries, pts->length, ctx);

    flint_free(v);

    return status;
}
