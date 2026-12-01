/*
    Copyright (C) 2026 Marc Mezzarobba

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* generated using Claude Opus 5.5 */

#include <float.h>
#include <string.h>
#include "acb.h"
#include "acf.h"
#include "dfloat.h"
#include "geom2d.h"
#include "geom2d/impl.h"

#define GEOM2D_ACB_PREC 64
#define GEOM2D_EXACT_PREC_LIMIT (WORD(1) << 24)
/* more than the number of bits of any finite dfloat value */
#define GEOM2D_DFLOAT_EXACT_PREC 2200

static int
is_dfloat(gr_ctx_t ctx)
{
    return ctx->which_ring == GR_CTX_DFLOAT || ctx->which_ring == GR_CTX_DFLOAT_BALL
        || ctx->which_ring == GR_CTX_DFLOAT_COMPLEX
        || ctx->which_ring == GR_CTX_DFLOAT_COMPLEX_BALL;
}

/* Evaluates pred on enclosures of the dfloat points in dNcb. */
static int
geom2d_predicate_dfloat_n(int * res, geom2d_pred_func pred, gr_srcptr * pts,
                          slong npts, int n, gr_ctx_t ctx)
{
    int status, nx = DFLOAT_CTX_N(ctx), bx = DFLOAT_CTX_BALL(ctx), i, j;
    double z[GEOM2D_MAX_PTS][2 * (DFLOAT_MAX_N + 1)], t[DFLOAT_MAX_N + 1];
    gr_srcptr zp[GEOM2D_MAX_PTS];
    gr_ctx_t dctx;

    GR_MUST_SUCCEED(gr_ctx_init_dfloat(dctx, n, DFLOAT_BALL | DFLOAT_COMPLEX));

    for (i = 0; i < npts; i++)
    {
        for (j = 0; j < 2; j++)
        {
            const double * x = (const double *) pts[i] + j * (nx + bx);
            double * r = z[i] + j * (n + 1);

            if (j == 1 && !DFLOAT_CTX_COMPLEX(ctx))
            {
                memset(r, 0, (n + 1) * sizeof(double));
            }
            else if (bx)
            {
                dfloat_ball_set_ball(r, n, x, nx);
            }
            else
            {
                memcpy(t, x, nx * sizeof(double));
                t[nx] = 0.0;
                dfloat_ball_set_ball(r, n, t, nx);
            }
        }

        zp[i] = z[i];
    }

    status = pred(res, zp, dctx);

    gr_ctx_clear(dctx);

    return status;
}

static int
dfloat_is_exact(gr_srcptr x, gr_ctx_t ctx)
{
    const double * d = x;
    int n = DFLOAT_CTX_N(ctx), ball = DFLOAT_CTX_BALL(ctx), j;

    for (j = 0; j < (DFLOAT_CTX_COMPLEX(ctx) ? 2 : 1); j++, d += n + ball)
        if (!(_dfloat_abs_sum(d, n) <= DBL_MAX) || (ball && d[n] != 0.0))
            return 0;

    return 1;
}

/* Evaluates pred on dfloat points in balls of increasing precision, from n,
   up to that of the points, or up to the maximum for exact points: the balls
   then stay exact as long as all operations are exact. */
static int
geom2d_predicate_dfloat(int * res, geom2d_pred_func pred, gr_srcptr * pts,
                        slong npts, int n, gr_ctx_t ctx)
{
    int status = GR_UNABLE, nmax = DFLOAT_MAX_N;
    slong i;

    for (i = 0; i < npts && nmax == DFLOAT_MAX_N; i++)
        if (!dfloat_is_exact(pts[i], ctx))
            nmax = DFLOAT_CTX_N(ctx);

    while (n <= nmax)
    {
        status = geom2d_predicate_dfloat_n(res, pred, pts, npts, n, ctx);
        if (status == GR_SUCCESS || n == nmax)
            break;
        n = FLINT_MIN(2 * n, nmax);
    }

    return status;
}

int
_geom2d_get_d1b(d1b_struct * z, gr_srcptr * pts, slong npts, int arf, gr_ctx_t ctx)
{
    slong i;
    int j;

    if (is_dfloat(ctx))
    {
        int n = DFLOAT_CTX_N(ctx), ball = DFLOAT_CTX_BALL(ctx);

        /* the head as the midpoint, the tail as part of the radius */
        for (i = 0; i < npts; i++)
        {
            if (!DFLOAT_CTX_COMPLEX(ctx))
                d1b_zero(z + 2 * i + 1);

            for (j = 0; j < (DFLOAT_CTX_COMPLEX(ctx) ? 2 : 1); j++)
            {
                const double * d = (const double *) pts[i] + j * (n + ball);
                double rad = ball ? d[n] : 0.0;
                d1b_struct * r = z + 2 * i + j;

                if (_dfloat_ball_is_whole(d, n, rad))
                {
                    d1b_indeterminate(r);
                }
                else
                {
                    r->d[0] = d[0];
                    r->rad = (n == 1) ? rad
                        : _dfloat_rad_finish(_dfloat_abs_sum(d + 1, n - 1) + rad);
                }
            }
        }

        return 1;
    }

    if (arf && ctx->which_ring == GR_CTX_CC_ACB && dfloat_is_supported())
    {
        for (i = 0; i < npts; i++)
        {
            d1b_set_arb(z + 2 * i, acb_realref((acb_srcptr) pts[i]));
            d1b_set_arb(z + 2 * i + 1, acb_imagref((acb_srcptr) pts[i]));
        }

        return 1;
    }

    if (arf && ctx->which_ring == GR_CTX_COMPLEX_FLOAT_ACF && dfloat_is_supported())
    {
        for (i = 0; i < npts; i++)
        {
            d1b_set_arf(z + 2 * i, acf_realref((acf_srcptr) pts[i]));
            d1b_set_arf(z + 2 * i + 1, acf_imagref((acf_srcptr) pts[i]));
        }

        return 1;
    }

    return 0;
}

/* Evaluates pred on the dyadic points z with a working precision large
   enough for all operations of a polynomial predicate of degree deg to be
   exact. After scaling by a power of two, the coordinates are integers of
   at most w bits, their differences have at most w + 1 bits, and the
   intermediate results of the predicate at most deg (w + 2) + O(1) bits. */
static int
geom2d_predicate_exact_acb(int * res, geom2d_pred_func pred, acb_srcptr z,
                           slong npts, slong deg)
{
    int status = GR_UNABLE, have = 0;
    slong i, j;
    fmpz_t emin, emax, e;
    gr_srcptr zp[GEOM2D_MAX_PTS];
    gr_ctx_t actx;

    fmpz_init(emin);
    fmpz_init(emax);
    fmpz_init(e);

    for (i = 0; i < npts; i++)
    {
        zp[i] = z + i;

        for (j = 0; j < 2; j++)
        {
            arf_srcptr x = arb_midref((j == 0) ? acb_realref(z + i) : acb_imagref(z + i));

            if (arf_is_zero(x))
                continue;

            fmpz_sub_si(e, ARF_EXPREF(x), arf_bits(x));
            if (!have || fmpz_cmp(e, emin) < 0)
                fmpz_set(emin, e);
            if (!have || fmpz_cmp(ARF_EXPREF(x), emax) > 0)
                fmpz_set(emax, ARF_EXPREF(x));
            have = 1;
        }
    }

    fmpz_sub(e, emax, emin);
    fmpz_add_ui(e, e, 2);
    fmpz_mul_si(e, e, deg);
    fmpz_add_ui(e, e, 16);

    if (fmpz_cmp_si(e, GEOM2D_EXACT_PREC_LIMIT) <= 0)
    {
        gr_ctx_init_complex_acb(actx, fmpz_get_si(e));
        status = pred(res, zp, actx);
        gr_ctx_clear(actx);
    }

    fmpz_clear(emin);
    fmpz_clear(emax);
    fmpz_clear(e);

    return status;
}

int
_geom2d_predicate(int * res, geom2d_pred_func pred, gr_srcptr * pts,
                  slong npts, slong deg, int filtered, gr_ctx_t ctx)
{
    int status = GR_SUCCESS, dfloat = is_dfloat(ctx);
    slong i, prec;
    acb_ptr z;
    gr_srcptr zp[GEOM2D_MAX_PTS];
    gr_ctx_t actx;

    FLINT_ASSERT(npts <= GEOM2D_MAX_PTS);

    *res = 0;

    if (ctx->which_ring == GR_CTX_FMPZ || ctx->which_ring == GR_CTX_FMPQ
            || ctx->which_ring == GR_CTX_FMPZI)
        return pred(res, pts, ctx);

    if (dfloat && geom2d_predicate_dfloat(res, pred, pts, npts, filtered ? 2 : 1, ctx)
                        == GR_SUCCESS)
        return GR_SUCCESS;

    /* Enclosures of the points, exact for floating-point types and exact
       balls since the precision is at least that of ctx, and for all finite
       dfloat values. */
    if (gr_ctx_get_real_prec(&prec, ctx) != GR_SUCCESS)
        prec = 0;
    prec = FLINT_MAX(prec, GEOM2D_ACB_PREC);

    gr_ctx_init_complex_acb(actx, dfloat ? GEOM2D_DFLOAT_EXACT_PREC : prec);
    z = _acb_vec_init(npts);

    for (i = 0; i < npts; i++)
    {
        status |= gr_set_other(z + i, pts[i], ctx, actx);
        zp[i] = z + i;
    }

    if (status == GR_SUCCESS)
    {
        /* dfloat points were already tried at their own precision */
        status = dfloat ? GR_UNABLE : pred(res, zp, actx);

        /* the enclosures are the points themselves */
        if (status != GR_SUCCESS && _acb_vec_is_exact(z, npts))
            status = geom2d_predicate_exact_acb(res, pred, z, npts, deg);
    }

    _acb_vec_clear(z, npts);
    gr_ctx_clear(actx);

    if (status != GR_SUCCESS && gr_ctx_is_exact(ctx) == T_TRUE)
        status = pred(res, pts, ctx);

    return status;
}

int
geom2d_predicate(int * res, geom2d_pred_func pred,
                 gr_srcptr * pts, slong npts, slong deg, gr_ctx_t ctx)
{
    return _geom2d_predicate(res, pred, pts, npts, deg, 0, ctx);
}
