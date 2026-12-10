/*
    Copyright (C) 2026 Marc Mezzarobba

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* generated using Claude Opus 5.5 */

#include "acb.h"
#include "geom2d.h"

#define GEOM2D_VIA_ACB_PREC 64
#define GEOM2D_EXACT_PREC_LIMIT (WORD(1) << 24)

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
geom2d_predicate_via_acb(int * res, geom2d_pred_func pred,
                         gr_srcptr * pts, slong npts, slong deg, gr_ctx_t ctx)
{
    int status = GR_SUCCESS;
    slong i, prec;
    acb_ptr z;
    gr_srcptr zp[GEOM2D_MAX_PTS];
    gr_ctx_t actx;

    FLINT_ASSERT(npts <= GEOM2D_MAX_PTS);

    *res = 0;

    if (ctx->which_ring == GR_CTX_FMPZ || ctx->which_ring == GR_CTX_FMPQ
            || ctx->which_ring == GR_CTX_FMPZI)
        return pred(res, pts, ctx);

    /* Enclosures of the points, exact for floating-point types and exact
       balls since the precision is at least that of ctx. */
    if (gr_ctx_get_real_prec(&prec, ctx) != GR_SUCCESS)
        prec = 0;
    prec = FLINT_MAX(prec, GEOM2D_VIA_ACB_PREC);

    gr_ctx_init_complex_acb(actx, prec);
    z = _acb_vec_init(npts);

    for (i = 0; i < npts; i++)
    {
        status |= gr_set_other(z + i, pts[i], ctx, actx);
        zp[i] = z + i;
    }

    if (status == GR_SUCCESS)
    {
        status = pred(res, zp, actx);

        /* the enclosures are the points themselves */
        if (status == GR_UNABLE && _acb_vec_is_exact(z, npts))
            status = geom2d_predicate_exact_acb(res, pred, z, npts, deg);
    }

    if (status != GR_SUCCESS && gr_ctx_is_exact(ctx) == T_TRUE)
        status = pred(res, pts, ctx);

    _acb_vec_clear(z, npts);
    gr_ctx_clear(actx);

    return status;
}
