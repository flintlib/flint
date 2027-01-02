/*
    Copyright (C) 2026 Joel Dahne

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "arb_poly.h"
#include "arb_hypgeom.h"
#include "gr_poly.h"

#define BESSEL_J 0
#define BESSEL_Y 1

/* Shared implementation for the Bessel functions J and Y, selected
   by kind */
static void
_bessel_jy_series(arb_ptr res, const arb_t nu,
    arb_srcptr z, slong zlen, slong len, int kind, slong prec)
{
    gr_ctx_t ctx;
    int status;

    gr_ctx_init_real_arb(ctx, prec);

    if (kind == BESSEL_J)
        status = _gr_poly_bessel_j_series(res, nu, z, zlen, len, ctx);
    else
        status = _gr_poly_bessel_y_series(res, nu, z, zlen, len, ctx);

    if (status != GR_SUCCESS)
        _arb_vec_indeterminate(res, len);
}

static void
bessel_jy_series(arb_poly_t res, const arb_t nu,
    const arb_poly_t z, slong len, int kind, slong prec)
{
    if (len == 0)
    {
        arb_poly_zero(res);
        return;
    }

    if (z->length < 2)
        len = 1;

    arb_poly_fit_length(res, len);
    _bessel_jy_series(res->coeffs, nu, z->coeffs, z->length, len, kind, prec);
    _arb_poly_set_length(res, len);
    _arb_poly_normalise(res);
}

void
_arb_hypgeom_bessel_j_series(arb_ptr res, const arb_t nu,
    arb_srcptr z, slong zlen, slong len, slong prec)
{
    _bessel_jy_series(res, nu, z, zlen, len, BESSEL_J, prec);
}

void
arb_hypgeom_bessel_j_series(arb_poly_t res, const arb_t nu,
    const arb_poly_t z, slong len, slong prec)
{
    bessel_jy_series(res, nu, z, len, BESSEL_J, prec);
}

void
_arb_hypgeom_bessel_y_series(arb_ptr res, const arb_t nu,
    arb_srcptr z, slong zlen, slong len, slong prec)
{
    _bessel_jy_series(res, nu, z, zlen, len, BESSEL_Y, prec);
}

void
arb_hypgeom_bessel_y_series(arb_poly_t res, const arb_t nu,
    const arb_poly_t z, slong len, slong prec)
{
    bessel_jy_series(res, nu, z, len, BESSEL_Y, prec);
}
