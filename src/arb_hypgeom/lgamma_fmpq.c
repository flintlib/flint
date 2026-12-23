/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpq.h"
#include "arb.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"

/*
    log Gamma(x) for rational x > 0.

    For x >= 4, |log Gamma(x)| >= x / 3 >= 2^(l - 3) with l = bits(p) - bits(q)
    for x = p/q, so a relative error of 2^-prec in the result allows an
    absolute error of 2^(l - 3 - prec), that is, Gamma(x) (or Gamma*(x)) is
    only needed to about prec - l bits. This is computed

    - by the saddle-point series for Gamma*(x) when arb_hypgeom_gamma_fmpq
      would use it at that precision, adding the logarithm of
      sqrt(2 pi) x^(x - 1/2) e^(-x) without forming an exponential;
    - by arb_hypgeom_gamma_fmpq followed by a logarithm when x has at most
      62 bits (the exact factorial, the reductions for small denominators
      and the Taylor series apply here);
    - otherwise by the Stirling series for log Gamma.

    For x < 4, Gamma(x) is computed and the logarithm is taken. This gives
    an absolute error, and near the zeros of log Gamma at c = 1 and c = 2,
    where |log Gamma(c + d)| >= |d| / 4 for |d| < 1/4, Gamma(x) is computed
    to about prec + log2(1/|d|) bits (at most 2 prec, as in
    arb_hypgeom_lgamma).
*/
void
arb_hypgeom_lgamma_fmpq(arb_t res, const fmpq_t x, slong prec)
{
    slong l, a, wp;
    arb_t t, u;

    if (fmpq_sgn(x) <= 0)
    {
        arb_indeterminate(res);
        return;
    }

    if (fmpz_is_one(fmpq_denref(x)) &&
        (fmpz_is_one(fmpq_numref(x)) || fmpz_equal_ui(fmpq_numref(x), 2)))
    {
        arb_zero(res);
        return;
    }

    l = (slong) fmpz_bits(fmpq_numref(x)) - (slong) fmpz_bits(fmpq_denref(x));

    arb_init(t);
    arb_init(u);

    if (l < 3)
    {
        slong extra = 0;
        fmpq_t d;

        /* d = x - c with c = 1 for x < 3/2 and c = 2 otherwise */
        fmpq_init(d);
        fmpz_mul_ui(fmpq_numref(d), fmpq_denref(x), 3);
        fmpz_mul_2exp(fmpq_denref(d), fmpq_numref(x), 1);
        fmpq_sub_si(d, x, (fmpz_cmp(fmpq_denref(d), fmpq_numref(d)) < 0) ? 1 : 2);

        /* |d| < 1/4: |d| >= 2^(bits(num) - bits(den) - 1) */
        fmpz_mul_2exp(fmpq_numref(d), fmpq_numref(d), 2);
        if (fmpz_cmpabs(fmpq_numref(d), fmpq_denref(d)) < 0)
        {
            extra = (slong) fmpz_bits(fmpq_denref(d)) - (slong) fmpz_bits(fmpq_numref(d)) + 5;
            extra = FLINT_MIN(FLINT_MAX(extra, 0), prec);
        }
        fmpq_clear(d);

        arb_hypgeom_gamma_fmpq(t, x, prec + extra + 4);
        arb_log(res, t, prec);
    }
    else
    {
        /* absolute precision needed for the terms of size about 1 */
        a = FLINT_MAX(prec - (l - 3), 10);
        wp = a + 4;

        if (_arb_hypgeom_gamma_fmpq_use_saddle(x, wp, 0) &&
            _arb_hypgeom_gamma_star_fmpq_p3(t, x, wp + 10))
        {
            arb_log(t, t, wp + 10);
            _arb_hypgeom_gamma_fmpq_stirling_main(u, x, a + 10);
            arb_add(res, u, t, prec);
        }
        else if (l <= 62)
        {
            arb_hypgeom_gamma_fmpq(t, x, wp);
            arb_log(res, t, prec);
        }
        else
        {
            /* the condition number of log Gamma at large x is about 1 */
            arb_set_fmpq(t, x, prec + 10);
            _arb_hypgeom_lgamma_stirling(res, t, prec);
        }
    }

    arb_clear(t);
    arb_clear(u);
}
