/*
    Copyright (C) 2020 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz_poly.h"
#include "arb_fmpz_poly.h"
#include "qqbar.h"

/* The root enclosed by z lies in t as well (t is either an interval Newton
   iterate from z, which keeps every root of z, or the isolated root that
   overlaps z). A part of z that is exact is the part of the root itself,
   so replacing that part of t by it still gives an enclosure of the root,
   and one that acb_contains(z, t) accepts. */
static void
_acb_project_exact_parts(acb_t t, const acb_t z, int re_exact, int im_exact)
{
    if (re_exact)
        arb_set(acb_realref(t), acb_realref(z));
    if (im_exact)
        arb_set(acb_imagref(t), acb_imagref(z));
}

void
_qqbar_enclosure_raw(acb_t res, const fmpz_poly_t poly, const acb_t zin, slong prec)
{
    slong d, orig_prec, step, acc;
    int re_exact, im_exact;
    fmpz_poly_t deriv;
    acb_t z, zmid, t, u;

    if (acb_rel_accuracy_bits(zin) >= prec - 3)
    {
        acb_set(res, zin);
        return;
    }

    d = fmpz_poly_degree(poly);

    if (d == 1)
    {
        arb_set_fmpz(acb_realref(res), poly->coeffs);
        arb_div_fmpz(acb_realref(res), acb_realref(res), poly->coeffs + 1, prec);
        arb_neg(acb_realref(res), acb_realref(res));
        arb_zero(acb_imagref(res));
        return;
    }

    if (acb_is_real(zin))
    {
        arb_fmpz_poly_refine_root_arb(acb_realref(res), poly, acb_realref(zin), prec);
        arb_zero(acb_imagref(res));
        return;
    }

    orig_prec = prec;

    acc = acb_rel_accuracy_bits(zin);
    prec = FLINT_MAX(acc, 32) + 10;

    fmpz_poly_init(deriv);
    fmpz_poly_derivative(deriv, poly);
    acb_init(z);
    acb_init(zmid);
    acb_init(t);
    acb_init(u);

    acb_set(z, zin);

    /* z is only ever replaced by a projected t, so these parts stay exact */
    re_exact = arb_is_exact(acb_realref(z));
    im_exact = arb_is_exact(acb_imagref(z));

    for (step = 0; ; step++)
    {
/*
        printf("trying %ld, %ld\n", step, prec);
        acb_printn(z, prec, ARB_STR_CONDENSE * 10);
        printf("\n");
*/

        if (step > 40 || prec > 1000000000)
        {
            flint_throw(FLINT_ERROR, "qqbar_enclosure_raw: root refinement not converging\n");
        }

        prec *= 2;

        /* Interval Newton refinement */
        acb_get_mid(zmid, z);
        arb_fmpz_poly_evaluate_acb(t, poly, zmid, prec);
        arb_fmpz_poly_evaluate_acb(u, deriv, z, prec);
        acb_div(t, t, u, prec);
        acb_sub(t, zmid, t, prec);
        _acb_project_exact_parts(t, z, re_exact, im_exact);

        if (acb_contains(z, t) && acb_rel_accuracy_bits(t) >= 1.1 * orig_prec)
        {
            acb_set(res, t);
            break;
        }

        if (acb_contains(z, t) && acb_rel_accuracy_bits(t) > 1.5 * acb_rel_accuracy_bits(z))
        {
            /* Use refined value for next iteration */
            acb_set(z, t);
        }
        else
        {
            /* Newton refinement seems to be converging too slowly --
               force a slow recomputation of all roots (this could be improved...) */
            acb_ptr roots;
            slong found, i, num;

/*
            printf("recompute %ld %ld\n", d, prec);
*/
            roots = _acb_vec_init(d);

/*
            fmpz_poly_print(poly);
            printf("\n");
*/

            if (!fmpz_poly_is_squarefree(poly))
                flint_throw(FLINT_ERROR, "(%s)\n", __func__);

            /* If z is a real enclosure, only the real roots are relevant */
            if (arb_is_zero(acb_imagref(z)))
            {
                arb_ptr rroots = _arb_vec_init(d);
                num = arb_fmpz_poly_real_roots(rroots, poly, 0, 2 * prec);
                for (i = 0; i < num; i++)
                    acb_set_arb(roots + i, rroots + i);
                _arb_vec_clear(rroots, d);
            }
            else
            {
                arb_fmpz_poly_complex_roots(roots, poly, 0, 2 * prec);
                num = d;
            }

            /* Check for unique root */
            found = -1;
            for (i = 0; i < num && found != -2; i++)
            {
                if (acb_overlaps(roots + i, z))
                {
                    if (found == -1)
                        found = i;
                    else
                        found = -2;
                }
            }

            if (found >= 0)
            {
                acb_set(t, roots + found);
                _acb_project_exact_parts(t, z, re_exact, im_exact);
            }

            _acb_vec_clear(roots, d);

            if (found >= 0 && acb_rel_accuracy_bits(t) >= 1.1 * orig_prec)
            {
                acb_set(res, t);
                break;
            }

            if (found >= 0 && acb_rel_accuracy_bits(t) > 1.5 * acb_rel_accuracy_bits(z) + 1)
            {
                /* Use refined value for next iteration */
                acb_set(z, t);
            }
        }
    }

    fmpz_poly_clear(deriv);
    acb_clear(z);
    acb_clear(zmid);
    acb_clear(t);
    acb_clear(u);
}

void
qqbar_enclosure_raw(acb_t res, const qqbar_t x, slong prec)
{
    _qqbar_enclosure_raw(res, QQBAR_POLY(x), QQBAR_ENCLOSURE(x), prec);
}
