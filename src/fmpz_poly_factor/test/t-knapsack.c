/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "test_helpers.h"
#include "ulong_extras.h"
#include "fmpz.h"
#include "nmod_poly.h"
#include "nmod_poly_factor.h"
#include "fmpz_poly.h"
#include "fmpz_poly_factor.h"

/* a piece with many local factors (Swinnerton-Dyer, translated) or a random
   polynomial */
static void
_random_piece(fmpz_poly_t g, flint_rand_t state)
{
    if (n_randint(state, 3) == 0)
    {
        fmpz_poly_randtest(g, state, n_randint(state, 12) + 2, n_randint(state, 60) + 1);
    }
    else
    {
        fmpz_poly_t s;
        fmpz_t c;

        fmpz_poly_init(s);
        fmpz_init(c);
        fmpz_poly_swinnerton_dyer(g, n_randint(state, 4) + 2);
        fmpz_randtest(c, state, 6);
        fmpz_poly_set_coeff_fmpz(s, 0, c);
        fmpz_poly_set_coeff_ui(s, 1, 1);
        fmpz_poly_compose(g, g, s);
        if (n_randint(state, 2))
        {
            fmpz_randtest_not_zero(c, state, 4);
            fmpz_poly_scalar_mul_fmpz(s, s, c);
            fmpz_poly_compose(g, g, s);
        }
        fmpz_poly_clear(s);
        fmpz_clear(c);
    }
}

TEST_FUNCTION_START(fmpz_poly_factor_knapsack, state)
{
    slong iter;

    for (iter = 0; iter < 60 * flint_test_multiplier(); iter++)
    {
        fmpz_poly_t f, g, d;
        fmpz_poly_factor_t truth, fac2, lifted;
        nmod_poly_factor_t fac;
        nmod_poly_t fp, t, rem;
        fmpz_t P;
        ulong p;
        slong i, j, k, r, nc, need, e, * cls, * tb, pieces;

        fmpz_poly_init(f);
        fmpz_poly_init(g);
        fmpz_poly_init(d);
        fmpz_poly_factor_init(truth);
        fmpz_poly_factor_init(fac2);
        fmpz_poly_factor_init(lifted);
        fmpz_init(P);

        /* f: product of pieces, with the true factorisation from the
           (small) pieces */
        fmpz_poly_one(f);
        pieces = n_randint(state, 4) + 1;
        for (k = 0; k < pieces; k++)
        {
            fmpz_poly_factor_t pf;

            do {
                _random_piece(g, state);
            } while (fmpz_poly_degree(g) < 1);

            fmpz_poly_mul(f, f, g);
            fmpz_poly_factor_init(pf);
            fmpz_poly_factor(pf, g);
            for (j = 0; j < pf->num; j++)
                fmpz_poly_factor_insert(truth, pf->p + j, pf->exp[j]);
            fmpz_poly_factor_clear(pf);
        }

        fmpz_poly_primitive_part(f, f);
        if (fmpz_sgn(fmpz_poly_lead(f)) < 0)
            fmpz_poly_neg(f, f);

        /* squarefree with distinct factors only */
        fmpz_poly_derivative(d, f);
        fmpz_poly_gcd(d, f, d);
        if (fmpz_poly_degree(f) < 4 || fmpz_poly_degree(d) > 0 ||
            fmpz_is_zero(f->coeffs + 0))
            goto next;
        for (j = 0; j < truth->num; j++)
            if (truth->exp[j] != 1)
                goto next;

        /* end to end */
        fmpz_poly_factor(fac2, f);
        {
            fmpz_poly_t prod;

            fmpz_poly_init(prod);
            fmpz_poly_set_fmpz(prod, &fac2->c);
            for (j = 0; j < fac2->num; j++)
            {
                fmpz_poly_t tt;
                fmpz_poly_init(tt);
                fmpz_poly_pow(tt, fac2->p + j, fac2->exp[j]);
                fmpz_poly_mul(prod, prod, tt);
                fmpz_poly_clear(tt);
            }

            if (!fmpz_poly_equal(prod, f) || fac2->num != truth->num)
            {
                flint_printf("FAIL (end to end)\n");
                flint_printf("f = "); fmpz_poly_print(f); flint_printf("\n");
                flint_printf("factors: %wd, expected %wd\n", fac2->num, truth->num);
                fflush(stdout);
                flint_abort();
            }
            fmpz_poly_clear(prod);
        }

        /* a good prime */
        p = 0;
        for (k = 0; k < 100; k++)
        {
            ulong q = n_randprime(state, n_randint(state, 12) + 2, 0);
            nmod_poly_init(fp, q);
            fmpz_poly_get_nmod_poly(fp, f);
            if (fp->length == f->length && fp->coeffs[0] != 0 &&
                nmod_poly_is_squarefree(fp))
            {
                p = q;
                nmod_poly_clear(fp);
                break;
            }
            nmod_poly_clear(fp);
        }
        if (p == 0)
            goto next;

        nmod_poly_init(fp, p);
        nmod_poly_init(t, p);
        nmod_poly_init(rem, p);
        nmod_poly_factor_init(fac);
        fmpz_poly_get_nmod_poly(fp, f);
        nmod_poly_make_monic(fp, fp);
        nmod_poly_factor(fac, fp);
        r = fac->num;

        if (r >= 2)
        {
            cls = flint_malloc(r * sizeof(slong));
            tb = flint_malloc(r * sizeof(slong));

            e = n_randint(state, 3) + 1;
            for (k = 0; k < 3; k++)
            {
                fmpz_set_ui(P, p);
                fmpz_pow_ui(P, P, e);
                fmpz_poly_factor_clear(lifted);
                fmpz_poly_factor_init(lifted);
                fmpz_poly_hensel_lift_once(lifted, f, fac, e);
                nc = _fmpz_poly_factor_knapsack_classes(cls, f, lifted->p, r, P, &need);
                if (nc != 0 || need == 0 || need > 20000)
                    break;
                e = (slong) ceil((need + 1) / log2((double) p)) + 1;
            }

            if (nc > 0)
            {
                /* true block of each leaf */
                for (i = 0; i < r; i++)
                {
                    tb[i] = -1;
                    for (j = 0; j < truth->num; j++)
                    {
                        fmpz_poly_get_nmod_poly(t, truth->p + j);
                        nmod_poly_rem(rem, t, fac->p + i);
                        if (nmod_poly_is_zero(rem))
                        {
                            tb[i] = j;
                            break;
                        }
                    }
                }

                for (i = 0; i < r; i++)
                    for (j = 0; j < r; j++)
                        if (cls[i] == cls[j] && tb[i] != tb[j])
                        {
                            flint_printf("FAIL (classes coarser than the factorisation)\n");
                            flint_printf("f = "); fmpz_poly_print(f); flint_printf("\n");
                            flint_printf("p = %wu, r = %wd, classes = %wd\n", p, r, nc);
                            fflush(stdout);
                            flint_abort();
                        }
            }

            flint_free(cls);
            flint_free(tb);
        }

        nmod_poly_factor_clear(fac);
        nmod_poly_clear(fp);
        nmod_poly_clear(t);
        nmod_poly_clear(rem);

next:
        fmpz_poly_clear(f);
        fmpz_poly_clear(g);
        fmpz_poly_clear(d);
        fmpz_poly_factor_clear(truth);
        fmpz_poly_factor_clear(fac2);
        fmpz_poly_factor_clear(lifted);
        fmpz_clear(P);
    }

    TEST_FUNCTION_END(state);
}
