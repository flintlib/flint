/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpq.h"
#include "fmpq_vec.h"
#include "bernoulli.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"
#include "acb.h"

TEST_FUNCTION_START(bernoulli_cache_limit, state)
{
    slong iter, saved;
    fmpq * ref;

    saved = bernoulli_cache_max_num;

    /* reference values B_0, ..., B_2999, computed once without the cache */
    ref = _fmpq_vec_init(3000);
    bernoulli_fmpq_vec_no_cache(ref, 0, 3000);

    /* reading in decreasing order across the limit */
    for (iter = 0; iter < 30 * flint_test_multiplier(); iter++)
    {
        bernoulli_cached_rev_t B;
        slong n, nmax, k;
        const fmpq * c;

        bernoulli_cache_clear();

        /* limits of 0 (that is, 128) to a few thousand entries */
        bernoulli_cache_max_num = n_randint(state, 2) ? 0 : n_randint(state, 3000);
        nmax = n_randint(state, 3000);

        if (n_randint(state, 4) == 0)
            bernoulli_cache_compute(n_randint(state, 2000));

        bernoulli_cached_rev_init(B, nmax);

        n = nmax;
        while (n >= 0)
        {
            /* read a block of up to 4 indices n, n - 2, ..., twice */
            slong len = 1 + n_randint(state, 4);

            for (k = 0; k < 2 * len; k++)
            {
                slong m = n - 2 * (k % len);

                if (m < 0)
                    continue;

                c = bernoulli_cached_rev_get(B, m);

                if (!fmpq_equal(ref + m, c))
                {
                    flint_printf("FAIL: value\n");
                    flint_printf("nmax = %wd, n = %wd, m = %wd, limit = %wd\n", nmax, n, m, bernoulli_cache_max_num);
                    flint_abort();
                }
            }

            n -= 2 * len;
        }

        bernoulli_cached_rev_clear(B);
    }

    _fmpq_vec_clear(ref, 3000);

    /* gamma and zeta with a limited cache agree with the unlimited ones */
    for (iter = 0; iter < 3 * flint_test_multiplier(); iter++)
    {
        arb_t x, y1, y2;
        acb_t s, a, z1, z2;
        slong prec;

        prec = 2000 + n_randint(state, 4000);

        arb_init(x);
        arb_init(y1);
        arb_init(y2);
        acb_init(s);
        acb_init(a);
        acb_init(z1);
        acb_init(z2);

        arb_urandom(x, state, prec);
        arb_mul_ui(x, x, 10, prec);
        acb_set_arb(s, x);
        arb_urandom(acb_imagref(s), state, prec);
        arb_mul_ui(acb_imagref(s), acb_imagref(s), 100, prec);
        acb_set_ui(a, 1 + n_randint(state, 3));

        bernoulli_cache_max_num = saved;
        arb_hypgeom_gamma(y1, x, prec);
        acb_hurwitz_zeta(z1, s, a, prec);

        bernoulli_cache_clear();
        bernoulli_cache_max_num = 0;
        arb_hypgeom_gamma(y2, x, prec);

        if (!arb_overlaps(y1, y2) || arb_rel_accuracy_bits(y2) < arb_rel_accuracy_bits(y1) - 2)
        {
            flint_printf("FAIL: gamma\n");
            flint_printf("y1 = "); arb_printd(y1, 30); flint_printf("\n");
            flint_printf("y2 = "); arb_printd(y2, 30); flint_printf("\n");
            flint_abort();
        }

        bernoulli_cache_clear();
        acb_hurwitz_zeta(z2, s, a, prec);

        if (!acb_overlaps(z1, z2) || acb_rel_accuracy_bits(z2) < acb_rel_accuracy_bits(z1) - 2)
        {
            flint_printf("FAIL: zeta\n");
            flint_printf("z1 = "); acb_printd(z1, 30); flint_printf("\n");
            flint_printf("z2 = "); acb_printd(z2, 30); flint_printf("\n");
            flint_abort();
        }

        bernoulli_cache_clear();
        acb_hypgeom_gamma(z2, s, prec);
        bernoulli_cache_max_num = saved;
        acb_hypgeom_gamma(z1, s, prec);

        if (!acb_overlaps(z1, z2) || acb_rel_accuracy_bits(z2) < acb_rel_accuracy_bits(z1) - 2)
        {
            flint_printf("FAIL: complex gamma\n");
            flint_printf("z1 = "); acb_printd(z1, 30); flint_printf("\n");
            flint_printf("z2 = "); acb_printd(z2, 30); flint_printf("\n");
            flint_abort();
        }

        arb_clear(x);
        arb_clear(y1);
        arb_clear(y2);
        acb_clear(s);
        acb_clear(a);
        acb_clear(z1);
        acb_clear(z2);
    }

    bernoulli_cache_max_num = saved;

    TEST_FUNCTION_END(state);
}
