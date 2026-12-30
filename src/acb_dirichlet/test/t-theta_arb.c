/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "acb_dirichlet.h"

TEST_FUNCTION_START(acb_dirichlet_theta_arb, state)
{
    slong iter;

    /* mag_tail_kexpk2_arb against a long partial sum */
    for (iter = 0; iter < 200 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t a, s, u;
        mag_t e;
        ulong n, k, K;

        arb_init(a);
        arb_init(s);
        arb_init(u);
        mag_init(e);

        n = n_randint(state, 10);
        arb_set_ui(a, 1 + n_randint(state, 1000));
        arb_mul_2exp_si(a, a, -(slong) n_randint(state, 12));

        mag_tail_kexpk2_arb(e, a, n);

        /* the terms are tiny beyond K */
        K = n + 200 + 2000 / (1 + arf_get_si(arb_midref(a), ARF_RND_DOWN));
        arb_zero(s);
        for (k = K; k > n; k--)
        {
            arb_mul_ui(u, a, k * k, 128);
            arb_neg(u, u);
            arb_exp(u, u, 128);
            arb_mul_ui(u, u, k, 128);
            arb_add(s, s, u, 128);
        }

        arb_get_lbound_arf(arb_midref(u), s, 128);

        if (arf_cmpabs_mag(arb_midref(u), e) > 0)
        {
            flint_printf("FAIL: tail bound\n\n");
            flint_printf("n = %wu, a = ", n); arb_printd(a, 15); flint_printf("\n\n");
            flint_printf("e = "); mag_printd(e, 15); flint_printf("\n\n");
            flint_printf("s = "); arb_printd(s, 15); flint_printf("\n\n");
            flint_abort();
        }

        arb_clear(a);
        arb_clear(s);
        arb_clear(u);
        mag_clear(e);
    }

    /* consistency between precisions, also for large t (few terms) */
    for (iter = 0; iter < 500 * 0.1 * flint_test_multiplier(); iter++)
    {
        dirichlet_group_t G;
        dirichlet_char_t chi;
        arb_t t;
        acb_t r1, r2;
        ulong q;
        slong prec;

        q = 1 + n_randint(state, 100);
        dirichlet_group_init(G, q);
        dirichlet_char_init(chi, G);
        dirichlet_char_index(chi, G, n_randint(state, G->phi_q));

        arb_init(t);
        acb_init(r1);
        acb_init(r2);

        prec = 2 + n_randint(state, 100);
        arb_set_ui(t, 1 + n_randint(state, 100));
        arb_div_ui(t, t, 1 + n_randint(state, 20), 256);

        acb_dirichlet_theta_arb(r1, G, chi, t, prec);
        acb_dirichlet_theta_arb(r2, G, chi, t, prec + 200);

        if (!acb_overlaps(r1, r2))
        {
            flint_printf("FAIL: overlap\n\n");
            flint_printf("q = %wu, chi = %wu, prec = %wd\n\n", q, dirichlet_char_exp(G, chi), prec);
            flint_printf("t = "); arb_printd(t, 15); flint_printf("\n\n");
            flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n\n");
            flint_printf("r2 = "); acb_printd(r2, 30); flint_printf("\n\n");
            flint_abort();
        }

        arb_clear(t);
        acb_clear(r1);
        acb_clear(r2);
        dirichlet_char_clear(chi);
        dirichlet_group_clear(G);
    }

    TEST_FUNCTION_END(state);
}
