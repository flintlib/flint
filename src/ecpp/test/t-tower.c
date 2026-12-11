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
#include "ulong_extras.h"
#include "fmpz.h"
#include "fmpz_poly.h"
#include "acb_modular.h"
#include "ecpp/impl.h"

/*
    For random D and primes N = (t^2 + |D| v^2)/4 (which split completely in
    the Hilbert class field), the root found through the tower gives a
    j-invariant that is a root of the Hilbert class polynomial mod N.
*/
TEST_FUNCTION_START(ecpp_tower, state)
{
    slong iter;

    for (iter = 0; iter < 30 * flint_test_multiplier(); iter++)
    {
        const ecpp_disc_struct * tab;
        const ecpp_tower_struct * T;
        slong len, D, k;
        fmpz_t N, t, v, u, j, y;
        fmpz sq[12];
        ecpp_sqrt_ctx_t ctx;
        fmpz_poly_t H;

        len = ecpp_disc_table(&tab, (iter % 5 == 0) ? 50000 : 5000);
        do {
            D = tab[n_randint(state, len)].D;
        } while (D == -3 || D == -4);

        fmpz_init(N); fmpz_init(t); fmpz_init(v); fmpz_init(u);
        fmpz_init(j); fmpz_init(y);
        for (k = 0; k < 12; k++)
            fmpz_init(sq + k);
        fmpz_poly_init(H);

        while (1)
        {
            fmpz_randbits_unsigned(t, state, 60 + n_randint(state, 100));
            fmpz_randbits_unsigned(v, state, 60);
            fmpz_mul(N, v, v);
            fmpz_mul_ui(N, N, -D);
            fmpz_addmul(N, t, t);
            if (fmpz_fdiv_ui(N, 4) != 0)
                continue;
            fmpz_fdiv_q_2exp(N, N, 2);
            if (fmpz_is_odd(N) && fmpz_is_probabprime(N))
                break;
        }

        T = ecpp_tower_cached(D, n_randint(state, 2));
        if (T == NULL)
            TEST_FUNCTION_FAIL("tower failed for D = %wd\n", D);

        ecpp_sqrt_ctx_init(ctx, N);
        for (k = 0; k < T->t; k++)
            if (ecpp_sqrt_si(sq + k, T->pd[k], ctx) != 1)
                TEST_FUNCTION_FAIL("sqrt failed\n");

        if (!ecpp_tower_root(u, T, sq, N, state) ||
            !ecpp_invariant_to_j(j, u, &T->inv, D, N))
            TEST_FUNCTION_FAIL("root failed for D = %wd, N = %{fmpz}\n", D, N);

        acb_modular_hilbert_class_poly(H, D);
        fmpz_poly_evaluate_fmpz(y, H, j);
        if (!fmpz_divisible(y, N))
            TEST_FUNCTION_FAIL("not a root of H_D: D = %wd, N = %{fmpz}, invariant (%d, %d, %d, %d)\n",
                D, N, T->inv.type, T->inv.i, T->inv.e, T->inv.k);

        ecpp_sqrt_ctx_clear(ctx);
        fmpz_clear(N); fmpz_clear(t); fmpz_clear(v); fmpz_clear(u);
        fmpz_clear(j); fmpz_clear(y);
        for (k = 0; k < 12; k++)
            fmpz_clear(sq + k);
        fmpz_poly_clear(H);
    }

    /*
        Towers with a level of prime degree l >= 5 and primes N = +-1 mod l:
        the root at that level must be found by radicals (Lagrange
        resolvents), and the result must again give a root of H_D.
    */
    for (iter = 0; iter < 6 * flint_test_multiplier(); iter++)
    {
        const ecpp_disc_struct * tab;
        const ecpp_tower_struct * T;
        slong len, D, k, l, nrad0, nfail0;
        int i, lev, old_verbose;
        fmpz_t N, t, v, u, j, y;
        fmpz sq[12];
        ecpp_sqrt_ctx_t ctx;
        fmpz_poly_t H;

        len = ecpp_disc_table(&tab, 5000);

        while (1)
        {
            D = tab[n_randint(state, len)].D;
            if (D == -3 || D == -4)
                continue;
            T = ecpp_tower_cached(D, 1);
            if (T == NULL)
                TEST_FUNCTION_FAIL("tower failed for D = %wd\n", D);
            lev = -1;
            for (i = 0; i < T->nlevels; i++)
                if (T->rad_offset[i] >= 0)
                    lev = i;
            if (lev >= 0)
                break;
        }

        l = T->deg[lev];

        fmpz_init(N); fmpz_init(t); fmpz_init(v); fmpz_init(u);
        fmpz_init(j); fmpz_init(y);
        for (k = 0; k < 12; k++)
            fmpz_init(sq + k);
        fmpz_poly_init(H);

        while (1)
        {
            ulong Nl;
            fmpz_randbits_unsigned(t, state, 60 + n_randint(state, 100));
            fmpz_randbits_unsigned(v, state, 60);
            fmpz_mul(N, v, v);
            fmpz_mul_ui(N, N, -D);
            fmpz_addmul(N, t, t);
            if (fmpz_fdiv_ui(N, 4) != 0)
                continue;
            fmpz_fdiv_q_2exp(N, N, 2);
            Nl = fmpz_fdiv_ui(N, l);
            if (Nl != 1 && Nl != (ulong) l - 1)
                continue;
            if (fmpz_is_odd(N) && fmpz_is_probabprime(N))
                break;
        }

        ecpp_sqrt_ctx_init(ctx, N);
        for (k = 0; k < T->t; k++)
            if (ecpp_sqrt_si(sq + k, T->pd[k], ctx) != 1)
                TEST_FUNCTION_FAIL("sqrt failed\n");

        /* the radical counters are only maintained in verbose mode */
        old_verbose = ecpp_verbose;
        ecpp_verbose = 1;
        nrad0 = ecpp_profile.nradical;
        nfail0 = ecpp_profile.nradical_fail;

        if (!ecpp_tower_root(u, T, sq, N, state) ||
            !ecpp_invariant_to_j(j, u, &T->inv, D, N))
            TEST_FUNCTION_FAIL("root failed for D = %wd, N = %{fmpz}\n", D, N);

        if (ecpp_profile.nradical + ecpp_profile.nradical_fail == nrad0 + nfail0)
            TEST_FUNCTION_FAIL("radicals not attempted: D = %wd, l = %wd, N = %{fmpz}\n", D, l, N);

        /* radicals may legitimately fail only in degenerate cases */
        if (ecpp_profile.nradical == nrad0 && (-D) % l != 0)
            TEST_FUNCTION_FAIL("radicals failed: D = %wd, l = %wd, N = %{fmpz}\n", D, l, N);

        ecpp_verbose = old_verbose;

        acb_modular_hilbert_class_poly(H, D);
        fmpz_poly_evaluate_fmpz(y, H, j);
        if (!fmpz_divisible(y, N))
            TEST_FUNCTION_FAIL("not a root of H_D (radicals): D = %wd, N = %{fmpz}\n", D, N);

        ecpp_sqrt_ctx_clear(ctx);
        fmpz_clear(N); fmpz_clear(t); fmpz_clear(v); fmpz_clear(u);
        fmpz_clear(j); fmpz_clear(y);
        for (k = 0; k < 12; k++)
            fmpz_clear(sq + k);
        fmpz_poly_clear(H);
    }

    TEST_FUNCTION_END(state);
}
