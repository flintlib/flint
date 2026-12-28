/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "nmod_poly.h"
#include "nmod_poly_factor.h"

/* number of irreducible factors of each degree (cnt has length n + 1) */
static void
_u8s_degree_counts(slong * cnt, const nmod_poly_factor_t D, const slong * degs, slong n)
{
    slong i;
    for (i = 0; i <= n; i++)
        cnt[i] = 0;
    for (i = 0; i < D->num; i++)
        cnt[degs[i]] += (D->p[i].length - 1) / degs[i];
}

static void
_u8s_check_product(const nmod_poly_factor_t D, const nmod_poly_t f, const char * what)
{
    nmod_poly_t prod;
    slong i;

    nmod_poly_init_mod(prod, f->mod);
    nmod_poly_one(prod);
    for (i = 0; i < D->num; i++)
        nmod_poly_mul(prod, prod, D->p + i);
    if (!nmod_poly_equal(prod, f))
    {
        flint_printf("FAIL (%s: product)\n", what);
        flint_printf("p = %wu, f = ", f->mod.n); nmod_poly_print(f);
        flint_printf("\n");
        fflush(stdout);
        flint_abort();
    }
    nmod_poly_clear(prod);
}

static void
_u8s_fail(const char * what, const nmod_poly_t f)
{
    flint_printf("FAIL (%s)\n", what);
    flint_printf("p = %wu, f = ", f->mod.n); nmod_poly_print(f);
    flint_printf("\n");
    fflush(stdout);
    flint_abort();
}

TEST_FUNCTION_START(nmod_poly_factor_u8_small, state)
{
    slong iter;

    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        static const ulong primes[11] = {2, 3, 5, 7, 11, 13, 17, 31, 61, 101, 127};
        ulong p = primes[n_randint(state, 11)];
        nmod_poly_t f, g, h;
        nmod_poly_factor_t D, R, E;
        slong * degs, * rdegs, * cnt, * rcnt;
        slong i, j, n, r, kmax;

        nmod_poly_init(f, p);
        nmod_poly_init(g, p);
        nmod_poly_init(h, p);
        nmod_poly_factor_init(D);
        nmod_poly_factor_init(R);

        /* squarefree test, also on non-squarefree inputs */
        nmod_poly_randtest(f, state, 1 + n_randint(state, 150));
        if (n_randint(state, 2))
        {
            nmod_poly_randtest(g, state, 1 + n_randint(state, 20));
            nmod_poly_mul(f, f, g);
            nmod_poly_mul(f, f, g);
        }
        if (!nmod_poly_is_zero(f) &&
            _nmod_poly_is_squarefree_u8_small(f) != nmod_poly_is_squarefree(f))
            _u8s_fail("squarefree", f);

        /* a monic squarefree product of irreducibles of a few degrees,
           occasionally of large degree (the band of the byte Berlekamp
           for p > 13) */
        nmod_poly_one(f);
        {
            slong d1 = 1 + n_randint(state, 8), d2 = 1 + n_randint(state, 40);
            slong target = (n_randint(state, 25) == 0) ? 450 + n_randint(state, 100)
                                                       : 2 + n_randint(state, 160);
            r = 0;
            while (nmod_poly_degree(f) < target && r < 400)
            {
                slong d = n_randint(state, 3) ? d1 : d2;
                if (n_randint(state, 8) == 0)
                    d = 1 + n_randint(state, target / 2 + 1);
                nmod_poly_randtest_monic_irreducible(g, state, d + 1);
                nmod_poly_mul(h, f, g);
                if (nmod_poly_is_squarefree(h))
                    nmod_poly_swap(f, h);
                r++;
            }
        }
        if (f->length < 2)
            nmod_poly_set_coeff_ui(f, 1, 1);

        n = nmod_poly_degree(f);
        degs = flint_malloc((n + 1) * sizeof(slong));
        rdegs = flint_malloc((n + 1) * sizeof(slong));
        cnt = flint_malloc((n + 1) * sizeof(slong));
        rcnt = flint_malloc((n + 1) * sizeof(slong));

        nmod_poly_factor_distinct_deg(R, f, &rdegs);
        _u8s_degree_counts(rcnt, R, rdegs, n);

        /* complete byte DDF */
        _nmod_poly_factor_distinct_deg_u8_small(D, &degs, f);
        _u8s_check_product(D, f, "distinct_deg_u8_small");
        _u8s_degree_counts(cnt, D, degs, n);
        for (i = 0; i <= n; i++)
            if (cnt[i] != rcnt[i])
                _u8s_fail("distinct_deg_u8_small: degrees", f);

        /* equal-degree splitting of each piece */
        for (j = 0; j < D->num; j++)
        {
            nmod_poly_factor_init(E);
            _nmod_poly_factor_equal_deg_u8_small(E, D->p + j, degs[j], state);
            _u8s_check_product(E, D->p + j, "equal_deg_u8_small");
            for (i = 0; i < E->num; i++)
                if (E->exp[i] != 1 || nmod_poly_degree(E->p + i) != degs[j] ||
                    !nmod_poly_is_irreducible(E->p + i))
                    _u8s_fail("equal_deg_u8_small: factor", D->p + j);
            nmod_poly_factor_clear(E);
        }

        /* partial byte DDF: the factors of degree <= kmax */
        kmax = n_randint(state, 20);
        nmod_poly_factor_clear(D);
        nmod_poly_factor_init(D);
        _nmod_poly_factor_distinct_deg_u8_partial(D, &degs, f, kmax);
        _u8s_degree_counts(cnt, D, degs, n);
        for (i = 0; i <= n; i++)
            if (cnt[i] != (i <= kmax ? rcnt[i] : 0))
                _u8s_fail("distinct_deg_u8_partial", f);

        /* the Berlekamp DDF: degrees, and irreducible factors where it
           splits them */
        nmod_poly_factor_clear(D);
        nmod_poly_factor_init(D);
        r = _nmod_poly_factor_berlekamp_u8_ddf(D, &degs, f, state);
        _u8s_check_product(D, f, "berlekamp_u8_ddf");
        _u8s_degree_counts(cnt, D, degs, n);
        for (i = 0, j = 0; i <= n; i++)
        {
            if (cnt[i] != rcnt[i])
                _u8s_fail("berlekamp_u8_ddf: degrees", f);
            j += cnt[i];
        }
        if (r != j)
            _u8s_fail("berlekamp_u8_ddf: count", f);

        flint_free(degs);
        flint_free(rdegs);
        flint_free(cnt);
        flint_free(rcnt);
        nmod_poly_clear(f);
        nmod_poly_clear(g);
        nmod_poly_clear(h);
        nmod_poly_factor_clear(D);
        nmod_poly_factor_clear(R);
    }

    TEST_FUNCTION_END(state);
}
