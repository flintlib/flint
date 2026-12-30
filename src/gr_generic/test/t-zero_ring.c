/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz.h"
#include "gr.h"
#include "gr_poly.h"
#include "gr_mpoly.h"
#include "gr_series.h"

/* Division-like operations on 0 in the zero ring, and in rings that do not
   know whether they are the zero ring: these must not claim GR_DOMAIN (or
   T_FALSE) unless the ring is known not to be the zero ring. */

static truth_t
zr_unknown_predicate(gr_ctx_t ctx)
{
    return T_UNKNOWN;
}

/* turn R into a copy which does not know whether it is the zero ring
   (or an integral domain or field) */
static void
zr_make_vague(gr_ctx_t R, gr_funcptr * tab)
{
    memcpy(tab, R->methods, sizeof(gr_static_method_table));
    tab[GR_METHOD_CTX_IS_ZERO_RING] = (gr_funcptr) zr_unknown_predicate;
    tab[GR_METHOD_CTX_IS_INTEGRAL_DOMAIN] = (gr_funcptr) zr_unknown_predicate;
    tab[GR_METHOD_CTX_IS_FIELD] = (gr_funcptr) zr_unknown_predicate;
    R->methods = tab;
}

/* zero_ring: T_TRUE (zero ring), T_FALSE (nonzero ring) or T_UNKNOWN
   (the base ring does not know) */
static int
zr_check(gr_ctx_t S, truth_t zero_ring, const char * descr)
{
    gr_ptr x, y, z;
    int s[5], i;
    truth_t inv;
    int fail = 0;
    const char * names[5] = { "inv", "div", "divexact", "rsqrt", "pow_si" };

    GR_TMP_INIT3(x, y, z, S);

    s[0] = gr_inv(z, x, S);
    s[1] = gr_div(z, x, y, S);
    s[2] = gr_divexact(z, x, y, S);
    s[3] = gr_rsqrt(z, x, S);
    s[4] = gr_pow_si(z, x, -1, S);
    inv = gr_is_invertible(x, S);

    for (i = 0; i < 5; i++)
    {
        if (zero_ring == T_TRUE && s[i] != GR_SUCCESS)
            fail = 1;
        if (zero_ring == T_UNKNOWN && s[i] == GR_DOMAIN)
            fail = 1;
        if (zero_ring == T_FALSE && s[i] == GR_SUCCESS && i != 2)
            fail = 1;
        if (fail)
        {
            flint_printf("FAIL: %s in %s, status %d\n", names[i], descr, s[i]);
            gr_ctx_println(S);
            break;
        }
    }

    if (!fail && ((zero_ring == T_TRUE && inv != T_TRUE)
                || (zero_ring == T_UNKNOWN && inv == T_FALSE)
                || (zero_ring == T_FALSE && inv == T_TRUE)))
    {
        flint_printf("FAIL: is_invertible(0) in %s\n", descr);
        gr_ctx_println(S);
        truth_println(inv);
        fail = 1;
    }

    GR_TMP_CLEAR3(x, y, z, S);

    return fail;
}

static int
zr_check_wrappers(gr_ctx_t R, truth_t zero_ring, truth_t base_zero_ring)
{
    gr_ctx_t S;
    int fail = 0;

    fail |= zr_check(R, base_zero_ring, "base ring");

    gr_ctx_init_gr_poly(S, R);
    fail |= zr_check(S, zero_ring, "gr_poly");
    gr_ctx_clear(S);

    gr_ctx_init_gr_mpoly(S, R, 2, ORD_LEX);
    fail |= zr_check(S, zero_ring, "gr_mpoly");
    gr_ctx_clear(S);

    gr_ctx_init_gr_series(S, R, 5);
    fail |= zr_check(S, zero_ring, "gr_series");
    gr_ctx_clear(S);

    gr_ctx_init_series_mod_gr_poly(S, R, 5);
    fail |= zr_check(S, zero_ring, "series_mod");
    gr_ctx_clear(S);

    return fail;
}

TEST_FUNCTION_START(gr_generic_zero_ring, state)
{
    gr_ctx_t R;
    gr_static_method_table tab;
    fmpz_t n;
    int fail = 0;
    ulong m;

    fmpz_init(n);

    for (m = 1; m <= 6; m += 5)
    {
        truth_t zero_ring = (m == 1) ? T_TRUE : T_FALSE;

        gr_ctx_init_nmod(R, m);
        fail |= zr_check_wrappers(R, zero_ring, zero_ring);
        gr_ctx_clear(R);

        fmpz_set_ui(n, m);
        gr_ctx_init_fmpz_mod(R, n);
        fail |= zr_check_wrappers(R, zero_ring, zero_ring);
        gr_ctx_clear(R);

        /* the zero ring, not known to be the zero ring by its context:
           the base ring decides by comparing elements, but the wrappers
           only query the context predicate */
        if (m == 1)
        {
            gr_ctx_init_nmod(R, m);
            zr_make_vague(R, tab);
            fail |= zr_check_wrappers(R, T_UNKNOWN, T_TRUE);
            gr_ctx_clear(R);
        }
    }

    fmpz_clear(n);

    if (fail)
        flint_abort();

    TEST_FUNCTION_END(state);
}
