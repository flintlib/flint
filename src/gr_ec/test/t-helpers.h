/*
    Copyright (C) 2026 Maël Hostettler
    Developed using Claude Opus 5 and Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#ifndef GR_EC_TEST_HELPERS_H
#define GR_EC_TEST_HELPERS_H

#include "ulong_extras.h"
#include "fmpz.h"
#include "gr.h"
#include "gr_ec.h"
#include "gr_ec/impl.h"

/* FLINT_TEST, also printing the curve on failure */
#define GR_EC_TEST(cond, E)                                         \
    do {                                                            \
        if (!(cond))                                                \
        {                                                           \
            flint_printf("FAIL: %s\n%s:%d\n", #cond, __FILE__, __LINE__); \
            GR_IGNORE(gr_ctx_println(E));                           \
            fflush(stdout);                                         \
            flint_abort();                                          \
        }                                                           \
    } while (0)

/* A base ring over which elliptic curves make sense, mostly finite so that
   random points can be found. Rings that are not fields and rings of
   characteristic 2 and 3 are included so that every code path is used. */
static inline void
gr_ec_test_ring(gr_ctx_t ctx, flint_rand_t state)
{
    fmpz_t p;

    switch (n_randint(state, 10))
    {
        case 0:
            gr_ctx_init_fmpq(ctx);
            break;

        case 1:
            gr_ctx_init_fmpz(ctx);
            break;

        case 2:
        case 3:
        case 4:
            while (gr_ctx_init_nmod(ctx,
                        n_randprime(state, 4 + n_randint(state, 20), 1))
                    != GR_SUCCESS)
                ;
            break;

        case 5:
        case 6:
            fmpz_init(p);
            /* n_randprime has to fit a word: 4 to 43 bits on a 64-bit
               machine, 4 to 31 on a 32-bit one */
            fmpz_set_ui(p, n_randprime(state,
                        4 + n_randint(state, FLINT_MIN(40, FLINT_BITS - 4)), 1));
            gr_ctx_init_fmpz_mod(ctx, p);
            fmpz_clear(p);

            /* square roots, hence random points, need a known prime;
               leave it unknown half the time */
            if (n_randint(state, 2))
                GR_MUST_SUCCEED(gr_ctx_set_is_field(ctx, T_TRUE));
            break;

        case 7:
            gr_ctx_init_fq_nmod(ctx, n_randprime(state, 3 + n_randint(state, 4), 1),
                    1 + n_randint(state, 3), "a");
            break;

        default:
            /* characteristic 2 and 3 */
            gr_ctx_init_fq_nmod(ctx, 2 + n_randint(state, 2),
                    1 + n_randint(state, 4), "a");
            break;
    }
}

/* An inexact ring, where zero tests are undecidable and essentially every
   operation is allowed to come back GR_UNABLE. */
static inline void
gr_ec_test_ring_inexact(gr_ctx_t ctx, flint_rand_t state)
{
    if (n_randint(state, 2))
        gr_ctx_init_real_arb(ctx, 64);
    else
        gr_ctx_init_complex_acb(ctx, 64);
}

/* A random curve. Both models are generated: short Weierstrass most of
   the time, and an explicit long Weierstrass equation often enough that
   the general formulas get exercised. Returns the gr status flag. */
static inline int
gr_ec_test_curve(gr_ec_ctx_t E, gr_ctx_t R, flint_rand_t state)
{
    slong which = n_randint(state, 4);
    gr_ptr a;
    int status = GR_UNABLE;
    slong iter;

    if (which == 0)
        return gr_ec_ctx_init_randtest(E, state, R);

    a = gr_heap_init_vec(5, R);

    for (iter = 0; iter < 10; iter++)
    {
        slong i;
        slong lo = (which == 1) ? 0 : 3;

        status = GR_SUCCESS;

        for (i = 0; i < 3; i++)
            status |= (i >= lo) ? gr_randtest(GR_ENTRY(a, i, R->sizeof_elem), state, R)
                                : gr_zero(GR_ENTRY(a, i, R->sizeof_elem), R);

        for (i = 3; i < 5; i++)
            status |= gr_randtest(GR_ENTRY(a, i, R->sizeof_elem), state, R);

        if (status == GR_SUCCESS)
            status = gr_ec_ctx_init(E, R,
                        GR_ENTRY(a, 0, R->sizeof_elem),
                        GR_ENTRY(a, 1, R->sizeof_elem),
                        GR_ENTRY(a, 2, R->sizeof_elem),
                        GR_ENTRY(a, 3, R->sizeof_elem),
                        GR_ENTRY(a, 4, R->sizeof_elem));

        if (status == GR_SUCCESS)
            break;
    }

    gr_heap_clear_vec(a, 5, R);

    return status;
}

/* Scalars have to stay tiny over infinite rings: without a normalization
   step the coordinates of 2^k P grow like 4^k, so even a 6-bit scalar is
   already expensive over ZZ or QQ. */
static inline slong
gr_ec_test_scalar_bits(gr_ctx_t R)
{
    return (gr_ctx_is_finite(R) == T_TRUE) ? 60 : 2;
}

#endif
