/*
    Copyright (C) 2023 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_poly.h"
#include "fmpq_poly.h"
#include "ulong_extras.h"
#include "long_extras.h"
#include "mpoly.h"
#include "fmpz_mpoly.h"
#include "fmpz_mpoly_q.h"
#include "gr.h"
#include "mpn_mod.h"
#include "gr_series.h"

/* For random composite rings, some base rings that don't require
   memory allocation. */
static gr_ctx_struct _gr_some_base_rings[11];

static gr_ctx_struct *
_gr_random_base_ring(flint_rand_t state)
{
    gr_ctx_init_fmpz(_gr_some_base_rings + 0);
    gr_ctx_init_nmod(_gr_some_base_rings + 1, 1);
    gr_ctx_init_nmod(_gr_some_base_rings + 2, 2);
    gr_ctx_init_nmod(_gr_some_base_rings + 3, 11);
    gr_ctx_init_nmod(_gr_some_base_rings + 4, 12);
    gr_ctx_init_nmod(_gr_some_base_rings + 5, 257);
    gr_ctx_init_fmpq(_gr_some_base_rings + 6);
    gr_ctx_init_real_arb(_gr_some_base_rings + 7, 64);
    gr_ctx_init_real_arb(_gr_some_base_rings + 8, 256);
    gr_ctx_init_complex_acb(_gr_some_base_rings + 9, 64);
    gr_ctx_init_complex_acb(_gr_some_base_rings + 10, 256);

    return _gr_some_base_rings + n_randint(state, sizeof(_gr_some_base_rings) / sizeof(gr_ctx_struct));
}

/* Precision for a random power series ring. Precision 0 (every element
   is O(x^0)) makes most tests trivial, so generate it only rarely. */
static slong
_gr_random_series_prec(flint_rand_t state)
{
    if (n_randint(state, 20) == 0)
        return 0;
    else
        return 1 + n_randint(state, 5);
}

static void
gr_ctx_init_random_ring_composite(gr_ctx_t ctx, flint_rand_t state)
{
    gr_ctx_struct * base_ring = _gr_random_base_ring(state);

    switch (n_randint(state, 10))
    {
        case 0:
            gr_ctx_init_gr_poly(ctx, base_ring);
            break;
        case 1:
            {
                /* Split state-mutating calls so consumption order is architecture-independent. */
                slong nvars = n_randint(state, 3);
                ordering_t ord = mpoly_ordering_randtest(state);
                gr_ctx_init_gr_mpoly(ctx, base_ring, nvars, ord);
            }
            break;
        case 2:
            gr_series_ctx_init(ctx, base_ring, _gr_random_series_prec(state));
            break;
        case 3:
            gr_series_mod_ctx_init(ctx, base_ring, _gr_random_series_prec(state));
            break;
        case 4:
            gr_ctx_init_vector_space_gr_vec(ctx, base_ring, n_randint(state, 4));
            break;
        case 5:
            {
                int flags = 0;
                flags |= n_randint(state, 2) ? GR_DEBUG_WRAP : 0;
                /* flags |= GR_DEBUG_VERBOSE; */
                double unable_probability = n_randint(state, 2) ? 0 : 0.1;
                gr_ctx_init_debug(ctx, base_ring, flags, unable_probability);
            }
            break;
        /* generate with slightly higher probability, because this is currently
           the only way we generate noncommutative test rings */
        default:
            gr_ctx_init_matrix_ring(ctx, base_ring, n_randint(state, 4));
            break;
    }
}

static void
gr_ctx_init_random_ring_integers_mod(gr_ctx_t ctx, flint_rand_t state)
{
    fmpz_t t;

    switch (n_randint(state, 5))
    {
        case 0:
            gr_ctx_init_nmod8(ctx, n_randtest(state) % 255 + 1);
            break;
        case 1:
            gr_ctx_init_nmod32(ctx, n_randtest(state) % UWORD(4294967295) + 1);
            break;
        case 2:
            gr_ctx_init_nmod(ctx, n_randtest_not_zero(state));
            break;
        case 3:
            fmpz_init(t);
            fmpz_randtest_not_zero(t, state, 100);
            fmpz_abs(t, t);
            gr_ctx_init_fmpz_mod(ctx, t);
            fmpz_clear(t);
            break;
        case 4:
            while (1)
            {
                gr_ctx_init_mpn_mod_randtest(ctx, state);
                if (MPN_MOD_CTX_NLIMBS(ctx) <= 5)
                    break;
                gr_ctx_clear(ctx);
            }
            break;

    }
}

void
gr_ctx_init_random_finite_field(gr_ctx_t ctx, flint_rand_t state)
{
    fmpz_t t;
    fmpz_init(t);

    switch (n_randint(state, 9))
    {
        case 0: gr_ctx_init_nmod8(ctx, 2); break;
        case 1: gr_ctx_init_nmod8(ctx, 3); break;
        case 2: gr_ctx_init_nmod8(ctx, 5); break;

        case 3:
            {
                ulong p = n_randtest_prime(state, 0);
                gr_ctx_init_nmod(ctx, p);
                GR_MUST_SUCCEED(gr_ctx_set_is_field(ctx, T_TRUE));
            }
            break;

        case 4:
            {
                flint_bitcnt_t bits = 2 + n_randint(state, 70);
                fmpz_randprime(t, state, bits, 0);
                gr_ctx_init_fmpz_mod(ctx, t);
                GR_MUST_SUCCEED(gr_ctx_set_is_field(ctx, T_TRUE));
            }
            break;

        case 5:
            /* gr_ctx_init_mpn_mod_randtest is cheap and
               generates primes with high probability */
            while (1)
            {
                gr_ctx_init_mpn_mod_randtest(ctx, state);
                if (gr_ctx_is_field(ctx) == T_TRUE)
                    break;
                else
                    gr_ctx_clear(ctx);
            } 
            break;

        case 6:
            {
                /* Split state-mutating calls so consumption order is architecture-independent. */
                ulong p = n_randtest_prime(state, 0);
                slong d = 1 + n_randint(state, 4);
                gr_ctx_init_fq_nmod(ctx, p, d, NULL);
            }
            break;

        case 7:
            {
                ulong p = n_randprime(state, 4, 0);
                slong d = 1 + n_randint(state, 3);
                gr_ctx_init_fq_zech(ctx, p, d, NULL);
            }
            break;

        default:
            {
                flint_bitcnt_t bits = 2 + n_randint(state, 70);
                slong d;
                fmpz_randprime(t, state, bits, 0);
                d = 1 + n_randint(state, 4);
                gr_ctx_init_fq(ctx, t, d, NULL);
            }
            break;
    }

    fmpz_clear(t);
}

static void
gr_ctx_init_random_ring_number_field(gr_ctx_t ctx, flint_rand_t state)
{
    fmpz_poly_t g;
    fmpq_poly_t f;

    fmpz_poly_init(g);
    fmpq_poly_init(f);

    do
    {
        slong len;
        flint_bitcnt_t bits;

        /* The two n_randint calls below have side effects on `state`; we
           split them into separate statements so the order of consumption
           is the same on every architecture (C does not specify the order
           in which function arguments are evaluated). */
        len = 2 + n_randint(state, 5);
        bits = 1 + n_randint(state, 10);
        fmpz_poly_randtest_irreducible(g, state, len, bits);
    } while (g->length < 2);

    fmpq_poly_set_fmpz_poly(f, g);
    fmpq_poly_scalar_div_ui(f, f, 1 + n_randtest(state) % 256);

    gr_ctx_init_nf(ctx, f);

    fmpz_poly_clear(g);
    fmpq_poly_clear(f);
}

static void
gr_ctx_init_random_ring_real_complex_ball(gr_ctx_t ctx, flint_rand_t state)
{
    if (n_randint(state, 2))
        gr_ctx_init_real_arb(ctx, 2 + n_randint(state, 200));
    else
        gr_ctx_init_complex_acb(ctx, 2 + n_randint(state, 200));
}

static void
gr_ctx_init_random_ring_real_complex_exact(gr_ctx_t ctx, flint_rand_t state)
{
    switch (n_randint(state, 4))
    {
        case 0:
            gr_ctx_init_real_ca(ctx);
            break;
        case 1:
            gr_ctx_init_complex_ca(ctx);
            break;
        case 2:
            gr_ctx_init_real_algebraic_ca(ctx);
            break;
        case 3:
            gr_ctx_init_complex_algebraic_ca(ctx);
            break;
/*
    slow -- we'll want to enable these selectively
        case 4:
            gr_ctx_init_real_qqbar(ctx);
            break;
        case 5:
            gr_ctx_init_complex_qqbar(ctx);
            break;
*/
    }
}

static void
gr_ctx_init_random_ring_builtin_poly(gr_ctx_t ctx, flint_rand_t state)
{

    switch (n_randint(state, 5))
    {
        case 0:
            gr_ctx_init_fmpz_poly(ctx);
            break;
        case 1:
            gr_ctx_init_fmpq_poly(ctx);
            break;
        case 2:
            {
                /* Split state-mutating calls so consumption order is architecture-independent. */
                slong nvars = n_randint(state, 3);
                ordering_t ord = mpoly_ordering_randtest(state);
                gr_ctx_init_fmpz_mpoly(ctx, nvars, ord);
            }
            break;
        case 3:
            {
                slong nvars = n_randint(state, 2);
                ordering_t ord = mpoly_ordering_randtest(state);
                gr_ctx_init_fmpz_mpoly_q(ctx, nvars, ord);
            }
            break;
        case 4:
            {
                slong nvars = n_randint(state, 2);
                ordering_t ord = mpoly_ordering_randtest(state);
                gr_ctx_init_fmpz_mpoly_q_factored(ctx, nvars, ord);
            }
            break;
    }
}

static void
_gr_ctx_init_random(gr_ctx_t ctx, flint_rand_t state, int flags)
{
    slong which;

    /* The Calcium fields are exact but can be very slow (with coefficient
       explosion in many algorithms), so they are opt-in. */
    do
    {
        which = n_randint(state, 12);
    }
    while (which == 9 && !(flags & GR_RANDOM_CA));

    switch (which)
    {
        case 0:
        case 1:
        case 2:
            gr_ctx_init_fmpz(ctx);
            break;
        case 3:
            gr_ctx_init_fmpq(ctx);
            break;
        case 4:
            gr_ctx_init_fmpzi(ctx);
            break;
        case 5:
            gr_ctx_init_random_ring_integers_mod(ctx, state);
            break;
        case 6:
            gr_ctx_init_random_finite_field(ctx, state);
            break;
        case 7:
            gr_ctx_init_random_ring_number_field(ctx, state);
            break;
        case 8:
            gr_ctx_init_random_ring_real_complex_ball(ctx, state);
            break;
        case 9:
            gr_ctx_init_random_ring_real_complex_exact(ctx, state);
            break;
        case 10:
            gr_ctx_init_random_ring_composite(ctx, state);
            break;
        case 11:
            gr_ctx_init_random_ring_builtin_poly(ctx, state);
            break;
    }

/*
    flint_printf("  ");
    gr_ctx_println(ctx);
*/
}

void gr_ctx_init_random_flags(gr_ctx_t ctx, flint_rand_t state, int flags)
{
    while (1)
    {
        _gr_ctx_init_random(ctx, state, flags);

        if ((!(flags & GR_RANDOM_COMMUTATIVE_RING) || gr_ctx_is_commutative_ring(ctx) == T_TRUE) &&
            (!(flags & GR_RANDOM_FIELD) || gr_ctx_is_field(ctx) == T_TRUE))
            break;

        gr_ctx_clear(ctx);
    }
}

void gr_ctx_init_random(gr_ctx_t ctx, flint_rand_t state)
{
    gr_ctx_init_random_flags(ctx, state, 0);
}

void gr_ctx_init_random_commutative_ring(gr_ctx_t ctx, flint_rand_t state)
{
    gr_ctx_init_random_flags(ctx, state, GR_RANDOM_COMMUTATIVE_RING);
}

void gr_ctx_init_random_field(gr_ctx_t ctx, flint_rand_t state)
{
    gr_ctx_init_random_flags(ctx, state, GR_RANDOM_FIELD);
}

void
gr_ctx_init_random_poly(gr_ctx_t ctx, flint_rand_t state)
{
    switch (n_randint(state, 8))
    {
        case 0:
            gr_ctx_init_fmpz_poly(ctx);
            break;
        case 1:
            gr_ctx_init_fmpq_poly(ctx);
            break;
        default:
            gr_ctx_init_gr_poly(ctx, _gr_random_base_ring(state));
            break;
    }
}

void
gr_ctx_init_random_mpoly(gr_ctx_t ctx, flint_rand_t state)
{
    ordering_t ordering = mpoly_ordering_randtest(state);

    switch (n_randint(state, 2))
    {
        case 0:
            {
                /* Split state-mutating calls so consumption order is architecture-independent. */
                gr_ctx_struct * base = _gr_random_base_ring(state);
                slong nvars = n_randint(state, 3);
                gr_ctx_init_gr_mpoly(ctx, base, nvars, ordering);
            }
            break;
        case 1:
            {
                slong nvars = n_randint(state, 3);
                ordering_t ord = mpoly_ordering_randtest(state);
                gr_ctx_init_fmpz_mpoly(ctx, nvars, ord);
            }
            break;
    }
}

void
gr_ctx_init_random_series(gr_ctx_t ctx, flint_rand_t state)
{
    gr_ctx_struct * base_ring = _gr_random_base_ring(state);

    switch (n_randint(state, 2))
    {
        case 0:
            gr_series_ctx_init(ctx, base_ring, _gr_random_series_prec(state));
            break;
        case 1:
            gr_series_mod_ctx_init(ctx, base_ring, _gr_random_series_prec(state));
            break;
    }
}
