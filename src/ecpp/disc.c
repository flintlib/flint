/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include <stdlib.h>
#include "ulong_extras.h"
#include "ecpp/impl.h"

/*
    Prime discriminants ordered by absolute value: -3, -4, 5, -7, 8, -8,
    -11, 13, ... Every negative fundamental discriminant is a product of
    distinct prime discriminants, with at most one of -4, 8, -8.
*/

FLINT_TLS_PREFIX slong _ecpp_pd_table[ECPP_PRIME_DISC_MAX];
FLINT_TLS_PREFIX int _ecpp_pd_init = 0;

static void
_ecpp_pd_table_init(void)
{
    slong i = 0, k;

    for (k = 3; i < ECPP_PRIME_DISC_MAX; k++)
    {
        if (k == 4)
            _ecpp_pd_table[i++] = -4;
        else if (k == 8)
        {
            _ecpp_pd_table[i++] = 8;
            if (i < ECPP_PRIME_DISC_MAX)
                _ecpp_pd_table[i++] = -8;
        }
        else if ((k & 1) && n_is_prime(k))
            _ecpp_pd_table[i++] = (k % 4 == 1) ? k : -k;
    }
    _ecpp_pd_init = 1;
}

slong
ecpp_prime_disc(slong i)
{
    if (!_ecpp_pd_init)
        _ecpp_pd_table_init();
    return _ecpp_pd_table[i];
}

/*
    Expected cost (in units of one exponentiation mod N) of finding a root
    of a polynomial of prime degree l over Z/NZ. radical = 1 or 2 if
    N = 1 or -1 mod l and the level is solved by radicals (with an l-th
    root in F_N or F_(N^2)), 0 if it is solved by random splitting, and -1
    for the average over N.
*/
double
ecpp_level_cost(ulong l, int radical)
{
    double split, r1, r2;

    if (l == 2)
        return 1.3;
    if (l == 3)     /* Cardano, or splitting if radical = -2 */
        return (radical == -2) ? 3.5 * pow(3.0, 1.6) : 4.5;

    /*
        Random splitting with fast polynomial arithmetic: measured to be
        about 3 l^1.6 (2048 bits) to 4 l^1.6 (1024 bits) exponentiations.
    */
    split = 3.5 * pow((double) l, 1.6);

    if (l > ECPP_RADICAL_MAX_DEG)
        return split;

    /*
        Solving by radicals: one l-th root in F_N^* (N = 1 mod l) or in the
        norm one torus of F_(N^2) (N = -1 mod l), plus O(l^2) operations
        in F_N (measured).
    */
    r1 = 3.0 + l * l / 120.0;
    r2 = 9.0 + l * l / 80.0;

    if (radical == 1)
        return r1;
    if (radical == 2)
        return r2;
    if (radical == 0)
        return split;

    return (r1 + r2) / (l - 1) + (1.0 - 2.0 / (l - 1)) * split;
}

/*
    Cost of the root finding when Cl^2 has order d = h / 2^(t-1), for
    the average N (rad = NULL) or for N with rad[l] = N mod l in
    {1, l - 1} information (rad[l] as for ecpp_level_cost, l < 64).
*/
double
ecpp_root_cost(int h, int t, const int * rad)
{
    ulong d = h >> (t - 1);
    double c = 0.0;
    n_factor_t fac;
    slong i;

    if (d <= 1)
        return 0.0;

    n_factor_init(&fac);
    n_factor(&fac, d, 1);
    for (i = 0; i < fac.num; i++)
        c += fac.exp[i] * ecpp_level_cost(fac.p[i],
                (rad == NULL || fac.p[i] >= 64) ? -1 : rad[fac.p[i]]);
    return c;
}

/* cost of the root finding for the average N */
double
ecpp_root_cost_estimate(int h, int t)
{
    return ecpp_root_cost(h, t, NULL);
}

/* Class numbers *************************************************************/

/*
    Number of reduced forms of discriminant -D for all 0 < D <= X, i.e.
    forms (a, b, c) with |b| <= a <= c, b >= 0 if |b| = a or a = c. For
    fundamental discriminants all forms are primitive, so this is h(D).
*/
static unsigned short *
_ecpp_class_number_sieve(slong X)
{
    unsigned short * h = flint_calloc(X + 1, sizeof(unsigned short));
    slong a, b, c, D;

    for (a = 1; 3 * a * a <= X; a++)
    {
        for (b = -a + 1; b <= a; b++)
        {
            /* c >= a, and c > a if b < 0 */
            c = (b < 0) ? a + 1 : a;
            D = 4 * a * c - b * b;
            for ( ; D <= X; D += 4 * a)
                h[D]++;
        }
    }

    return h;
}

int
ecpp_class_number(slong D)
{
    slong a, b, ac, h = 0, d = -D;

    if (D >= 0 || (d % 4 != 0 && d % 4 != 3))
        return 0;

    for (b = d & 1; 3 * b * b <= d; b += 2)
    {
        ac = (b * b + d) / 4;
        for (a = FLINT_MAX(b, 1); a * a <= ac; a++)
        {
            if (ac % a == 0 && n_gcd(n_gcd(a, b), ac / a) == 1)
                h += (b == 0 || a == b || a * a == ac) ? 1 : 2;
        }
    }

    return h;
}

/* Discriminant table ********************************************************/

FLINT_TLS_PREFIX ecpp_disc_struct * _ecpp_disc_tab = NULL;
FLINT_TLS_PREFIX slong _ecpp_disc_tab_len = 0;
FLINT_TLS_PREFIX slong _ecpp_disc_tab_Dmax = 0;

typedef struct
{
    ecpp_disc_struct * tab;
    slong len;
    slong alloc;
    slong Dmax;
    const unsigned short * h;
}
_disc_gen_t;

static void
_disc_gen(_disc_gen_t * G, slong start, slong prod, int have2, int t, uint16_t * idx)
{
    slong i, pd, p;

    if (prod < 0 && t > 0)
    {
        ecpp_disc_struct * d;

        if (G->len == G->alloc)
        {
            G->alloc = FLINT_MAX(256, 2 * G->alloc);
            G->tab = flint_realloc(G->tab, G->alloc * sizeof(ecpp_disc_struct));
        }

        d = G->tab + G->len;
        d->D = prod;
        d->nprimes = t;
        for (i = 0; i < t; i++)
            d->p[i] = idx[i];
        d->h = G->h[-prod];
        d->deg = d->h >> (t - 1);
        d->cost = ecpp_root_cost_estimate(d->h, t);
        G->len++;
    }

    if (t >= 12)
        return;

    for (i = start; i < ECPP_PRIME_DISC_MAX; i++)
    {
        pd = ecpp_prime_disc(i);
        p = FLINT_ABS(pd);

        if (p > G->Dmax / FLINT_ABS(prod))
            break;

        if (p == 4 || p == 8)
        {
            if (have2)
                continue;
            idx[t] = i;
            _disc_gen(G, i + 1, prod * pd, 1, t + 1, idx);
        }
        else
        {
            idx[t] = i;
            _disc_gen(G, i + 1, prod * pd, have2, t + 1, idx);
        }
    }
}

static int
_disc_cmp(const void * x, const void * y)
{
    const ecpp_disc_struct * a = x;
    const ecpp_disc_struct * b = y;

    if (a->cost < b->cost) return -1;
    if (a->cost > b->cost) return 1;
    if (a->D > b->D) return -1;     /* smaller |D| first */
    if (a->D < b->D) return 1;
    return 0;
}

static void
_ecpp_disc_table_cleanup(void)
{
    flint_free(_ecpp_disc_tab);
    _ecpp_disc_tab = NULL;
    _ecpp_disc_tab_len = 0;
    _ecpp_disc_tab_Dmax = 0;
}

/*
    Table of fundamental discriminants -Dmax <= D < 0 composed of the
    tabulated prime discriminants, sorted by expected root finding cost
    and then by |D|. Cached per thread.
*/
slong
ecpp_disc_table(const ecpp_disc_struct ** tab, slong Dmax)
{
    if (Dmax > _ecpp_disc_tab_Dmax)
    {
        _disc_gen_t G;
        uint16_t idx[16];
        unsigned short * h;

        G.tab = NULL;
        G.len = G.alloc = 0;
        G.Dmax = Dmax;
        h = _ecpp_class_number_sieve(Dmax);
        G.h = h;

        _disc_gen(&G, 0, 1, 0, 0, idx);
        qsort(G.tab, G.len, sizeof(ecpp_disc_struct), _disc_cmp);

        flint_free(h);
        if (_ecpp_disc_tab == NULL)
            flint_register_cleanup_function(_ecpp_disc_table_cleanup);
        flint_free(_ecpp_disc_tab);
        _ecpp_disc_tab = G.tab;
        _ecpp_disc_tab_len = G.len;
        _ecpp_disc_tab_Dmax = Dmax;
    }

    *tab = _ecpp_disc_tab;
    return _ecpp_disc_tab_len;
}
