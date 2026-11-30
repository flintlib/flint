/*
    Copyright (C) 2026 Vincent Delecroix

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "ulong_extras.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "fmpz_poly.h"
#include "fmpz_mpoly.h"
#include "arb.h"
#include "acb.h"
#include "arb_fmpz_poly.h"
#include "qqbar.h"

/* The working precision only changes the slack of the bound: every
   quantity is rounded in the direction that makes the bound larger. */
#define SEP_PREC 64

/* The best partition of the variables into groups costs 3^u steps. */
#define SEP_GROUP_LIMIT 10

static void
_arb_set_upper(arb_t x)
{
    arf_t t;
    arf_init(t);
    arb_get_ubound_arf(t, x, SEP_PREC);
    arb_set_arf(x, t);
    arf_clear(t);
}

static void
_arb_set_lower(arb_t x)
{
    arf_t t;
    arf_init(t);
    arb_get_lbound_arf(t, x, SEP_PREC);
    arb_set_arf(x, t);
    arf_clear(t);
}

/* Upper bound of log2 max(1, x), x an upper bound of a modulus. */
static void
_log2_max_one_upper(arb_t res, const arb_t x)
{
    arb_t one;
    arb_init(one);
    arb_one(one);
    arb_max(res, x, one, SEP_PREC);
    arb_log_base_ui(res, res, 2, SEP_PREC);
    _arb_set_upper(res);
    arb_clear(one);
}

/* The cost N_G (D' h_G - log2 max(1, max_{j in G} |a_j|)) of the group G
   of the entries listed in members, in the Liouville inequality. The
   height of the projective point (1 : a_j : ...) is at most the sum of the
   heights of its coordinates, and at most the ultrametric part
   sum (log2 c_j) / d_j plus the largest archimedean part log2 max(1,
   rho_j); the term of the given place is subtracted, so it enters by a
   lower bound. */
static void
_group_cost(arb_t res, const slong * members, slong len, const fmpz_t NG,
    const arb_t Dp, arb_srcptr h, arb_srcptr lch, arb_srcptr logrho,
    arb_srcptr place)
{
    arb_t hsum, other, rmax, pmax;
    slong i;

    arb_init(hsum);
    arb_init(other);
    arb_init(rmax);
    arb_init(pmax);

    for (i = 0; i < len; i++)
    {
        arb_add(hsum, hsum, h + members[i], SEP_PREC);
        arb_add(other, other, lch + members[i], SEP_PREC);
        arb_max(rmax, rmax, logrho + members[i], SEP_PREC);
        arb_max(pmax, pmax, place + members[i], SEP_PREC);
    }

    if (len >= 2)
    {
        arb_add(other, other, rmax, SEP_PREC);
        arb_min(hsum, hsum, other, SEP_PREC);
    }

    arb_mul(res, Dp, hsum, SEP_PREC);
    arb_sub(res, res, pmax, SEP_PREC);
    arb_mul_fmpz(res, res, NG, SEP_PREC);

    arb_clear(hsum);
    arb_clear(other);
    arb_clear(rmax);
    arb_clear(pmax);
}

slong
qqbar_evaluate_fmpz_mpoly_separation_bits(const fmpz_mpoly_t f,
    qqbar_srcptr x, slong D, const fmpz_mpoly_ctx_t ctx)
{
    slong n = ctx->minfo->nvars;
    slong i, j, k, t, T, u, result;
    slong * U, * pidx, * members;
    int * used;
    int nonreal;
    fmpz_mpoly_t g;
    fmpz * e, * E, * N, * Qc;
    fmpz ** ep;
    fmpz_t c, L, NG;
    arb_ptr rho, logrho, h, lch, place;
    arb_t Dp, Dp1, R, Lv, groups, s, v, one;
    arf_t bound;

    if (D < 0)
        flint_throw(FLINT_ERROR, "(%s): negative degree bound D = %wd\n",
            __func__, D);

    fmpz_mpoly_init(g, ctx);
    _qqbar_evaluate_fmpz_mpoly_merge(g, f, x, ctx);

    if (g->length == 0)
    {
        fmpz_mpoly_clear(g, ctx);
        return -WORD_MAX;
    }

    used = flint_malloc(FLINT_MAX(n, 1) * sizeof(int));
    U = flint_malloc(FLINT_MAX(n, 1) * sizeof(slong));
    pidx = flint_malloc(FLINT_MAX(n, 1) * sizeof(slong));
    members = flint_malloc(FLINT_MAX(n, 1) * sizeof(slong));

    fmpz_mpoly_used_vars(used, g, ctx);
    u = 0;
    for (j = 0; j < n; j++)
        if (used[j])
            U[u++] = j;

    /* pidx[i]: the first entry of U with the minimal polynomial of the
       entry i, whose roots then serve every entry sharing it */
    for (i = 0; i < u; i++)
    {
        pidx[i] = i;
        for (k = 0; k < i; k++)
        {
            if (pidx[k] == k && fmpz_poly_equal(QQBAR_POLY(x + U[i]),
                                                QQBAR_POLY(x + U[k])))
            {
                pidx[i] = k;
                break;
            }
        }
    }

    if (D == 0)
    {
        /* The entries left by the merging are pairwise distinct; k distinct
           roots of an irreducible polynomial of degree d generate a field
           of degree at most d (d - 1) ... (d - k + 1), and the compositum
           of fields has degree at most the product of their degrees. */
        ulong Dr = 1;
        int overflow = 0;

        for (i = 0; i < u && !overflow; i++)
        {
            slong d;

            if (pidx[i] != i)
                continue;

            d = qqbar_degree(x + U[i]);
            for (k = i; k < u && !overflow; k++)
            {
                if (pidx[k] == i)
                {
                    overflow = n_mul_checked(&Dr, Dr, (ulong) d) || Dr > (ulong) WORD_MAX;
                    d--;
                }
            }
        }

        if (overflow)
        {
            flint_free(used);
            flint_free(U);
            flint_free(pidx);
            flint_free(members);
            fmpz_mpoly_clear(g, ctx);
            return WORD_MAX;
        }

        D = Dr;
    }

    /* A non-real entry makes the archimedean place of the evaluation
       complex, of local degree 2: the Liouville inequality and the norm
       argument hold with D/2 in place of D. */
    nonreal = 0;
    for (i = 0; i < u; i++)
    {
        if (qqbar_sgn_im(x + U[i]) != 0)
        {
            nonreal = 1;
            break;
        }
    }

    arb_init(Dp);
    arb_init(Dp1);
    arb_init(R);
    arb_init(Lv);
    arb_init(groups);
    arb_init(s);
    arb_init(v);
    arb_init(one);
    arf_init(bound);
    fmpz_init(c);
    fmpz_init(L);
    fmpz_init(NG);

    arb_one(one);
    arb_set_si(Dp, D);
    if (nonreal)
        arb_mul_2exp_si(Dp, Dp, -1);
    arb_sub_ui(Dp1, Dp, 1, SEP_PREC);

    /* f = c Q with Q primitive: |E| = c |Q(a)|, so the bound of Q, less
       log2 c, bounds E. */
    T = g->length;
    _fmpz_vec_content(c, g->coeffs, T);
    Qc = _fmpz_vec_init(T);
    for (t = 0; t < T; t++)
    {
        fmpz_divexact(Qc + t, g->coeffs + t, c);
        fmpz_abs(Qc + t, Qc + t);
        fmpz_add(L, L, Qc + t);
    }

    /* the exponents of the used variables, term by term */
    e = _fmpz_vec_init(FLINT_MAX(n, 1));
    ep = flint_malloc(FLINT_MAX(n, 1) * sizeof(fmpz *));
    for (j = 0; j < n; j++)
        ep[j] = e + j;
    E = _fmpz_vec_init(FLINT_MAX(T * u, 1));
    N = _fmpz_vec_init(FLINT_MAX(u, 1));
    for (t = 0; t < T; t++)
    {
        fmpz_mpoly_get_term_exp_fmpz(ep, g, t, ctx);
        for (i = 0; i < u; i++)
        {
            fmpz_set(E + t * u + i, e + U[i]);
            if (fmpz_cmp(E + t * u + i, N + i) > 0)
                fmpz_set(N + i, E + t * u + i);
        }
    }

    rho = _arb_vec_init(FLINT_MAX(u, 1));
    logrho = _arb_vec_init(FLINT_MAX(u, 1));
    h = _arb_vec_init(FLINT_MAX(u, 1));
    lch = _arb_vec_init(FLINT_MAX(u, 1));
    place = _arb_vec_init(FLINT_MAX(u, 1));

    for (i = 0; i < u; i++)
    {
        acb_t z;

        if (pidx[i] == i)
        {
            const fmpz_poly_struct * p = QQBAR_POLY(x + U[i]);
            slong d = qqbar_degree(x + U[i]);
            acb_ptr roots = _acb_vec_init(d);

            /* rho bounds the moduli of all the roots of f_j, as the
               embeddings send a_j to any of them */
            arb_fmpz_poly_complex_roots(roots, p, 0, SEP_PREC);
            for (k = 0; k < d; k++)
            {
                acb_abs(s, roots + k, SEP_PREC);
                arb_max(rho + i, rho + i, s, SEP_PREC);
            }
            _arb_set_upper(rho + i);
            _log2_max_one_upper(logrho + i, rho + i);

            /* h(a_j) = log2 M(f_j) / d_j */
            _arb_fmpz_poly_mahler_measure_roots(h + i, p->coeffs + d, roots, d, SEP_PREC);
            arb_log_base_ui(h + i, h + i, 2, SEP_PREC);
            arb_div_si(h + i, h + i, d, SEP_PREC);
            _arb_set_upper(h + i);

            arb_set_fmpz(lch + i, p->coeffs + d);
            arb_log_base_ui(lch + i, lch + i, 2, SEP_PREC);
            arb_div_si(lch + i, lch + i, d, SEP_PREC);
            _arb_set_upper(lch + i);

            _acb_vec_clear(roots, d);
        }
        else
        {
            arb_set(rho + i, rho + pidx[i]);
            arb_set(logrho + i, logrho + pidx[i]);
            arb_set(h + i, h + pidx[i]);
            arb_set(lch + i, lch + pidx[i]);
        }

        /* the term of the given place is subtracted: a lower bound */
        acb_init(z);
        qqbar_get_acb(z, x + U[i], SEP_PREC);
        acb_abs(s, z, SEP_PREC);
        _arb_set_lower(s);
        arb_max(s, s, one, SEP_PREC);
        arb_log_base_ui(place + i, s, 2, SEP_PREC);
        _arb_set_lower(place + i);
        acb_clear(z);
    }

    /* (R) with B = Pbar(rho), which bounds |Q| at every embedding:
       (D' - 1) log2 max(1, B) + D' sum_j (N_j / d_j) log2 c_j */
    arb_zero(R);
    for (t = 0; t < T; t++)
    {
        arb_set_fmpz(v, Qc + t);
        for (i = 0; i < u; i++)
        {
            if (!fmpz_is_zero(E + t * u + i))
            {
                arb_pow_fmpz(s, rho + i, E + t * u + i, SEP_PREC);
                arb_mul(v, v, s, SEP_PREC);
            }
        }
        arb_add(R, R, v, SEP_PREC);
    }
    _arb_set_upper(R);
    _log2_max_one_upper(R, R);
    arb_mul(R, R, Dp1, SEP_PREC);
    arb_zero(v);
    for (i = 0; i < u; i++)
    {
        arb_mul_fmpz(s, lch + i, N + i, SEP_PREC);
        arb_add(v, v, s, SEP_PREC);
    }
    arb_addmul(R, Dp, v, SEP_PREC);
    _arb_set_upper(R);

    /* Liouville: (D' - 1) log2 L(Q) + the least cost of a partition of the
       used variables into groups */
    if (u <= SEP_GROUP_LIMIT)
    {
        ulong full = (UWORD(1) << u) - 1, mask, low, rest, sub;
        fmpz * S = _fmpz_vec_init(full + 1);
        fmpz * NGs = _fmpz_vec_init(full + 1);
        arb_ptr cost = _arb_vec_init(full + 1);
        arb_ptr best = _arb_vec_init(full + 1);

        /* N_G for every subset G: the largest over the terms of the sum of
           their exponents in G */
        for (t = 0; t < T; t++)
        {
            for (mask = 1; mask <= full; mask++)
            {
                low = mask & (~mask + 1);
                for (k = 0; (UWORD(1) << k) != low; k++) ;
                fmpz_add(S + mask, S + (mask ^ low), E + t * u + k);
                if (fmpz_cmp(S + mask, NGs + mask) > 0)
                    fmpz_set(NGs + mask, S + mask);
            }
        }

        for (mask = 1; mask <= full; mask++)
        {
            slong len = 0;
            for (k = 0; k < u; k++)
                if ((mask >> k) & 1)
                    members[len++] = k;
            _group_cost(cost + mask, members, len, NGs + mask, Dp, h, lch, logrho, place);
            _arb_set_upper(cost + mask);
        }

        /* best[mask]: the least cost of a partition of mask; the group of
           its lowest variable runs over the subsets that contain it */
        for (mask = 1; mask <= full; mask++)
        {
            int first = 1;
            low = mask & (~mask + 1);
            rest = mask ^ low;
            sub = rest;
            for (;;)
            {
                ulong b = sub | low;
                arb_add(v, cost + b, best + (mask ^ b), SEP_PREC);
                _arb_set_upper(v);
                if (first || arb_lt(v, best + mask))
                    arb_set(best + mask, v);
                first = 0;
                if (sub == 0)
                    break;
                sub = (sub - 1) & rest;
            }
        }

        arb_set(groups, best + full);

        _fmpz_vec_clear(S, full + 1);
        _fmpz_vec_clear(NGs, full + 1);
        _arb_vec_clear(cost, full + 1);
        _arb_vec_clear(best, full + 1);
    }
    else
    {
        /* the better of one variable per group and one single group */
        arb_zero(groups);
        for (i = 0; i < u; i++)
        {
            members[0] = i;
            _group_cost(v, members, 1, N + i, Dp, h, lch, logrho, place);
            _arb_set_upper(v);
            arb_add(groups, groups, v, SEP_PREC);
        }
        _arb_set_upper(groups);

        fmpz_zero(NG);
        for (t = 0; t < T; t++)
        {
            fmpz_t tot;
            fmpz_init(tot);
            for (i = 0; i < u; i++)
                fmpz_add(tot, tot, E + t * u + i);
            if (fmpz_cmp(tot, NG) > 0)
                fmpz_swap(tot, NG);
            fmpz_clear(tot);
        }
        for (i = 0; i < u; i++)
            members[i] = i;
        _group_cost(v, members, u, NG, Dp, h, lch, logrho, place);
        _arb_set_upper(v);
        if (arb_lt(v, groups))
            arb_set(groups, v);
    }

    arb_set_fmpz(Lv, L);
    arb_log_base_ui(Lv, Lv, 2, SEP_PREC);
    arb_mul(Lv, Lv, Dp1, SEP_PREC);
    arb_add(Lv, Lv, groups, SEP_PREC);
    _arb_set_upper(Lv);

    /* b = min(R, Lv) - log2 c, the content entering by a lower bound */
    if (arb_lt(Lv, R))
        arb_set(R, Lv);
    arb_set_fmpz(s, c);
    arb_log_base_ui(s, s, 2, SEP_PREC);
    _arb_set_lower(s);
    arb_sub(R, R, s, SEP_PREC);
    arb_get_ubound_arf(bound, R, SEP_PREC);

    if (!arf_is_finite(bound) || arf_cmpabs_2exp_si(bound, FLINT_BITS - 2) >= 0)
    {
        /* any larger value is a separation bound too, so a value below
           the range is raised into it */
        result = (arf_sgn(bound) < 0 && arf_is_finite(bound)) ? -WORD_MAX + 1 : WORD_MAX;
    }
    else
    {
        fmpz_t z;
        fmpz_init(z);
        arf_get_fmpz(z, bound, ARF_RND_CEIL);
        result = fmpz_get_si(z);
        fmpz_clear(z);
    }

    _arb_vec_clear(rho, FLINT_MAX(u, 1));
    _arb_vec_clear(logrho, FLINT_MAX(u, 1));
    _arb_vec_clear(h, FLINT_MAX(u, 1));
    _arb_vec_clear(lch, FLINT_MAX(u, 1));
    _arb_vec_clear(place, FLINT_MAX(u, 1));
    _fmpz_vec_clear(E, FLINT_MAX(T * u, 1));
    _fmpz_vec_clear(N, FLINT_MAX(u, 1));
    _fmpz_vec_clear(e, FLINT_MAX(n, 1));
    _fmpz_vec_clear(Qc, T);
    flint_free(ep);
    arb_clear(Dp);
    arb_clear(Dp1);
    arb_clear(R);
    arb_clear(Lv);
    arb_clear(groups);
    arb_clear(s);
    arb_clear(v);
    arb_clear(one);
    arf_clear(bound);
    fmpz_clear(c);
    fmpz_clear(L);
    fmpz_clear(NG);
    flint_free(used);
    flint_free(U);
    flint_free(pidx);
    flint_free(members);
    fmpz_mpoly_clear(g, ctx);

    return result;
}
