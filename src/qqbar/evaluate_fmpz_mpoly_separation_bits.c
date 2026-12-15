/*
    Copyright (C) 2026 Vincent Delecroix

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include "ulong_extras.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "fmpz_poly.h"
#include "fmpz_mpoly.h"
#include "arb.h"
#include "acb.h"
#include "arb_poly.h"
#include "arb_fmpz_poly.h"
#include "qqbar.h"

/* The working precision only changes the slack of the bound: every
   quantity is rounded in the direction that makes the bound larger. */
#define SEP_PREC 64

/* The root-squaring steps on a minimal polynomial of degree d stop after
   this number of them, or once the polynomial g they reach has
   coefficients of more than SEP_GRAEFFE_RELATIVE (d + 1) bits, or a size
   (d + 1 times the bits of its largest coefficient) above
   SEP_GRAEFFE_SIZE. Each step halves the excess of the bounds read from
   g, which is at most d / 2^k on log2 of the Mahler measure after k
   steps, and about doubles the bits of the coefficients. These bits are
   at most 2^k log2 M + d + 1, so beyond the relative limit the excess is
   below log2 M over the limit minus one: the steps stop when the bounds
   are sharp relative to their value, and the size bounds the cost of a
   step. */
#define SEP_GRAEFFE_STEPS 8
#define SEP_GRAEFFE_RELATIVE 64
#define SEP_GRAEFFE_SIZE 65536

/* The best partition of the variables into groups costs 3^u steps. */
#define SEP_GROUP_LIMIT 10

/* The largest number of assignments of the entries to roots over which the
   public function takes the maximum of |Q|. Each assignment costs one ball
   evaluation of Q, while the bits the maximum removes only shorten the
   last refinement of the entries and the final evaluation of Q in a zero
   test, whose cost grows slowly with the precision. */
#define QQBAR_SEPARATION_MAX_ASSIGNMENTS 2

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

/* Sets h to an upper bound of log2 M(p) / d and rho to an upper bound of
   the moduli of the roots of p, of degree d >= 1, without isolating the
   roots: isolation costs more as the degree grows and as roots get close,
   and neither bound depends on telling the roots apart.

   The root-squaring step sends p(x) = e(x^2) + x o(x^2) to e(y)^2 - y
   o(y)^2, of the same degree, whose roots are the squares of those of p.
   After k steps the polynomial g has Mahler measure M(p)^(2^k) and root
   radius the 2^k-th power of that of p, so with M(g) <= |g|_2 (Landau)
   and the bound of Fujiwara on the roots of g,

     log2 M(p) <= log2 |g|_2 / 2^k,   rho(p) <= Fujiwara(g)^(1 / 2^k).

   Since |g|_2 <= 2^d M(g) and Fujiwara(g) is at most twice the root
   radius of g, the first bound exceeds log2 M(p) by at most d / 2^k and
   the second exceeds the root radius by a factor at most 2^(1 / 2^k). */
static void
_height_and_root_radius(arb_t h, arb_t rho, const fmpz_poly_t p)
{
    slong d = fmpz_poly_degree(p);
    slong i, k;
    fmpz_poly_t g, e, o;
    arb_poly_t t;
    fmpz_t s;
    mag_t m;
    arf_t a;

    fmpz_poly_init(g);
    fmpz_poly_init(e);
    fmpz_poly_init(o);
    arb_poly_init(t);
    fmpz_init(s);
    mag_init(m);
    arf_init(a);

    fmpz_poly_set(g, p);
    for (k = 0; k < SEP_GRAEFFE_STEPS; k++)
    {
        slong bits = FLINT_ABS(fmpz_poly_max_bits(g));

        if (bits > SEP_GRAEFFE_RELATIVE * (d + 1)
                || bits > SEP_GRAEFFE_SIZE / (d + 1))
            break;

        fmpz_poly_zero(e);
        fmpz_poly_zero(o);
        for (i = 0; i <= d; i++)
            fmpz_poly_set_coeff_fmpz((i % 2) ? o : e, i / 2, g->coeffs + i);

        fmpz_poly_sqr(e, e);
        fmpz_poly_sqr(o, o);
        fmpz_poly_shift_left(o, o, 1);
        fmpz_poly_sub(g, e, o);
    }

    /* log2 |g|_2 / (2^k d), from the integer |g|_2^2 */
    for (i = 0; i <= d; i++)
        fmpz_addmul(s, g->coeffs + i, g->coeffs + i);
    arb_set_round_fmpz(h, s, SEP_PREC);
    arb_log_base_ui(h, h, 2, SEP_PREC);
    arb_mul_2exp_si(h, h, -k - 1);
    arb_div_si(h, h, d, SEP_PREC);
    _arb_set_upper(h);

    /* the balls of the coefficients enter the bound of Fujiwara by their
       upper ends, the leading one by its lower end; each mag_sqrt rounds
       up */
    arb_poly_set_fmpz_poly(t, g, SEP_PREC);
    arb_poly_root_bound_fujiwara(m, t);
    for (i = 0; i < k; i++)
        mag_sqrt(m, m);
    arf_set_mag(a, m);
    arb_set_arf(rho, a);

    fmpz_poly_clear(g);
    fmpz_poly_clear(e);
    fmpz_poly_clear(o);
    arb_poly_clear(t);
    fmpz_clear(s);
    mag_clear(m);
    arf_clear(a);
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

static int
_slong_cmp(const void * a, const void * b)
{
    slong x = *(const slong *) a, y = *(const slong *) b;
    return (x > y) - (x < y);
}

/* The least root index at least start of the entry p that no earlier entry
   of its group takes in the assignment a; d when there is none. The entries
   of a group come at or after its first entry pidx[p]. */
static slong
_next_free_root(const slong * a, const slong * pidx, slong p, slong start,
    slong d)
{
    slong r, q;

    for (r = start; r < d; r++)
    {
        for (q = pidx[p]; q < p; q++)
            if (pidx[q] == pidx[p] && a[q] == r)
                break;
        if (q == p)
            return r;
    }

    return d;
}

/* Sets res to an upper bound of max |Q(b)| over the assignments b of the u
   used entries to roots of their minimal polynomials, injective on the
   entries of one group (pidx). Q has the coefficients Qs and the exponents
   E (T rows of u entries, each fitting an slong); roots[pidx[i]] holds the
   deg[pidx[i]] root enclosures of the entry i. Each entry gets the powers of
   its roots at the distinct nonzero exponents of its column only, so that
   the memory does not grow with the degree of a sparse Q. */
static void
_max_over_assignments(arf_t res, const fmpz * Qs, const fmpz * E, slong T,
    slong u, const slong * pidx, acb_ptr const * roots, const slong * deg)
{
    slong i, k, t, p, q, len, lo, hi, d;
    slong * ex, * idx, * m, * a;
    acb_ptr * pows;
    acb_ptr coeffs;
    acb_t val, term;
    arb_t s;
    arf_t ub;

    m = flint_malloc(FLINT_MAX(u, 1) * sizeof(slong));
    a = flint_malloc(FLINT_MAX(u, 1) * sizeof(slong));
    pows = flint_malloc(FLINT_MAX(u, 1) * sizeof(acb_ptr));
    ex = flint_malloc(FLINT_MAX(T, 1) * sizeof(slong));
    idx = flint_malloc(FLINT_MAX(T * u, 1) * sizeof(slong));
    coeffs = _acb_vec_init(T);

    for (t = 0; t < T; t++)
        acb_set_round_fmpz(coeffs + t, Qs + t, SEP_PREC);

    for (i = 0; i < u; i++)
    {
        acb_srcptr r = roots[pidx[i]];
        d = deg[pidx[i]];

        len = 0;
        for (t = 0; t < T; t++)
            if (!fmpz_is_zero(E + t * u + i))
                ex[len++] = fmpz_get_si(E + t * u + i);
        qsort(ex, len, sizeof(slong), _slong_cmp);
        m[i] = 0;
        for (k = 0; k < len; k++)
            if (k == 0 || ex[k] != ex[k - 1])
                ex[m[i]++] = ex[k];

        /* idx: the position of the exponent of the term in ex, -1 for 0 */
        for (t = 0; t < T; t++)
        {
            if (fmpz_is_zero(E + t * u + i))
            {
                idx[t * u + i] = -1;
                continue;
            }
            k = fmpz_get_si(E + t * u + i);
            lo = 0;
            hi = m[i] - 1;
            while (lo < hi)
            {
                slong mid = lo + (hi - lo) / 2;
                if (ex[mid] < k)
                    lo = mid + 1;
                else
                    hi = mid;
            }
            idx[t * u + i] = lo;
        }

        pows[i] = _acb_vec_init(FLINT_MAX(d * m[i], 1));
        for (p = 0; p < d; p++)
            for (k = 0; k < m[i]; k++)
                acb_pow_ui(pows[i] + p * m[i] + k, r + p, ex[k], SEP_PREC);
    }

    acb_init(val);
    acb_init(term);
    arb_init(s);
    arf_init(ub);
    arf_zero(res);

    for (p = 0; p < u; p++)
        a[p] = _next_free_root(a, pidx, p, 0, deg[pidx[p]]);

    for (;;)
    {
        acb_zero(val);
        for (t = 0; t < T; t++)
        {
            acb_set(term, coeffs + t);
            for (i = 0; i < u; i++)
                if (idx[t * u + i] >= 0)
                    acb_mul(term, term, pows[i] + a[i] * m[i] + idx[t * u + i], SEP_PREC);
            acb_add(val, val, term, SEP_PREC);
        }

        /* the upper end of the ball, so that res bounds the exact value */
        acb_abs(s, val, SEP_PREC);
        arb_get_ubound_arf(ub, s, SEP_PREC);
        if (arf_cmp(ub, res) > 0)
            arf_set(res, ub);

        /* the next assignment: the last entry that can take a larger free
           root does, the entries after it take their least free roots */
        for (p = u - 1; p >= 0; p--)
        {
            a[p] = _next_free_root(a, pidx, p, a[p] + 1, deg[pidx[p]]);
            if (a[p] < deg[pidx[p]])
                break;
        }
        if (p < 0)
            break;
        for (q = p + 1; q < u; q++)
            a[q] = _next_free_root(a, pidx, q, 0, deg[pidx[q]]);
    }

    for (i = 0; i < u; i++)
        _acb_vec_clear(pows[i], FLINT_MAX(deg[pidx[i]] * m[i], 1));
    _acb_vec_clear(coeffs, T);
    acb_clear(val);
    acb_clear(term);
    arb_clear(s);
    arf_clear(ub);
    flint_free(m);
    flint_free(a);
    flint_free(pows);
    flint_free(ex);
    flint_free(idx);
}

slong
_qqbar_evaluate_fmpz_mpoly_separation_bits(const fmpz_mpoly_t f,
    qqbar_srcptr x, slong D, slong max_assignments, const fmpz_mpoly_ctx_t ctx)
{
    slong n = ctx->minfo->nvars;
    slong i, j, k, t, T, u, result;
    slong * U, * pidx, * members, * deg;
    int * used;
    int nonreal, overflow;
    ulong count;
    fmpz_mpoly_t g;
    fmpz * e, * E, * N, * Qc, * Qs;
    fmpz ** ep;
    fmpz_t c, L, NG;
    acb_ptr * roots;
    arb_ptr rho, logrho, h, lch, place;
    arb_t Dp, Dp1, R, Lv, groups, s, v, one, lcs;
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

    /* The number of assignments of the used entries to roots of their
       minimal polynomials, injective on the entries of one polynomial:
       d (d - 1) ... (d - k + 1) for each polynomial of degree d with k
       entries, which are pairwise distinct after the merging, so k <= d. */
    count = 1;
    overflow = 0;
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
                overflow = n_mul_checked(&count, count, (ulong) d) || count > (ulong) WORD_MAX;
                d--;
            }
        }
    }

    if (D == 0)
    {
        /* k distinct roots of an irreducible polynomial of degree d generate
           a field of degree at most d (d - 1) ... (d - k + 1), and the
           compositum of fields has degree at most the product of their
           degrees: the number of assignments bounds the degree. */
        if (overflow)
        {
            flint_free(used);
            flint_free(U);
            flint_free(pidx);
            flint_free(members);
            fmpz_mpoly_clear(g, ctx);
            return WORD_MAX;
        }

        D = count;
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
    arb_init(lcs);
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
    Qs = _fmpz_vec_init(T);
    for (t = 0; t < T; t++)
    {
        fmpz_divexact(Qs + t, g->coeffs + t, c);
        fmpz_abs(Qc + t, Qs + t);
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
    roots = flint_calloc(FLINT_MAX(u, 1), sizeof(acb_ptr));
    deg = flint_malloc(FLINT_MAX(u, 1) * sizeof(slong));

    for (i = 0; i < u; i++)
    {
        acb_t z;

        if (pidx[i] == i)
        {
            const fmpz_poly_struct * p = QQBAR_POLY(x + U[i]);
            slong d = qqbar_degree(x + U[i]);

            deg[i] = d;

            /* rho bounds the moduli of all the roots of f_j, as the
               embeddings send a_j to any of them, and h bounds h(a_j) =
               log2 M(f_j) / d_j */
            _height_and_root_radius(h + i, rho + i, p);
            _log2_max_one_upper(logrho + i, rho + i);

            arb_set_fmpz(lch + i, p->coeffs + d);
            arb_log_base_ui(lch + i, lch + i, 2, SEP_PREC);
            arb_div_si(lch + i, lch + i, d, SEP_PREC);
            _arb_set_upper(lch + i);
        }
        else
        {
            deg[i] = deg[pidx[i]];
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
    for (i = 0; i < u; i++)
    {
        arb_mul_fmpz(s, lch + i, N + i, SEP_PREC);
        arb_add(lcs, lcs, s, SEP_PREC);
    }
    arb_addmul(R, Dp, lcs, SEP_PREC);
    _arb_set_upper(R);

    /* (R) with B the maximum of |Q| over the assignments of the entries to
       roots of their minimal polynomials, injective on the entries of one
       polynomial. An embedding sends each entry to a root of its minimal
       polynomial and distinct entries to distinct roots; the entries left
       by the merging are distinct, so every embedding is an assignment and
       B bounds |Q| at each of them. A degree N_j beyond an slong already
       puts R and the Liouville bound out of the range of the result, so
       the maximum is skipped then. */
    if (max_assignments > 0 && !overflow && count <= (ulong) max_assignments)
    {
        int small = 1;

        for (i = 0; i < u; i++)
            if (!fmpz_fits_si(N + i))
                small = 0;

        if (small)
        {
            arf_t B;
            arb_t Rmax;

            arf_init(B);
            arb_init(Rmax);

            /* the assignments need the roots themselves */
            for (i = 0; i < u; i++)
            {
                if (pidx[i] == i)
                {
                    roots[i] = _acb_vec_init(deg[i]);
                    arb_fmpz_poly_complex_roots(roots[i],
                        QQBAR_POLY(x + U[i]), 0, SEP_PREC);
                }
            }

            _max_over_assignments(B, Qs, E, T, u, pidx, roots, deg);
            arb_set_arf(Rmax, B);
            _log2_max_one_upper(Rmax, Rmax);
            arb_mul(Rmax, Rmax, Dp1, SEP_PREC);
            arb_addmul(Rmax, Dp, lcs, SEP_PREC);
            _arb_set_upper(Rmax);
            if (arb_lt(Rmax, R))
                arb_set(R, Rmax);

            arf_clear(B);
            arb_clear(Rmax);
        }
    }

    /* Liouville: (D' - 1) log2 L(Q) + the least cost of a partition of the
       used variables into groups */
    if (u <= SEP_GROUP_LIMIT)
    {
        ulong full = (UWORD(1) << u) - 1, mask, low, rest, sub, prev;
        fmpz * S = _fmpz_vec_init(full + 1);
        fmpz * NGs = _fmpz_vec_init(full + 1);
        double * cost = flint_malloc((full + 1) * sizeof(double));
        double * best = flint_malloc((full + 1) * sizeof(double));
        double * hU = flint_malloc(FLINT_MAX(u, 1) * sizeof(double));
        double * cU = flint_malloc(FLINT_MAX(u, 1) * sizeof(double));
        double * rU = flint_malloc(FLINT_MAX(u, 1) * sizeof(double));
        double * pL = flint_malloc(FLINT_MAX(u, 1) * sizeof(double));
        double * hs = flint_malloc((full + 1) * sizeof(double));
        double * os = flint_malloc((full + 1) * sizeof(double));
        double * rm = flint_malloc((full + 1) * sizeof(double));
        double * pm = flint_malloc((full + 1) * sizeof(double));
        unsigned char * len = flint_malloc(full + 1);
        double DU, f, ngU, ngL, hsum;
        arf_t tt;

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

        /* The cost of every group, as in _group_cost, in doubles: each
           subset adds its lowest variable to the subset without it. In
           round-to-nearest, +, - and * of doubles are within half an ulp of
           the exact result, so the next double up bounds it above. The terms
           of the entries enter by their upper ends, the term of the given
           place by its lower end, and all are nonnegative except possibly
           that lower end and the difference f. fmpz_get_d is within one
           ulp, so N_G lies between the doubles on each side of it, and the
           product takes the side that bounds it above for the sign of f. */
        arf_init(tt);
        for (k = 0; k < u; k++)
        {
            arb_get_ubound_arf(tt, h + k, SEP_PREC);
            hU[k] = arf_get_d(tt, ARF_RND_CEIL);
            arb_get_ubound_arf(tt, lch + k, SEP_PREC);
            cU[k] = arf_get_d(tt, ARF_RND_CEIL);
            arb_get_ubound_arf(tt, logrho + k, SEP_PREC);
            rU[k] = arf_get_d(tt, ARF_RND_CEIL);
            arb_get_lbound_arf(tt, place + k, SEP_PREC);
            pL[k] = arf_get_d(tt, ARF_RND_FLOOR);
        }
        arb_get_ubound_arf(tt, Dp, SEP_PREC);
        DU = arf_get_d(tt, ARF_RND_CEIL);
        arf_clear(tt);

        hs[0] = os[0] = rm[0] = pm[0] = 0.0;
        len[0] = 0;
        for (mask = 1; mask <= full; mask++)
        {
            low = mask & (~mask + 1);
            for (k = 0; (UWORD(1) << k) != low; k++) ;
            prev = mask ^ low;
            hs[mask] = nextafter(hs[prev] + hU[k], HUGE_VAL);
            os[mask] = nextafter(os[prev] + cU[k], HUGE_VAL);
            rm[mask] = FLINT_MAX(rm[prev], rU[k]);
            pm[mask] = FLINT_MAX(pm[prev], pL[k]);
            len[mask] = len[prev] + 1;

            hsum = hs[mask];
            if (len[mask] >= 2)
                hsum = FLINT_MIN(hsum, nextafter(os[mask] + rm[mask], HUGE_VAL));
            f = nextafter(DU * hsum, HUGE_VAL);
            f = nextafter(f - pm[mask], HUGE_VAL);

            /* Every used variable has a positive exponent in some term, so
               N_G >= 1 and f N_G is inf * 0 only when f itself is not
               finite. A cost that is not finite (an infinite term, or N_G
               beyond the range of fmpz_get_d) gets HUGE_VAL, which bounds
               it; a best partition that is not finite then leaves the
               Liouville form out. */
            if (fmpz_bits(NGs + mask) < DBL_MAX_EXP)
            {
                ngU = fmpz_get_d(NGs + mask);
                ngL = FLINT_MAX(nextafter(ngU, -HUGE_VAL), 0.0);
                ngU = nextafter(ngU, HUGE_VAL);
                cost[mask] = nextafter(f * (f >= 0 ? ngU : ngL), HUGE_VAL);
            }
            else
            {
                cost[mask] = HUGE_VAL;
            }
            if (!isfinite(cost[mask]))
                cost[mask] = HUGE_VAL;
        }

        /* best[mask]: the least cost of a partition of mask; the group of
           its lowest variable runs over the subsets that contain it */
        best[0] = 0.0;
        for (mask = 1; mask <= full; mask++)
        {
            int first = 1;
            low = mask & (~mask + 1);
            rest = mask ^ low;
            sub = rest;
            for (;;)
            {
                ulong b = sub | low;
                double w = nextafter(cost[b] + best[mask ^ b], HUGE_VAL);
                if (first || w < best[mask])
                    best[mask] = w;
                first = 0;
                if (sub == 0)
                    break;
                sub = (sub - 1) & rest;
            }
        }

        if (isfinite(best[full]))
            arb_set_d(groups, best[full]);
        else
            arb_pos_inf(groups);

        _fmpz_vec_clear(S, full + 1);
        _fmpz_vec_clear(NGs, full + 1);
        flint_free(cost);
        flint_free(best);
        flint_free(hU);
        flint_free(cU);
        flint_free(rU);
        flint_free(pL);
        flint_free(hs);
        flint_free(os);
        flint_free(rm);
        flint_free(pm);
        flint_free(len);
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

    /* b = min(R, Rmax, Lv) - log2 c (R holds the least of the two forms of
       (R)), the content entering by a lower bound */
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
    for (i = 0; i < u; i++)
        if (roots[i] != NULL)
            _acb_vec_clear(roots[i], deg[i]);
    flint_free(roots);
    flint_free(deg);
    _fmpz_vec_clear(E, FLINT_MAX(T * u, 1));
    _fmpz_vec_clear(N, FLINT_MAX(u, 1));
    _fmpz_vec_clear(e, FLINT_MAX(n, 1));
    _fmpz_vec_clear(Qc, T);
    _fmpz_vec_clear(Qs, T);
    flint_free(ep);
    arb_clear(Dp);
    arb_clear(Dp1);
    arb_clear(R);
    arb_clear(Lv);
    arb_clear(groups);
    arb_clear(s);
    arb_clear(v);
    arb_clear(one);
    arb_clear(lcs);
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

slong
qqbar_evaluate_fmpz_mpoly_separation_bits(const fmpz_mpoly_t f,
    qqbar_srcptr x, slong D, const fmpz_mpoly_ctx_t ctx)
{
    return _qqbar_evaluate_fmpz_mpoly_separation_bits(f, x, D,
        QQBAR_SEPARATION_MAX_ASSIGNMENTS, ctx);
}
