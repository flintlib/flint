/*
    Copyright (C) 2026 Fredrik Johansson
    Copyright (C) 2026 Xuda Ye
    Copyright (C) 2026 Zhihan Zhang

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "ulong_extras.h"
#include "nmod.h"
#include "nmod_poly.h"
#include "nmod_poly_factor.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "fmpq.h"
#include "fmpz_poly.h"
#include "fmpz_poly_factor.h"

/*
    Lifting and recombination with a precision ladder.

    The local factors are first lifted to one word of p-adic precision.
    Single local factors and pairs of low-degree local factors are tried as
    true factors: a candidate is recovered from the monic lifted product by
    rational reconstruction (so a non-monic factor with small coefficients
    is found at low precision even when lc(f) is huge), filtered modulo a
    word prime and accepted only after exact division. The precision is then
    doubled, testing single factors at each level, until it reaches the
    precision at which van Hoeij's algorithm starts for the remaining
    cofactor. Whatever remains is handed to the existing van Hoeij or
    Zassenhaus code, which certifies the result.

    A divisor G found from a single local factor g_i is accepted only if
    G mod p is a scalar multiple of g_i mod p; it is then irreducible since
    g_i is irreducible mod p and p does not divide lc(G). A divisor found
    from a pair is checked the same way against g_i g_j and is then
    factored completely by the small-degree routines (it has degree <= 4
    and may be a product of two true factors).
*/

#define LADDER_PAIR_MAXDEG 4

/* one-word p-adic precision and the filter prime stay below 2^LADDER_WORD */
#define LADDER_WORD (FLINT_BITS - 2)

typedef struct
{
    const nmod_poly_factor_struct * fac;   /* local factors mod p */
    fmpz_poly_t g;          /* remaining cofactor */
    char * active;
    slong nact;
    nmod_t q;               /* filter prime */
    nmod_poly_t gq;         /* g mod q */
    slong budget;           /* remaining candidate blocks the trace
                               searches may try (work cutoff) */
    slong nfalse;           /* candidates that passed all filters but
                               were no factor */
    slong nrej;             /* candidates with matching traces rejected
                               by the cheap filters */
    fmpz * s2;              /* lc^2 * (sum of squares of the roots) of each
                               lifted factor mod P, or NULL */
    const fmpz * s2mod;     /* the modulus P of s2 */
    fmpz_t s2win;           /* window for the second power sum */
    /* Accepted factors are divided out of g lazily: a candidate that passes
       the local test and divides g modulo the word prime q is accepted at
       once, and g is replaced by g / (product of the accepted factors) by a
       single exact division when it is next needed. Until then deg, lead
       and g0 describe the cofactor and gq is the cofactor modulo q. If the
       exact division fails (some candidate was not a factor), the ladder
       restarts with the plain van Hoeij algorithm. */
    const zassenhaus_prune_struct * Z;  /* degree sets for the input */
    fmpz_poly_factor_t pend;
    slong deg;
    fmpz_t lead;
    fmpz_t g0;
    int failed;
} ladder_struct;

/* after this many candidates with matching power sums that were not
   factors, the traces are deemed structured (e.g. sums of conjugate roots
   that vanish identically) and the block search is abandoned for good */
#define LADDER_MAX_FALSE 64
/* likewise for candidates rejected by the cheap filters (random traces
   almost never match, so many matches also indicate structure) */
#define LADDER_MAX_REJECT 1000
/* with few local factors van Hoeij's lattice is small and certifies the
   whole factorisation at once, which is cheaper than finding blocks and
   certifying each of them */
#define LADDER_TRACE_MIN_R 10
#define LADDER_ZAS_MAX_R 5
/* ... but only at small degree, where lifting to the Mignotte bound is
   cheap (at degree 2048 it costs far more than van Hoeij) */
#define LADDER_ZAS_MAX_DEG 64

static void
_ladder_update(ladder_struct * L)
{
    fmpz_poly_get_nmod_poly(L->gq, L->g);
    L->deg = fmpz_poly_degree(L->g);
    fmpz_set(L->lead, fmpz_poly_lead(L->g));
    fmpz_set(L->g0, L->g->coeffs + 0);
}

/* a divisor of the input of degree d is irreducible if the degree sets
   of the chosen primes admit no factor of degree in (0, d) */
static int
_degrees_certify_irreducible(const ladder_struct * L, slong d)
{
    slong i;
    if (L->Z == NULL || d > L->Z->deg)
        return 0;
    for (i = 1; i < d; i++)
        if (L->Z->pos_degs[i])
            return 0;
    return 1;
}

/* record the accepted factor G (already known to divide g modulo q, with
   gq replaced by the quotient) */
static void
_ladder_remove(ladder_struct * L, const fmpz_poly_t G)
{
    fmpz_poly_factor_insert(L->pend, G, 1);
    L->deg -= fmpz_poly_degree(G);
    fmpz_divexact(L->lead, L->lead, fmpz_poly_lead(G));
    fmpz_divexact(L->g0, L->g0, G->coeffs + 0);
}

/* divide the pending factors out of g */
/* balanced product of len >= 1 polynomials */
static void
_ladder_product(fmpz_poly_t res, const fmpz_poly_struct * a, slong len)
{
    if (len == 1)
        fmpz_poly_set(res, a);
    else if (len == 2)
        fmpz_poly_mul(res, a, a + 1);
    else
    {
        fmpz_poly_t t, u;
        fmpz_poly_init(t);
        fmpz_poly_init(u);
        _ladder_product(t, a, len / 2);
        _ladder_product(u, a + len / 2, len - len / 2);
        fmpz_poly_mul(res, t, u);
        fmpz_poly_clear(t);
        fmpz_poly_clear(u);
    }
}

static void
_ladder_flush(ladder_struct * L)
{
    slong i;
    fmpz_poly_t prod, Q;

    if (L->pend->num == 0)
        return;

    fmpz_poly_init(prod);
    fmpz_poly_init(Q);
    _ladder_product(prod, L->pend->p, L->pend->num);

    if (fmpz_poly_divides(Q, L->g, prod))
    {
        fmpz_poly_swap(L->g, Q);
        _ladder_update(L);
    }
    else
        L->failed = 1;

    for (i = 0; i < L->pend->num; i++)
        fmpz_poly_zero(L->pend->p + i);
    L->pend->num = 0;
    fmpz_poly_clear(prod);
    fmpz_poly_clear(Q);
}

/* word rational reconstruction: num == den*a mod m, |num| <= N, 0 < den <= D */
static int
_ratrecon_ui(ulong a, ulong m, ulong N, ulong D)
{
    ulong r0 = m, r1 = a, qq, r2;
    slong t0 = 0, t1 = 1, t2;

    while (r1 > N)
    {
        qq = r0 / r1;
        r2 = r0 - qq * r1;
        t2 = t0 - (slong) qq * t1;
        r0 = r1; r1 = r2; t0 = t1; t1 = t2;
    }

    if (t1 == 0)
        return 0;

    return (ulong) FLINT_ABS(t1) <= D;
}

/*
    From h, monic and reduced symmetrically mod P, find L <= D such that
    all coefficients of L*h smod P are bounded by N; set G to the primitive
    part of the resulting integer polynomial. Return 0 on failure.
*/
static int
_recon_candidate(fmpz_poly_t G, const fmpz_poly_t h, const fmpz_t P,
                 const fmpz_t N, const fmpz_t D)
{
    slong j, k = fmpz_poly_degree(h);
    fmpz_t L, c, num, den;
    int ok = 1;

    fmpz_init_set_ui(L, 1);
    fmpz_init(c); fmpz_init(num); fmpz_init(den);

    for (j = k - 1; j >= 0 && ok; j--)
    {
        fmpz_mul(c, L, h->coeffs + j);
        fmpz_smod(c, c, P);
        if (fmpz_cmpabs(c, N) <= 0)
            continue;
        fmpz_mod(c, c, P);
        if (!_fmpq_reconstruct_fmpz_2(num, den, c, P, N, D))
            ok = 0;
        else
        {
            fmpz_mul(L, L, den);
            if (fmpz_cmp(L, D) > 0)
                ok = 0;
        }
    }

    if (ok)
    {
        fmpz_poly_fit_length(G, k + 1);
        for (j = 0; j < k && ok; j++)
        {
            fmpz_mul(c, L, h->coeffs + j);
            fmpz_smod(G->coeffs + j, c, P);
            if (fmpz_cmpabs(G->coeffs + j, N) > 0)
                ok = 0;
        }
        fmpz_set(G->coeffs + k, L);
        _fmpz_poly_set_length(G, k + 1);
        _fmpz_poly_normalise(G);
        if (ok)
            fmpz_poly_primitive_part(G, G);   /* also makes lc positive */
    }

    fmpz_clear(L); fmpz_clear(c); fmpz_clear(num); fmpz_clear(den);
    return ok;
}

/*
    G = primitive part of lc * h smod P, accepted as a
    candidate if its coefficients are well below P (a factor G0 of g with
    lc(G0) | lc gives lc * h = (lc / lc(G0)) G0 mod P, which this finds once
    P > 2^16 |lc| |G0|, at about half the precision of the rational
    reconstruction).
*/
#define LADDER_DIRECT_MARGIN 16

static int
_recon_direct(fmpz_poly_t G, const fmpz_poly_t h, const fmpz_t lc, const fmpz_t P)
{
    fmpz_poly_scalar_mul_fmpz(G, h, lc);
    fmpz_poly_scalar_smod_fmpz(G, G, P);
    if (fmpz_poly_degree(G) != fmpz_poly_degree(h))
        return 0;
    if (FLINT_ABS(fmpz_poly_max_bits(G)) + LADDER_DIRECT_MARGIN >= (slong) fmpz_bits(P))
        return 0;
    fmpz_poly_primitive_part(G, G);
    return 1;
}

/* cheap filters and division modulo the word prime q; on success the
   cofactor modulo q is replaced by the quotient (see _ladder_remove) */
static int
_try_divide(ladder_struct * L, const fmpz_poly_t G)
{
    nmod_poly_t a, r, qq;
    slong dg = fmpz_poly_degree(G);
    int res = 0;

    if (dg <= 0 || dg >= L->deg)
        return 0;
    if (!fmpz_divisible(L->lead, fmpz_poly_lead(G)))
        return 0;
    if (!fmpz_divisible(L->g0, G->coeffs + 0))
        return 0;

    nmod_poly_init_mod(a, L->q);
    nmod_poly_init_mod(r, L->q);
    nmod_poly_init_mod(qq, L->q);
    fmpz_poly_get_nmod_poly(a, G);
    if (a->length == G->length)
    {
        nmod_poly_divrem(qq, r, L->gq, a);
        if (nmod_poly_is_zero(r))
        {
            nmod_poly_swap(L->gq, qq);
            res = 1;
        }
    }
    nmod_poly_clear(a);
    nmod_poly_clear(r);
    nmod_poly_clear(qq);
    return res;
}

/* is G mod p a scalar multiple of g_i (times g_j if j >= 0) mod p? */
static int
_matches_local(const ladder_struct * L, const fmpz_poly_t G, slong i, slong j)
{
    nmod_poly_t a, b;
    int res;

    nmod_poly_init_mod(a, L->fac->p[i].mod);
    nmod_poly_init_mod(b, L->fac->p[i].mod);
    fmpz_poly_get_nmod_poly(a, G);
    if (a->length != G->length)
    {
        nmod_poly_clear(a); nmod_poly_clear(b);
        return 0;
    }
    nmod_poly_make_monic(a, a);
    if (j >= 0)
        nmod_poly_mul(b, L->fac->p + i, L->fac->p + j);
    else
        nmod_poly_set(b, L->fac->p + i);
    res = nmod_poly_equal(a, b);
    nmod_poly_clear(a); nmod_poly_clear(b);
    return res;
}

static void
_accept(fmpz_poly_factor_t final_fac, ladder_struct * L, const fmpz_poly_t G,
        slong exp, slong i, slong j)
{
    if (j < 0 || fmpz_poly_degree(G) <= 1)
        fmpz_poly_factor_insert(final_fac, G, exp);
    else if (fmpz_poly_degree(G) == 2)
        _fmpz_poly_factor_quadratic(final_fac, G, exp);
    else if (fmpz_poly_degree(G) == 3)
        _fmpz_poly_factor_cubic(final_fac, G, exp);
    else if (_degrees_certify_irreducible(L, fmpz_poly_degree(G)))
        fmpz_poly_factor_insert(final_fac, G, exp);
    else
        _fmpz_poly_factor_zassenhaus(final_fac, exp, G, 8, 1);

    _ladder_remove(L, G);
    L->active[i] = 0; L->nact--;
    if (j >= 0)
    {
        L->active[j] = 0; L->nact--;
    }
}

static void
_test_singles(fmpz_poly_factor_t final_fac, ladder_struct * L,
              const fmpz_poly_factor_t lifted, const fmpz_t P,
              const fmpz_t N, const fmpz_t D, slong exp)
{
    slong i;
    fmpz_poly_t G;

    fmpz_poly_init(G);

    for (i = 0; i < lifted->num && L->nact > 1; i++)
    {
        if (!L->active[i])
            continue;
        if (2 * fmpz_poly_degree(lifted->p + i) > L->deg)
            continue;
        if (_recon_candidate(G, lifted->p + i, P, N, D) &&
            _matches_local(L, G, i, -1) && _try_divide(L, G))
            _accept(final_fac, L, G, exp, i, -1);
        else if (_recon_direct(G, lifted->p + i, L->lead, P) &&
            _matches_local(L, G, i, -1) && _try_divide(L, G))
            _accept(final_fac, L, G, exp, i, -1);
    }

    fmpz_poly_clear(G);
}

/* pairs of low-degree local factors at one-word precision P < 2^LADDER_WORD */
static void
_test_pairs(fmpz_poly_factor_t final_fac, ladder_struct * L,
            const fmpz_poly_factor_t lifted, const fmpz_t P, slong exp)
{
    slong i, j, r = lifted->num, b;
    ulong m, bnd;
    ulong * top;
    slong * deg;
    nmod_t mod;
    fmpz_t N, D;
    fmpz_poly_t h, G;

    if (fmpz_bits(P) > LADDER_WORD)
        return;
    b = (fmpz_bits(P) - 21) / 2;
    if (b < 4)
        return;

    m = fmpz_get_ui(P);
    nmod_init(&mod, m);
    bnd = UWORD(1) << b;

    top = flint_malloc(r * sizeof(ulong));
    deg = flint_malloc(r * sizeof(slong));
    for (i = 0; i < r; i++)
    {
        deg[i] = fmpz_poly_degree(lifted->p + i);
        top[i] = fmpz_fdiv_ui(lifted->p[i].coeffs + deg[i] - 1, m);
    }

    fmpz_init_set_ui(N, bnd);
    fmpz_init_set_ui(D, bnd);
    fmpz_poly_init(h); fmpz_poly_init(G);

    for (i = 0; i < r && L->nact > 2; i++)
    {
        if (!L->active[i] || deg[i] >= LADDER_PAIR_MAXDEG)
            continue;

        for (j = i + 1; j < r && L->active[i]; j++)
        {
            if (!L->active[j] || deg[i] + deg[j] > LADDER_PAIR_MAXDEG)
                continue;
            if (2 * (deg[i] + deg[j]) > L->deg)
                continue;

            /* filter: the subleading coefficient (minus the sum of the
               roots) must be a fraction with small numerator and
               denominator */
            if (!_ratrecon_ui(nmod_add(top[i], top[j], mod), m, bnd, bnd))
                continue;

            fmpz_poly_mul(h, lifted->p + i, lifted->p + j);
            fmpz_poly_scalar_smod_fmpz(h, h, P);
            if (_recon_candidate(G, h, P, N, D) &&
                _matches_local(L, G, i, j) && _try_divide(L, G))
                _accept(final_fac, L, G, exp, i, j);
        }
    }

    fmpz_clear(N); fmpz_clear(D);
    fmpz_poly_clear(h); fmpz_poly_clear(G);
    flint_free(top); flint_free(deg);
}


/*
    Trace-based block search at one-word precision P (monic or small lc).

    For a local factor g_i let s_i = -lc(f) * (subleading coefficient of the
    monic lift g_i) mod P, i.e. lc(f) times the sum of its p-adic roots. For
    a true factor G whose local factors form the block S, the sum of s_i
    over S is the integer -lc(f)/lc(G) * G[k-1], which is small when G has
    small coefficients and lc(f) is small, while the sum over a random
    subset is a random residue. Subsets of size <= 3 are tabulated by their
    sums and blocks of size <= 6 are found by meet in the middle. This only
    proposes candidates: each one is reconstructed, compared with the local
    factors mod p and verified by exact division, and blocks of more than one
    local factor are factored again (they could be products of true
    factors whose own sums are not small).
*/

typedef struct
{
    ulong s;
    unsigned short i[3];
    unsigned short k;
    slong deg;
} _trace_entry;


/*
    Counting sort of the entry indices by the top bits of the sums (one
    pass; the entries are not moved): entries with sum in
    [b 2^sh, (b + 1) 2^sh) are ord[t] for start[b] <= t < start[b + 1]. The
    windows searched are much narrower than a bucket, so each lookup scans
    about one entry.
*/
static slong *
_trace_bucket_sort(unsigned int * ord, const _trace_entry * e, slong len,
                   flint_bitcnt_t bits, flint_bitcnt_t * sh)
{
    slong nb, i, sum, * start;
    flint_bitcnt_t B = FLINT_BIT_COUNT(len);

    B = FLINT_MAX(B, 4);
    B = FLINT_MIN(B, 16);
    B = FLINT_MIN(B, bits);
    *sh = bits - B;
    nb = WORD(1) << B;

    start = flint_calloc(nb + 1, sizeof(slong));
    for (i = 0; i < len; i++)
        start[(e[i].s >> *sh) + 1]++;
    for (i = 0, sum = 0; i <= nb; i++)
    {
        sum += start[i];
        start[i] = sum;
    }

    for (i = 0; i < len; i++)
        ord[start[e[i].s >> *sh]++] = (unsigned int) i;
    /* restore the bucket starts */
    for (i = nb; i > 0; i--)
        start[i] = start[i - 1];
    start[0] = 0;

    return start;
}

static int
_entry_active(const ladder_struct * L, const _trace_entry * e)
{
    slong t;
    for (t = 0; t < e->k; t++)
        if (!L->active[e->i[t]])
            return 0;
    return 1;
}

/* try the block given by the union of entries a (may be NULL) and b */
static int
_try_block(fmpz_poly_factor_t final_fac, ladder_struct * L,
           const fmpz_poly_factor_t lifted, const fmpz_t P, const fmpz_t N,
           const fmpz_t D, slong exp, const _trace_entry * a, const _trace_entry * b)
{
    slong idx[6] = {0}, k = 0, t, u;
    fmpz_poly_t h, G;
    nmod_poly_t loc, tmp;
    int ok = 0;

    if (L->budget <= 0)
        return 0;

    if (a != NULL)
        for (t = 0; t < a->k; t++)
            idx[k++] = a->i[t];
    for (t = 0; t < b->k; t++)
    {
        for (u = 0; u < k; u++)
            if (idx[u] == b->i[t])
                return 0;
        idx[k++] = b->i[t];
    }
    for (t = 0; t < k; t++)
        if (!L->active[idx[t]])
            return 0;

    /* necessary condition: the second power sum of the roots of a true
       factor, times lc^2, is an integer of moderate size */
    if (L->s2 != NULL)
    {
        fmpz_t x;
        int small;
        fmpz_init(x);
        for (t = 0; t < k; t++)
            fmpz_add(x, x, L->s2 + idx[t]);
        fmpz_smod(x, x, L->s2mod);
        small = (fmpz_cmpabs(x, L->s2win) < 0);
        fmpz_clear(x);
        if (!small)
        {
            if (++L->nrej >= LADDER_MAX_REJECT)
                L->budget = 0;
            return 0;
        }
    }

    /* necessary condition (Zassenhaus): with G = c * prod g_i the true
       factor, lc(g) G(0) / lc(G) = lc(g) prod g_i(0) is a divisor of
       lc(g) g(0); this value is below the reconstruction bound times
       lc(g) <= P/2 for every candidate the reconstruction can accept */
    if (!fmpz_is_zero(L->g0))
    {
        fmpz_t x, y;
        int div;
        fmpz_init(x); fmpz_init(y);
        fmpz_mod(x, L->lead, P);
        for (t = 0; t < k; t++)
        {
            fmpz_mul(x, x, lifted->p[idx[t]].coeffs + 0);
            fmpz_mod(x, x, P);
        }
        fmpz_smod(x, x, P);
        fmpz_mul(y, L->lead, L->g0);
        div = !fmpz_is_zero(x) && fmpz_divisible(y, x);
        fmpz_clear(x); fmpz_clear(y);
        if (!div)
        {
            if (++L->nrej >= LADDER_MAX_REJECT)
                L->budget = 0;
            return 0;
        }
    }

    L->budget--;

    fmpz_poly_init(h); fmpz_poly_init(G);
    nmod_poly_init_mod(loc, L->fac->p[0].mod);
    nmod_poly_init_mod(tmp, L->fac->p[0].mod);

    fmpz_poly_set(h, lifted->p + idx[0]);
    nmod_poly_set(loc, L->fac->p + idx[0]);
    for (t = 1; t < k; t++)
    {
        fmpz_poly_mul(h, h, lifted->p + idx[t]);
        fmpz_poly_scalar_smod_fmpz(h, h, P);
        nmod_poly_mul(loc, loc, L->fac->p + idx[t]);
    }

    if (_recon_candidate(G, h, P, N, D))
    {
        fmpz_poly_get_nmod_poly(tmp, G);
        if (tmp->length == G->length)
        {
            nmod_poly_make_monic(tmp, tmp);
            if (nmod_poly_equal(tmp, loc) && _try_divide(L, G))
            {
                if (k == 1 || _degrees_certify_irreducible(L, fmpz_poly_degree(G)))
                    fmpz_poly_factor_insert(final_fac, G, exp);
                else
                    _fmpz_poly_factor_zassenhaus(final_fac, exp, G, 8, 1);
                _ladder_remove(L, G);
                for (t = 0; t < k; t++)
                {
                    L->active[idx[t]] = 0;
                    L->nact--;
                }
                ok = 1;
            }
        }
    }

    if (!ok && ++L->nfalse >= LADDER_MAX_FALSE)
        L->budget = 0;

    fmpz_poly_clear(h); fmpz_poly_clear(G);
    nmod_poly_clear(loc); nmod_poly_clear(tmp);
    return ok;
}

/* set up the second power sum filter for the lifted factors mod P */
static void
_s2_setup(ladder_struct * L, const fmpz_poly_factor_t lifted, const fmpz_t P)
{
    slong i, d, r = lifted->num;
    fmpz_t lc2;

    fmpz_init(lc2);
    fmpz_mul(lc2, L->lead, L->lead);
    L->s2 = _fmpz_vec_init(r);
    L->s2mod = P;
    for (i = 0; i < r; i++)
    {
        const fmpz * c = lifted->p[i].coeffs;
        d = fmpz_poly_degree(lifted->p + i);
        /* p2 = e1^2 - 2 e2 with e1 = -c[d-1], e2 = c[d-2] (monic) */
        fmpz_mul(L->s2 + i, c + d - 1, c + d - 1);
        if (d >= 2)
            fmpz_submul_ui(L->s2 + i, c + d - 2, 2);
        fmpz_mod(L->s2 + i, L->s2 + i, P);
        fmpz_mul(L->s2 + i, L->s2 + i, lc2);
        fmpz_mod(L->s2 + i, L->s2 + i, P);
    }
    fmpz_fdiv_q_2exp(L->s2win, P, FLINT_MIN(16, fmpz_bits(P) / 4));
    fmpz_clear(lc2);
}

static void
_s2_clear(ladder_struct * L, const fmpz_poly_factor_t lifted)
{
    if (L->s2 != NULL)
        _fmpz_vec_clear(L->s2, lifted->num);
    L->s2 = NULL;
}

#define TRACE_TABLE_MAX 2000000

static void
_trace_search(fmpz_poly_factor_t final_fac, ladder_struct * L,
              const fmpz_poly_factor_t lifted, const fmpz_t P, slong exp)
{
    slong r = lifted->num, i, j, l, len, maxsize, pass;
    ulong m, R, lcm;
    ulong * s;
    slong * deg, * start, u;
    unsigned int * ord;
    flint_bitcnt_t sh;
    _trace_entry * e;
    nmod_t mod;
    fmpz_t N, D;

    /* the entries store indices of local factors in 16 bits */
    if (fmpz_bits(P) > LADDER_WORD || fmpz_bits(L->lead) > 20 || r > 65535)
        return;

    if (L->budget <= 0)
        return;

    _s2_setup(L, lifted, P);

    m = fmpz_get_ui(P);
    nmod_init(&mod, m);
    R = UWORD(1) << (FLINT_BIT_COUNT(m) / 2 - 1);
    lcm = fmpz_fdiv_ui(L->lead, m);

    fmpz_init(N); fmpz_init(D);
    if (fmpz_is_one(L->lead))
    {
        fmpz_fdiv_q_2exp(N, P, 2);
        fmpz_one(D);
    }
    else
    {
        slong b = (fmpz_bits(P) - 21) / 2;
        fmpz_one(N); fmpz_mul_2exp(N, N, b); fmpz_set(D, N);
    }

    s = flint_malloc(r * sizeof(ulong));
    deg = flint_malloc(r * sizeof(slong));
    for (i = 0; i < r; i++)
    {
        deg[i] = fmpz_poly_degree(lifted->p + i);
        s[i] = nmod_neg(nmod_mul(fmpz_fdiv_ui(lifted->p[i].coeffs + deg[i] - 1, m), lcm, mod), mod);
    }

    for (pass = 2; pass <= 3 && L->nact > 2; pass++)
    {
        slong half = L->deg / 2;
        slong ra = L->nact;

        maxsize = pass;   /* tabulate subsets of size <= maxsize */
        /* table size estimate */
        if (ra * (ra - 1) / 2 + ra > TRACE_TABLE_MAX ||
            (maxsize == 3 && (double) ra * (ra - 1) * (ra - 2) / 6 + ra * ra > TRACE_TABLE_MAX))
            break;

        len = ra + ra * (ra - 1) / 2 + (maxsize == 3 ? ra * (ra - 1) * (ra - 2) / 6 : 0);
        e = flint_malloc(len * sizeof(_trace_entry));
        len = 0;
        for (i = 0; i < r; i++)
        {
            if (!L->active[i]) continue;
            e[len].s = s[i]; e[len].k = 1; e[len].i[0] = i; e[len].deg = deg[i]; len++;
            for (j = i + 1; j < r; j++)
            {
                if (!L->active[j] || deg[i] + deg[j] > half) continue;
                e[len].s = nmod_add(s[i], s[j], mod); e[len].k = 2;
                e[len].i[0] = i; e[len].i[1] = j; e[len].deg = deg[i] + deg[j]; len++;
                if (maxsize < 3) continue;
                for (l = j + 1; l < r; l++)
                {
                    if (!L->active[l] || deg[i] + deg[j] + deg[l] > half) continue;
                    e[len].s = nmod_add(nmod_add(s[i], s[j], mod), s[l], mod);
                    e[len].k = 3; e[len].i[0] = i; e[len].i[1] = j; e[len].i[2] = l;
                    e[len].deg = deg[i] + deg[j] + deg[l]; len++;
                }
            }
        }

        ord = flint_malloc(FLINT_MAX(len, 1) * sizeof(unsigned int));
        start = _trace_bucket_sort(ord, e, len, FLINT_BIT_COUNT(m), &sh);

        /* blocks that are a single table entry: sum itself small */
        for (i = 0; i < len && L->nact > 2 && L->budget > 0; i++)
        {
            ulong x = e[i].s;
            if (e[i].k < 2 || !(x < R || x > m - R)) continue;
            if (!_entry_active(L, e + i)) continue;
            _try_block(final_fac, L, lifted, P, N, D, exp, NULL, e + i);
        }

        /* blocks that are a union of two entries (pairs of positions
           u < v in the bucket order) */
        for (u = 0; u < len && L->nact > 2 && L->budget > 0; u++)
        {
            const _trace_entry * ei = e + ord[u];
            ulong lo, hi;
            slong a0, a1, b0, b1, t;

            if (!_entry_active(L, ei)) continue;
            /* target: ei->s + y in (-R, R) mod m */
            lo = nmod_sub(nmod_neg(ei->s, mod), R - 1, mod);
            hi = nmod_add(nmod_neg(ei->s, mod), R - 1, mod);
            /* positions in the buckets covering [lo, hi] (or [lo, m) and
               [0, hi] if the window wraps), checked exactly below */
            if (lo <= hi)
            {
                a0 = start[lo >> sh]; a1 = start[(hi >> sh) + 1];
                b0 = b1 = 0;
            }
            else
            {
                a0 = start[lo >> sh]; a1 = len;
                b0 = 0; b1 = start[(hi >> sh) + 1];
            }
            for (t = FLINT_MAX(a0, u + 1); t < a1 && L->active[ei->i[0]]; t++)
            {
                const _trace_entry * et = e + ord[t];
                if (et->s >= lo && (lo > hi || et->s <= hi) &&
                    ei->deg + et->deg <= half && _entry_active(L, et))
                    _try_block(final_fac, L, lifted, P, N, D, exp, ei, et);
            }
            for (t = FLINT_MAX(b0, u + 1); t < b1 && L->active[ei->i[0]]; t++)
            {
                const _trace_entry * et = e + ord[t];
                if (et->s <= hi &&
                    ei->deg + et->deg <= half && _entry_active(L, et))
                    _try_block(final_fac, L, lifted, P, N, D, exp, ei, et);
            }
        }

        flint_free(e);
        flint_free(ord);
        flint_free(start);
    }

    _s2_clear(L, lifted);
    flint_free(s);
    flint_free(deg);
    fmpz_clear(N); fmpz_clear(D);
}


/*
    The same block search at precision P above one word, with fmpz sums.
    Used along the ladder (after the single-factor tests) when the number of
    tabulated subsets is small; finds blocks of local factors belonging to
    factors whose coefficients are too large for one-word precision.
*/

typedef struct
{
    fmpz s;
    unsigned short i[3];
    unsigned short k;
    slong deg;
} _trace_entry_z;

static int
_trace_cmp_z(const void * a, const void * b)
{
    return fmpz_cmp(&((const _trace_entry_z *) a)->s, &((const _trace_entry_z *) b)->s);
}

static slong
_trace_lower_z(const _trace_entry_z * e, slong len, const fmpz_t x)
{
    slong lo = 0, hi = len;
    while (lo < hi)
    {
        slong mid = lo + (hi - lo) / 2;
        if (fmpz_cmp(&e[mid].s, x) < 0) lo = mid + 1; else hi = mid;
    }
    return lo;
}

#define TRACE_TABLE_MAX_Z 100000

static void
_trace_search_z(fmpz_poly_factor_t final_fac, ladder_struct * L,
                const fmpz_poly_factor_t lifted, const fmpz_t P, slong exp)
{
    slong r = lifted->num, i, j, l, len, half, ra, t;
    fmpz * s;
    slong * deg;
    _trace_entry_z * e;
    fmpz_t N, D, R, lo, hi, tmp;
    int maxsize;

    if (L->nact <= 2 || fmpz_bits(L->lead) > 20 || L->budget <= 0)
        return;

    ra = L->nact;
    maxsize = ((double) ra * (ra - 1) * (ra - 2) / 6 + ra * ra <= TRACE_TABLE_MAX_Z) ? 3 :
              ((double) ra * ra <= TRACE_TABLE_MAX_Z) ? 2 : 0;
    if (maxsize == 0)
        return;

    fmpz_init(N); fmpz_init(D); fmpz_init(R); fmpz_init(lo); fmpz_init(hi); fmpz_init(tmp);
    if (fmpz_is_one(L->lead))
    {
        fmpz_fdiv_q_2exp(N, P, 2);
        fmpz_one(D);
    }
    else
    {
        fmpz_fdiv_q_2exp(N, P, 1); fmpz_sqrt(N, N);
        fmpz_fdiv_q_2exp(N, N, 10); fmpz_set(D, N);
    }
    fmpz_one(R);
    fmpz_mul_2exp(R, R, fmpz_bits(P) / 2 - 1);

    _s2_setup(L, lifted, P);

    s = _fmpz_vec_init(r);
    deg = flint_malloc(r * sizeof(slong));
    for (i = 0; i < r; i++)
    {
        deg[i] = fmpz_poly_degree(lifted->p + i);
        fmpz_mul(s + i, lifted->p[i].coeffs + deg[i] - 1, L->lead);
        fmpz_neg(s + i, s + i);
        fmpz_mod(s + i, s + i, P);
    }

    half = L->deg / 2;
    len = ra + ra * (ra - 1) / 2 + (maxsize == 3 ? ra * (ra - 1) * (ra - 2) / 6 : 0);
    e = flint_malloc(len * sizeof(_trace_entry_z));
    len = 0;
    for (i = 0; i < r; i++)
    {
        if (!L->active[i]) continue;
        fmpz_init_set(&e[len].s, s + i); e[len].k = 1; e[len].i[0] = i; e[len].deg = deg[i]; len++;
        for (j = i + 1; j < r; j++)
        {
            if (!L->active[j] || deg[i] + deg[j] > half) continue;
            fmpz_init(&e[len].s);
            fmpz_add(&e[len].s, s + i, s + j);
            if (fmpz_cmp(&e[len].s, P) >= 0) fmpz_sub(&e[len].s, &e[len].s, P);
            e[len].k = 2; e[len].i[0] = i; e[len].i[1] = j; e[len].deg = deg[i] + deg[j]; len++;
            if (maxsize < 3) continue;
            for (l = j + 1; l < r; l++)
            {
                if (!L->active[l] || deg[i] + deg[j] + deg[l] > half) continue;
                fmpz_init(&e[len].s);
                fmpz_add(&e[len].s, s + i, s + j);
                fmpz_add(&e[len].s, &e[len].s, s + l);
                fmpz_mod(&e[len].s, &e[len].s, P);
                e[len].k = 3; e[len].i[0] = i; e[len].i[1] = j; e[len].i[2] = l;
                e[len].deg = deg[i] + deg[j] + deg[l]; len++;
            }
        }
    }

    qsort(e, len, sizeof(_trace_entry_z), _trace_cmp_z);

    /* single entries with a small sum */
    fmpz_sub(tmp, P, R);
    for (i = 0; i < len && L->nact > 2 && L->budget > 0; i++)
    {
        if (e[i].k < 2) continue;
        if (fmpz_cmp(&e[i].s, R) >= 0 && fmpz_cmp(&e[i].s, tmp) <= 0) continue;
        {
            _trace_entry b; slong u;
            b.k = e[i].k; for (u = 0; u < b.k; u++) b.i[u] = e[i].i[u];
            if (_entry_active(L, &b))
                _try_block(final_fac, L, lifted, P, N, D, exp, NULL, &b);
        }
    }

    /* unions of two entries */
    for (i = 0; i < len && L->nact > 2 && L->budget > 0; i++)
    {
        _trace_entry a; slong u, a0, a1, b0 = 0, b1 = 0;

        a.k = e[i].k; for (u = 0; u < a.k; u++) a.i[u] = e[i].i[u];
        if (!_entry_active(L, &a)) continue;

        /* window [-s - R + 1, -s + R - 1] mod P */
        fmpz_neg(lo, &e[i].s); fmpz_sub(lo, lo, R); fmpz_add_ui(lo, lo, 1); fmpz_mod(lo, lo, P);
        fmpz_neg(hi, &e[i].s); fmpz_add(hi, hi, R); fmpz_sub_ui(hi, hi, 1); fmpz_mod(hi, hi, P);
        fmpz_add_ui(tmp, hi, 1);
        if (fmpz_cmp(lo, hi) <= 0)
        {
            a0 = _trace_lower_z(e, len, lo); a1 = _trace_lower_z(e, len, tmp);
        }
        else
        {
            a0 = _trace_lower_z(e, len, lo); a1 = len;
            b0 = 0; b1 = _trace_lower_z(e, len, tmp);
        }
        for (t = a0; t < a1 && _entry_active(L, &a); t++)
        {
            _trace_entry b;
            if (t <= i || e[i].deg + e[t].deg > half) continue;
            b.k = e[t].k; for (u = 0; u < b.k; u++) b.i[u] = e[t].i[u];
            if (_entry_active(L, &b))
                _try_block(final_fac, L, lifted, P, N, D, exp, &a, &b);
        }
        for (t = b0; t < b1 && _entry_active(L, &a); t++)
        {
            _trace_entry b;
            if (t <= i || e[i].deg + e[t].deg > half) continue;
            b.k = e[t].k; for (u = 0; u < b.k; u++) b.i[u] = e[t].i[u];
            if (_entry_active(L, &b))
                _try_block(final_fac, L, lifted, P, N, D, exp, &a, &b);
        }
    }

    for (i = 0; i < len; i++)
        fmpz_clear(&e[i].s);
    flint_free(e);
    _s2_clear(L, lifted);
    _fmpz_vec_clear(s, r);
    flint_free(deg);
    fmpz_clear(N); fmpz_clear(D); fmpz_clear(R); fmpz_clear(lo); fmpz_clear(hi); fmpz_clear(tmp);
}

/* bits of p-adic precision at which van Hoeij starts for g with r factors */
static slong
_van_hoeij_start_bits(const fmpz_poly_t g, slong r)
{
    fmpz_t lead_b, trail_b;
    slong b;

    fmpz_init(lead_b); fmpz_init(trail_b);
    fmpz_poly_CLD_bound(lead_b, g, g->length - 2);
    fmpz_poly_CLD_bound(trail_b, g, 0);
    b = FLINT_MIN(fmpz_bits(lead_b), fmpz_bits(trail_b)) + (slong) (2.5 * r);
    fmpz_clear(lead_b); fmpz_clear(trail_b);
    return b;
}

/* bits of the precision used by Zassenhaus for g: 2 |lc(g)| B + 1 */
static slong
_mignotte_bits(const fmpz_poly_t g)
{
    fmpz_t T;
    slong b;

    fmpz_init(T);
    fmpz_poly_factor_mignotte(T, g);
    fmpz_mul(T, T, g->coeffs + g->length - 1);
    fmpz_abs(T, T);
    fmpz_mul_ui(T, T, 2);
    fmpz_add_ui(T, T, 1);
    b = fmpz_bits(T) + 1;
    fmpz_clear(T);
    return b;
}

/*
    Before an expensive van Hoeij step on the r local factors that the
    cheap searches left over (f is then their product), look at further
    primes for an image with fewer factors: the cost of the lattice
    reduction grows quickly with r, whereas a distinct-degree factorisation
    is cheap by comparison. On success fac2 holds the complete
    factorisation modulo *p2.
*/
#define LADDER_REPRIME_MIN_R 128
#define LADDER_REPRIME_TRIES 12
#define LADDER_REPRIME_MIN_DEG 512

static int
_ladder_better_prime(nmod_poly_factor_t fac2, ulong * p2, const fmpz_poly_t f,
                     ulong p, slong r)
{
    const slong n = fmpz_poly_degree(f);
    slong tries = 0, good = 0, best = r, j, cnt;
    ulong q = p, bestq = 0;
    slong * degs = flint_malloc((n + 1) * sizeof(slong));

    while (good < LADDER_REPRIME_TRIES && tries < 10 * LADDER_REPRIME_TRIES)
    {
        nmod_poly_t t;
        nmod_poly_factor_t ddf;

        q = n_nextprime(q, 0);
        tries++;
        nmod_poly_init(t, q);
        fmpz_poly_get_nmod_poly(t, f);
        if (t->length != n + 1 || t->coeffs[0] == 0 || !nmod_poly_is_squarefree(t))
        {
            nmod_poly_clear(t);
            continue;
        }
        good++;
        nmod_poly_make_monic(t, t);
        nmod_poly_factor_init(ddf);
        nmod_poly_factor_distinct_deg(ddf, t, &degs);
        cnt = 0;
        for (j = 0; j < ddf->num; j++)
            cnt += (ddf->p[j].length - 1) / degs[j];
        if (cnt < best)
        {
            best = cnt;
            bestq = q;
        }
        nmod_poly_factor_clear(ddf);
        nmod_poly_clear(t);
    }

    flint_free(degs);

    /* worthwhile only for a clearly smaller lattice */
    if (bestq == 0 || 10 * best > 9 * r)
        return 0;

    {
        nmod_poly_t t;
        nmod_poly_init(t, bestq);
        fmpz_poly_get_nmod_poly(t, f);
        nmod_poly_make_monic(t, t);
        fac2->num = 0;
        nmod_poly_factor(fac2, t);
        nmod_poly_clear(t);
    }
    *p2 = bestq;
    return 1;
}

static int
_pow_below_word(ulong p, slong a)
{
    ulong x = 1;
    for ( ; a > 0; a--)
    {
        if (x > (UWORD(1) << LADDER_WORD) / p)
            return 0;
        x *= p;
    }
    return x < (UWORD(1) << LADDER_WORD);
}

/*
    Knapsack recombination (knapsack.c): one word-size lattice reduction on
    columns of CLD data gives classes of local factors which refine the
    true factorisation. One class proves the cofactor irreducible;
    otherwise the class products form a much shorter local factorisation,
    recombined by a recursive call. Returns 0 if nothing was learnt (the
    caller then runs van Hoeij on the same lift).
*/
static void _lift_recombine(fmpz_poly_factor_t final_fac,
            const nmod_poly_factor_t fac, const fmpz_poly_t f, slong exp,
            ulong p, const zassenhaus_prune_t Z, slong cutoff, int use_van_hoeij,
            int classes);

/*
    Try to finish with the class products at the current precision P (as
    in van Hoeij's solution check): each class but the one of largest degree
    is reconstructed as lc * product of its leaves (symmetric mod P,
    primitive part) and divided out; the remaining cofactor is the last
    factor. Since the classes refine the true partition, every class
    product which divides the cofactor is an irreducible factor.
*/
static int
_ladder_knap_check(fmpz_poly_factor_t final_fac, const ladder_struct * L,
                   const fmpz_poly_struct * leaves, const slong * cls,
                   slong nact, slong nc, const fmpz_t P, slong exp)
{
    const fmpz * lc = fmpz_poly_lead(L->g);
    fmpz_poly_t prod, q, rest;
    fmpz_poly_factor_t trial;
    nmod_poly_t gq, a, rq, qq;
    fmpz_t c, d, clc;
    slong i, j, big = 0, bigdeg = -1, * deg;
    int res = 0;

    deg = flint_calloc(nc, sizeof(slong));
    for (j = 0; j < nact; j++)
        deg[cls[j]] += leaves[j].length - 1;
    for (i = 0; i < nc; i++)
        if (deg[i] > bigdeg)
        {
            bigdeg = deg[i];
            big = i;
        }

    fmpz_init(c);
    fmpz_init(d);
    fmpz_init(clc);
    fmpz_poly_init(prod);
    fmpz_poly_init(q);
    fmpz_poly_init(rest);
    fmpz_poly_factor_init(trial);

    /* cheap necessary condition on the constant terms */
    if (!fmpz_is_zero(L->g->coeffs + 0))
    {
        fmpz_mul(d, lc, L->g->coeffs + 0);
        for (i = 0; i < nc; i++)
        {
            if (i == big)
                continue;
            fmpz_mod(c, lc, P);
            for (j = 0; j < nact; j++)
                if (cls[j] == i)
                {
                    fmpz_mul(c, c, leaves[j].coeffs + 0);
                    fmpz_mod(c, c, P);
                }
            fmpz_smod(c, c, P);
            if (fmpz_is_zero(c) || !fmpz_divisible(d, c))
                goto cleanup;
        }
    }

    nmod_poly_init_mod(gq, L->q);
    nmod_poly_init_mod(a, L->q);
    nmod_poly_init_mod(rq, L->q);
    nmod_poly_init_mod(qq, L->q);
    fmpz_poly_get_nmod_poly(gq, L->g);

    for (i = 0; i < nc; i++)
    {
        if (i == big)
            continue;
        fmpz_poly_set_fmpz(prod, lc);
        for (j = 0; j < nact; j++)
            if (cls[j] == i)
            {
                fmpz_poly_mul(prod, prod, leaves + j);
                fmpz_poly_scalar_smod_fmpz(prod, prod, P);
            }
        /* a reconstruction at insufficient precision has coefficients of
           the size of P */
        if (FLINT_ABS(fmpz_poly_max_bits(prod)) + 4 >= (slong) fmpz_bits(P))
            goto cleanup2;
        fmpz_poly_content(clc, prod);
        fmpz_abs(clc, clc);
        fmpz_poly_scalar_divexact_fmpz(prod, prod, clc);
        if (fmpz_sgn(fmpz_poly_lead(prod)) < 0)
            fmpz_poly_neg(prod, prod);
        /* divisibility modulo the word prime q first */
        fmpz_poly_get_nmod_poly(a, prod);
        if (a->length != prod->length)
            goto cleanup2;
        nmod_poly_divrem(qq, rq, gq, a);
        if (!nmod_poly_is_zero(rq))
            goto cleanup2;
        nmod_poly_swap(gq, qq);
        fmpz_poly_factor_insert(trial, prod, 1);
    }

    if (trial->num >= 2)
    {
        /* one division by the product (balanced product tree) instead of
           one division per factor */
        slong m = trial->num, k;
        fmpz_poly_struct * T = flint_malloc(sizeof(fmpz_poly_struct) * m);

        for (k = 0; k < m; k++)
        {
            fmpz_poly_init(T + k);
            fmpz_poly_set(T + k, trial->p + k);
        }
        while (m > 1)
        {
            for (k = 0; 2 * k + 1 < m; k++)
                fmpz_poly_mul(T + k, T + 2 * k, T + 2 * k + 1);
            if (m & 1)
                fmpz_poly_swap(T + k, T + m - 1);
            m = (m + 1) / 2;
        }
        k = fmpz_poly_divides(rest, L->g, T + 0);
        for (m = 0; m < trial->num; m++)
            fmpz_poly_clear(T + m);
        flint_free(T);
        if (!k)
            goto cleanup2;
    }
    else
    {
        fmpz_poly_set(rest, L->g);
        for (i = 0; i < trial->num; i++)
        {
            if (!fmpz_poly_divides(q, rest, trial->p + i))
                goto cleanup2;
            fmpz_poly_swap(q, rest);
        }
    }

    for (i = 0; i < trial->num; i++)
        fmpz_poly_factor_insert(final_fac, trial->p + i, exp);
    fmpz_poly_factor_insert(final_fac, rest, exp);
    res = 1;

cleanup2:
    nmod_poly_clear(gq);
    nmod_poly_clear(a);
    nmod_poly_clear(rq);
    nmod_poly_clear(qq);

cleanup:
    flint_free(deg);
    fmpz_clear(c);
    fmpz_clear(d);
    fmpz_clear(clc);
    fmpz_poly_clear(prod);
    fmpz_poly_clear(q);
    fmpz_poly_clear(rest);
    fmpz_poly_factor_clear(trial);
    return res;
}

/*
    Symmetry split (as in the Prism implementation of Ye and Zhang): if
    some irreducible factors h of g come with h(-x) or the reversal of h
    also dividing g, then gcd(g(x), g(-x)) or gcd(g, rev g) is a proper
    factor which an integer gcd finds at the cost of a few multiplications.
    A modular gcd of large degree gates the integer gcd. Both parts are then
    factored from scratch (the symmetric part may be even, hence deflated).
*/
#define LADDER_SYM_MIN_R 64
#define LADDER_SYM_MIN_DEG 192

static int
_ladder_symmetry_split(fmpz_poly_factor_t final_fac, const ladder_struct * L,
                       ulong p, slong exp)
{
    const slong n = fmpz_poly_degree(L->g), r = L->fac->num;
    nmod_poly_t a, b, d;
    fmpz_poly_t t, G, Q;
    int op, res = 0;

    if (n < LADDER_SYM_MIN_DEG || L->nact < LADDER_SYM_MIN_R || n <= 2 * L->nact ||
        fmpz_is_zero(L->g->coeffs + 0))
        return 0;

    nmod_poly_init_mod(a, L->fac->p[0].mod);
    nmod_poly_init_mod(b, L->fac->p[0].mod);
    nmod_poly_init_mod(d, L->fac->p[0].mod);
    fmpz_poly_init(t);
    fmpz_poly_init(G);
    fmpz_poly_init(Q);

    fmpz_poly_get_nmod_poly(a, L->g);

    for (op = 0; op < 2 && !res; op++)
    {
        slong i, j, dg;

        if (op == 0)
        {
            if (p == 2)
                continue;
            nmod_poly_set(b, a);
            for (i = 1; i < b->length; i += 2)
                b->coeffs[i] = nmod_neg(b->coeffs[i], b->mod);
        }
        else
            nmod_poly_reverse(b, a, n + 1);

        nmod_poly_gcd(d, a, b);
        if (d->length - 1 <= n / 8 || d->length - 1 >= n)
            continue;

        if (op == 0)
        {
            fmpz_poly_set(t, L->g);
            for (i = 1; i < t->length; i += 2)
                fmpz_neg(t->coeffs + i, t->coeffs + i);
        }
        else
            fmpz_poly_reverse(t, L->g, n + 1);

        fmpz_poly_gcd(G, t, L->g);
        dg = fmpz_poly_degree(G);
        if (dg < 1 || dg >= n || !fmpz_poly_divides(Q, L->g, G))
            continue;

        /* sanity check: the local factors of G (dividing it modulo p)
           must account for its whole degree, and some must remain */
        {
            nmod_poly_t Gp, rem;
            slong degG = 0, rest = 0;

            nmod_poly_init_mod(Gp, L->fac->p[0].mod);
            nmod_poly_init_mod(rem, L->fac->p[0].mod);
            fmpz_poly_get_nmod_poly(Gp, G);

            for (j = 0; j < r; j++)
            {
                if (!L->active[j])
                    continue;
                nmod_poly_rem(rem, Gp, L->fac->p + j);
                if (nmod_poly_is_zero(rem))
                    degG += L->fac->p[j].length - 1;
                else
                    rest++;
            }

            if (degG == dg && rest > 0)
            {
                fmpz_poly_factor_t gfac;

                /* both parts from scratch: the symmetric part may deflate,
                   and another prime may give the other part fewer local
                   factors (the recombination cost grows quickly with r) */
                fmpz_poly_factor_init(gfac);
                fmpz_poly_factor(gfac, G);
                for (i = 0; i < gfac->num; i++)
                    fmpz_poly_factor_insert(final_fac, gfac->p + i, exp * gfac->exp[i]);
                gfac->num = 0;
                fmpz_poly_factor(gfac, Q);
                for (i = 0; i < gfac->num; i++)
                    fmpz_poly_factor_insert(final_fac, gfac->p + i, exp * gfac->exp[i]);
                fmpz_poly_factor_clear(gfac);
                res = 1;
            }

            nmod_poly_clear(Gp);
            nmod_poly_clear(rem);
        }
    }

    nmod_poly_clear(a);
    nmod_poly_clear(b);
    nmod_poly_clear(d);
    fmpz_poly_clear(t);
    fmpz_poly_clear(G);
    fmpz_poly_clear(Q);
    return res;
}

#define LADDER_KNAP_MIN_R 14
/* the gradual knapsack (knapsack.c) handles up to this many leaves */
#define LADDER_KNAP_MAX_R 512
#define LADDER_KNAP_MAX_BITS 32768
/* beyond this many leaves, a failed knapsack attempt is more likely; it
   may leave a lift below the van Hoeij start */
#define LADDER_KNAP_OLD_MAX_R 128

static int
_ladder_knapsack(fmpz_poly_factor_t final_fac, ladder_struct * L,
                 fmpz_poly_factor_t lifted, slong * link, fmpz_poly_t * v,
                 fmpz_poly_t * w, slong * prev, slong * a, fmpz_t P,
                 const fmpz_poly_t f, slong exp, ulong p, slong cutoff,
                 int use_van_hoeij)
{
    const slong r = L->fac->num, nact = L->nact;
    fmpz_poly_struct * leaves;
    fmpz_poly_factor_t own;
    nmod_poly_factor_t rest;
    slong * cls, * map;
    slong i, j, nc, need = 0, relift = 0;
    double lp = log2((double) p);
    fmpz_t Pk;
    int res = 0, have_own = 0;

    leaves = flint_malloc(nact * sizeof(fmpz_poly_struct));
    map = flint_malloc(nact * sizeof(slong));
    cls = flint_malloc(nact * sizeof(slong));
    fmpz_poly_factor_init(own);
    nmod_poly_factor_init(rest);
    fmpz_init_set(Pk, P);

    for (i = 0, j = 0; i < r; i++)
        if (L->active[i])
            map[j++] = i;

    /* leaves by decreasing degree (stable insertion sort): the lattice
       reduction time depends on the order (H1: 3x faster than the order
       of the modular factorisation) */
    for (i = 1; i < nact; i++)
        for (j = i; j > 0 && lifted->p[map[j - 1]].length < lifted->p[map[j]].length; j--)
        {
            slong t = map[j];
            map[j] = map[j - 1];
            map[j - 1] = t;
        }

    while (1)
    {
        for (j = 0; j < nact; j++)
            leaves[j] = have_own ? own->p[j] : lifted->p[map[j]];

        nc = _fmpz_poly_factor_knapsack_classes(cls, L->g, leaves, nact, Pk,
                                                &need);

        if (nc != 0 || need == 0 || need > LADDER_KNAP_MAX_BITS || ++relift > 1)
            break;

        {
            slong anew = (slong) ceil((need + 1) / lp);
            fmpz_t fp;

            fmpz_init_set_ui(fp, p);
            if (nact == r)
            {
                /* continue the lift of the whole tree, which van Hoeij
                   would use if this fails */
                if (anew <= *a)
                    anew = *a + 1;
                *prev = _fmpz_poly_hensel_continue_lift(lifted, link, v, w, f,
                                                        *prev, *a, anew, fp);
                *a = anew;
                fmpz_pow_ui(P, fp, anew);
                fmpz_set(Pk, P);
            }
            else
            {
                /* factors were removed: lift only the active ones, as
                   factors of the cofactor */
                if (rest->num == 0)
                    for (j = 0; j < nact; j++)
                        nmod_poly_factor_insert(rest, L->fac->p + map[j], 1);
                fmpz_poly_factor_clear(own);
                fmpz_poly_factor_init(own);
                fmpz_poly_hensel_lift_once(own, L->g, rest, anew);
                have_own = 1;
                fmpz_pow_ui(Pk, fp, anew);
            }
            fmpz_clear(fp);
        }
    }

    if (nc == 1)
    {
        /* the classes refine the true partition */
        fmpz_poly_factor_insert(final_fac, L->g, exp);
        res = 1;
    }
    else if (nc > 1 && nc < nact &&
             _ladder_knap_check(final_fac, L, leaves, cls, nact, nc, Pk, exp))
    {
        res = 1;
    }
    else if (nc > 1 && nc < nact)
    {
        nmod_poly_factor_t gfac;
        nmod_poly_t t;
        slong c;

        nmod_poly_factor_init(gfac);
        nmod_poly_init_mod(t, L->fac->p[0].mod);
        for (c = 0; c < nc; c++)
        {
            nmod_poly_one(t);
            for (j = 0; j < nact; j++)
                if (cls[j] == c)
                    nmod_poly_mul(t, t, L->fac->p + map[j]);
            nmod_poly_factor_insert(gfac, t, 1);
        }
        nmod_poly_clear(t);

        _lift_recombine(final_fac, gfac, L->g, exp, p, NULL, cutoff,
                        use_van_hoeij, 1);
        nmod_poly_factor_clear(gfac);
        res = 1;
    }

    flint_free(leaves);
    flint_free(map);
    flint_free(cls);
    fmpz_poly_factor_clear(own);
    nmod_poly_factor_clear(rest);
    fmpz_clear(Pk);
    return res;
}

static slong _root_bound_bits(const fmpz_poly_t g);

static int
_ladder_knapsack_t(fmpz_poly_factor_t final_fac, ladder_struct * L,
                 fmpz_poly_factor_t lifted, slong * link, fmpz_poly_t * v,
                 fmpz_poly_t * w, slong * prev, slong * a, fmpz_t P,
                 const fmpz_poly_t f, slong exp, ulong p, slong cutoff,
                 int use_van_hoeij)
{
    int res;
    res = _ladder_knapsack(final_fac, L, lifted, link, v, w, prev, a, P, f, exp, p, cutoff, use_van_hoeij);
    return res;
}

void
_fmpz_poly_factor_lift_recombine(fmpz_poly_factor_t final_fac,
            const nmod_poly_factor_t fac, const fmpz_poly_t f, slong exp,
            ulong p, const zassenhaus_prune_t Z, slong cutoff, int use_van_hoeij)
{
    _lift_recombine(final_fac, fac, f, exp, p, Z, cutoff, use_van_hoeij, 0);
}

/*
    With classes != 0 the local factors are the class products found by the
    knapsack: they refine the true factorisation and usually coincide with
    it. For a few classes, the subset search is the final method: single
    class products are tested as the precision doubles (also for two
    classes), which finds factors at about twice their height, far below
    the Mignotte bound for large coefficients; van Hoeij would lift all
    classes much further before its solution check succeeds.
*/
#define LADDER_KNAP_ZAS_MAX 6

/*
    Trace certificate for few local factors (or classes).

    Every complex root of g has |z| < 2^R with R from Fujiwara's bound.
    A proper factor G of g over Z with lc(G) | lc(g) = l is congruent to
    lc(G) prod_{i in S} h_i mod P for a set S of active leaves; its trace
    (sum of roots) equals sum_{i in S} t_i in Z_p, where t_i is minus the
    subleading coefficient of the monic leaf h_i, and l * trace(G) is an
    integer of absolute value < |l| deg(G) 2^R. When P exceeds twice this
    bound for deg(G) = n, the symmetric residue of l * sum t_i is that
    integer, so a set whose residue is larger cannot give a factor. If no
    set S with 0 < deg(S) <= n/2 passes (complements of factors are
    factors), g is irreducible.
*/
#define LADDER_TRACE_CERT_MAX 20
#define LADDER_TRACE_CERT_MARGIN 24

/* bits B such that every root of g has absolute value < 2^B */
static slong
_root_bound_bits(const fmpz_poly_t g)
{
    slong n = fmpz_poly_degree(g), k, b, best = 0;
    slong lb = fmpz_bits(g->coeffs + n);

    for (k = 1; k <= n; k++)
    {
        slong c = fmpz_bits(g->coeffs + n - k);
        if (c == 0)
            continue;
        b = (c - lb + 1 + k - 1) / k;    /* ceil((c - lb + 1) / k) */
        best = FLINT_MAX(best, b);
    }
    return best + 1;
}

#define LADDER_TRACE_CERT_K 2

static slong
_trace_cert_bits(const ladder_struct * L, slong K)
{
    slong n = fmpz_poly_degree(L->g);
    return K * (fmpz_bits(fmpz_poly_lead(L->g)) + _root_bound_bits(L->g))
           + FLINT_BIT_COUNT(n) + 2 + LADDER_TRACE_CERT_MARGIN + L->nact;
}

/* 1 if g is certified irreducible, 0 otherwise (requires the precision of
   _trace_cert_bits); g must be flushed (no pending factors). Uses the power
   sums s_1, ..., s_K: l^k s_k(G) is an integer of absolute value below
   |l|^k n 2^(k R) for a factor G of g. */
static int
_trace_certify(const ladder_struct * L, const fmpz_poly_factor_t lifted,
               const fmpz_t P, slong K)
{
    slong r = lifted->num, k = 0, i, j, n = fmpz_poly_degree(L->g), R;
    fmpz t[LADDER_TRACE_CERT_MAX * LADDER_TRACE_CERT_K];
    fmpz_t x, e1, e2, s1, s2, lk;
    fmpz bound[LADDER_TRACE_CERT_K];
    ulong mask, top;
    int res = 1, pass;

    if (L->nact < 2 || L->nact > LADDER_TRACE_CERT_MAX)
        return 0;

    fmpz_init(x); fmpz_init(e1); fmpz_init(e2); fmpz_init(s1); fmpz_init(s2); fmpz_init(lk);
    R = _root_bound_bits(L->g);

    for (i = 0; i < r; i++)
    {
        const fmpz_poly_struct * h = lifted->p + i;
        slong d;
        if (!L->active[i])
            continue;
        d = fmpz_poly_degree(h);
        /* monic h = x^d + c_{d-1} x^{d-1} + ...: e1 = -c_{d-1}, e2 = c_{d-2} */
        fmpz_neg(e1, h->coeffs + d - 1);
        if (d >= 2) fmpz_set(e2, h->coeffs + d - 2); else fmpz_zero(e2);
        fmpz_set(s1, e1);
        fmpz_mul(s2, e1, s1);
        fmpz_submul_ui(s2, e2, 2);
        fmpz_init(t + k * K + 0);
        fmpz_mul(t + k * K + 0, s1, fmpz_poly_lead(L->g));
        fmpz_mod(t + k * K + 0, t + k * K + 0, P);
        if (K >= 2)
        {
            fmpz_init(t + k * K + 1);
            fmpz_mul(lk, fmpz_poly_lead(L->g), fmpz_poly_lead(L->g));
            fmpz_mul(t + k * K + 1, s2, lk);
            fmpz_mod(t + k * K + 1, t + k * K + 1, P);
        }
        k++;
    }

    for (j = 0; j < K; j++)
    {
        fmpz_init(bound + j);
        fmpz_pow_ui(bound + j, fmpz_poly_lead(L->g), j + 1);
        fmpz_abs(bound + j, bound + j);
        fmpz_mul_ui(bound + j, bound + j, n);
        fmpz_mul_2exp(bound + j, bound + j, (j + 1) * R);
    }

    /* subsets not containing the last leaf (if S gives a factor, so does
       its complement); the bounds hold for factors of any degree. The
       subsets are enumerated in Gray code order. A word filter comes first:
       with W = 2^FLINT_BITS, y = floor(W t / P) for each value, so that
       the wrapped sum Y over a subset is W frac(sum t / P) up to -k; a
       subset can only pass if Y is within beta of 0 mod W, where beta
       covers bound / P and the rounding. Survivors are checked exactly. Returns 1 if all fail
       (irreducible), -1 if all passing subsets have vanishing power sums
       (likely structural; more power sums may help), 0 otherwise. */
    {
        ulong y[LADDER_TRACE_CERT_MAX * LADDER_TRACE_CERT_K], Y[LADDER_TRACE_CERT_K], beta[LADDER_TRACE_CERT_K];
        fmpz * acc = _fmpz_vec_init(K);
        int allzero = 1, filt = 1;
        slong npass = 0;

        for (j = 0; j < K; j++)
        {
            /* beta = ceil(W bound / P) + k + 1, if small */
            fmpz_mul_2exp(x, bound + j, FLINT_BITS);
            fmpz_cdiv_q(x, x, P);
            fmpz_add_ui(x, x, k + 1);
            if (fmpz_bits(x) > FLINT_BITS - 2)
                filt = 0;
            else
                beta[j] = fmpz_get_ui(x);
            Y[j] = 0;
        }
        for (i = 0; i < k * K; i++)
        {
            fmpz_mul_2exp(x, t + i, FLINT_BITS);
            fmpz_fdiv_q(x, x, P);
            y[i] = fmpz_get_ui(x);      /* t < P, so x < W */
        }

        top = UWORD(1) << (k - 1);
        for (mask = 1; mask < top && res != 0; mask++)
        {
            slong bit = flint_ctz(mask);
            ulong g = mask ^ (mask >> 1);
            int add = (g >> bit) & 1;

            for (j = 0; j < K; j++)
                Y[j] = add ? Y[j] + y[bit * K + j] : Y[j] - y[bit * K + j];

            if (filt)
            {
                pass = 1;
                for (j = 0; j < K && pass; j++)
                    if (Y[j] >= beta[j] && Y[j] <= -beta[j])
                        pass = 0;
                if (!pass)
                    continue;
            }

            /* exact check of the subset g */
            pass = 1;
            for (j = 0; j < K && pass; j++)
            {
                slong b;
                fmpz_zero(acc + j);
                for (b = 0; b < k - 1; b++)
                    if ((g >> b) & 1)
                        fmpz_add(acc + j, acc + j, t + b * K + j);
                fmpz_smod(x, acc + j, P);
                if (fmpz_cmpabs(x, bound + j) >= 0)
                    pass = 0;
                else if (!fmpz_is_zero(x))
                    allzero = 0;
            }
            if (pass)
            {
                res = allzero ? -1 : 0;
                /* many vanishing sums: structural, give up */
                if (++npass > 64)
                    res = 0;
            }
        }
        _fmpz_vec_clear(acc, K);
    }

    for (i = 0; i < k * K; i++)
        fmpz_clear(t + i);
    for (j = 0; j < K; j++)
        fmpz_clear(bound + j);
    fmpz_clear(x); fmpz_clear(e1); fmpz_clear(e2); fmpz_clear(s1); fmpz_clear(s2); fmpz_clear(lk);
    return res;
}

static void
_lift_recombine(fmpz_poly_factor_t final_fac,
            const nmod_poly_factor_t fac, const fmpz_poly_t f, slong exp,
            ulong p, const zassenhaus_prune_t Z, slong cutoff, int use_van_hoeij,
            int classes)
{
    const slong r = fac->num;
    slong i, a, prev, n, target = 0, target_nact, num0;
    int zas = 0, trace_tried = 0, knap_tried = 0;
    double lp = log2((double) p);
    fmpz_t fp, P, N, D;
    fmpz_poly_factor_t lifted;
    slong * link;
    fmpz_poly_t * v, * w;
    ladder_struct L;

    fmpz_init_set_ui(fp, p);
    fmpz_init(P); fmpz_init(N); fmpz_init(D);
    fmpz_poly_factor_init(lifted);
    link = flint_malloc((2 * r - 2) * sizeof(slong));
    v = flint_malloc((2 * r - 2) * sizeof(fmpz_poly_t));
    w = flint_malloc((2 * r - 2) * sizeof(fmpz_poly_t));
    for (i = 0; i < 2 * r - 2; i++)
    {
        fmpz_poly_init(v[i]);
        fmpz_poly_init(w[i]);
    }

    L.fac = fac;
    /* structured inputs (e.g. f(x) even, so that local factors pair up with
       opposite traces) can produce huge numbers of candidates with exactly
       zero trace sum; bound the work spent on proposals */
    L.budget = 1000 + 20 * r;
    L.nfalse = 0;
    L.nrej = 0;
    L.s2 = NULL;
    fmpz_init(L.s2win);
    fmpz_poly_factor_init(L.pend);
    fmpz_init(L.lead);
    fmpz_init(L.g0);
    L.failed = 0;
    L.Z = (Z != NULL && Z->deg == fmpz_poly_degree(f)) ? Z : NULL;
    num0 = final_fac->num;
    fmpz_poly_init(L.g);
    fmpz_poly_set(L.g, f);
    L.active = flint_malloc(r);
    memset(L.active, 1, r);
    L.nact = r;
    nmod_init(&L.q, n_nextprime(UWORD(1) << LADDER_WORD, 0));
    nmod_poly_init_mod(L.gq, L.q);
    _ladder_update(&L);

    /* before any lifting: split by an integer gcd with the reflected or
       reversed polynomial */
    {
    int done;
    done = (!classes && _ladder_symmetry_split(final_fac, &L, p, exp));
    if (done)
        goto cleanup;
    }

    /* one-word precision */
    a = FLINT_MAX(1, (slong) floor(LADDER_WORD / lp));
    /* the word-size start needs p^a < 2^LADDER_WORD (exactly 2^62 for p = 2
       with the floor above) */
    while (a >= 3 && !_pow_below_word(p, a))
        a--;
    prev = (a >= 2 && r >= 2 && _pow_below_word(p, a)) ?
        _fmpz_poly_hensel_start_lift_nmod(lifted, link, v, w, f, fac, a) :
        _fmpz_poly_hensel_start_lift(lifted, link, v, w, f, fac, a);
    fmpz_pow_ui(P, fp, a);

    {
        slong b = (fmpz_bits(P) - 21) / 2;
        if (b >= 4)
        {
            fmpz_one(N); fmpz_mul_2exp(N, N, b); fmpz_set(D, N);
            _test_singles(final_fac, &L, lifted, P, N, D, exp);
            if (L.nact > 2)
                _test_pairs(final_fac, &L, lifted, P, exp);
            if (L.nact > LADDER_TRACE_MIN_R)
                _trace_search(final_fac, &L, lifted, P, exp);
        }
    }

    /* ladder: double precision, testing single factors, until the
       precision of the final method: van Hoeij's starting precision, or
       the Mignotte bound when the remaining cofactor will be recombined by
       Zassenhaus (which then reuses this lift) */
    target_nact = -1;
    while (1)
    {
        slong anew, nb;

        _ladder_flush(&L);
        if (L.failed)
            break;

        n = fmpz_poly_degree(L.g);
        if (L.nact <= 1 || n <= 3)
            break;

        /* the final method and its precision only change when a factor
           has been removed; the bounds are not free (O(len) each) */
        if (L.nact != target_nact)
        {
            slong vh = _van_hoeij_start_bits(L.g, L.nact);
            /* with very few local factors and small degree the subset
               search is trivial and van Hoeij's fixed costs (CLD bounds)
               dominate, even when the coefficients make the Mignotte bound
               much larger */
            zas = !(use_van_hoeij &&
                    (L.nact > LADDER_ZAS_MAX_R || n > LADDER_ZAS_MAX_DEG) &&
                    (L.nact > cutoff ||
                    vh * 4 < FLINT_ABS(fmpz_poly_max_bits(L.g)) + n));
            if (classes && L.nact <= LADDER_KNAP_ZAS_MAX)
                zas = 1;
            target = zas ? _mignotte_bits(L.g) : vh;
            /* when the knapsack will be the final method, lift only to
               the precision its cheapest columns need */
            if (!zas && !classes && L.nact >= LADDER_KNAP_MIN_R &&
                L.nact <= LADDER_KNAP_MAX_R)
            {
                slong need, * cls2, j2, k2;
                fmpz_poly_struct * lv;
                fmpz_t two;
                cls2 = flint_malloc(L.nact * sizeof(slong));
                lv = flint_malloc(L.nact * sizeof(fmpz_poly_struct));
                for (j2 = 0, k2 = 0; j2 < r; j2++)
                    if (L.active[j2])
                        lv[k2++] = lifted->p[j2];
                fmpz_init_set_ui(two, 2);
                _fmpz_poly_factor_knapsack_classes(cls2, L.g, lv, L.nact, two, &need);
                fmpz_clear(two);
                flint_free(cls2);
                flint_free(lv);
                if (L.nact >= 64 && need > 0 && 2 * need < target)
                    target = need;
            }
            target_nact = L.nact;
        }

        /* few leaves and an expensive final precision: lift only far
           enough for the trace certificate first (first power sum, then
           the first two if that fails) */
        if (trace_tried < LADDER_TRACE_CERT_K && L.nact >= 2 &&
            L.nact <= LADDER_TRACE_CERT_MAX)
        {
            slong K = trace_tried + 1;
            slong tb = _trace_cert_bits(&L, K);
            /* below the final precision, or a moderate excess over a
               van Hoeij / knapsack start (whose fixed costs dominate for
               few leaves) */
            int try_cert = (10 * tb < 9 * target || (!zas && tb <= 8 * target + 512));

            /* beyond 12 leaves the subset enumeration is
               still cheap, but a reducible input (where the certificate
               fails) should not pay for extra lifting: only lift to tb if
               the final method (knapsack: its estimated need) goes that
               far anyway */
            if (try_cert && L.nact > 12 && 10 * tb >= 9 * target)
            {
                slong need = 0;
                if (!zas && !classes && L.nact >= LADDER_KNAP_MIN_R)
                {
                    slong * cls2, j2, k2;
                    fmpz_poly_struct * lv;
                    fmpz_t two;
                    cls2 = flint_malloc(L.nact * sizeof(slong));
                    lv = flint_malloc(L.nact * sizeof(fmpz_poly_struct));
                    for (j2 = 0, k2 = 0; j2 < r; j2++)
                        if (L.active[j2])
                            lv[k2++] = lifted->p[j2];
                    fmpz_init_set_ui(two, 2);
                    _fmpz_poly_factor_knapsack_classes(cls2, L.g, lv, L.nact, two, &need);
                    fmpz_clear(two);
                    flint_free(cls2);
                    flint_free(lv);
                }
                if (tb > need)
                    try_cert = 0;
            }

            if (try_cert)
            {
                if ((slong) fmpz_bits(P) >= tb)
                {
                    int tc;
                    trace_tried = K;
                    tc = _trace_certify(&L, lifted, P, K);
                    if (tc == 0)
                        trace_tried = LADDER_TRACE_CERT_K;
                    if (tc == 1)
                    {
                        fmpz_poly_factor_insert(final_fac, L.g, exp);
                        goto cleanup;
                    }
                    continue;
                }
                else
                {
                    /* in one call (its internal Newton chain ends exactly
                       at the target, whereas doubling steps can end with a
                       nearly full step for a few bits) */
                    slong tb2 = tb, a2;
                    /* the final method needs not much more: lift there at
                       once (the certificate works at any higher precision) */
                    if (!zas && target > tb && 5 * tb >= 4 * target)
                        tb2 = target;
                    a2 = (slong) ceil(tb2 / lp);
                    if (a2 <= a)
                        a2 = a + 1;
                    prev = _fmpz_poly_hensel_continue_lift(lifted, link, v, w, f, prev, a, a2, fp);
                    a = a2;
                    fmpz_pow_ui(P, fp, a);
                    continue;
                }
            }
            else
                trace_tried = LADDER_TRACE_CERT_K;
        }

        if ((slong) fmpz_bits(P) >= target)
            break;

        anew = FLINT_MIN(2 * a, (slong) ceil(target / lp));
        if (anew <= a)
            anew = a + 1;

        prev = _fmpz_poly_hensel_continue_lift(lifted, link, v, w, f, prev, a, anew, fp);
        a = anew;
        fmpz_pow_ui(P, fp, a);

        if (L.nact > 2 || (classes && L.nact == 2))
        {
            fmpz_fdiv_q_2exp(N, P, 1);
            fmpz_sqrt(N, N);
            nb = fmpz_bits(N) - 10;
            fmpz_one(N); fmpz_mul_2exp(N, N, nb); fmpz_set(D, N);
            _test_singles(final_fac, &L, lifted, P, N, D, exp);
            if (L.nact > LADDER_TRACE_MIN_R)
                _trace_search_z(final_fac, &L, lifted, P, exp);
        }
    }

    _ladder_flush(&L);

    n = fmpz_poly_degree(L.g);

    if (L.failed)
    {
        /* a provisionally accepted candidate was no factor (this needs a
           false positive modulo the word prime q): start again */
        final_fac->num = num0;
        fmpz_poly_factor_van_hoeij(final_fac, fac, f, exp, p);
    }
    else if (n <= 0)
    {
        /* nothing left (cannot happen for squarefree f, kept for safety) */
    }
    else if (L.nact == 1 || (L.nact < r && _degrees_certify_irreducible(&L, n)))
    {
        /* one local factor left, or no admissible degree for a proper
           factor: the cofactor is irreducible */
        fmpz_poly_factor_insert(final_fac, L.g, exp);
    }
    else if (n <= 3)
    {
        if (n < 2)
            fmpz_poly_factor_insert(final_fac, L.g, exp);
        else if (n == 2)
            _fmpz_poly_factor_quadratic(final_fac, L.g, exp);
        else
            _fmpz_poly_factor_cubic(final_fac, L.g, exp);
    }
    else if (L.nact < r && fmpz_is_one(fmpz_poly_lead(L.g)) &&
             _fmpz_poly_factor_is_radical_sum(L.g))
    {
        /* the cofactor is a certified irreducible radical sum */
        fmpz_poly_factor_insert(final_fac, L.g, exp);
    }
    else if (!zas && !classes && L.nact >= LADDER_KNAP_MIN_R &&
             L.nact <= LADDER_KNAP_MAX_R && (knap_tried = 1) &&
             _ladder_knapsack_t(final_fac, &L, lifted, link, v, w, &prev, &a, P,
                              f, exp, p, cutoff, use_van_hoeij))
    {
        /* solved by one word-size knapsack lattice reduction */
    }
    else if (!zas)
    {
        /* hand the remaining local factors to van Hoeij; if nothing was
           removed, our lift (and Hensel tree) is the one it would compute */
        nmod_poly_factor_t fac2;
        ulong p2;

        nmod_poly_factor_init(fac2);
        int better;
        better = (L.nact >= LADDER_REPRIME_MIN_R &&
            fmpz_poly_degree(L.g) >= LADDER_REPRIME_MIN_DEG &&
            _ladder_better_prime(fac2, &p2, L.g, p, L.nact));
        if (better)
        {
            /* also when the searches removed a few factors: the cost of
               van Hoeij depends on the number of remaining local factors */
            fmpz_poly_factor_van_hoeij(final_fac, fac2, L.g, exp, p2);
        }
        else if (L.nact == r)
        {
            /* a failed knapsack attempt may have stopped the lift below
               the van Hoeij start, where its reduction is much slower */
            if (knap_tried && L.nact > LADDER_KNAP_OLD_MAX_R)
            {
                slong anew = (slong) ceil(_van_hoeij_start_bits(L.g, L.nact) / lp);
                if (anew > a)
                {
                    prev = _fmpz_poly_hensel_continue_lift(lifted, link, v, w, f, prev, a, anew, fp);
                    a = anew;
                }
            }
            _fmpz_poly_factor_van_hoeij_with_lift(final_fac, fac, f, exp, p,
                                                  lifted, link, v, w, prev, a);
        }
        else
        {
            nmod_poly_factor_t rest;

            nmod_poly_factor_init(rest);
            for (i = 0; i < r; i++)
                if (L.active[i])
                    nmod_poly_factor_insert(rest, fac->p + i, 1);
            fmpz_poly_factor_van_hoeij(final_fac, rest, L.g, exp, p);
            nmod_poly_factor_clear(rest);
        }
        nmod_poly_factor_clear(fac2);
    }
    else
    {
        /* Zassenhaus recombination on our own lift, which now has at least
           the Mignotte precision for the remaining cofactor */
        fmpz_poly_factor_t lf;

        fmpz_poly_factor_init(lf);
        for (i = 0; i < r; i++)
            if (L.active[i])
                fmpz_poly_factor_insert(lf, lifted->p + i, 1);
        if (L.nact == r && L.Z != NULL)
            fmpz_poly_factor_zassenhaus_recombination_with_prune(final_fac,
                                                         lf, L.g, P, exp, L.Z);
        else
            fmpz_poly_factor_zassenhaus_recombination(final_fac,
                                                         lf, L.g, P, exp);
        fmpz_poly_factor_clear(lf);
    }

cleanup:
    for (i = 0; i < 2 * r - 2; i++)
    {
        fmpz_poly_clear(v[i]);
        fmpz_poly_clear(w[i]);
    }
    flint_free(v); flint_free(w); flint_free(link);
    fmpz_poly_factor_clear(lifted);
    fmpz_poly_clear(L.g);
    fmpz_clear(L.s2win);
    fmpz_poly_factor_clear(L.pend);
    fmpz_clear(L.lead);
    fmpz_clear(L.g0);
    flint_free(L.active);
    nmod_poly_clear(L.gq);
    fmpz_clear(fp); fmpz_clear(P); fmpz_clear(N); fmpz_clear(D);
}
