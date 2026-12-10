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
#include <string.h>
#include "ulong_extras.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "arb.h"
#include "acb.h"
#include "ecpp/impl.h"

/*
    Decomposition of the class field of a class invariant u as a tower.

    Let Cl be the class group of D, t the number of prime discriminants
    p_1*, ..., p_t* dividing D, and A_0 = Cl^2 the principal genus, of
    index 2^(t-1). Choose a chain A_0 > A_1 > ... > A_s = 1 with prime
    indices l_0, ..., l_(s-1), generators g_1, ..., g_s (A_i = <g_(i+1),
    ..., g_s>) and genus representatives r_gamma. Every class is then
    uniquely r_gamma g_1^(e_1) ... g_s^(e_s), and the cosets of A_i are
    indexed by (gamma, e_1, ..., e_i).

    Let theta_i be the sum of the conjugates of u^(k_i) over a coset of
    A_i (k_s = 1, so theta_s = u). The polynomial of level i is
    P_i(X) = prod (X - theta_(i+1)) over the cosets of A_(i+1) contained in
    a coset of A_i; its coefficients lie in the fixed field L_i of A_i.

    An element F of L_i (i >= 1) is represented through
    F = delta(theta_i) / P_(i-1)'(theta_i), where the coefficients of
    delta(X) = sum_sigma sigma(F) prod_(sigma' != sigma) (X - sigma'(theta_i))
    lie in L_(i-1) and are algebraic integers when F is. Elements of
    L_0 that are real lie in the real genus field, with basis
    e_S = prod_(i in S) sqrt(p_i*) over the subsets S with an even number
    of negative p_i*; the coordinates c_S satisfy 2^t c_S in Z and are
    obtained from the conjugates (indexed by the genera) by a
    Walsh-Hadamard transform with the genus characters.

    Modulo N, sqrt(p_i*) maps to the known square roots, the level
    polynomials are evaluated one after the other, and one root of each
    (of prime degree l_i) is found; the last root is the image of u.
*/

void
ecpp_tower_init(ecpp_tower_t T)
{
    T->data = NULL;
    T->data_len = 0;
    T->sub = NULL;
    T->nlevels = 0;
    T->h = 0;
    T->radicals = 0;
}

void
ecpp_tower_clear(ecpp_tower_t T)
{
    if (T->data != NULL)
        _fmpz_vec_clear(T->data, T->data_len);
    flint_free(T->sub);
}

/* size of a node (element representation) at level i */
static slong
_node_size(const ecpp_tower_struct * T, int i)
{
    slong s = T->ngenus;
    int j;
    for (j = 0; j < i; j++)
        s *= T->deg[j];
    return s;
}

/* Numerical part ************************************************************/

typedef struct
{
    const ecpp_tower_struct * T;
    slong prec;
    acb_ptr esinv;      /* 2 / e_S for the WHT, per S */
    int * chi;          /* chi[S * ngenus + gamma] = +-1 */
    acb_ptr * theta;    /* theta[i] for i = 1..s (theta[0] unused) */
    acb_ptr * polys;    /* polys[i]: level i polynomials, n_i * l_i coeffs */
    slong * ncos;       /* number of cosets at level i */
    fmpz * out;
    int ok;
    int estimate;       /* only record magnitudes */
    slong maxmag;       /* log2 of the largest intermediate value */
}
_hecke_t;

static void
_record_mag(_hecke_t * H, const acb_t z)
{
    slong e;
    e = arf_abs_bound_lt_2exp_si(arb_midref(acb_realref(z)));
    if (e != -ARF_PREC_EXACT && e > H->maxmag) H->maxmag = e;
    e = arf_abs_bound_lt_2exp_si(arb_midref(acb_imagref(z)));
    if (e != -ARF_PREC_EXACT && e > H->maxmag) H->maxmag = e;
}

/* level 0: genus WHT */
static void
_hecke_leaf(_hecke_t * H, acb_srcptr F, fmpz * out)
{
    slong ng = H->T->ngenus, S, g;
    acb_t s;
    arb_t im;

    acb_init(s);
    arb_init(im);

    for (g = 0; g < ng; g++)
        _record_mag(H, F + g);

    if (H->estimate)
    {
        acb_clear(s);
        arb_clear(im);
        return;
    }

    for (S = 0; S < ng; S++)
    {
        acb_zero(s);
        for (g = 0; g < ng; g++)
        {
            if (H->chi[S * ng + g] > 0)
                acb_add(s, s, F + g, H->prec);
            else
                acb_sub(s, s, F + g, H->prec);
        }
        acb_mul(s, s, H->esinv + S, H->prec);

        if (!arb_contains_zero(acb_imagref(s)) ||
            !arb_get_unique_fmpz(out + S, acb_realref(s)))
        {
            H->ok = 0;
            fmpz_zero(out + S);
        }
    }

    acb_clear(s);
    arb_clear(im);
}

/* F is a function on the cosets of level i; write its representation */
static void
_hecke_reduce(_hecke_t * H, acb_srcptr F, int i, fmpz * out)
{
    const ecpp_tower_struct * T = H->T;
    slong l, nc, c, e, k, sz;
    acb_ptr delta, q;
    acb_srcptr P, th;

    if (!H->ok)
        return;

    if (i == 0)
    {
        _hecke_leaf(H, F, out);
        return;
    }

    l = T->deg[i - 1];
    nc = H->ncos[i - 1];
    sz = _node_size(T, i - 1);

    /* delta[k * nc + c] */
    delta = _acb_vec_init(l * nc);
    q = _acb_vec_init(l);

    for (c = 0; c < nc; c++)
    {
        P = H->polys[i - 1] + c * l;     /* monic, l coefficients stored */
        th = H->theta[i] + c * l;

        for (e = 0; e < l; e++)
        {
            /* q = P(X) / (X - th[e]) by synthetic division */
            acb_one(q + l - 1);
            for (k = l - 1; k >= 1; k--)
            {
                acb_mul(q + k - 1, q + k, th + e, H->prec);
                acb_add(q + k - 1, q + k - 1, P + k, H->prec);
            }
            for (k = 0; k < l; k++)
                acb_addmul(delta + k * nc + c, q + k, F + c * l + e, H->prec);
        }
    }

    for (k = 0; k < l * nc; k++)
        _record_mag(H, delta + k);

    for (k = 0; k < l && H->ok; k++)
        _hecke_reduce(H, delta + k * nc, i - 1, out + k * sz);

    _acb_vec_clear(delta, l * nc);
    _acb_vec_clear(q, l);
}

/*
    Radical data for the level i of prime degree l (Hanrot-Morain). Let
    tau generate the Galois group of the level: within each coset c,
    tau maps the root theta(c, e) to theta(c, e + 1). With zeta a primitive
    l-th root of unity, the Lagrange resolvents R_k = sum_e zeta^(k e)
    theta_e satisfy tau(R_k) = zeta^-k R_k, so that A = R_1^l and
    C_k = R_k R_1^(l-k) (2 <= k < l) are fixed by tau: they lie in
    L_i (x) Q(zeta) and can be written sum_(j=1)^(l-1) alpha_j zeta^j with
    alpha_j in L_i. Their conjugates X^(g)(c) (zeta -> zeta^g) are computed
    numerically, and l alpha_j = sum_(g=1)^(l-1) X^(g) (zeta^(-g j) - 1).
    Complex conjugation maps alpha_j(c) to alpha_(l-j)(conj c), so we store
    the elements alpha_j + alpha_(l-j) and sqrt(D) (alpha_j - alpha_(l-j))
    (times l) of L_i, which have real genus coordinates. Modulo N, one
    l-th root r of A gives R_1 = r, R_k = C_k r^k / A, and the root
    theta_0 = (R_0 + ... + R_(l-1)) / l with R_0 = minus the coefficient
    of x^(l-1).
*/
static void
_radical_data(_hecke_t * H, slong i, slong prec)
{
    const ecpp_tower_struct * T = H->T;
    slong l = T->deg[i], nc = H->ncos[i], sz = _node_size(T, i);
    slong c, e, g, x, m, jj, p;
    acb_ptr zp, R, Rp, F, alpha;
    acb_t X, sqrtD, t;
    fmpz * out = H->out + T->rad_offset[i];

    zp = _acb_vec_init(l);
    R = _acb_vec_init(l);
    Rp = _acb_vec_init(l * l);              /* Rp[g * l + p] = R_g^p */
    alpha = _acb_vec_init(l * l);           /* alpha[x * l + m] */
    F = _acb_vec_init((l - 1) * (l - 1) * nc);
    acb_init(X);
    acb_init(sqrtD);
    acb_init(t);

    for (e = 0; e < l; e++)
    {
        acb_unit_root(zp + e, l, prec);
        acb_pow_ui(zp + e, zp + e, e, prec);
    }

    /* sqrt(D) as the product of the principal square roots of the p_j*,
       consistently with the basis e_S */
    acb_one(sqrtD);
    for (e = 0; e < T->t; e++)
    {
        acb_set_si(t, T->pd[e]);
        acb_sqrt(t, t, prec);
        acb_mul(sqrtD, sqrtD, t, prec);
    }

    for (c = 0; c < nc; c++)
    {
        acb_srcptr th = H->theta[i + 1] + c * l;

        for (g = 0; g < l; g++)
        {
            acb_zero(R + g);
            for (e = 0; e < l; e++)
                acb_addmul(R + g, zp + ((g * e) % l), th + e, prec);
            acb_one(Rp + g * l);
            for (p = 1; p < l; p++)
                acb_mul(Rp + g * l + p, Rp + g * l + p - 1, R + g, prec);
        }

        _acb_vec_zero(alpha, l * l);
        for (x = 1; x < l; x++)
        {
            for (g = 1; g < l; g++)
            {
                /* X^(g) = R_(g x) R_g^(l - x) */
                acb_mul(X, R + ((g * x) % l), Rp + g * l + (l - x), prec);
                for (m = 1; m < l; m++)
                {
                    acb_sub_ui(t, zp + ((l - (g * m) % l) % l), 1, prec);
                    acb_addmul(alpha + x * l + m, X, t, prec);
                }
            }

            for (jj = 1; 2 * jj < l; jj++)
            {
                acb_ptr f1 = F + (((x - 1) * (l - 1) + 2 * (jj - 1)) * nc);
                acb_ptr f2 = f1 + nc;
                acb_add(f1 + c, alpha + x * l + jj, alpha + x * l + (l - jj), prec);
                acb_sub(t, alpha + x * l + jj, alpha + x * l + (l - jj), prec);
                acb_mul(f2 + c, t, sqrtD, prec);
            }
        }
    }

    for (x = 0; x < (l - 1) * (l - 1) && H->ok; x++)
        _hecke_reduce(H, F + x * nc, i, out + x * sz);

    _acb_vec_clear(zp, l);
    _acb_vec_clear(R, l);
    _acb_vec_clear(Rp, l * l);
    _acb_vec_clear(alpha, l * l);
    _acb_vec_clear(F, (l - 1) * (l - 1) * nc);
    acb_clear(X);
    acb_clear(sqrtD);
    acb_clear(t);
}

/* Group structure ***********************************************************/

typedef struct
{
    ecpp_clgrp_struct * G;
    slong * gens;
    int * degs;
    slong * map;    /* coordinate index -> form index */
    slong pos;
}
_fill_t;

static void
_fill(_fill_t * W, int j, int s, slong x)
{
    slong y = x, e;

    if (j == s)
    {
        W->map[W->pos++] = x;
        return;
    }

    for (e = 0; e < W->degs[j]; e++)
    {
        _fill(W, j + 1, s, y);
        if (e + 1 < W->degs[j])
            y = ecpp_clgrp_mul(W->G, y, W->gens[j]);
    }
}

/* Main computation **********************************************************/

static int
_tower_compute_prec(ecpp_tower_t T, ecpp_clgrp_t G, const slong * map,
    int estimate, slong * maxmag, slong prec, double * maxbits)
{
    slong h = T->h, ng = T->ngenus, i, j, x, c, e, k, g;
    int s = T->nlevels, t = T->t;
    acb_ptr u, tmp;
    _hecke_t H;
    int ok = 1;

    u = _acb_vec_init(h);
    tmp = _acb_vec_init(1);

    /*
        Values of the conjugates, in coordinate order. Since u(tau_0) is
        real, complex conjugation maps the conjugate of a class to that of
        the inverse class, so only one value per pair {x, x^-1} is computed
        (an error here would make the rounding below fail).
    */
    {
        slong * pos = flint_malloc(h * sizeof(slong));
        int * done = flint_calloc(h, sizeof(int));

        for (i = 0; i < h; i++)
            pos[map[i]] = i;

        for (i = 0; i < h; i++)
        {
            slong f = map[i], fi;
            if (done[f])
                continue;
            ecpp_invariant_eval(u + i, &T->inv, G->forms + f, T->D, prec);
            done[f] = 1;
            fi = ecpp_clgrp_inv(G, f);
            if (!done[fi])
            {
                acb_conj(u + pos[fi], u + i);
                done[fi] = 1;
            }
        }

        flint_free(pos);
        flint_free(done);
    }

    *maxbits = 0;

    H.T = T;
    H.prec = prec;
    H.ok = 1;
    H.estimate = estimate;
    H.maxmag = 0;
    H.out = T->data;
    for (i = 0; i < h; i++)
        _record_mag(&H, u + i);
    H.ncos = flint_malloc((s + 1) * sizeof(slong));
    H.theta = flint_malloc((s + 1) * sizeof(acb_ptr));
    H.polys = flint_malloc((s + 1) * sizeof(acb_ptr));

    H.ncos[0] = ng;
    for (i = 1; i <= s; i++)
        H.ncos[i] = H.ncos[i - 1] * T->deg[i - 1];

    /* theta_s = u; theta_i = sums of powers */
    for (i = 0; i <= s; i++)
        H.theta[i] = NULL;
    if (s > 0)
    {
        H.theta[s] = u;
        for (i = s - 1; i >= 1; i--)
        {
            slong ki;
            acb_ptr pw = _acb_vec_init(h);

            H.theta[i] = _acb_vec_init(H.ncos[i]);

            for (ki = 1; ki <= 6; ki++)
            {
                /* theta_i[c] = sum over the coset of u^ki */
                slong blk = h / H.ncos[i], cc;
                int distinct = 1;

                for (x = 0; x < h; x++)
                    acb_pow_ui(pw + x, u + x, ki, prec);
                for (cc = 0; cc < H.ncos[i]; cc++)
                {
                    acb_zero(H.theta[i] + cc);
                    for (x = 0; x < blk; x++)
                        acb_add(H.theta[i] + cc, H.theta[i] + cc, pw + cc * blk + x, prec);
                }

                /* distinct within cosets of level i - 1 */
                for (cc = 0; cc < H.ncos[i - 1] && distinct; cc++)
                {
                    slong l = T->deg[i - 1], e1, e2;
                    for (e1 = 0; e1 < l && distinct; e1++)
                        for (e2 = e1 + 1; e2 < l && distinct; e2++)
                            if (acb_overlaps(H.theta[i] + cc * l + e1, H.theta[i] + cc * l + e2))
                                distinct = 0;
                }

                if (distinct || estimate)
                {
                    break;
                }
            }

            _acb_vec_clear(pw, h);

            if (ki > 6)
            {
                ok = (prec >= 128) ? -1 : 0;
                goto cleanup;
            }
        }

        /* u itself must be distinct within cosets of A_(s-1) */
        {
            slong l = T->deg[s - 1], e1, e2;
            for (c = 0; c < H.ncos[s - 1] && ok; c++)
                for (e1 = 0; e1 < l && ok; e1++)
                    for (e2 = e1 + 1; e2 < l && ok; e2++)
                        if (!estimate && acb_overlaps(u + c * l + e1, u + c * l + e2))
                            ok = 0;
            if (!ok)
            {
                ok = (prec >= 128) ? -1 : 0;
                goto cleanup;
            }
        }
    }

    /* level polynomials: polys[i] has, for each coset c of level i, the
       l_i low coefficients of prod (X - theta_(i+1)) */
    for (i = 0; i < s; i++)
    {
        slong l = T->deg[i];
        acb_ptr pol = _acb_vec_init(l + 1);

        H.polys[i] = _acb_vec_init(H.ncos[i] * l);
        for (c = 0; c < H.ncos[i]; c++)
        {
            _acb_vec_zero(pol, l + 1);
            acb_one(pol + 0);
            for (e = 0; e < l; e++)
            {
                acb_srcptr th = H.theta[i + 1] + c * l + e;
                /* pol holds coefficients of degree 0..e (monic of degree e);
                   new[k] = old[k-1] - th * old[k] */
                for (k = e + 1; k >= 0; k--)
                {
                    acb_mul(tmp, pol + k, th, prec);
                    if (k > 0)
                        acb_sub(pol + k, pol + k - 1, tmp, prec);
                    else
                        acb_neg(pol + k, tmp);
                }
            }
            for (k = 0; k < l; k++)
                acb_set(H.polys[i] + c * l + k, pol + k);
        }
        _acb_vec_clear(pol, l + 1);
    }

    /* genus characters and 2 / e_S */
    {
        slong nS = 0, sub;

        H.chi = flint_malloc(ng * ng * sizeof(int));
        H.esinv = _acb_vec_init(ng);

        for (sub = 0; sub < (WORD(1) << t); sub++)
        {
            int nneg = 0;
            acb_t es, sq;

            for (j = 0; j < t; j++)
                if ((sub >> j) & 1)
                    nneg += (T->pd[j] < 0);
            if (nneg % 2 != 0)
                continue;

            acb_init(es);
            acb_init(sq);
            acb_one(es);
            for (j = 0; j < t; j++)
            {
                if ((sub >> j) & 1)
                {
                    acb_set_si(sq, T->pd[j]);
                    acb_sqrt(sq, sq, prec);
                    acb_mul(es, es, sq, prec);
                }
            }
            /* 2^t c_S = 2 sum chi F / e_S */
            acb_inv(es, es, prec);
            acb_mul_2exp_si(H.esinv + nS, es, 1);
            acb_clear(es);
            acb_clear(sq);

            for (g = 0; g < ng; g++)
            {
                int v = 1;
                for (j = 0; j < t; j++)
                {
                    if ((sub >> j) & 1)
                    {
                        int cj;
                        if (j < t - 1)
                            cj = ((g >> j) & 1) ? -1 : 1;
                        else
                        {
                            int jj;
                            cj = 1;
                            for (jj = 0; jj < t - 1; jj++)
                                if ((g >> jj) & 1)
                                    cj = -cj;
                        }
                        v *= cj;
                    }
                }
                H.chi[nS * ng + g] = v;
            }

            T->sub[nS] = sub;
            nS++;
        }

        if (nS != ng)
            flint_throw(FLINT_ERROR, "ecpp_tower: genus count mismatch\n");
    }

    /* representations */
    {
        slong pos = 0;

        if (s == 0)
        {
            _hecke_reduce(&H, u, 0, T->data);
            pos = ng;
        }
        else
        {
            for (i = 0; i < s && H.ok; i++)
            {
                slong l = T->deg[i], nc = H.ncos[i], sz = _node_size(T, i);
                acb_ptr F = _acb_vec_init(nc);

                for (k = 0; k < l && H.ok; k++)
                {
                    for (c = 0; c < nc; c++)
                        acb_set(F + c, H.polys[i] + c * l + k);
                    _hecke_reduce(&H, F, i, T->data + pos);
                    pos += sz;
                }

                _acb_vec_clear(F, nc);
            }

            for (i = 0; i < s && H.ok; i++)
            {
                if (T->rad_offset[i] < 0)
                    continue;
                if (T->rad_offset[i] != pos)
                    flint_throw(FLINT_ERROR, "ecpp_tower: radical offset mismatch\n");
                _radical_data(&H, i, prec);
                pos += (T->deg[i] - 1) * (T->deg[i] - 1) * _node_size(T, i);
            }
        }

        if (pos != T->data_len && H.ok)
            flint_throw(FLINT_ERROR, "ecpp_tower: size mismatch\n");
    }

    ok = H.ok;
    *maxmag = H.maxmag;

    if (ok && !estimate)
    {
        double mb = 0;
        for (i = 0; i < T->data_len; i++)
            mb = FLINT_MAX(mb, (double) fmpz_bits(T->data + i));
        *maxbits = mb;
    }

    flint_free(H.chi);
    _acb_vec_clear(H.esinv, ng);
    for (i = 0; i < s; i++)
        _acb_vec_clear(H.polys[i], H.ncos[i] * T->deg[i]);

cleanup:
    for (i = 1; i < s; i++)
        if (H.theta[i] != NULL)
            _acb_vec_clear(H.theta[i], H.ncos[i]);
    flint_free(H.theta);
    flint_free(H.polys);
    flint_free(H.ncos);
    _acb_vec_clear(u, h);
    _acb_vec_clear(tmp, 1);
    return ok;
}

/* measured: a loss at 2048 bits, about break-even at 3300 bits */
slong ecpp_radical_min_bits = 4000;

int
ecpp_tower_compute(ecpp_tower_t T, slong D, int radicals)
{
    ecpp_clgrp_t G;
    slong h, i, j, x, d, ng, sz;
    int t, s, ok = 0;
    slong * gidx, * gens_bu, * map, * reps;
    int * degs_bu;
    char * inA;
    slong * Alist;
    slong Alen;
    double H_est;
    slong prec;
    int direct;

    T->D = D;
    ecpp_clgrp_init(G, D);
    h = G->h;
    T->h = h;

    /* prime discriminants dividing D, in table order */
    t = 0;
    {
        slong rem = D;
        for (i = 0; i < ECPP_PRIME_DISC_MAX && rem != 1; i++)
        {
            slong pd = ecpp_prime_disc(i);
            if (rem % pd == 0)
            {
                slong q = rem / pd;
                /* q must again be a discriminant (or 1) */
                if (q == 1 || ((q % 4 == 0 || q % 4 == 1 || q % 4 == -3) && q != 0))
                {
                    if ((pd == -4 || pd == 8 || pd == -8) && (q % 2 == 0))
                        continue;
                    T->pd[t++] = pd;
                    rem = q;
                }
            }
        }
        if (rem != 1 || t > 12)
        {
            ecpp_clgrp_clear(G);
            return 0;
        }
    }
    T->t = t;
    ng = WORD(1) << (t - 1);
    T->ngenus = ng;

    if (h % ng != 0)
    {
        ecpp_clgrp_clear(G);
        return 0;
    }
    d = h / ng;

    ecpp_invariant_choose(&T->inv, D);

    /* genus of each form */
    gidx = flint_malloc(h * sizeof(slong));
    reps = flint_malloc(ng * sizeof(slong));
    for (i = 0; i < ng; i++)
        reps[i] = -1;
    for (x = 0; x < h; x++)
    {
        slong g = 0;
        for (j = 0; j < t - 1; j++)
            if (ecpp_qf_genus_char(G->forms + x, T->pd[j]) < 0)
                g |= (WORD(1) << j);
        gidx[x] = g;
        if (reps[g] == -1)
            reps[g] = x;
    }

    /* chain in A_0, bottom-up */
    inA = flint_calloc(h, 1);
    Alist = flint_malloc(h * sizeof(slong));
    gens_bu = flint_malloc(64 * sizeof(slong));
    degs_bu = flint_malloc(64 * sizeof(int));
    inA[0] = 1;
    Alist[0] = 0;
    Alen = 1;
    s = 0;

    while (Alen < d)
    {
        slong y = -1, z, k, l, g, a, e, cur;
        n_factor_t fac;

        for (x = 0; x < h; x++)
            if (gidx[x] == 0 && !inA[x])
            {
                y = x;
                break;
            }
        if (y < 0)
            break;

        /* order of y modulo the current subgroup */
        z = y;
        k = 1;
        while (!inA[z])
        {
            z = ecpp_clgrp_mul(G, z, y);
            k++;
        }

        n_factor_init(&fac);
        n_factor(&fac, k, 1);
        l = fac.p[0];
        /* prefer the largest prime factor at the bottom (cheap levels on top) */
        for (i = 0; i < fac.num; i++)
            l = FLINT_MAX(l, (slong) fac.p[i]);

        g = y;
        for (i = 1; i < k / l; i++)
            g = ecpp_clgrp_mul(G, g, y);

        /* new subgroup = union of g^e * A */
        cur = Alen;
        for (a = 0; a < cur; a++)
        {
            slong w = Alist[a];
            for (e = 1; e < l; e++)
            {
                w = ecpp_clgrp_mul(G, w, g);
                if (inA[w])
                    flint_throw(FLINT_ERROR, "ecpp_tower: chain error\n");
                inA[w] = 1;
                Alist[Alen++] = w;
            }
        }

        gens_bu[s] = g;
        degs_bu[s] = l;
        s++;
    }

    if (Alen != d)
        goto cleanup;

    T->nlevels = s;
    {
        _fill_t W;
        slong gg;

        /* top-down order */
        for (i = 0; i < s; i++)
            T->deg[i] = degs_bu[s - 1 - i];

        W.G = G;
        W.gens = flint_malloc((s + 1) * sizeof(slong));
        W.degs = flint_malloc((s + 1) * sizeof(int));
        for (i = 0; i < s; i++)
        {
            W.gens[i] = gens_bu[s - 1 - i];
            W.degs[i] = T->deg[i];
        }
        map = flint_malloc(h * sizeof(slong));
        W.map = map;
        W.pos = 0;
        for (gg = 0; gg < ng; gg++)
        {
            if (reps[gg] < 0)
            {
                flint_free(W.gens);
                flint_free(W.degs);
                flint_free(map);
                goto cleanup;
            }
            _fill(&W, 0, s, reps[gg]);
        }
        flint_free(W.gens);
        flint_free(W.degs);

        /* sanity check: bijection, and genus consistency */
        {
            char * seen = flint_calloc(h, 1);
            int bad = 0;
            for (i = 0; i < h; i++)
            {
                if (seen[map[i]] || gidx[map[i]] != i / d)
                    bad = 1;
                seen[map[i]] = 1;
            }
            flint_free(seen);
            if (bad)
                flint_throw(FLINT_ERROR, "ecpp_tower: coordinate error\n");
        }
    }

    /* data layout */
    sz = 0;
    if (s == 0)
        sz = ng;
    else
        for (i = 0; i < s; i++)
            sz += T->deg[i] * _node_size(T, i);
    for (i = 0; i < 64; i++)
        T->rad_offset[i] = -1;
    T->radicals = radicals;
    for (i = 0; i < s; i++)
    {
        if (radicals && T->deg[i] >= ECPP_RADICAL_MIN_DEG && T->deg[i] <= ECPP_RADICAL_MAX_DEG)
        {
            T->rad_offset[i] = sz;
            sz += (T->deg[i] - 1) * (T->deg[i] - 1) * _node_size(T, i);
        }
    }
    T->data_len = sz;
    T->data = _fmpz_vec_init(sz);
    T->sub = flint_calloc(ng, sizeof(slong));

    /* precision estimate: log|u| is about pi sqrt|D| / (a r) for the form
       (a, b, c), r being the height ratio of the invariant */
    H_est = 0;
    for (x = 0; x < h; x++)
        H_est += 3.14159265358979 * sqrt((double) -D) / (G->forms[x].a *
                    ecpp_invariant_height_factor(&T->inv));
    H_est = H_est * 1.4426950408889634 + h;

    /*
        For small towers, skip the magnitude estimate and try a precision
        from H_est directly (the magnitudes found by the estimate are at
        most 0.8 H_est + 10 bits for 94% of |D| < 2000); this saves about a
        third of the time when it succeeds.
    */
    direct = (H_est < 1000 && !radicals);

    for (i = 0; i < 8; i++)
    {
        double maxbits;
        slong maxmag;
        int r;

        if (i == 0)
        {
            if (direct)
            {
                prec = (slong) (0.8 * H_est) + 2 * t + 2 * FLINT_BIT_COUNT(h) + 50;
            }
            else
            {
                /* low precision pass to find the magnitudes */
                slong p0 = 64 + (slong) (0.02 * H_est);
                _tower_compute_prec(T, G, map, 1, &maxmag, p0, &maxbits);
                prec = maxmag + 2 * t + 2 * FLINT_BIT_COUNT(h) + 40;
            }
        }

        r = _tower_compute_prec(T, G, map, 0, &maxmag, prec, &maxbits);

        if (r == 1)
        {
            if (ecpp_verbose >= 3)
                flint_printf("tower D = %wd: h = %wd, t = %d, levels = %d, inv = (%d,%d,%d,%d), prec %wd, max data bits %.0f\n",
                    D, h, t, s, T->inv.type, T->inv.i, T->inv.e, T->inv.k, prec, maxbits);
            ok = 1;
            break;
        }

        if (r == -1)
        {
            /* the invariant does not generate the class field: use j */
            if (T->inv.type == ECPP_INV_J)
                break;
            T->inv.type = ECPP_INV_J;
            T->inv.i = 0;
            T->inv.e = 1;
            T->inv.k = 0;
            T->inv.sqrtD = 0;
            H_est = 0;
            for (x = 0; x < h; x++)
                H_est += 3.14159265358979 * sqrt((double) -D) / G->forms[x].a;
            H_est = H_est * 1.4426950408889634 + h;
            i = -1;     /* redo the estimate */
            continue;
        }

        if (direct && i == 0)
        {
            /* the direct guess was too low: estimate the magnitudes */
            direct = 0;
            i = -1;
            continue;
        }

        prec = prec * 2;
    }

    flint_free(map);

cleanup:
    flint_free(gidx);
    flint_free(reps);
    flint_free(inA);
    flint_free(Alist);
    flint_free(gens_bu);
    flint_free(degs_bu);
    ecpp_clgrp_clear(G);
    return ok;
}

/* Cache *********************************************************************/

typedef struct
{
    slong D;
    ecpp_tower_struct * T;      /* NULL if the computation failed */
}
_tower_cache_entry;

FLINT_TLS_PREFIX _tower_cache_entry * _ecpp_tower_cache = NULL;
FLINT_TLS_PREFIX slong _ecpp_tower_cache_len = 0;
FLINT_TLS_PREFIX slong _ecpp_tower_cache_alloc = 0;

/* maximum number of cached towers (the cache is flushed when full) */
#define ECPP_TOWER_CACHE_MAX 4096

/* hash index: 1 + position in the cache, or 0; linear probing */
#define ECPP_TOWER_HASH_SIZE (2 * ECPP_TOWER_CACHE_MAX)
FLINT_TLS_PREFIX slong * _ecpp_tower_hash = NULL;

static ulong
_tower_hash(slong D)
{
    return ((ulong) (-D) * UWORD(2654435761)) % ECPP_TOWER_HASH_SIZE;
}

/* position of D in the cache, or -1 */
static slong
_tower_cache_find(slong D)
{
    ulong k;

    if (_ecpp_tower_hash == NULL)
        return -1;

    for (k = _tower_hash(D); _ecpp_tower_hash[k] != 0; k = (k + 1) % ECPP_TOWER_HASH_SIZE)
        if (_ecpp_tower_cache[_ecpp_tower_hash[k] - 1].D == D)
            return _ecpp_tower_hash[k] - 1;

    return -1;
}

int
ecpp_tower_is_cached(slong D)
{
    return _tower_cache_find(D) >= 0;
}

static void
_ecpp_tower_cache_flush(void)
{
    slong i;
    for (i = 0; i < _ecpp_tower_cache_len; i++)
    {
        if (_ecpp_tower_cache[i].T != NULL)
        {
            ecpp_tower_clear(_ecpp_tower_cache[i].T);
            flint_free(_ecpp_tower_cache[i].T);
        }
    }
    _ecpp_tower_cache_len = 0;
    if (_ecpp_tower_hash != NULL)
        memset(_ecpp_tower_hash, 0, ECPP_TOWER_HASH_SIZE * sizeof(slong));
}

static void
_ecpp_tower_cache_cleanup(void)
{
    _ecpp_tower_cache_flush();
    flint_free(_ecpp_tower_cache);
    flint_free(_ecpp_tower_hash);
    _ecpp_tower_cache = NULL;
    _ecpp_tower_hash = NULL;
    _ecpp_tower_cache_alloc = 0;
}

/*
    The tower of D, computed on first use and cached per thread (NULL if it
    could not be computed); with radicals != 0, including the data for
    solving levels by radicals (a cached tower without it is recomputed).
    The pointer is valid until the cache is flushed or the entry replaced,
    which happens only when a new tower is computed; callers must not keep
    it across calls.
*/
const ecpp_tower_struct *
ecpp_tower_cached(slong D, int radicals)
{
    slong i;
    ulong k;
    ecpp_tower_struct * T;

    i = _tower_cache_find(D);

    if (i >= 0)
    {
        T = _ecpp_tower_cache[i].T;
        if (T == NULL || T->radicals || !radicals)
            return T;
        /* replace by the tower with radical data */
        ecpp_tower_clear(T);
        ecpp_tower_init(T);
        if (!ecpp_tower_compute(T, D, 1))
        {
            ecpp_tower_clear(T);
            flint_free(T);
            T = NULL;
        }
        _ecpp_tower_cache[i].T = T;
        return T;
    }

    if (_ecpp_tower_cache_len >= ECPP_TOWER_CACHE_MAX)
        _ecpp_tower_cache_flush();

    T = flint_malloc(sizeof(ecpp_tower_struct));
    ecpp_tower_init(T);
    if (!ecpp_tower_compute(T, D, radicals))
    {
        ecpp_tower_clear(T);
        flint_free(T);
        T = NULL;
    }

    if (_ecpp_tower_cache_len == _ecpp_tower_cache_alloc)
    {
        if (_ecpp_tower_cache == NULL)
        {
            flint_register_cleanup_function(_ecpp_tower_cache_cleanup);
            _ecpp_tower_hash = flint_calloc(ECPP_TOWER_HASH_SIZE, sizeof(slong));
        }
        _ecpp_tower_cache_alloc = FLINT_MAX(16, 2 * _ecpp_tower_cache_alloc);
        _ecpp_tower_cache = flint_realloc(_ecpp_tower_cache,
            _ecpp_tower_cache_alloc * sizeof(_tower_cache_entry));
    }
    _ecpp_tower_cache[_ecpp_tower_cache_len].D = D;
    _ecpp_tower_cache[_ecpp_tower_cache_len].T = T;
    for (k = _tower_hash(D); _ecpp_tower_hash[k] != 0; k = (k + 1) % ECPP_TOWER_HASH_SIZE)
        ;
    _ecpp_tower_hash[k] = _ecpp_tower_cache_len + 1;
    _ecpp_tower_cache_len++;

    return T;
}

/* Root finding modulo N *****************************************************/

typedef struct
{
    const ecpp_tower_struct * T;
    const fmpz * N;
    fmpz * sS;          /* images of e_S mod N */
    fmpz_t inv2t;       /* 1 / 2^t */
    fmpz * roots;       /* r_1, ..., r_s */
    fmpz * dinv;        /* 1 / P_(i-1)'(r_i) */
    const fmpz * sqrtpd;
}
_eval_t;

static void
_eval_node(fmpz_t res, _eval_t * E, const fmpz * data, int i)
{
    const ecpp_tower_struct * T = E->T;
    const fmpz * N = E->N;

    if (i == 0)
    {
        slong S;
        fmpz_zero(res);
        for (S = 0; S < T->ngenus; S++)
            fmpz_addmul(res, data + S, E->sS + S);
        fmpz_mod(res, res, N);
        fmpz_mul(res, res, E->inv2t);
        fmpz_mod(res, res, N);
    }
    else
    {
        slong l = T->deg[i - 1], sz = _node_size(T, i - 1), k;
        fmpz_t c;
        fmpz_init(c);
        fmpz_zero(res);
        for (k = l - 1; k >= 0; k--)
        {
            fmpz_mul(res, res, E->roots + i - 1);
            _eval_node(c, E, data + k * sz, i - 1);
            fmpz_add(res, res, c);
            fmpz_mod(res, res, N);
        }
        fmpz_mul(res, res, E->dinv + i - 1);
        fmpz_mod(res, res, N);
        fmpz_clear(c);
    }
}

/*
    Root of the level i polynomial (low coefficients poly[0..l-1], monic)
    by radicals, for N = +-1 mod l (zeta in F_N or in F_(N^2)). Returns 0
    if not applicable or on failure.
*/
static int
_radical_root(fmpz_t root, _eval_t * E, int i, const fmpz * poly, const fmpz_t N)
{
    const ecpp_tower_struct * T = E->T;
    slong l = T->deg[i], sz = _node_size(T, i), x, jj, k;
    ulong Nl = fmpz_fdiv_ui(N, l);
    ecpp_grp_struct G;
    fmpz_t s, g0, g1, z0, z1, sqD, isqD, il2, f1, f2, a, b, t0, t1, r0, r1, A0, A1, Ai0, Ai1, th0, th1;
    fmpz * X;
    const fmpz * data = T->data + T->rad_offset[i];
    int ok = 0, torus;

    if (T->rad_offset[i] < 0 || (Nl != 1 && Nl != (ulong) l - 1))
        return 0;
    torus = (Nl != 1);

    fmpz_init(s); fmpz_init(g0); fmpz_init(g1); fmpz_init(z0); fmpz_init(z1);
    fmpz_init(sqD); fmpz_init(isqD); fmpz_init(il2); fmpz_init(f1); fmpz_init(f2);
    fmpz_init(a); fmpz_init(b); fmpz_init(t0); fmpz_init(t1); fmpz_init(r0);
    fmpz_init(r1); fmpz_init(A0); fmpz_init(A1); fmpz_init(Ai0); fmpz_init(Ai1);
    fmpz_init(th0); fmpz_init(th1);
    X = _fmpz_vec_init(2 * l);

    G.N = N;
    G.torus = torus;
    if (torus)
    {
        if (!ecpp_nonresidue(s, N))
            goto cleanup;
    }
    else
        fmpz_one(s);    /* unused: all elements have zero w part */
    G.s = s;

    /* generator g of the l-Sylow subgroup, zeta = (z0, z1) of order l */
    if (!ecpp_grp_nonpower(g0, g1, z0, z1, l, &G))
        goto cleanup;

    /* sqrt(D), 1/sqrt(D), 1/(2l) */
    fmpz_one(sqD);
    for (k = 0; k < T->t; k++)
    {
        fmpz_mul(sqD, sqD, E->sqrtpd + k);
        fmpz_mod(sqD, sqD, N);
    }
    if (!fmpz_invmod(isqD, sqD, N))
        goto cleanup;
    fmpz_set_ui(il2, 2 * l);
    if (!fmpz_invmod(il2, il2, N))
        goto cleanup;

    /* X_x = sum_m alpha_(x,m) zeta^m, as elements (X[2x], X[2x+1]) */
    for (x = 1; x < l; x++)
    {
        fmpz_t zp0, zp1, zq0, zq1;
        fmpz_init(zp0); fmpz_init(zp1); fmpz_init(zq0); fmpz_init(zq1);

        fmpz_zero(X + 2 * x);
        fmpz_zero(X + 2 * x + 1);

        for (jj = 1; 2 * jj < l; jj++)
        {
            const fmpz * d1 = data + ((x - 1) * (l - 1) + 2 * (jj - 1)) * sz;
            _eval_node(f1, E, d1, i);
            _eval_node(f2, E, d1 + sz, i);
            /* l alpha_j = (F1 + F2 / sqrt(D)) / 2, l alpha_(l-j) = (F1 - F2 / sqrt(D)) / 2 */
            fmpz_mul(f2, f2, isqD);
            fmpz_add(a, f1, f2);
            fmpz_sub(b, f1, f2);
            fmpz_mul(a, a, il2);
            fmpz_mod(a, a, N);
            fmpz_mul(b, b, il2);
            fmpz_mod(b, b, N);

            /* zeta^jj and zeta^(l - jj) */
            fmpz_set_ui(t0, jj);
            ecpp_fq2_pow(zp0, zp1, z0, z1, t0, s, N);
            fmpz_set_ui(t0, l - jj);
            ecpp_fq2_pow(zq0, zq1, z0, z1, t0, s, N);

            fmpz_addmul(X + 2 * x, a, zp0);
            fmpz_addmul(X + 2 * x + 1, a, zp1);
            fmpz_addmul(X + 2 * x, b, zq0);
            fmpz_addmul(X + 2 * x + 1, b, zq1);
            fmpz_mod(X + 2 * x, X + 2 * x, N);
            fmpz_mod(X + 2 * x + 1, X + 2 * x + 1, N);
        }

        fmpz_clear(zp0); fmpz_clear(zp1); fmpz_clear(zq0); fmpz_clear(zq1);
    }

    /* r = A^(1/l), A = X_1 */
    fmpz_set(A0, X + 2);
    fmpz_set(A1, X + 3);
    if (torus)
        ok = ecpp_fq2_root(r0, r1, A0, A1, l, g0, g1, s, N);
    else
        ok = !fmpz_is_zero(A0) && ecpp_grp_root(r0, r1, A0, A1, l, g0, g1, &G);
    if (!ok)
        goto cleanup;

    /* 1/A = conj(A) / norm(A) */
    fmpz_mul(t0, A0, A0);
    fmpz_mul(t1, A1, A1);
    fmpz_submul(t0, t1, s);
    fmpz_mod(t0, t0, N);
    if (!fmpz_invmod(t0, t0, N))
    {
        ok = 0;
        goto cleanup;
    }
    fmpz_mul(Ai0, A0, t0);
    fmpz_mod(Ai0, Ai0, N);
    fmpz_mul(Ai1, A1, t0);
    fmpz_neg(Ai1, Ai1);
    fmpz_mod(Ai1, Ai1, N);

    /* theta = (R_0 + R_1 + sum_(k >= 2) C_k r^k / A) / l */
    fmpz_neg(th0, poly + l - 1);
    fmpz_zero(th1);
    fmpz_add(th0, th0, r0);
    fmpz_add(th1, th1, r1);
    fmpz_set(a, r0);
    fmpz_set(b, r1);        /* (a, b) = r^k */
    for (k = 2; k < l; k++)
    {
        ecpp_fq2_mul(a, b, a, b, r0, r1, s, N);
        ecpp_fq2_mul(t0, t1, X + 2 * k, X + 2 * k + 1, a, b, s, N);
        ecpp_fq2_mul(t0, t1, t0, t1, Ai0, Ai1, s, N);
        fmpz_add(th0, th0, t0);
        fmpz_add(th1, th1, t1);
    }
    fmpz_set_ui(t0, l);
    fmpz_invmod(t0, t0, N);
    fmpz_mul(th0, th0, t0);
    fmpz_mod(th0, th0, N);
    fmpz_mul(th1, th1, t0);
    fmpz_mod(th1, th1, N);

    ok = fmpz_is_zero(th1);
    if (ok)
    {
        /* check that it is a root */
        fmpz_one(t0);
        for (k = l - 1; k >= 0; k--)
        {
            fmpz_mul(t0, t0, th0);
            fmpz_add(t0, t0, poly + k);
            fmpz_mod(t0, t0, N);
        }
        ok = fmpz_is_zero(t0);
        if (ok)
            fmpz_set(root, th0);
    }

cleanup:
    fmpz_clear(s); fmpz_clear(g0); fmpz_clear(g1); fmpz_clear(z0); fmpz_clear(z1);
    fmpz_clear(sqD); fmpz_clear(isqD); fmpz_clear(il2); fmpz_clear(f1); fmpz_clear(f2);
    fmpz_clear(a); fmpz_clear(b); fmpz_clear(t0); fmpz_clear(t1); fmpz_clear(r0);
    fmpz_clear(r1); fmpz_clear(A0); fmpz_clear(A1); fmpz_clear(Ai0); fmpz_clear(Ai1);
    fmpz_clear(th0); fmpz_clear(th1);
    _fmpz_vec_clear(X, 2 * l);
    return ok;
}

int
ecpp_tower_root(fmpz_t u, const ecpp_tower_struct * T, const fmpz * sqrtpd,
    const fmpz_t N, flint_rand_t state)
{
    _eval_t E;
    slong i, j, S, pos;
    int s = T->nlevels, ok = 1;
    fmpz * poly;

    E.T = T;
    E.N = N;
    E.sqrtpd = sqrtpd;
    E.sS = _fmpz_vec_init(T->ngenus);
    E.roots = _fmpz_vec_init(s + 1);
    E.dinv = _fmpz_vec_init(s + 1);
    fmpz_init(E.inv2t);

    for (S = 0; S < T->ngenus; S++)
    {
        slong sub = T->sub[S];
        fmpz_one(E.sS + S);
        for (j = 0; j < T->t; j++)
            if ((sub >> j) & 1)
            {
                fmpz_mul(E.sS + S, E.sS + S, sqrtpd + j);
                fmpz_mod(E.sS + S, E.sS + S, N);
            }
    }

    fmpz_one(E.inv2t);
    fmpz_mul_2exp(E.inv2t, E.inv2t, T->t);
    if (!fmpz_invmod(E.inv2t, E.inv2t, N))
    {
        ok = 0;
        goto cleanup;
    }

    if (s == 0)
    {
        _eval_node(u, &E, T->data, 0);
        goto cleanup;
    }

    {
        slong maxdeg = 1;
        for (i = 0; i < s; i++)
            maxdeg = FLINT_MAX(maxdeg, T->deg[i]);
        poly = _fmpz_vec_init(maxdeg + 1);
        j = maxdeg + 1;     /* remember the allocation */
    }
    pos = 0;
    pos = 0;

    for (i = 0; i < s && ok; i++)
    {
        slong l = T->deg[i], sz = _node_size(T, i), k;

        for (k = 0; k < l; k++)
        {
            _eval_node(poly + k, &E, T->data + pos, i);
            pos += sz;
        }
        fmpz_one(poly + l);

        {
            double t0 = ecpp_verbose ? ecpp_wall_time() : 0;
            ulong Nl = fmpz_fdiv_ui(N, l);
            ok = _radical_root(E.roots + i, &E, i, poly, N);
            if (ecpp_verbose && T->rad_offset[i] >= 0 && (Nl == 1 || Nl == (ulong) l - 1))
            {
                if (ok)
                    ecpp_profile.nradical++;
                else
                    ecpp_profile.nradical_fail++;
            }
            if (!ok)
                ok = ecpp_poly_find_root(E.roots + i, poly, l + 1, N, state);
            if (ecpp_verbose && l < 64)
            {
                ecpp_profile.root_deg[l] += ecpp_wall_time() - t0;
                ecpp_profile.root_cnt[l]++;
            }
        }

        if (ok)
        {
            /* derivative at the root */
            fmpz_t d;
            fmpz_init(d);
            fmpz_mul_ui(d, poly + l, l);
            for (k = l - 1; k >= 1; k--)
            {
                fmpz_mul(d, d, E.roots + i);
                fmpz_addmul_ui(d, poly + k, k);
                fmpz_mod(d, d, N);
            }
            ok = fmpz_invmod(E.dinv + i, d, N);
            fmpz_clear(d);
        }
    }

    if (ok)
        fmpz_set(u, E.roots + s - 1);

    _fmpz_vec_clear(poly, j);

cleanup:
    _fmpz_vec_clear(E.sS, T->ngenus);
    _fmpz_vec_clear(E.roots, s + 1);
    _fmpz_vec_clear(E.dinv, s + 1);
    fmpz_clear(E.inv2t);
    return ok;
}
