/*
    Copyright (C) 2026 Marc Mezzarobba

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* generated using Claude Code (Claude Fable 5, Claude Opus 5.5) */

#include <math.h>

#include "acb_types.h"
#include "acb.h"
#include "acb_hypgeom.h"
#include "acb_mat.h"
#include "acb_ode.h"
#include "acb_poly.h"
#include "arb.h"
#include "gr.h"
#include "gr_poly.h"
#include "gr_ore_poly.h"
#include "gr_vec.h"

/* Sets dop (in Dop = R[x][d/dx]) to an operator annihilating
   x ↦ pFq(a; b; 1 + x), namely the hypergeometric operator
       z⁻¹ (θ (θ + b_1 - 1) ··· (θ + b_q - 1) - z (θ + a_1) ··· (θ + a_p)),
   θ = z d/dz, written in terms of d/dz and recentered at z = 1. */
static int
hypgeom_operator_at_1(gr_ore_poly_t dop, const gr_vec_t a, const gr_vec_t b,
                      gr_ctx_t R, gr_ore_poly_ctx_t Dop)
{
    gr_ctx_struct * Pol = GR_ORE_POLY_CTX(Dop)->base_ring;
    slong p = a->length, q = b->length;
    slong order = q + 1;
    gr_ore_poly_ctx_t Theta;
    gr_ore_poly_t L;
    gr_poly_t P1, P2;
    gr_vec_t rts;
    gr_ptr t;
    slong sh;

    int status = GR_SUCCESS;

    FLINT_ASSERT(p <= order);

    gr_ore_poly_ctx_init(Theta, Pol, 0, ORE_ALGEBRA_EULER_DERIVATIVE);
    gr_ore_poly_init(L, Theta);
    gr_poly_init(P1, R);
    gr_poly_init(P2, R);
    gr_vec_init(rts, order, R);
    GR_TMP_INIT(t, R);

    /* P1 = θ ∏ (θ + b_j - 1), P2 = ∏ (θ + a_i) as polynomials in θ */

    status |= gr_zero(gr_vec_entry_ptr(rts, 0, R), R);
    for (slong j = 0; j < q; j++)
    {
        gr_ptr r = gr_vec_entry_ptr(rts, 1 + j, R);
        status |= gr_neg(r, gr_vec_entry_srcptr(b, j, R), R);
        status |= gr_add_si(r, r, 1, R);
    }
    status |= gr_poly_product_roots(P1, rts, R);

    gr_vec_set_length(rts, p, R);
    for (slong i = 0; i < p; i++)
        status |= gr_neg(gr_vec_entry_ptr(rts, i, R),
                         gr_vec_entry_srcptr(a, i, R), R);
    status |= gr_poly_product_roots(P2, rts, R);

    /* L = P1(θ) - z P2(θ) */

    gr_ore_poly_fit_length(L, order + 1, Theta);
    for (slong k = 0; k <= order; k++)
    {
        gr_poly_struct * c = gr_ore_poly_coeff_ptr(L, k, Theta);
        status |= gr_poly_zero(c, R);
        if (k < P1->length)
            status |= gr_poly_set_coeff_scalar(c, 0,
                    gr_poly_coeff_srcptr(P1, k, R), R);
        if (k < P2->length)
        {
            status |= gr_neg(t, gr_poly_coeff_srcptr(P2, k, R), R);
            status |= gr_poly_set_coeff_scalar(c, 1, t, R);
        }
    }
    _gr_ore_poly_set_length(L, order + 1, Theta);
    _gr_ore_poly_normalise(L, Theta);

    /* rewrite in terms of d/dz, divide by z, and substitute z = 1 + x */

    status |= gr_ore_poly_convert(dop, &sh, L, Dop, Theta);

    status |= gr_one(t, R);
    for (slong i = 0; i < dop->length; i++)
    {
        gr_poly_struct * c = gr_ore_poly_coeff_ptr(dop, i, Dop);
        FLINT_ASSERT(c->length == 0
                     || gr_is_zero(gr_poly_coeff_srcptr(c, 0, R), R) != T_FALSE);
        status |= gr_poly_shift_right(c, c, 1, R);
        status |= gr_poly_taylor_shift(c, c, t, R);
    }

    GR_TMP_CLEAR(t, R);
    gr_vec_clear(rts, R);
    gr_poly_clear(P2, R);
    gr_poly_clear(P1, R);
    gr_ore_poly_clear(L, Theta);
    gr_ore_poly_ctx_clear(Theta);

    return status;
}

/* Sets s = Σ b_j - Σ a_i. */
static int
hypgeom_excess(gr_ptr s, const gr_vec_t a, const gr_vec_t b, gr_ctx_t R)
{
    int status = gr_zero(s, R);
    for (slong j = 0; j < b->length; j++)
        status |= gr_add(s, s, gr_vec_entry_srcptr(b, j, R), R);
    for (slong i = 0; i < a->length; i++)
        status |= gr_sub(s, s, gr_vec_entry_srcptr(a, i, R), R);
    return status;
}

/* Exponent structure at 1 of the hypergeometric equation. When p = q + 1, the
   exponents are {0, ..., q-1} ∪ {s} with s = Σ b_j - Σ a_i; otherwise, 1 is
   an ordinary point. */
static int
hypgeom_exponents_at_1(acb_ode_exponents_t expos, const gr_vec_t a,
                       const gr_vec_t b, gr_ctx_t R, gr_ctx_t CC)
{
    slong p = a->length, q = b->length;
    int status = GR_SUCCESS;

    if (p < q + 1)
    {
        acb_ode_exponents_ordinary(expos, q + 1);
        return GR_SUCCESS;
    }

    gr_ptr t;
    acb_t s;
    slong m;
    GR_TMP_INIT(t, R);
    acb_init(s);

    status |= hypgeom_excess(t, a, b, R);
    status |= gr_set_other(s, t, R, CC);

    /* decide whether s is a (small) integer */
    int is_int;
    if (gr_get_si(&m, t, R) == GR_SUCCESS)
        is_int = 1;
    else if (!acb_contains_int(s))
        is_int = 0;
    else
        is_int = -1;

    if (status != GR_SUCCESS || is_int < 0)
    {
        status |= GR_UNABLE;
        goto cleanup;
    }

    /* at most two groups and q + 1 shifts */
    acb_ode_exponents_clear(expos);
    slong ngroups = (!is_int && q > 0) ? 2 : 1;
    size_t off = 2 * sizeof(acb_ode_group_struct);
    unsigned char * buf = flint_malloc(off
                                       + (q + 1) * sizeof(acb_ode_shift_struct));
    acb_ode_group_struct * grp = (acb_ode_group_struct *) buf;
    acb_ode_shift_struct * shifts = (acb_ode_shift_struct *) (buf + off);
    expos->groups = grp;
    expos->ngroups = ngroups;
    for (slong g = 0; g < ngroups; g++)
        acb_init(grp[g].leader);

    if (!is_int)
    {
        /* {0, ..., q-1}, {s} */
        if (q > 0)
        {
            acb_zero(grp->leader);
            grp->shifts = shifts;
            for (slong i = 0; i < q; i++)
            {
                grp->shifts[i].n = i;
                grp->shifts[i].mult = 1;
            }
            grp->nshifts = q;
            grp++;
            shifts += q;
        }
        acb_set(grp->leader, s);
        grp->shifts = shifts;
        grp->shifts[0].n = 0;
        grp->shifts[0].mult = 1;
        grp->nshifts = 1;
    }
    else
    {
        /* single group {0, ..., q-1} ∪ {m} */
        slong lead = (q > 0) ? FLINT_MIN(0, m) : m;
        slong ns = 0;

        acb_set_si(grp->leader, lead);
        grp->shifts = shifts;
        if (m < 0)
        {
            grp->shifts[ns].n = 0;
            grp->shifts[ns].mult = 1;
            ns++;
        }
        for (slong i = 0; i < q; i++)
        {
            grp->shifts[ns].n = i - lead;
            grp->shifts[ns].mult = (i == m) ? 2 : 1;
            ns++;
        }
        if (m >= q)
        {
            grp->shifts[ns].n = m - lead;
            grp->shifts[ns].mult = 1;
            ns++;
        }
        grp->nshifts = ns;
    }

cleanup:
    acb_clear(s);
    GR_TMP_CLEAR(t, R);

    return status;
}

/* About -log2 of the distance from s = Σ b_j - Σ a_i to the nearest integer,
   or 0 if s is not close to an integer or the distance cannot be bounded from
   below. */
static slong
hypgeom_resonance_bits(const gr_vec_t a, const gr_vec_t b, gr_ctx_t R)
{
    slong res = 0;
    gr_ctx_t CC;
    gr_ptr t;
    acb_t s;
    mag_t d;
    int status = GR_SUCCESS;

    gr_ctx_init_complex_acb(CC, 64);
    GR_TMP_INIT(t, R);
    acb_init(s);
    mag_init(d);

    status |= hypgeom_excess(t, a, b, R);
    status |= gr_set_other(s, t, R, CC);

    if (status == GR_SUCCESS && acb_is_finite(s)
        && arf_cmpabs_2exp_si(arb_midref(acb_realref(s)), FLINT_BITS - 2) < 0)
    {
        slong m = arf_get_si(arb_midref(acb_realref(s)), ARF_RND_NEAR);
        /* subtract m before converting, so that the distance is obtained with
           a relative error of 2^-64 when R is exact */
        status |= gr_sub_si(t, t, m, R);
        status |= gr_set_other(s, t, R, CC);
        acb_get_mag_lower(d, s);
        if (status == GR_SUCCESS && !mag_is_zero(d) && mag_cmp_2exp_si(d, -1) < 0)
            res = -mag_get_d_log2_approx(d);
    }

    mag_clear(d);
    acb_clear(s);
    GR_TMP_CLEAR(t, R);
    gr_ctx_clear(CC);

    return res;
}

/* Chooses the number of terms nterms and an amount of extra precision for
   evaluating the jet of length len of pFq(a; b; ·) at 0 < z < 1 from the
   series. The number of terms is chosen so that the tail of
   each row of the jet is negligible and the error bound used by
   acb_hypgeom_pfq_series_direct is finite and reasonably tight. The extra
   precision is the largest term magnitude over the range of indices where the
   terms may change sign, which is an estimate of the cancellation assuming
   that the sum is of moderate size. Both are capped linearly in prec. */
static void
hypgeom_pfq_jet_choose(slong * nterms, slong * extra,
                       acb_srcptr a, slong p, acb_srcptr b, slong q,
                       double z, slong len, slong prec)
{
    double * re = flint_malloc(sizeof(double) * (4 * (q + 2) + len));
    double * im = re + (q + 2);
    double * lre = im + (q + 2);
    double * lim = lre + (q + 2);
    double * lmax = lim + (q + 2);
    double log2_z = log2(z), lt = 0., hump = 0.;
    slong n, n_sign = 0, n_min = len;
    slong n_max = FLINT_MIN(WORD_MAX / 4, 1000 + 10 * prec);
    int real = 1;

    for (slong i = 0; i < p; i++)
    {
        re[i] = arf_get_d(arb_midref(acb_realref(a + i)), ARF_RND_NEAR);
        im[i] = arf_get_d(arb_midref(acb_imagref(a + i)), ARF_RND_NEAR);
    }
    for (slong j = 0; j <= q; j++)
    {
        lre[j] = (j < q) ? arf_get_d(arb_midref(acb_realref(b + j)), ARF_RND_NEAR) : 1.;
        lim[j] = (j < q) ? arf_get_d(arb_midref(acb_imagref(b + j)), ARF_RND_NEAR) : 0.;
    }

    for (slong i = 0; i < p + q + 1; i++)
    {
        double r = (i < p) ? re[i] : lre[i - p];
        double m = (i < p) ? im[i] : lim[i - p];
        if (m != 0.)
            real = 0;
        if (r < 0.)
            n_sign = FLINT_MAX(n_sign, (slong) ceil(-r) + 1);
        /* the error bound requires Re(b_j + n) > 0 */
        if (i >= p)
            n_min = FLINT_MAX(n_min, (slong) floor(-r) + 2);
        /* terminating series */
        if (i < p && acb_is_int(a + i) && r <= 0.)
            n_max = FLINT_MIN(n_max, (slong) (-r) + 1);
    }

    lmax[0] = 0.;
    for (slong k = 1; k < len; k++)
        lmax[k] = -HUGE_VAL;

    for (n = 1; n < n_max; n++)
    {
        /* log2 |t_n| where t_n is the coefficient of z^n */
        double u = 1.;
        for (slong i = 0; i <= q; i++)
        {
            if (i < p)
                u *= (re[i] + n - 1) * (re[i] + n - 1) + im[i] * im[i];
            u /= FLINT_MAX(1e-300,
                           (lre[i] + n - 1) * (lre[i] + n - 1) + lim[i] * lim[i]);
        }
        lt += 0.5 * log2(u) + log2_z;

        if (!real || n <= n_sign)
            hump = FLINT_MAX(hump, lt);

        /* log2 of the term of index n of row k, and convergence check */
        int done = (n >= n_min);
        double lbinom = 0.;
        for (slong k = 0; k < len && k <= n; k++)
        {
            if (k > 0)
                lbinom += log2((double) (n - k + 1) / k);
            double l = lt + lbinom - k * log2_z;
            lmax[k] = FLINT_MAX(lmax[k], l);
            if (l > lmax[k] - prec - hump - 8)
                done = 0;
        }

        if (done)
        {
            /* the majorant used for the tail bound should converge */
            double v = z;
            for (slong i = 0; i <= q; i++)
            {
                double bn = hypot(lre[i] + n, lim[i]);
                if (i < p)
                    v *= 1. + hypot(re[i] - lre[i], im[i] - lim[i]) / bn;
                else
                    v /= bn;
            }
            if (v <= 0.5 * (1. + z))
                break;
        }
    }

    *nterms = FLINT_MAX(n, n_min);
    *extra = FLINT_MIN((slong) hump + FLINT_BIT_COUNT(*nterms), 2 * prec);

    flint_free(re);
}

/* Sets the column vector B to the Taylor coefficients of order < len of
   pFq(a; b; ·) at 0 < zp < 1, len = nrows(B). */
static int
hypgeom_pfq_jet_at_pivot(acb_mat_t B, const gr_vec_t a, const gr_vec_t b,
                         gr_ctx_t R, const acb_t zp, slong prec)
{
    slong p = a->length, q = b->length, len = acb_mat_nrows(B);
    slong nterms, extra;
    acb_ptr ab = _acb_vec_init(p + q);
    acb_poly_struct * pols = _acb_poly_vec_init(p + q + 2);
    acb_poly_t jet;
    gr_ctx_t CC;
    int status = GR_SUCCESS;

    acb_poly_init(jet);

    gr_ctx_init_complex_acb(CC, prec);
    status |= _gr_vec_set_other(ab, a->entries, R, p, CC);
    status |= _gr_vec_set_other(ab + p, b->entries, R, q, CC);
    gr_ctx_clear(CC);
    if (status != GR_SUCCESS)
        goto cleanup;

    hypgeom_pfq_jet_choose(&nterms, &extra, ab, p, ab + p, q,
                           arf_get_d(arb_midref(acb_realref(zp)), ARF_RND_NEAR),
                           len, prec);
    prec += extra;

    if (extra > 0)
    {
        gr_ctx_init_complex_acb(CC, prec);
        status |= _gr_vec_set_other(ab, a->entries, R, p, CC);
        status |= _gr_vec_set_other(ab + p, b->entries, R, q, CC);
        gr_ctx_clear(CC);
        if (status != GR_SUCCESS)
            goto cleanup;
    }

    for (slong i = 0; i < p + q; i++)
        acb_poly_set_acb(pols + i, ab + i);
    acb_poly_one(pols + p + q);
    acb_poly_set_coeff_acb(pols + p + q + 1, 0, zp);
    acb_poly_set_coeff_si(pols + p + q + 1, 1, 1);

    acb_hypgeom_pfq_series_direct(jet, pols, p, pols + p, q + 1,
                                  pols + p + q + 1, 0, nterms, len, prec);

    for (slong i = 0; i < len; i++)
    {
        if (i < jet->length)
            acb_swap(acb_mat_entry(B, i, 0), jet->coeffs + i);
        else
            acb_zero(acb_mat_entry(B, i, 0));
    }

cleanup:
    acb_poly_clear(jet);
    _acb_poly_vec_clear(pols, p + q + 2);
    _acb_vec_clear(ab, p + q);

    return status;
}

static slong
vec_rel_accuracy_bits(acb_srcptr v, slong len)
{
    slong acc = ARF_PREC_EXACT;
    for (slong i = 0; i < len; i++)
        if (!acb_is_zero(v + i))
            acc = FLINT_MIN(acc, acb_rel_accuracy_bits(v + i));
    return acc;
}

static slong
mat_rel_accuracy_bits(const acb_mat_t M)
{
    FLINT_ASSERT(M->stride == acb_mat_ncols(M));
    return vec_rel_accuracy_bits(M->entries,
                                 acb_mat_nrows(M) * acb_mat_ncols(M));
}

/* Information collected by hypgeom_pfq_eval to choose the parameters of a
   second attempt. The estimates of kappa and canc are computed from the
   midpoints, cannot exceed about the working precision, and are meaningless
   when fm_acc is small. They are -1 when the computation fails early. */
typedef struct
{
    /* log2 of the condition number of the fundamental matrix at the pivot,
       after power-of-two row and column equilibration */
    double kappa;
    /* log2 of the cancellation in the combination of the local solutions
       giving the value at the evaluation point */
    double canc;
    /* minimum relative accuracy of the entries of the fundamental matrices */
    slong fm_acc;
    /* whether the propagated radius of the evaluation point dominates the
       radius of each output */
    int input_dominates;
}
pfq_diag_t;

/* Divides each row (or column if cols is set) of A by a power of two close to
   the largest absolute value of its entries. */
static void
mat_equilibrate_2exp(acb_mat_t A, int cols)
{
    slong n = cols ? acb_mat_ncols(A) : acb_mat_nrows(A);
    slong m = cols ? acb_mat_nrows(A) : acb_mat_ncols(A);
    mag_t t, u;
    mag_init(t);
    mag_init(u);

    for (slong i = 0; i < n; i++)
    {
        mag_zero(t);
        for (slong j = 0; j < m; j++)
        {
            acb_get_mag(u, cols ? acb_mat_entry(A, j, i) : acb_mat_entry(A, i, j));
            mag_max(t, t, u);
        }
        slong e = mag_is_zero(t) ? 0 : (slong) mag_get_d_log2_approx(t);
        for (slong j = 0; j < m; j++)
        {
            acb_ptr x = cols ? acb_mat_entry(A, j, i) : acb_mat_entry(A, i, j);
            acb_mul_2exp_si(x, x, -e);
        }
    }

    mag_clear(u);
    mag_clear(t);
}

/* Fills diag (except for input_dominates) from the fundamental matrices M0 at
   the pivot and M1 at the evaluation point and the jet B at the pivot. The
   estimates saturate at about prec, so prec should be the working precision;
   the cost is negligible compared to that of the summations. */
static void
hypgeom_pfq_diagnostics(pfq_diag_t * diag, const acb_mat_t M0,
                        const acb_mat_t B, const acb_mat_t M1, slong prec)
{
    slong n = acb_mat_nrows(M0);
    acb_mat_t A, X, c;
    acb_t u, v, w;
    mag_t m, t;

    acb_mat_init(A, n, n);
    acb_mat_init(X, n, n);
    acb_mat_init(c, n, 1);
    acb_init(u);
    acb_init(v);
    acb_init(w);
    mag_init(m);
    mag_init(t);

    acb_mat_get_mid(A, M0);
    mat_equilibrate_2exp(A, 1);
    mat_equilibrate_2exp(A, 0);
    diag->kappa = prec;
    if (acb_mat_approx_inv(X, A, prec) && acb_mat_is_finite(X))
    {
        acb_mat_bound_inf_norm(m, A);
        acb_mat_bound_inf_norm(t, X);
        mag_mul(m, m, t);
        diag->kappa = FLINT_MAX(0., mag_get_d_log2_approx(m));
    }

    /* m = Σ |M1[0,j] c_j|, v = Σ M1[0,j] c_j with c ≈ M0⁻¹ B */
    diag->canc = 0.;
    acb_mat_get_mid(A, M0);
    acb_mat_get_mid(c, B);
    if (acb_mat_approx_solve(c, A, c, prec) && acb_mat_is_finite(c))
    {
        mag_zero(m);
        for (slong j = 0; j < n; j++)
        {
            acb_get_mid(w, acb_mat_entry(M1, 0, j));
            acb_mul(u, w, acb_mat_entry(c, j, 0), MAG_BITS);
            acb_get_mag(t, u);
            mag_add(m, m, t);
            acb_addmul(v, w, acb_mat_entry(c, j, 0), prec);
        }
        acb_get_mag(t, v);
        if (mag_is_zero(t))
            diag->canc = prec;
        else if (!mag_is_zero(m))
            diag->canc = FLINT_MAX(0., mag_get_d_log2_approx(m)
                                       - mag_get_d_log2_approx(t));
    }

    diag->fm_acc = FLINT_MIN(mat_rel_accuracy_bits(M0),
                             mat_rel_accuracy_bits(M1));

    mag_clear(t);
    mag_clear(m);
    acb_clear(w);
    acb_clear(v);
    acb_clear(u);
    acb_mat_clear(c);
    acb_mat_clear(X);
    acb_mat_clear(A);
}

/* Sets F to the fundamental matrix at h of the canonical basis of solutions
   of dop at the ordinary point xm (i.e., of the operator recentered at xm),
   with dop as computed by hypgeom_operator_at_1. The roots of the leading
   coefficient ±x^ε (1 + x)^q of dop are known in closed form. */
static int
hypgeom_fundamental_matrix_ordinary(acb_mat_t F, const gr_ore_poly_t dop,
                                    gr_ore_poly_ctx_t Dop, gr_ctx_t R,
                                    slong p, slong q, const acb_t xm,
                                    const acb_t h, slong prec)
{
    gr_ctx_t CC, Pol, Dopm;
    gr_ore_poly_t dopm;
    acb_ode_exponents_t expos;
    slong eps = (p == q + 1), order = q + 1;
    acb_ptr lcrt = _acb_vec_init(eps + q);
    int status = GR_SUCCESS;

    gr_ctx_init_complex_acb(CC, prec);
    gr_ctx_init_gr_poly(Pol, CC);
    gr_ore_poly_ctx_init(Dopm, Pol, 0, ORE_ALGEBRA_DERIVATIVE);
    gr_ore_poly_init(dopm, Dopm);
    acb_ode_exponents_init(expos);

    gr_ore_poly_fit_length(dopm, dop->length, Dopm);
    for (slong i = 0; i < dop->length; i++)
    {
        gr_poly_struct * c = gr_ore_poly_coeff_ptr(dopm, i, Dopm);
        status |= gr_poly_set_gr_poly_other(c,
                gr_ore_poly_coeff_srcptr(dop, i, Dop), R, CC);
        status |= gr_poly_taylor_shift(c, c, xm, CC);
    }
    _gr_ore_poly_set_length(dopm, dop->length, Dopm);

    if (eps)
        acb_neg(lcrt, xm);
    for (slong i = eps; i < eps + q; i++)
    {
        acb_add_ui(lcrt + i, xm, 1, prec);
        acb_neg(lcrt + i, lcrt + i);
    }

    acb_ode_exponents_ordinary(expos, order);

    if (status == GR_SUCCESS)
        status |= acb_ode_fundamental_matrix(F, dopm, Dopm, expos, lcrt, h,
                                             ACB_ODE_BASIS_ECHELON,
                                             ACB_ODE_ORDINARY, prec);

    acb_ode_exponents_clear(expos);
    gr_ore_poly_clear(dopm, Dopm);
    gr_ctx_clear(Dopm);
    gr_ctx_clear(Pol);
    gr_ctx_clear(CC);
    _acb_vec_clear(lcrt, eps + q);

    return status;
}

/* Determines which combinations of the local solutions at 1 are needed to
   evaluate pFq on the ball z = 1 + x (see hypgeom_pfq_eval). When p = q + 1,
   the local solutions are cut along x ∈ (-1, 0] and pFq along x ∈ [0, ∞), so
   that pFq coincides with a combination of the local solutions on the upper
   half-disk and on x ∈ (-1, 0), and with another combination on the lower
   half-disk and on x ∈ [0, 1). Sets up (resp. low) when the ball meets the
   corresponding region. When mid is set, the caller evaluates the combination
   at the midpoint of x and continues it analytically to the ball; for balls
   that straddle the real axis left of 1, where pFq is analytic, it then
   suffices to use the combination valid at the midpoint. */
static void
hypgeom_pfq_branches(int * up, int * low, const acb_t x, int mid,
                     slong p, slong q)
{
    const arb_struct * re = acb_realref(x);
    const arb_struct * im = acb_imagref(x);

    *up = 1;
    *low = 0;
    if (p == q + 1)
    {
        if (arb_is_negative(im) || (arb_is_zero(im) && arb_is_nonnegative(re)))
            *up = 0;
        if (!(arb_is_positive(im) || (arb_is_zero(im) && arb_is_negative(re))))
            *low = 1;
        if (mid && *up && *low && arb_is_negative(re))
        {
            if (arf_sgn(arb_midref(im)) >= 0)
                *low = 0;
            else
                *up = 0;
        }
    }
}

/* Given the Taylor coefficients f_i at m of a solution f in the first rows of
   jet (at least order of them) and the canonical local fundamental matrix F at
   m evaluated on the ball dx = w - m (with len + 1 rows), turns the first len
   entries of jet into enclosures of the f_i on the ball m + dx. Returns whether
   the added error dominates the radius of every entry.

   Since f is determined by f_0, ..., f_{order-1}, the product of F by these
   coefficients encloses f_0, ..., f_len on the ball. F is computed at low
   precision, so we only use the result to bound the variation of each f_i,
   via f_i(w) - f_i(m) ∈ (w - m) · hull(f_i'(ball)) with f_i' = (i+1) f_{i+1},
   and add it to the accurate value at m. */
static int
hypgeom_pfq_add_variation(acb_mat_t jet, const acb_mat_t F, const acb_t dx,
                          slong len, slong prec)
{
    slong order = acb_mat_ncols(F);
    acb_mat_t jet_m, der;
    acb_t t;
    int dominates = 1;

    acb_mat_init(der, len + 1, 1);
    acb_init(t);

    acb_mat_window_init(jet_m, jet, 0, 0, order, 1);
    acb_mat_mul(der, F, jet_m, prec);
    acb_mat_window_clear(jet_m);

    for (slong i = 0; i < len; i++)
    {
        acb_ptr v = acb_mat_entry(jet, i, 0);
        acb_mul_ui(t, acb_mat_entry(der, i + 1, 0), i + 1, prec);
        acb_mul(t, t, dx, prec);
        if (mag_cmp(arb_radref(acb_realref(t)), arb_radref(acb_realref(v))) < 0
            || mag_cmp(arb_radref(acb_imagref(t)), arb_radref(acb_imagref(v))) < 0)
            dominates = 0;
        acb_add(v, v, t, prec);
    }

    dominates = dominates && mat_rel_accuracy_bits(der) > 0;

    acb_clear(t);
    acb_mat_clear(der);

    return dominates;
}

/* Evaluates the jet of pFq at z using the pivot zp and the working precision
   wp, with dop as computed by hypgeom_operator_at_1, and fills diag if it is
   not NULL.

   We match pFq with the solutions of the equation at the pivot. When
   p = q + 1, the local solutions at 1 are (principal branches of)
   x^λ (log x)^k times analytic functions of x = z - 1, cut along z ∈ (0, 1].
   Since principal values on the cut of log are limits from the upper
   half-plane, the matching yields a combination of them that agrees with pFq
   on the closed upper half-disk. The restriction of pFq to the lower half-disk,
   whose boundary values on [1, 2) are the desired values on the cut, is
   obtained by transporting the coefficient vector through the left half of the
   disk, i.e., by applying the counterclockwise local monodromy matrix. */
static int
hypgeom_pfq_eval(acb_ptr res, pfq_diag_t * diag,
                 const gr_ore_poly_t dop, gr_ore_poly_ctx_t Dop,
                 const gr_vec_t a, const gr_vec_t b, gr_ctx_t R,
                 const acb_t zp, const acb_t z, slong len, slong wp)
{
    slong p = a->length, q = b->length;
    slong order = q + 1;

    int status = GR_SUCCESS;

    if (diag != NULL)
    {
        diag->kappa = diag->canc = -1.;
        diag->fm_acc = -1;
        diag->input_dominates = 0;
    }

    gr_ctx_t ECC;
    /* The summation may internally use a precision several times larger than
       wp, and the accuracy of the exponents limits that of the corresponding
       solutions.
       todo: Use a better estimate in the style of acb_ode_choose_prec, or add
       support for passing exact exponents to acb_ode_fundamental_matrix. */
    gr_ctx_init_complex_acb(ECC, 8 * wp);

    acb_ode_exponents_t expos;
    acb_ode_exponents_init(expos);

    acb_ptr pts = _acb_vec_init(2);
    acb_ptr lcrt = _acb_vec_init(order);
    acb_t x, dx;
    acb_init(x);
    acb_init(dx);

    acb_mat_struct mats[2];
    acb_mat_init(mats + 0, order, order);
    acb_mat_init(mats + 1, FLINT_MAX(len, order), order);
    acb_mat_t F, B, c_up, c, val, mono;
    acb_mat_init(F, len + 1, order);
    acb_mat_init(B, order, 1);
    acb_mat_init(c_up, order, 1);
    acb_mat_init(c, order, 1);
    acb_mat_init(val, FLINT_MAX(len, order), 1);
    acb_mat_init(mono, order, order);

    status |= hypgeom_exponents_at_1(expos, a, b, R, ECC);
    if (status != GR_SUCCESS)
        goto cleanup;

    /* fundamental matrices at the pivot and at the evaluation point */

    acb_sub_ui(pts + 0, zp, 1, wp);
    acb_sub_ui(x, z, 1, wp);
    for (slong i = 0; i < q; i++)
        acb_set_si(lcrt + i, -1);

    /* For an inexact evaluation point, we compute the jet of the relevant
       branch(es) of pFq at the midpoint m of the ball, and transport it to
       the ball using the local fundamental matrix at m. */
    int use_mid = !acb_is_exact(x) && !acb_contains_zero(x);
    if (use_mid)
    {
        acb_get_mid(pts + 1, x);
        acb_sub(dx, x, pts + 1, wp);
        status |= hypgeom_fundamental_matrix_ordinary(F, dop, Dop, R, p, q,
                                                      pts + 1, dx, 64);
        if (!acb_mat_is_finite(F))
            use_mid = 0;
    }
    if (!use_mid)
        acb_set(pts + 1, x);

    int need_up, need_low;
    hypgeom_pfq_branches(&need_up, &need_low, x, use_mid, p, q);

    status |= acb_ode_fundamental_matrix_vec(mats, dop, Dop, expos, lcrt,
                                             pts, 2, ACB_ODE_BASIS_ECHELON, 0,
                                             wp);
    if (status != GR_SUCCESS)
        goto cleanup;

    /* coordinates c_up of pFq in the local basis, valid on the upper
       half-disk */

    status |= hypgeom_pfq_jet_at_pivot(B, a, b, R, zp, wp);
    if (status != GR_SUCCESS)
        goto cleanup;
    if (diag != NULL)
        hypgeom_pfq_diagnostics(diag, mats + 0, B, mats + 1, wp);
    if (!acb_mat_solve(c_up, mats + 0, B, wp))
    {
        _acb_vec_indeterminate(res, len);
        goto cleanup;
    }

    if (need_low)
    {
        status |= acb_ode_local_monodromy(mono, dop, Dop, expos, 0, wp);
        if (status != GR_SUCCESS)
            goto cleanup;
    }

    int input_dominates = use_mid;
    for (int low = 0; low < 2; low++)
    {
        if (!(low ? need_low : need_up))
            continue;

        if (low)
            acb_mat_mul(c, mono, c_up, wp);
        else
            acb_mat_set(c, c_up);

        acb_mat_mul(val, mats + 1, c, wp);
        if (use_mid)
            input_dominates &= hypgeom_pfq_add_variation(val, F, dx, len, wp);

        for (slong i = 0; i < len; i++)
        {
            if (low && need_up)
                acb_union(res + i, res + i, acb_mat_entry(val, i, 0), wp);
            else
                acb_set(res + i, acb_mat_entry(val, i, 0));
        }
    }
    if (diag != NULL)
        diag->input_dominates = input_dominates;

cleanup:
    acb_mat_clear(mono);
    acb_mat_clear(val);
    acb_mat_clear(c);
    acb_mat_clear(c_up);
    acb_mat_clear(B);
    acb_mat_clear(F);
    acb_mat_clear(mats + 1);
    acb_mat_clear(mats + 0);
    acb_clear(dx);
    acb_clear(x);
    _acb_vec_clear(lcrt, order);
    _acb_vec_clear(pts, 2);
    acb_ode_exponents_clear(expos);
    gr_ctx_clear(ECC);

    return status;
}

/* Returns whether the multiset of entries of v is provably invariant under
   complex conjugation. */
static int
vec_is_conj_invariant(const gr_vec_t v, gr_ctx_t R)
{
    slong len = v->length;
    char * used = flint_calloc(len, 1);
    gr_ptr c;
    int res = 1;

    GR_TMP_INIT(c, R);

    for (slong i = 0; i < len && res; i++)
    {
        if (used[i])
            continue;
        gr_srcptr x = gr_vec_entry_srcptr(v, i, R);
        if (gr_conj(c, x, R) != GR_SUCCESS)
        {
            res = 0;
            break;
        }
        res = 0;
        for (slong j = i; j < len && !res; j++)
        {
            if (!used[j]
                && gr_equal(c, gr_vec_entry_srcptr(v, j, R), R) == T_TRUE)
            {
                used[i] = used[j] = 1;
                res = 1;
            }
        }
    }

    GR_TMP_CLEAR(c, R);
    flint_free(used);

    return res;
}

/* pFq(a; b; ·) is known to be real on the ball z when the lists of parameters
   are invariant under complex conjugation, z is real, and z < 1 when
   p = q + 1. */
static int
hypgeom_pfq_is_real(const gr_vec_t a, const gr_vec_t b, gr_ctx_t R,
                    const acb_t z)
{
    slong p = a->length, q = b->length;
    int real = arb_is_zero(acb_imagref(z));

    if (real && p == q + 1)
    {
        arb_t t;
        arb_init(t);
        arb_sub_ui(t, acb_realref(z), 1, MAG_BITS);
        real = arb_is_negative(t);
        arb_clear(t);
    }

    return real && vec_is_conj_invariant(a, R) && vec_is_conj_invariant(b, R);
}

/* Sets the imaginary parts of enclosures of real numbers to zero. */
static void
vec_zero_imag(acb_ptr v, slong len)
{
    for (slong i = 0; i < len; i++)
    {
        FLINT_ASSERT(arb_contains_zero(acb_imagref(v + i)));
        arb_zero(acb_imagref(v + i));
    }
}

int
acb_ode_hypgeom_pfq(acb_ptr res, const gr_vec_t a, const gr_vec_t b,
                    gr_ctx_t R, const acb_t z, slong len, slong prec)
{
    slong p = a->length, q = b->length;
    slong wp = prec + 32;
    slong max_wp = FLINT_MAX(wp, 10 * prec * FLINT_BIT_COUNT(prec));
    double r0 = 0.25, r1;

    int status = GR_SUCCESS;

    if (p > q + 1)
        return GR_UNABLE;

    if (len <= 0)
        return GR_SUCCESS;

    if (p == q + 1)
        wp += 2 * hypgeom_resonance_bits(a, b, R);
    wp = FLINT_MIN(wp, max_wp);

    gr_ctx_t Pol, Dop;
    gr_ctx_init_gr_poly(Pol, R);
    gr_ore_poly_ctx_init(Dop, Pol, 0, ORE_ALGEBRA_DERIVATIVE);

    gr_ore_poly_t dop;
    gr_ore_poly_init(dop, Dop);

    acb_t zp;
    acb_init(zp);
    acb_ptr res1 = _acb_vec_init(len);

    status |= hypgeom_operator_at_1(dop, a, b, R, Dop);
    if (status != GR_SUCCESS)
        goto cleanup;

    pfq_diag_t diag;
    acb_set_d(zp, 1. - r0);
    status |= hypgeom_pfq_eval(res, &diag, dop, Dop, a, b, R, zp, z, len, wp);
    if (status != GR_SUCCESS)
        goto cleanup;

    int real = hypgeom_pfq_is_real(a, b, R, z);
    if (real)
        vec_zero_imag(res, len);

    slong acc = vec_rel_accuracy_bits(res, len);
    if (acc >= prec || wp >= max_wp || diag.input_dominates)
        goto cleanup;

    /* Retry with a pivot closer to 1 and at a precision based on the observed
       loss.

       Moving the pivot closer to 1 makes the evaluation of the jet at the pivot
       more expensive (and often more prone to cancellation). However, with
       large parameters, the main difficulty is that the fundamental matrix at
       the pivot is ill-conditioned, with, empirically, log2(cond) ≈ C·sqrt(r)
       where r = 1 - pivot. */

    double kappa = diag.kappa, canc = diag.canc;
    int fm_ok = (diag.fm_acc > 0);
    if (kappa >= wp - 16)
        kappa *= 2;
    if (canc >= wp - 16)
        canc *= 2;

    r1 = r0;
    if (fm_ok && kappa > 32.)
        r1 = FLINT_MAX(r0 / 4, r0 * (32. / kappa) * (32. / kappa));
    double gain = fm_ok ? kappa * (1. - sqrt(r1 / r0)) : 0.;

    double loss;
    if (acc > -ARF_PREC_EXACT)
        loss = wp - acc;
    else if (fm_ok)
        loss = 2 * kappa + canc;
    else
        /* the summation itself failed, typically because of cancellation
           not anticipated by acb_ode_choose_prec */
        loss = FLINT_MAX(3 * wp, 2 * kappa + canc);

    slong wp1 = prec + 32 + (slong) (loss - gain);
    wp1 = FLINT_MAX(wp1, prec + 32);
    wp1 = FLINT_MIN(wp1, max_wp);

    acb_set_d(zp, 1. - r1);
    status |= hypgeom_pfq_eval(res1, NULL, dop, Dop, a, b, R, zp, z, len, wp1);

    if (status == GR_SUCCESS)
    {
        if (real)
            vec_zero_imag(res1, len);
        if (vec_rel_accuracy_bits(res1, len) > acc)
            _acb_vec_swap(res, res1, len);
    }

cleanup:
    _acb_vec_clear(res1, len);
    acb_clear(zp);
    gr_ore_poly_clear(dop, Dop);
    gr_ctx_clear(Dop);
    gr_ctx_clear(Pol);

    return status;
}
