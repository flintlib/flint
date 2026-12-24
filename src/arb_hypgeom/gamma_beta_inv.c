/*
    Copyright (C) 2026 David Gary

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "arb.h"
#include "arb_hypgeom.h"

/*
    We solve F(x) = t for x, where F is one of the functions

        P(a, x),        Q(a, x) = 1 - P(a, x),
        I(a, b; x),     1 - I(a, b; x) = I(b, a; 1 - x).

    Throughout, b = NULL stands for the gamma functions P and Q, and
    upper = 1 for the second function in each row, which decreases with x.
    We always have t <= 1/2, as we work with the function in the row that
    has the smaller value at the root, and for I and 1 - I the root is at
    most about 1/2, as we swap (a, b, x) for (b, a, 1 - x) otherwise. The
    smaller of x and 1 - x then gives the other to full relative accuracy.

    The function

        f(x) = F(x) - t    or, for upper = 1,    f(x) = t - F(x)

    increases with x, and

        1 / f'(x) = Gamma(a) x^(1-a) exp(x)
                    or    B(a, b) x^(1-a) (1-x)^(1-b).
*/

/*
    res = F(x) for an exact x, where F(x) is about t close to the root. For
    I and 1 - I = I(b, a; 1 - x), there are two ways: the function itself,
    or one minus the other one, which loses -log2(t) bits. We use the second
    way if the first result is not accurate enough to be compared with t,
    as I(a, b; x) cannot always be computed accurately. As the second way
    can be slow, we don't fall back to a way that has failed before it was
    ever accurate. works[0] is for the function itself and works[1] for one
    minus the other one: 0 before the way is used, 1 once it has been
    accurate, and -1 if it failed before that.
*/
static void
gamma_beta_inv_eval(arb_t res, const arb_t a, arb_srcptr b, const arb_t x,
    const arb_t t, int upper, int * works, slong prec)
{
    if (b == NULL)
    {
        if (upper)
            arb_hypgeom_gamma_upper(res, a, x, 1, prec);
        else
            arb_hypgeom_gamma_lower(res, a, x, 1, prec);
    }
    else
    {
        slong cancel = -arf_abs_bound_lt_2exp_si(arb_midref(t));
        slong limit = 10 * prec + 10000;
        slong wp, acc, best;
        int complement, k;
        arb_t y, r;

        arb_init(y);
        arb_init(r);

        /* As x <= 1/2, I(a, b; x) is usually easier to compute than
           I(b, a; 1 - x). So for 1 - I, we start with 1 - I(a, b; x),
           unless that loses far too many bits, or (from timings) more than
           prec bits for a large a and an x that is not tiny. */
        complement = upper && !(cancel > limit || (cancel > prec &&
                arf_cmpabs_2exp_si(arb_midref(a), 14) > 0 &&
                arf_cmpabs_2exp_si(arb_midref(x), -32) > 0));
        best = 0;

        for (k = 0; k < 2; k++, complement = !complement)
        {
            if (k == 1 && works[complement] < 0)
                break;

            if (complement && cancel > limit)
                continue;

            wp = complement ? prec + cancel : prec;

            if (upper != complement)
            {
                arb_sub_ui(y, x, 1, ARF_PREC_EXACT);
                arb_neg(y, y);
                arb_hypgeom_beta_lower(r, b, a, y, 1, wp);
            }
            else
            {
                arb_hypgeom_beta_lower(r, a, b, x, 1, wp);
            }

            if (complement)
            {
                arb_sub_ui(r, r, 1, wp);
                arb_neg(r, r);
            }

            /* The error of r compared with t */
            arb_add(y, r, t, prec);
            acc = arb_rel_accuracy_bits(y);

            if (k == 0 || acc > best)
            {
                arb_swap(res, r);
                best = acc;
            }

            if (acc >= 10)
            {
                works[complement] = 1;
                break;
            }

            if (works[complement] == 0)
                works[complement] = -1;
        }

        arb_clear(y);
        arb_clear(r);
    }
}

/* res = log(Gamma(a)) or log(B(a, b)) */
static void
gamma_beta_inv_lognorm(arb_t res, const arb_t a, arb_srcptr b, slong prec)
{
    if (b == NULL)
    {
        arb_lgamma(res, a, prec);
    }
    else
    {
        arb_t t;
        arb_init(t);
        arb_add(t, a, b, prec);
        arb_lgamma(t, t, prec);
        arb_lgamma(res, a, prec);
        arb_sub(res, res, t, prec);
        arb_lgamma(t, b, prec);
        arb_add(res, res, t, prec);
        arb_clear(t);
    }
}

/* res = 1 / f'(x) for an exact x, where c = log(Gamma(a)) or log(B(a, b)) */
static void
gamma_beta_inv_recip_deriv(arb_t res, const arb_t a, arb_srcptr b,
    const arb_t c, const arb_t x, slong prec)
{
    arb_t t, u, v;

    arb_init(t);
    arb_init(u);
    arb_init(v);

    arb_log(u, x, prec);
    arb_sub_ui(t, a, 1, prec);
    arb_mul(u, u, t, prec);
    arb_sub(v, c, u, prec);

    if (b == NULL)
    {
        arb_add(v, v, x, prec);
    }
    else
    {
        arb_neg(u, x);
        arb_log1p(u, u, prec);
        arb_sub_ui(t, b, 1, prec);
        arb_mul(u, u, t, prec);
        arb_sub(v, v, u, prec);
    }

    arb_exp(res, v, prec);

    arb_clear(t);
    arb_clear(u);
    arb_clear(v);
}

/*
    Bounds |f'(m) / f'(y) - 1| for all y in the ball x with midpoint m. By
    the mean value theorem, log(f'(m) / f'(y)) = (y - m) D(z) for some z in
    x, where

        D(z) = 1 - (a - 1) / z    or    (b - 1) / (1 - z) - (a - 1) / z

    is the derivative of log(1 / f'). For large a and b, evaluating f' on the
    ball would give a much larger bound. The bound is infinite if x contains
    0 or, for I, 1.
*/
static void
gamma_beta_inv_deriv_variation(mag_t res, const arb_t a, arb_srcptr b,
    const arb_t x, slong prec)
{
    arb_t t, u, v;

    arb_init(t);
    arb_init(u);
    arb_init(v);

    if (b == NULL)
    {
        arb_one(u);
    }
    else
    {
        arb_sub_ui(u, b, 1, prec);
        arb_sub_ui(v, x, 1, prec);
        arb_neg(v, v);
        arb_div(u, u, v, prec);
    }

    arb_sub_ui(t, a, 1, prec);
    arb_div(t, t, x, prec);
    arb_sub(t, u, t, prec);

    arb_get_mag(res, t);
    mag_mul(res, res, arb_radref(x));
    mag_expm1(res, res);

    arb_clear(t);
    arb_clear(u);
    arb_clear(v);
}

/*
    To find a starting value, we use w = log(x) or w = log(x / (1 - x)), and
    the function

        g(w) = log(F(x) / t)    or, for upper = 1,    g(w) = log(t / F(x)),

    which increases with w, with derivative

        g'(w) = x^a exp(-x) / (Gamma(a) F(x))
                or    x^a (1-x)^b / (B(a, b) F(x)).

    Sets g and dg to g(w) and g'(w), or to -1 or 1 and 0 if F(x) is too small
    to compute g(w), but certainly smaller than t / 2. Returns 0 if the error
    of F(x) is too large. As above, c = log(Gamma(a)) or log(B(a, b)).
*/
static int
gamma_beta_inv_log_ratio(arb_t g, arb_t dg, const arb_t a, arb_srcptr b,
    const arb_t c, const arb_t t, int upper, int * works, const arf_t w,
    slong prec)
{
    arb_t x, u, v;
    int ok;

    arb_init(x);
    arb_init(u);
    arb_init(v);

    arb_set_arf(u, w);

    if (b == NULL)
    {
        arb_exp(x, u, prec);
        arb_mul(dg, a, u, prec);
        arb_sub(dg, dg, x, prec);
    }
    else
    {
        /* log(1 - x) = -log(1 + e^w), log(x) = -log(1 + e^(-w)) */
        arb_exp(v, u, prec);
        arb_log1p(v, v, prec);
        arb_neg(u, u);
        arb_exp(u, u, prec);
        arb_log1p(u, u, prec);
        arb_mul(dg, a, u, prec);
        arb_addmul(dg, b, v, prec);
        arb_neg(dg, dg);
        arb_neg(u, u);
        arb_exp(x, u, prec);
    }

    arb_sub(dg, dg, c, prec);

    /* A starting value does not need the error of x, and if t is tiny, we
       can only compute 1 - I(a, b; x) accurately for an exact x. */
    mag_zero(arb_radref(x));
    gamma_beta_inv_eval(u, a, b, x, t, upper, works, prec);
    arb_div(u, u, t, prec);
    arb_log(g, u, prec);
    ok = mag_cmp_2exp_si(arb_radref(g), -10) < 0;

    if (ok)
    {
        arb_exp(dg, dg, prec);
        arb_div(dg, dg, u, prec);
        arb_div(dg, dg, t, prec);
    }
    else
    {
        arb_mul_2exp_si(u, u, 1);
        arb_sub_ui(u, u, 1, prec);
        ok = arb_is_negative(u);
        arb_set_si(g, -1);
        arb_zero(dg);
    }

    if (upper)
        arb_neg(g, g);

    arb_clear(x);
    arb_clear(u);
    arb_clear(v);

    return ok;
}

/* Approximation of the root, to be validated, or NaN. Sets extraprec to the
   number of extra bits that F needs, and gives up if that is more than
   limit. */
static void
gamma_beta_inv_guess(arb_t res, slong * extraprec, const arb_t a,
    arb_srcptr b, const arb_t t, int upper, int * works, slong limit)
{
    arb_t c, u, v, g, dg;
    arf_t w, next, lo, hi, step;
    mag_t err, m;
    slong prec, abits, bbits, e;
    int i, fails, newton, below;

    arb_init(c);
    arb_init(u);
    arb_init(v);
    arb_init(g);
    arb_init(dg);
    arf_init(w);
    arf_init(next);
    arf_init(lo);
    arf_init(hi);
    arf_init(step);
    mag_init(err);
    mag_init(m);

    abits = arf_abs_bound_lt_2exp_si(arb_midref(a));
    bbits = (b == NULL) ? abits : arf_abs_bound_lt_2exp_si(arb_midref(b));

    /* For a large or tiny shape or a tiny t, F needs more bits. */
    *extraprec = 15 + fmpz_bits(ARF_EXPREF(arb_midref(t))) + FLINT_ABS(abits);
    if (b != NULL)
        *extraprec += FLINT_MAX(0, bbits);

    if (*extraprec > limit)
    {
        arb_indeterminate(res);
        goto cleanup;
    }

    prec = *extraprec + 50;
    gamma_beta_inv_lognorm(c, a, b, prec);

    /*
        For small x, the series of P and I give log(x) = u + O(x / (a + 1))
        or u + O((b - 1) x / (a + 1)), where u = log(p a Gamma(a)) / a or
        log(p a B(a, b)) / a, and p = t or 1 - t. If u gives a tiny x, it is
        accurate.
    */
    if (upper)
    {
        arb_neg(u, t);
        arb_log1p(u, u, prec);
    }
    else
    {
        arb_log(u, t, prec);
    }
    arb_log(v, a, prec);
    arb_add(u, u, v, prec);
    arb_add(u, u, c, prec);
    arb_div(u, u, a, prec);

    e = 0;
    if (b != NULL)
    {
        /* |b - 1| / (a + 1) < 2^e */
        arb_sub_ui(v, b, 1, prec);
        arb_add_ui(g, a, 1, prec);
        arb_div(v, v, g, prec);
        e = FLINT_MAX(0, arf_abs_bound_lt_2exp_si(arb_midref(v)));
    }

    if (arf_cmp_si(arb_midref(u), -40 - e) < 0)
    {
        arb_exp(res, u, prec);
        arf_get_mag(err, arb_midref(res));
        mag_mul_2exp_si(err, err, -50);
        arb_add_error_mag(res, err);
        goto cleanup;
    }

    /* For large a and b, F changes from near 0 to near 1 when w changes by
       a few times min(a, b)^(-1/2), close to the mean, w = log(a) or
       log(a / b). We start slightly below the mean, and from u otherwise. */
    e = FLINT_MAX(0, FLINT_MIN(abits, bbits)) / 2;

    if (e > 4)
    {
        if (b == NULL)
        {
            arb_log(u, a, prec);
        }
        else
        {
            arb_div(u, a, b, prec);
            arb_log(u, u, prec);
        }

        arb_one(v);
        arb_mul_2exp_si(v, v, -e - 2);
        arb_sub(u, u, v, prec);
    }

    arf_set(w, arb_midref(u));
    arf_one(step);
    arf_mul_2exp_si(step, step, 2 - e);
    arf_neg_inf(lo);
    arf_pos_inf(hi);
    fails = 0;

    /* Newton's method on g, with lo < root < hi. The steps are limited at
       first, and replaced by bisection if they leave (lo, hi). */
    for (i = 0; i < 200; i++)
    {
        if (!gamma_beta_inv_log_ratio(g, dg, a, b, c, t, upper, works, w,
                prec))
        {
            /* Validating a root where F needs still more bits would be very
               slow, if possible at all. */
            *extraprec *= 2;

            if (++fails > 3 || *extraprec > limit)
            {
                arb_indeterminate(res);
                goto cleanup;
            }

            prec = *extraprec + 50;
            gamma_beta_inv_lognorm(c, a, b, prec);
            continue;
        }

        arb_get_mag(err, g);
        if (mag_cmp_2exp_si(err, -24) < 0 || arb_contains_zero(g))
            break;

        below = arf_sgn(arb_midref(g)) < 0;
        arf_set(below ? lo : hi, w);

        newton = arb_is_positive(dg);
        if (newton)
        {
            arb_div(u, g, dg, prec);
            arb_neg(u, u);
            /* In the upper tail, log(F(x)) is closer to linear in e^w than
               in w. A Newton step for e^w is log(1 + u) for w, and avoids
               going much too far, where F is expensive to compute. */
            if (upper && below)
                arb_log1p(u, u, prec);
            arf_add(next, w, arb_midref(u), prec, ARF_RND_NEAR);
        }

        if (arf_is_finite(lo) && arf_is_finite(hi))
        {
            if (!newton || arf_cmp(next, lo) <= 0 || arf_cmp(next, hi) >= 0)
            {
                arf_add(next, lo, hi, prec, ARF_RND_NEAR);
                arf_mul_2exp_si(next, next, -1);
            }
        }
        else if (!newton || arf_cmpabs(arb_midref(u), step) > 0)
        {
            if (below)
                arf_add(next, w, step, prec, ARF_RND_NEAR);
            else
                arf_sub(next, w, step, prec, ARF_RND_NEAR);
            arf_mul_2exp_si(step, step, 2);
        }

        arf_swap(w, next);
    }

    if (i == 200)
    {
        arb_indeterminate(res);
        goto cleanup;
    }

    /* The distance from w to the root is about g / g'. */
    arb_get_mag(err, g);
    mag_mul_2exp_si(err, err, 1);
    arb_get_mag_lower(m, dg);
    mag_div(err, err, m);

    /* x = e^w or 1 / (1 + e^(-w)) */
    arb_set_arf(u, w);
    if (b == NULL)
    {
        arb_exp(res, u, prec);
    }
    else
    {
        arb_neg(u, u);
        arb_exp(u, u, prec);
        arb_add_ui(u, u, 1, prec);
        arb_inv(res, u, prec);
    }
    arf_get_mag(m, arb_midref(res));
    mag_mul(err, err, m);
    arb_add_error_mag(res, err);

cleanup:
    arb_clear(c);
    arb_clear(u);
    arb_clear(v);
    arb_clear(g);
    arb_clear(dg);
    arf_clear(w);
    arf_clear(next);
    arf_clear(lo);
    arf_clear(hi);
    arf_clear(step);
    mag_clear(err);
    mag_clear(m);
}

/* The root, for a and b exact and positive, and t exact with 0 < t <= 1/2.
   This is the iteration of erfinv, but if it does not reach the goal, we
   still return the best enclosure that it has proved. We give up if F needs
   more than limit extra bits. */
static void
gamma_beta_inv_precise(arb_t res, const arb_t a, arb_srcptr b, const arb_t t,
    int upper, slong prec, slong limit)
{
    slong wp, extraprec, goal, acc, abits, bbits;
    arb_t f, root, best, mid, step, u, c;
    mag_t err, m;
    int validated, accurate, stalled;
    int works[2] = {0, 0};

    /* Give up, as erfinv does, if this needs too much precision: for tiny a,
       a tiny root has relative condition number about 1 / a, and for large
       shapes, f' and I lose about log2(max(a, b)) bits. */
    abits = arf_abs_bound_lt_2exp_si(arb_midref(a));
    bbits = (b == NULL) ? 0 : arf_abs_bound_lt_2exp_si(arb_midref(b));

    if (FLINT_ABS(abits) > limit || bbits > limit)
    {
        arb_indeterminate(res);
        return;
    }

    arb_init(f);
    arb_init(root);
    arb_init(best);
    arb_init(mid);
    arb_init(step);
    arb_init(u);
    arb_init(c);
    mag_init(err);
    mag_init(m);

    goal = prec * 1.001 + 5;
    gamma_beta_inv_guess(root, &extraprec, a, b, t, upper, works, limit);
    arb_indeterminate(best);
    validated = stalled = 0;

    while (!validated || arb_rel_accuracy_bits(root) <= goal)
    {
        /* Give up with the best proven enclosure, if any. In particular, a
           useless guess might not even be in the domain of F. */
        if (arb_rel_accuracy_bits(root) < 1 || stalled > 5 ||
            extraprec > limit)
        {
            arb_swap(root, best);
            break;
        }

        acc = FLINT_MIN(FLINT_MAX(arb_rel_accuracy_bits(root), 0), goal);

        /* We should get double the accuracy, and need no more than goal. */
        wp = FLINT_MIN(acc * 2, goal) + extraprec;

        arb_set(mid, root);
        mag_zero(arb_radref(mid));

        gamma_beta_inv_eval(f, a, b, mid, t, upper, works, wp);
        arb_sub(f, f, t, wp);
        if (upper)
            arb_neg(f, f);

        /* step = f(mid) / f'(mid) */
        gamma_beta_inv_lognorm(c, a, b, wp);
        gamma_beta_inv_recip_deriv(step, a, b, c, mid, wp);
        arb_mul(step, step, f, wp);

        /* u = mid - f(mid) / f'(root) */
        gamma_beta_inv_deriv_variation(err, a, b, root, wp);
        arb_get_mag(m, step);
        mag_mul(err, err, m);
        arb_sub(u, mid, step, wp);
        arb_add_error_mag(u, err);

        /* Whether f tells on which side of the root we are. */
        accurate = arb_is_finite(f) && !arb_contains_zero(f);

        if (arb_contains_interior(root, u))
        {
            /* Interval Newton proves inclusion. */
            validated = 1;
            arb_swap(root, u);
        }
        else if (accurate)
        {
            /* Try to improve the guess with a floating-point Newton step.
               The step is a good guess for the error. */
            arf_swap(arb_midref(root), arb_midref(u));
            mag_mul_2exp_si(arb_radref(root), m, 1);
            validated = 0;
        }

        if (validated && arb_rel_accuracy_bits(root) >
                            arb_rel_accuracy_bits(best) + 1)
        {
            arb_set(best, root);
            stalled = 0;
        }
        else
        {
            /* Use more working precision to get out of any numerical
               difficulties, and much more if the error of f is the limit:
               if f can be zero, or if the second step in a row does not
               improve a proven enclosure. */
            if (arb_is_finite(best))
                stalled++;
            if (!accurate || stalled > 1)
                extraprec *= 2;
            else
                extraprec = extraprec * 1.05 + 10;
        }
    }

    arb_set_round(res, root, prec);

    arb_clear(f);
    arb_clear(root);
    arb_clear(best);
    arb_clear(mid);
    arb_clear(step);
    arb_clear(u);
    arb_clear(c);
    mag_clear(err);
    mag_clear(m);
}

/*
    Whether the root of F(x) = t is above 1/2, for F = I(a, b; x) or
    1 - I(a, b; x). Near 1/2 either answer will do: it only decides which of
    x and 1 - x we solve for. We compare at 64 bits. For large shapes,
    F(1/2) loses about log2(max(a, b)) bits, so if that is not decided, we
    add that many bits, up to limit. If the comparison is still not decided,
    the root is near 1/2 or F(1/2) could not be computed accurately, and we
    compare the mean a / (a + b) with 1/2 instead.
*/
static int
beta_inv_root_above_half(const arb_t a, const arb_t b, const arb_t t,
    int upper, slong limit)
{
    arb_t h, F;
    arb_srcptr p, q;
    slong prec;
    int above;

    arb_init(h);
    arb_init(F);

    prec = FLINT_MAX(arf_abs_bound_lt_2exp_si(arb_midref(a)),
                     arf_abs_bound_lt_2exp_si(arb_midref(b)));
    prec = 64 + FLINT_MIN(FLINT_MAX(prec, 0), limit);

    arb_one(h);
    arb_mul_2exp_si(h, h, -1);

    /* 1 - I(a, b; 1/2) = I(b, a; 1/2) */
    p = upper ? b : a;
    q = upper ? a : b;

    arb_hypgeom_beta_lower(F, p, q, h, 1, 64);
    if (!arb_lt(F, t) && !arb_gt(F, t) && prec > 64)
        arb_hypgeom_beta_lower(F, p, q, h, 1, prec);

    if (arb_lt(F, t))
        above = !upper;
    else if (arb_gt(F, t))
        above = upper;
    else
        above = arf_cmp(arb_midref(a), arb_midref(b)) > 0;

    arb_clear(h);
    arb_clear(F);

    return above;
}

/* The root of F(x) = t for exact a > 0, b > 0 and 0 <= t <= 1. We solve for
   x or 1 - x with an accuracy of wp bits, and round 1 - x to prec bits. As
   in erfinv, we give up if F needs more than 10 prec + 10000 extra bits. */
static void
gamma_beta_inv_exact(arb_t res, const arf_t a, arf_srcptr b, const arf_t t,
    int upper, slong wp, slong prec)
{
    slong limit = 10 * prec + 10000;
    arb_t A, B, T;

    if (arf_is_zero(t) || arf_is_one(t))
    {
        if (arf_is_one(t) == upper)
            arb_zero(res);
        else if (b == NULL)
            arb_pos_inf(res);
        else
            arb_one(res);
        return;
    }

    arb_init(A);
    arb_init(B);
    arb_init(T);

    arb_set_arf(A, a);
    if (b != NULL)
        arb_set_arf(B, b);
    arb_set_arf(T, t);

    /* Solve with the smaller of t and 1 - t. */
    if (arf_cmp_2exp_si(t, -1) > 0)
    {
        arb_sub_ui(T, T, 1, ARF_PREC_EXACT);
        arb_neg(T, T);
        upper = !upper;
    }

    if (b == NULL)
    {
        gamma_beta_inv_precise(res, A, NULL, T, upper, wp, limit);
    }
    else if (!beta_inv_root_above_half(A, B, T, upper, limit))
    {
        gamma_beta_inv_precise(res, A, B, T, upper, wp, limit);
    }
    else
    {
        /* I(a, b; x) = 1 - I(b, a; 1 - x) */
        gamma_beta_inv_precise(res, B, A, T, !upper, wp, limit);
        arb_sub_ui(res, res, 1, prec);
        arb_neg(res, res);
    }

    arb_clear(A);
    arb_clear(B);
    arb_clear(T);
}

/*
    For inexact arguments, the result encloses the roots at two corners of
    the input balls. If the balls are narrow, these roots are close, so
    rather than solving again at the second corner (a, b, t), we take one
    interval Newton step there from the midpoint m of the first root x1:

        N = m - f(m) / f'(X),    X = [m +/- 2 |s|],    s = f(m) / f'(m),

    where f is the function for the second corner. If N lies in the
    interior of X, it contains the second root. This needs one evaluation
    of F, with the extra precision that gamma_beta_inv_guess starts with.
    Returns 0 if the step fails.
*/
static int
gamma_beta_inv_step(arb_t res, const arb_t x1, const arf_t a, arf_srcptr b,
    const arf_t t, int upper, slong wp, slong prec)
{
    slong abits, bbits, extraprec, evalprec;
    arb_t A, B, T, X, N, s, c;
    mag_t err, m;
    int swap, ok, works[2] = {0, 0};

    if (!arb_is_finite(x1) || arf_sgn(arb_midref(x1)) <= 0 ||
        (b != NULL && arf_cmp_si(arb_midref(x1), 1) >= 0) ||
        arf_sgn(t) <= 0 || arf_cmp_si(t, 1) >= 0)
        return 0;

    arb_init(A);
    arb_init(B);
    arb_init(T);
    arb_init(X);
    arb_init(N);
    arb_init(s);
    arb_init(c);
    mag_init(err);
    mag_init(m);

    arb_set_arf(A, a);
    if (b != NULL)
        arb_set_arf(B, b);
    arb_set_arf(T, t);

    /* As in gamma_beta_inv_exact, work with the smaller of t and 1 - t, and
       for I, solve for the smaller of x and 1 - x. */
    if (arf_cmp_2exp_si(t, -1) > 0)
    {
        arb_sub_ui(T, T, 1, ARF_PREC_EXACT);
        arb_neg(T, T);
        upper = !upper;
    }

    swap = (b != NULL && arf_cmp_2exp_si(arb_midref(x1), -1) > 0);
    if (swap)
    {
        arb_swap(A, B);
        arb_sub_ui(X, x1, 1, prec);
        arb_neg(X, X);
        upper = !upper;
    }
    else
    {
        arb_set(X, x1);
    }

    /* The step starts from the midpoint of x1, or of 1 - x1, which is no
       use if that is not accurate, as when it is too close to 0 for prec. */
    ok = (arb_rel_accuracy_bits(X) >= 16);
    mag_zero(arb_radref(X));

    /* As in gamma_beta_inv_guess and gamma_beta_inv_precise */
    abits = arf_abs_bound_lt_2exp_si(arb_midref(A));
    bbits = (b == NULL) ? 0 : arf_abs_bound_lt_2exp_si(arb_midref(B));
    extraprec = 15 + fmpz_bits(ARF_EXPREF(arb_midref(T))) + FLINT_ABS(abits) +
        FLINT_MAX(0, bbits);
    ok = ok && (extraprec <= 10 * prec + 10000);

    if (ok)
    {
        evalprec = wp * 1.001 + 5 + extraprec;

        gamma_beta_inv_eval(N, A, (b == NULL) ? NULL : B, X, T, upper, works,
            evalprec);
        arb_sub(N, N, T, evalprec);
        if (upper)
            arb_neg(N, N);

        gamma_beta_inv_lognorm(c, A, (b == NULL) ? NULL : B, evalprec);
        gamma_beta_inv_recip_deriv(s, A, (b == NULL) ? NULL : B, c, X,
            evalprec);
        arb_mul(s, s, N, evalprec);

        arb_get_mag(m, s);
        mag_mul_2exp_si(arb_radref(X), m, 1);
        gamma_beta_inv_deriv_variation(err, A, (b == NULL) ? NULL : B, X,
            evalprec);
        mag_mul(err, err, m);

        arb_set_arf(N, arb_midref(X));
        arb_sub(N, N, s, evalprec);
        arb_add_error_mag(N, err);

        ok = arb_is_finite(N) && arb_contains_interior(X, N);
    }

    if (ok)
    {
        if (swap)
        {
            arb_sub_ui(N, N, 1, prec);
            arb_neg(N, N);
        }
        arb_swap(res, N);
    }

    arb_clear(A);
    arb_clear(B);
    arb_clear(T);
    arb_clear(X);
    arb_clear(N);
    arb_clear(s);
    arb_clear(c);
    mag_clear(err);
    mag_clear(m);

    return ok;
}

static void
gamma_beta_inv(arb_t res, const arb_t a, arb_srcptr b, const arb_t t,
    int upper, slong prec)
{
    arf_t alo, ahi, blo, bhi, tlo, thi;
    arb_t xlo, xhi;
    slong acc, e, wp, n;
    int narrow;

    if (!arb_is_finite(a) || !arb_is_positive(a) || !arb_is_finite(t) ||
        (b != NULL && (!arb_is_finite(b) || !arb_is_positive(b))))
    {
        arb_indeterminate(res);
        return;
    }

    /* At t = 0 and t = 1, the root does not depend on a and b. */
    if (arb_is_exact(t) &&
        (arf_is_zero(arb_midref(t)) || arf_is_one(arb_midref(t)) ||
            (arb_is_exact(a) && (b == NULL || arb_is_exact(b)))))
    {
        if (arf_sgn(arb_midref(t)) < 0 || arf_cmp_si(arb_midref(t), 1) > 0)
            arb_indeterminate(res);
        else
            gamma_beta_inv_exact(res, arb_midref(a),
                (b == NULL) ? NULL : arb_midref(b), arb_midref(t), upper,
                prec, prec);
        return;
    }

    arf_init(alo);
    arf_init(ahi);
    arf_init(blo);
    arf_init(bhi);
    arf_init(tlo);
    arf_init(thi);
    arb_init(xlo);
    arb_init(xhi);

    /* As in erfinv, solve no more precisely than the inputs warrant. The
       root can be more accurate than the inputs, by up to about log2(a)
       bits for large shapes (log2(min(a, b)) for I), and log2(-log(t))
       bits in the tails. */
    acc = FLINT_MIN(arb_rel_accuracy_bits(a), arb_rel_accuracy_bits(t));
    e = arf_abs_bound_lt_2exp_si(arb_midref(a));
    if (b != NULL)
    {
        acc = FLINT_MIN(acc, arb_rel_accuracy_bits(b));
        e = FLINT_MIN(e, arf_abs_bound_lt_2exp_si(arb_midref(b)));
    }
    acc = FLINT_MAX(FLINT_MIN(acc, prec), 0);

    /* For large shapes, F goes from near 0 to near 1 as x (or 1 - x) changes
       by a few times min(a, b)^(-1/2) relative to itself, so one Newton step
       from the root at one corner of the inputs can only enclose the root at
       the other if they are much narrower than that. */
    narrow = (acc >= FLINT_MAX(16, FLINT_MAX(e, 0) / 2 + 8));

    e = FLINT_MIN(FLINT_MAX(e, 0), prec);
    e += FLINT_MIN((slong) fmpz_bits(ARF_EXPREF(arb_midref(t))), prec);
    wp = FLINT_MAX(FLINT_MIN(prec, acc + MAG_BITS + e), 2);

    /* The endpoints of the inputs, rounded outward, which never crosses
       0 or 1. This only rounds an endpoint that needs far more bits than
       its midpoint. */
    n = 10 * prec + 10000;
    arb_get_lbound_arf(alo, a, arf_bits(arb_midref(a)) + n);
    arb_get_ubound_arf(ahi, a, arf_bits(arb_midref(a)) + n);
    if (b != NULL)
    {
        arb_get_lbound_arf(blo, b, arf_bits(arb_midref(b)) + n);
        arb_get_ubound_arf(bhi, b, arf_bits(arb_midref(b)) + n);
    }
    arb_get_lbound_arf(tlo, t, arf_bits(arb_midref(t)) + n);
    arb_get_ubound_arf(thi, t, arf_bits(arb_midref(t)) + n);

    if (arf_sgn(tlo) < 0 || arf_cmp_si(thi, 1) > 0)
    {
        arb_indeterminate(res);
    }
    else
    {
        /* The root increases with a and decreases with b. It increases with
           t for P and I, and decreases with t for Q and 1 - I. */
        gamma_beta_inv_exact(xlo, alo, (b == NULL) ? NULL : bhi,
            upper ? thi : tlo, upper, wp, prec);

        if (!narrow || !gamma_beta_inv_step(xhi, xlo, ahi,
                (b == NULL) ? NULL : blo, upper ? tlo : thi, upper, wp, prec))
            gamma_beta_inv_exact(xhi, ahi, (b == NULL) ? NULL : blo,
                upper ? tlo : thi, upper, wp, prec);

        if (!arb_is_finite(xlo) || !arb_is_finite(xhi))
        {
            arb_indeterminate(res);
        }
        else
        {
            arb_get_lbound_arf(alo, xlo, prec);
            arb_get_ubound_arf(ahi, xhi, prec);
            arb_set_interval_arf(res, alo, ahi, prec);
        }
    }

    arf_clear(alo);
    arf_clear(ahi);
    arf_clear(blo);
    arf_clear(bhi);
    arf_clear(tlo);
    arf_clear(thi);
    arb_clear(xlo);
    arb_clear(xhi);
}

void
arb_hypgeom_gamma_lower_inv(arb_t res, const arb_t s, const arb_t p,
    slong prec)
{
    gamma_beta_inv(res, s, NULL, p, 0, prec);
}

void
arb_hypgeom_gamma_upper_inv(arb_t res, const arb_t s, const arb_t q,
    slong prec)
{
    gamma_beta_inv(res, s, NULL, q, 1, prec);
}

void
arb_hypgeom_beta_lower_inv(arb_t res, const arb_t a, const arb_t b,
    const arb_t p, slong prec)
{
    gamma_beta_inv(res, a, b, p, 0, prec);
}

void
arb_hypgeom_beta_upper_inv(arb_t res, const arb_t a, const arb_t b,
    const arb_t q, slong prec)
{
    gamma_beta_inv(res, a, b, q, 1, prec);
}
