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
#include "acb.h"
#include "arb/impl.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/* x^(-p) for x > 0 by binary powering (faster than pow for small p) */
static double
_d_pow_neg(double x, ulong p)
{
    double r = 1.0, y = 1.0 / x;

    while (p != 0)
    {
        if (p & 1)
            r *= y;
        y *= y;
        p >>= 1;
    }

    return r;
}

/*
    Upper bound for sup |psi^(m)(z)| over the ball z (m = 0: the digamma
    function), for propagating the radius of an input ball through the
    gamma function and its relatives, by mag arithmetic only.

    With K0 >= 0 the smallest integer such that Re(z) + K0 >= 1 on the
    ball, and D_k a lower bound for |z + k| on the ball,

        psi(z) = psi(z + K0) - sum_(k<K0) 1/(z+k),
        psi^(m)(z) = (-1)^(m+1) m! sum_(k>=0) 1/(z+k)^(m+1)  (m >= 1).

    For w = z + K0 (Re(w) >= 1):

      m = 0: |psi(w)| <= |log w| + 1/(2|w|) + E, with E the bound of
             acb_gamma_stirling_bound for the first derivative and no terms,
             and |log w| <= log |w| + min(pi/2, |Im w| / Re w);
      m >= 1: sum_(k>=0) |w+k|^(-m-1) <= |w|^(-m-1) + int_0^inf
             ((a+t)^2 + b^2)^(-(m+1)/2) dt with a <= Re(w), b <= |Im(w)|,
             and the integral is at most min(1/(m a^m), (pi/2) / b^m).

    Returns infinity if the ball contains a pole, comes closer to one than
    the lower bounds resolve, or needs K0 > 64 (very negative real parts,
    which the callers handle by the reflection formula).
*/
/* The shift K0 >= 0: Re(z) + K0 >= 1 on the ball, or K0 = 0 if the ball
   lies in the sector |Im(z)| >= max(1, -Re(z)) (where the Stirling
   bounds apply without a shift); -1 if K0 would exceed 64. */
static slong
_psi_shift(const acb_t z)
{
    arf_t lo;
    mag_t b;
    slong K0;

    arf_init(lo);
    mag_init(b);

    arb_get_lbound_arf(lo, acb_realref(z), MAG_BITS);
    arb_get_mag_lower(b, acb_imagref(z));

    if (arf_cmp_si(lo, 1) >= 0)
    {
        K0 = 0;
    }
    else if (mag_cmp_2exp_si(b, 0) >= 0 && (arf_sgn(lo) >= 0 || arf_cmpabs_mag(lo, b) <= 0))
    {
        K0 = 0;
    }
    else if (arf_cmp_si(lo, -63) < 0)
    {
        K0 = -1;
    }
    else
    {
        arf_neg(lo, lo);
        arf_add_ui(lo, lo, 1, MAG_BITS, ARF_RND_UP);
        K0 = arf_get_si(lo, ARF_RND_CEIL);
    }

    arf_clear(lo);
    mag_clear(b);
    return K0;
}

/* The same in double precision for moderate input; returns 0 if not
   applicable. With lower and upper bounds Dl, Du for |w| on the ball:
   m = 0: |log |w|| + |arg w| + 1/(2 Dl) + E, where for Re(w) > 0 the
   Stirling remainder (acb_gamma_stirling_bound with n = 1, k = 1) is
   E = Du / (6 Dl^3 cos(arg(w)/2)^3) <= 0.4718 Du / Dl^3, and in the
   sector |arg(w)| <= 3 pi/4, E <= 2.98 Du / Dl^3. */
static int
_psi_bound_noshift_d(mag_t res, const acb_t w, ulong m)
{
    double a, b, ra, rb, Dl, Du, al, bl, bu, t, u, f;
    int right;
    ulong i;

    if (m > 40 ||
        arf_cmpabs_2exp_si(arb_midref(acb_realref(w)), 30) > 0 ||
        arf_cmpabs_2exp_si(arb_midref(acb_imagref(w)), 30) > 0 ||
        mag_cmp_2exp_si(arb_radref(acb_realref(w)), 20) > 0 ||
        mag_cmp_2exp_si(arb_radref(acb_imagref(w)), 20) > 0)
        return 0;

    a = arf_get_d(arb_midref(acb_realref(w)), ARF_RND_NEAR);
    b = arf_get_d(arb_midref(acb_imagref(w)), ARF_RND_NEAR);
    ra = mag_get_d(arb_radref(acb_realref(w))) + (fabs(a) + 1) * ldexp(1.0, -52);
    rb = mag_get_d(arb_radref(acb_imagref(w))) + (fabs(b) + 1) * ldexp(1.0, -52);
    ra *= (1 + 1e-14);
    rb *= (1 + 1e-14);

    al = a - ra;                       /* Re(w) >= al */
    bl = FLINT_MAX(fabs(b) - rb, 0.0); /* |Im(w)| >= bl */
    bu = fabs(b) + rb;
    right = (al > 0.5);

    if (!right && (bl < 1.0 || al < -bl))
        return 0;

    Du = sqrt((fabs(a) + ra) * (fabs(a) + ra) + bu * bu) * (1 + 1e-14);
    if (right)
        Dl = sqrt(al * al + bl * bl) * (1 - 1e-14);
    else
        Dl = bl * (1 - 1e-14);
    if (!(Dl > 1e-3))
        return 0;

    if (m == 0)
    {
        t = FLINT_MAX(fabs(log(Du)), fabs(log(Dl))) * (1 + 1e-14) + 1e-15;
        if (right)
            u = FLINT_MIN(atan(bu / al) * (1 + 1e-14) + 1e-15, 1.5708);
        else
            u = 3.1416;
        t += u;
        t += 0.5 / Dl;
        t += (right ? 0.4718 : 3.0) * Du / (Dl * Dl * Dl);
    }
    else
    {
        /* m! (Dl^(-m-1) + min(1/(m al^m), pi / bl^m)) */
        t = _d_pow_neg(Dl, m + 1);
        u = HUGE_VAL;
        if (right)
            u = _d_pow_neg(al, m) / m;
        if (bl > 0)
            u = FLINT_MIN(u, 3.1416 * _d_pow_neg(bl, m));
        t += u;
        f = 1.0;
        for (i = 2; i <= m; i++)
            f *= i;
        t *= f;
    }

    if (!(t < 1e300))
        return 0;

    mag_set_d(res, t * (1 + 1e-12));
    return 1;
}

/* sup |psi^(m)(w)| on a ball w with Re(w) >= 1 or in the sector of
   _psi_shift (no shift) */
static void
_psi_bound_noshift(mag_t res, const acb_t w, ulong m)
{
    mag_t D, t, u, a, b;
    int right = arb_is_positive(acb_realref(w)) &&
                arf_cmp_si(arb_midref(acb_realref(w)), 0) > 0;

    if (_psi_bound_noshift_d(res, w, m))
        return;

    mag_init(D);
    mag_init(t);
    mag_init(u);
    mag_init(a);
    mag_init(b);

    acb_get_mag_lower(D, w);
    arb_get_mag_lower(b, acb_imagref(w));
    if (right)
        arb_get_mag_lower(a, acb_realref(w));

    if (mag_is_zero(D) || (!right && mag_cmp_2exp_si(b, 0) < 0))
    {
        mag_inf(res);
    }
    else if (m == 0)
    {
        mag_t E;
        mag_init(E);

        /* |log w| <= |log |w|| + |arg w| */
        acb_get_mag(t, w);
        mag_log(t, t);
        mag_neg_log(u, D);
        if (mag_cmp(u, t) > 0)
            mag_swap(t, u);

        if (right && !mag_is_zero(a))
        {
            arb_get_mag(u, acb_imagref(w));
            mag_div(u, u, a);
            if (mag_cmp_2exp_si(u, 1) > 0)
                mag_set_ui_2exp_si(u, 13, -3);  /* 1.625 >= pi/2 */
        }
        else
        {
            mag_set_ui_2exp_si(u, 13, -2);      /* 3.25 >= pi */
        }
        mag_add(t, t, u);

        /* + 1/(2|w|) + the Stirling remainder */
        mag_inv(u, D);
        mag_mul_2exp_si(u, u, -1);
        mag_add(t, t, u);
        acb_gamma_stirling_bound(E, w, 1, 1, 1);
        mag_add(res, t, E);

        mag_clear(E);
    }
    else
    {
        /* sum_(k>=0) |w+k|^(-m-1) <= |w|^(-m-1) + integral, the integral
           at most 1/(m a^m) (Re(w) >= a > 0) and at most
           int_R (t^2 + b^2)^(-(m+1)/2) dt <= pi / b^m */
        mag_inv(t, D);
        mag_pow_ui(t, t, m + 1);

        mag_inf(u);
        if (right && !mag_is_zero(a))
        {
            mag_inv(u, a);
            mag_pow_ui(u, u, m);
            mag_div_ui(u, u, m);
        }

        if (!mag_is_zero(b))
        {
            mag_t v;
            mag_init(v);
            mag_inv(v, b);
            mag_pow_ui(v, v, m);
            mag_mul_ui(v, v, 4);   /* >= pi */
            if (mag_cmp(v, u) < 0)
                mag_swap(u, v);
            mag_clear(v);
        }

        mag_add(t, t, u);
        mag_fac_ui(u, m);
        mag_mul(res, t, u);
    }

    mag_clear(D);
    mag_clear(t);
    mag_clear(u);
    mag_clear(a);
    mag_clear(b);
}

/* Bounds for the shift sum T(z) = sum_(k<K0) (z+k)^(-p) on the ball:
   sup |T| (if sup is not NULL) and sup |T(z) - T(m)| (if diff is not
   NULL), where m is the midpoint and r >= |z - m|. The values at the
   midpoint are computed in ball arithmetic at low precision, which
   captures the cancellation between terms of both signs:

     sup |T| <= |T(m)| + r p sum_k D_k^(-p-1),
     sup |T(z) - T(m)| <= min(r (|T'(m)| + r p (p+1) sum_k D_k^(-p-2)),
                              sum_k min(r p D_k^(-p-1), D_k^(-p) + |m+k|^(-p))).

   Returns 0 if some D_k vanishes. */
/* The same in double precision, for moderate input; returns 0 if not
   applicable. The ball is contained in the disk around the double
   midpoint m' with radius r' = r + |m - m'|, which takes the place of the
   midpoint in the bound for sup |T| and in the bound for sup |T'| (the
   variation itself is r times the latter); the rounding errors of the
   sums are bounded by
   (4p + 16) 2^-53 times the sums of the absolute values of the terms,
   and all bounds are inflated by a safety factor. */
static int
_shift_sum_bounds_d(mag_t sup, mag_t diff, const acb_t z, slong K0, ulong p, const mag_t r)
{
    double a, b, r0, rr, ex, ab, D, M, s1, s2, s3r, s3c, Sabs, S1abs, u, v, w, mag2;
    double Tre, Tim, T1re, T1im, cre, cim, pre, pim, qre, qim, tre, tim;
    slong k;
    ulong i;

    if (p > 40 || K0 > 64)
        return 0;

    if (arf_cmpabs_2exp_si(arb_midref(acb_realref(z)), 20) > 0 ||
        arf_cmpabs_2exp_si(arb_midref(acb_imagref(z)), 20) > 0 ||
        mag_cmp_2exp_si(r, -30) > 0)
        return 0;

    a = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    b = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    /* upper bound for |z - m| (clamped upwards by mag_get_d when tiny);
       r0 is used only in choices and in rr, while the final error terms
       proportional to the radius are multiplied by r itself */
    r0 = mag_get_d(r) * (1 + 1e-14);
    ex = (fabs(a) + fabs(b) + 1.0) * ldexp(1.0, -52);  /* |m - m'| */
    rr = (r0 + ex) * (1 + 1e-14);                      /* |z - m'| */

    Tre = Tim = T1re = T1im = 0.0;
    s1 = s2 = s3r = s3c = Sabs = S1abs = 0.0;

    for (k = 0; k < K0; k++)
    {
        cre = a + k;
        cim = b;
        mag2 = cre * cre + cim * cim;
        ab = sqrt(mag2);

        /* lower bounds for |m' + k| (with the rounding of cre) and for
           |z + k| on the ball; far from underflow and overflow */
        M = ab * (1 - 1e-14) - ex;
        D = M - rr;
        if (!(D > 1e-6))
            return 0;

        /* q = 1/c, then c^(-p) and c^(-p-1) */
        qre = cre / mag2;
        qim = -cim / mag2;
        pre = qre;
        pim = qim;
        for (i = 1; i < p; i++)
        {
            tre = pre * qre - pim * qim;
            tim = pre * qim + pim * qre;
            pre = tre;
            pim = tim;
        }
        Tre += pre;
        Tim += pim;
        u = _d_pow_neg(ab, p);
        Sabs += u;

        tre = pre * qre - pim * qim;
        tim = pre * qim + pim * qre;
        T1re += tre;
        T1im += tim;
        v = u / ab;
        S1abs += v;

        u = _d_pow_neg(D, p);
        v = u / D;
        w = v / D;
        s1 += v;
        s2 += w;

        /* min(r p D^(-p-1), D^(-p) + M^(-p)); either choice is valid */
        v = p * v;
        u = u + _d_pow_neg(M, p);
        if (r0 * v <= u)
            s3r += v;
        else
            s3c += u;
    }

    if (sup != NULL)
    {
        u = sqrt(Tre * Tre + Tim * Tim) * (1 + 1e-14) + (4.0 * p + 16) * ldexp(1.0, -53) * Sabs * 1.5;
        u += rr * p * s1;
        mag_set_d(sup, u * (1 + 1e-12));
    }

    if (diff != NULL)
    {
        u = sqrt(T1re * T1re + T1im * T1im) * (1 + 1e-14) + (4.0 * p + 20) * ldexp(1.0, -53) * S1abs * 1.5;
        /* r sup |T'| on the ball, with sup |T'| <= |T'(m')| + |z - m'| sup |T''| */
        u = p * u + rr * p * (p + 1) * s2;
        {
            mag_t t, t2;
            mag_init(t);
            mag_init(t2);
            mag_set_d(t, u * (1 + 1e-12));
            mag_mul(t, t, r);
            mag_set_d(t2, s3r * (1 + 1e-12));
            mag_mul(t2, t2, r);
            mag_set_d(diff, s3c * (1 + 1e-12));
            mag_add(t2, t2, diff);
            mag_min(diff, t, t2);
            mag_clear(t);
            mag_clear(t2);
        }
    }

    return 1;
}

static int
_shift_sum_bounds(mag_t sup, mag_t diff, const acb_t z, slong K0, ulong p, const mag_t r)
{
    acb_t m, t, T, T1;
    mag_t D, M, s1, s2, s3, u, v;
    slong k;
    int ok = 1;

    if (_shift_sum_bounds_d(sup, diff, z, K0, p, r))
        return 1;

    acb_init(m);
    acb_init(t);
    acb_init(T);
    acb_init(T1);
    mag_init(D);
    mag_init(M);
    mag_init(s1);
    mag_init(s2);
    mag_init(s3);
    mag_init(u);
    mag_init(v);

    acb_get_mid(m, z);

    for (k = 0; k < K0; k++)
    {
        acb_add_ui(t, z, k, MAG_BITS);
        acb_get_mag_lower(D, t);

        if (mag_is_zero(D))
        {
            ok = 0;
            break;
        }

        /* T(m) and T'(m) / (-p) */
        acb_add_ui(t, m, k, MAG_BITS);
        acb_get_mag_lower(M, t);
        acb_inv(t, t, MAG_BITS);
        acb_pow_ui(t, t, p, MAG_BITS);
        acb_add(T, T, t, MAG_BITS);
        acb_get_mid(t, m);
        acb_add_ui(t, t, k, MAG_BITS);
        acb_inv(t, t, MAG_BITS);
        acb_pow_ui(t, t, p + 1, MAG_BITS);
        acb_add(T1, T1, t, MAG_BITS);

        /* s1 = sum D^(-p-1), s2 = sum D^(-p-2) */
        mag_inv(u, D);
        mag_pow_ui(v, u, p + 1);
        mag_add(s1, s1, v);
        mag_mul(v, v, u);
        mag_add(s2, s2, v);

        /* s3 = sum min(r p D^(-p-1), D^(-p) + M^(-p)) */
        mag_pow_ui(v, u, p + 1);
        mag_mul(v, v, r);
        mag_mul_ui(v, v, p);
        mag_pow_ui(u, u, p);
        if (!mag_is_zero(M))
        {
            mag_t w;
            mag_init(w);
            mag_inv(w, M);
            mag_pow_ui(w, w, p);
            mag_add(u, u, w);
            mag_clear(w);
        }
        else
            mag_inf(u);
        if (mag_cmp(u, v) < 0)
            mag_swap(u, v);
        mag_add(s3, s3, v);
    }

    if (ok)
    {
        if (sup != NULL)
        {
            acb_get_mag(sup, T);
            mag_mul(u, s1, r);
            mag_mul_ui(u, u, p);
            mag_add(sup, sup, u);
        }

        if (diff != NULL)
        {
            acb_get_mag(u, T1);
            mag_mul_ui(u, u, p);
            mag_mul(v, s2, r);
            mag_mul_ui(v, v, p * (p + 1));
            mag_add(u, u, v);
            mag_mul(u, u, r);
            if (mag_cmp(u, s3) > 0)
                mag_set(u, s3);
            mag_set(diff, u);
        }
    }

    acb_clear(m);
    acb_clear(t);
    acb_clear(T);
    acb_clear(T1);
    mag_clear(D);
    mag_clear(M);
    mag_clear(s1);
    mag_clear(s2);
    mag_clear(s3);
    mag_clear(u);
    mag_clear(v);
    return ok;
}

void
_acb_hypgeom_psi_bound(mag_t res, const acb_t z, ulong m)
{
    slong K0;
    acb_t w;
    mag_t r, t;

    if (!acb_is_finite(z))
    {
        mag_inf(res);
        return;
    }

    K0 = _psi_shift(z);
    if (K0 < 0)
    {
        mag_inf(res);
        return;
    }

    acb_init(w);
    mag_init(r);
    mag_init(t);

    acb_add_ui(w, z, K0, MAG_BITS);
    _psi_bound_noshift(res, w, m);

    if (K0 > 0 && mag_is_finite(res))
    {
        /* psi^(m)(z) = psi^(m)(w) + (-1)^(m+1) m! sum_(k<K0) (z+k)^(-m-1) */
        mag_hypot(r, arb_radref(acb_realref(z)), arb_radref(acb_imagref(z)));
        if (_shift_sum_bounds(t, NULL, z, K0, m + 1, r))
        {
            if (m >= 1)
            {
                mag_t f;
                mag_init(f);
                mag_fac_ui(f, m);
                mag_mul(t, t, f);
                mag_clear(f);
            }
            mag_add(res, res, t);
        }
        else
        {
            mag_inf(res);
        }
    }

    acb_clear(w);
    mag_clear(r);
    mag_clear(t);
}

/* Upper bound for sup |psi^(n)(z) - psi^(n)(m)| over the ball z with
   midpoint m: r S_(n+1)(w) for the shifted part (w = z + K0) plus the
   bounds of _shift_sum_bounds for the shift terms, which remain tight
   close to a pole and capture the cancellation between the terms. */
void
_acb_hypgeom_psi_diff_bound(mag_t res, const acb_t z, ulong n)
{
    slong K0;
    acb_t w;
    mag_t r, t;

    if (!acb_is_finite(z))
    {
        mag_inf(res);
        return;
    }

    K0 = _psi_shift(z);
    if (K0 < 0)
    {
        mag_inf(res);
        return;
    }

    acb_init(w);
    mag_init(r);
    mag_init(t);

    mag_hypot(r, arb_radref(acb_realref(z)), arb_radref(acb_imagref(z)));

    acb_add_ui(w, z, K0, MAG_BITS);
    _psi_bound_noshift(res, w, n + 1);
    mag_mul(res, res, r);

    if (K0 > 0 && mag_is_finite(res))
    {
        if (_shift_sum_bounds(NULL, t, z, K0, n + 1, r))
        {
            if (n >= 1)
            {
                mag_t f;
                mag_init(f);
                mag_fac_ui(f, n);
                mag_mul(t, t, f);
                mag_clear(f);
            }
            mag_add(res, res, t);
        }
        else
        {
            mag_inf(res);
        }
    }

    acb_clear(w);
    mag_clear(r);
    mag_clear(t);
}

/*
    Bounds for L = log Gamma(z) - log Gamma(m) on the ball z with midpoint
    m (L taken along the segment from m, on which Gamma has no pole): for
    all z in the ball,

        Re L <= up,   -Re L <= dn,   |Im L| <= im.

    With the shift of _acb_hypgeom_psi_bound, log Gamma(z) =
    log Gamma(z + K0) - sum_(k<K0) log(z + k), the shift terms contribute
    log(|m+k| / |z+k|) and its negative, bounded with the extreme values
    of |z + k| on the ball, and the change of arg(z + k), at most
    asin(rho / |m+k|) <= (pi/2) rho / |m+k| for rho = |z - m| < |m+k|
    (and at most pi otherwise). For w = z + K0, Re(w) >= 1, with
    |Re psi(w)| <= A and |Im psi(w)| <= B on the ball (from log w, 1/(2w)
    and the Stirling remainder), |Re L_w| <= A rr + B ri and
    |Im L_w| <= B rr + A ri for the radii rr, ri of the real and imaginary
    parts. All bounds are infinite if not determined.
*/
void
_acb_hypgeom_lgamma_diff_bound(mag_t up, mag_t dn, mag_t im, const acb_t z)
{
    arf_t lo;
    slong K0, k;
    acb_t w, mk, lw;
    mag_t D, U, M, Mlo, t, rho, A, B, E;
    const mag_struct * rr = arb_radref(acb_realref(z));
    const mag_struct * ri = arb_radref(acb_imagref(z));

    if (!acb_is_finite(z))
    {
        mag_inf(up);
        mag_inf(dn);
        mag_inf(im);
        return;
    }

    arf_init(lo);
    acb_init(w);
    acb_init(mk);
    acb_init(lw);
    mag_init(D);
    mag_init(U);
    mag_init(M);
    mag_init(Mlo);
    mag_init(t);
    mag_init(rho);
    mag_init(A);
    mag_init(B);
    mag_init(E);

    mag_zero(up);
    mag_zero(dn);
    mag_zero(im);

    mag_hypot(rho, rr, ri);

    K0 = _psi_shift(z);
    if (K0 < 0)
        goto infinite;

    for (k = 0; k < K0; k++)
    {
        acb_add_ui(w, z, k, MAG_BITS);
        acb_get_mag_lower(D, w);
        acb_get_mag(U, w);

        acb_get_mid(mk, z);
        acb_add_ui(mk, mk, k, MAG_BITS);
        acb_get_mag(M, mk);
        acb_get_mag_lower(Mlo, mk);

        if (mag_is_zero(D) || mag_is_zero(Mlo))
            goto infinite;

        /* log(|m+k| / |z+k|) and log(|z+k| / |m+k|) */
        mag_div(t, M, D);
        mag_log(t, t);
        mag_add(up, up, t);
        mag_div(t, U, Mlo);
        mag_log(t, t);
        mag_add(dn, dn, t);

        /* change of arg(z + k) */
        if (mag_cmp(rho, Mlo) < 0)
        {
            mag_div(t, rho, Mlo);
            mag_mul_ui(t, t, 2);   /* >= pi/2 */
            if (mag_cmp_2exp_si(t, 2) > 0)
                mag_set_ui(t, 4);
        }
        else
        {
            mag_set_ui(t, 4);      /* >= pi */
        }
        mag_add(im, im, t);
    }

    acb_add_ui(w, z, K0, MAG_BITS);
    acb_get_mag_lower(D, w);
    if (mag_is_zero(D))
        goto infinite;

    /* A >= sup |Re psi(w)|, B >= sup |Im psi(w)| */
    acb_log(lw, w, MAG_BITS);
    acb_gamma_stirling_bound(E, w, 1, 1, 1);
    mag_inv(t, D);
    mag_mul_2exp_si(t, t, -1);
    mag_add(E, E, t);
    arb_get_mag(A, acb_realref(lw));
    arb_get_mag(B, acb_imagref(lw));
    mag_add(A, A, E);
    mag_add(B, B, E);

    if (!mag_is_finite(A) || !mag_is_finite(B))
        goto infinite;

    /* A rr + B ri */
    mag_mul(t, A, rr);
    mag_addmul(t, B, ri);
    mag_add(up, up, t);
    mag_add(dn, dn, t);

    /* B rr + A ri */
    mag_mul(t, B, rr);
    mag_addmul(t, A, ri);
    mag_add(im, im, t);

    goto cleanup;

infinite:
    mag_inf(up);
    mag_inf(dn);
    mag_inf(im);

cleanup:
    arf_clear(lo);
    acb_clear(w);
    acb_clear(mk);
    acb_clear(lw);
    mag_clear(D);
    mag_clear(U);
    mag_clear(M);
    mag_clear(Mlo);
    mag_clear(t);
    mag_clear(rho);
    mag_clear(A);
    mag_clear(B);
    mag_clear(E);
}

/* For exact z close to a zero c of a function (log Gamma at 1 and 2,
   psi at 1.4616...), log2(1/|z - c|) capped at prec (0 unless
   |z - c| < 1/4): the extra working precision for an absolute error
   2^-prec relative to |z - c|. c is given as a ball (with at least prec
   bits of accuracy, or the extra precision is limited accordingly). */
slong
_acb_hypgeom_zero_extra_prec(const acb_t z, const arb_t c, slong prec)
{
    acb_t t;
    mag_t d;
    slong extra = 0;

    if (!acb_is_exact(z) || !acb_is_finite(z))
        return 0;

    acb_init(t);
    mag_init(d);

    acb_sub_arb(t, z, c, MAG_BITS + prec);
    acb_get_mag(d, t);

    if (mag_cmp_2exp_si(d, -2) < 0)
    {
        acb_get_mag_lower(d, t);
        if (mag_is_zero(d))
            extra = prec;
        else
            extra = FLINT_MIN(prec, -MAG_EXP(d) + 1);
        extra = FLINT_MAX(extra, 0);
    }

    acb_clear(t);
    mag_clear(d);
    return extra;
}

/* Whether the ball x is narrow: its radius is below 2^-24 times the
   distance d of the midpoint to the nearest pole 0, -1, -2, ... (and
   below 2^-24), and also below about 2^(-prec+4) d, so that the
   propagated error is at most comparable to the rounding error at the
   working precision (prec = 0 omits this condition; the gamma function
   and its logarithm propagate errors accurately enough already). Then ball arithmetic in the algorithms for the
   gamma function and its relatives is accurate (the overestimation of
   the propagated part, typically a few bits, is hidden by the rounding
   error), and callers may skip the midpoint evaluation with propagated
   error bounds. Cheap (doubles). */
int
_acb_hypgeom_ball_is_narrow(const acb_t x, slong prec)
{
    double a, b, d, r;
    slong e;

    if (arf_cmpabs_2exp_si(arb_midref(acb_realref(x)), 40) > 0 ||
        arf_cmpabs_2exp_si(arb_midref(acb_imagref(x)), 40) > 0)
        return 0;

    if (mag_cmp_2exp_si(arb_radref(acb_realref(x)), -24) > 0 ||
        mag_cmp_2exp_si(arb_radref(acb_imagref(x)), -24) > 0)
        return 0;

    a = arf_get_d(arb_midref(acb_realref(x)), ARF_RND_NEAR);
    b = arf_get_d(arb_midref(acb_imagref(x)), ARF_RND_NEAR);
    r = mag_get_d(arb_radref(acb_realref(x))) + mag_get_d(arb_radref(acb_imagref(x)));

    if (a >= 0.5)
        d = sqrt(a * a + b * b);
    else
    {
        d = a - floor(a + 0.5);
        d = sqrt(d * d + b * b);
    }

    if (!(r <= ldexp(d, -24)))
        return 0;

    /* relative to the precision, using 2^ilogb(d) <= d */
    e = ilogb(d) - prec + 3;
    return mag_cmp_2exp_si(arb_radref(acb_realref(x)), e) <= 0 &&
           mag_cmp_2exp_si(arb_radref(acb_imagref(x)), e) <= 0;
}

int
_arb_hypgeom_ball_is_narrow(const arb_t x, slong prec)
{
    double a, d, r;

    if (arf_cmpabs_2exp_si(arb_midref(x), 40) > 0 ||
        mag_cmp_2exp_si(arb_radref(x), -24) > 0)
        return 0;

    a = arf_get_d(arb_midref(x), ARF_RND_NEAR);
    r = mag_get_d(arb_radref(x));

    if (a >= 0.5)
        d = a;
    else
        d = fabs(a - floor(a + 0.5));

    if (!(r <= ldexp(d, -24)))
        return 0;

    return mag_cmp_2exp_si(arb_radref(x), ilogb(d) - prec + 4) <= 0;
}
