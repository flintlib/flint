/*
    Copyright (C) 2026 Joel Dahne

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "fmpz.h"
#include "fmpz_vec.h"
#include "gr.h"
#include "gr_vec.h"
#include "gr_special.h"

/*
    The Bessel functions J and Y satisfy the same recurrence relations
    in the order and the same relations for the derivative. The
    algorithms are therefore implemented for both functions at once, with
    the function being selected by the argument kind. In the comments C
    denotes the function that is computed, either J or Y.
*/
#define BESSEL_J 0
#define BESSEL_Y 1

static int
_bessel_jy(gr_ptr res, gr_srcptr nu, gr_srcptr z, int kind, gr_ctx_t ctx)
{
    if (kind == BESSEL_J)
        return gr_bessel_j(res, nu, z, ctx);
    else
        return gr_bessel_y(res, nu, z, ctx);
}

/*
    The formula from https://fungrim.org/entry/2488bb/

        C_nu^{(r)}(z) = 2^{-r} sum_{k=0}^{r} (-1)^k binomial(r, k) C_{nu + 2k - r}(z)

    which holds for both J and Y. The coefficient of x^r in the jet is
    C_nu^{(r)}(z) / r!. With n = len - 1, this requires C_{nu + j}(z) for
    -n <= j <= n. The terms used for a given r
    all have j of the same parity as r. We therefore store the values with
    j - n even and odd in two separate arrays, so that the sum for each r is a
    dot product of contiguous entries with a row of signed binomial
    coefficients.

    The value C_{nu - n + i}(z), 0 <= i <= 2n, is stored in entry
    BESSEL_ORDER_ENTRY(v, i, len, sz) of the vector v of length 2 * len - 1.
*/
#define BESSEL_ORDER_ENTRY(v, i, len, sz) \
    GR_ENTRY(v, (((i) % 2 == 0) ? 0 : (len)) + (i) / 2, sz)

/*
    Sets res to the jet given the values C_{nu - n + i}(z) in v. The
    entries of v are overwritten.
*/
static int
_bessel_jy_jet_direct_sum(gr_ptr res, gr_ptr v, slong len, gr_ctx_t ctx)
{
    fmpz * s;
    gr_ptr c;
    slong sz = ctx->sizeof_elem;
    slong n, k, r;
    int status = GR_SUCCESS;

    n = len - 1;

    /* s[k] = (-1)^k binomial(r, k), computed exactly. For the dot
       product they are converted to the ring in c, since the dot
       product of two vectors in the ring is typically faster than
       _gr_vec_dot_fmpz. */
    s = _fmpz_vec_init(len);
    c = gr_heap_init_vec(len, ctx);
    fmpz_one(s);

    for (r = 0; r <= n; r++)
    {
        /* (-1)^k binomial(r, k) = (-1)^k binomial(r - 1, k) - (-1)^(k - 1) binomial(r - 1, k - 1) */
        for (k = r; k >= 1; k--)
            fmpz_sub(s + k, s + k, s + k - 1);

        /* The terms are C_{nu - n + i}(z) for i = n - r + 2k, 0 <= k <= r */
        for (k = 0; k <= r; k++)
            status |= gr_set_fmpz(GR_ENTRY(c, k, sz), s + k, ctx);
        status |= _gr_vec_dot(GR_ENTRY(res, r, sz), NULL, 0,
            BESSEL_ORDER_ENTRY(v, n - r, len, sz), c, r + 1, ctx);
        status |= gr_mul_2exp_si(GR_ENTRY(res, r, sz), GR_ENTRY(res, r, sz), -r, ctx);
    }

    _fmpz_vec_clear(s, len);
    gr_heap_clear_vec(c, len, ctx);

    /* Divide by r! */
    status |= gr_rfac_vec(v, len, ctx);
    status |= _gr_vec_mul(res, res, v, len, ctx);

    return status;
}

/*
    Uses the formula above, evaluating all the C_{nu + j}(z) directly.
*/
static int
_bessel_jy_jet_direct(gr_ptr res, gr_srcptr nu, gr_srcptr z, slong len, int kind, gr_ctx_t ctx)
{
    gr_ptr v, mu;
    slong sz = ctx->sizeof_elem;
    slong n, i;
    int status = GR_SUCCESS;

    if (len <= 0)
        return status;

    n = len - 1;

    v = gr_heap_init_vec(2 * len - 1, ctx);
    GR_TMP_INIT(mu, ctx);

    for (i = 0; i <= 2 * n; i++)
    {
        status |= gr_add_si(mu, nu, i - n, ctx);
        status |= _bessel_jy(BESSEL_ORDER_ENTRY(v, i, len, sz), mu, z, kind, ctx);

        if (status != GR_SUCCESS)
            goto cleanup;
    }

    status |= _bessel_jy_jet_direct_sum(res, v, len, ctx);

cleanup:
    GR_TMP_CLEAR(mu, ctx);
    gr_heap_clear_vec(v, 2 * len - 1, ctx);

    return status;
}

/*
    Sets y[k] = Y_{mu + k}(z) for 0 <= k < cnt, where zinv2 = 2 / z, by
    evaluating two consecutive values and computing the remaining ones
    with the recurrence

        Y_{mu-1}(z) + Y_{mu+1}(z) = (2 mu / z) Y_mu(z).

    For orders larger than |z| the function Y is the dominant solution
    in the direction of increasing order. For orders smaller than |z|
    the two directions are equally good when z is real, but for non-real
    z the function Y is only dominant in the direction of decreasing
    order, with the recurrence in the other direction losing accuracy
    at a rate proportional to |im(z)|. When the imaginary part of z is
    small we therefore start from the two lowest orders, where Y is the
    cheapest to evaluate, and otherwise from the orders closest to |z|,
    using the recurrence in both directions from there.

    The starting point is only a heuristic for numerical stability, the
    result is correct for any choice. It is therefore computed from
    double approximations, and if these are not available we start
    from the lowest orders.
*/
static int
_bessel_y_order_recurrence(gr_ptr y, gr_srcptr mu, gr_srcptr z, gr_srcptr zinv2, slong cnt, gr_ctx_t ctx)
{
    gr_ptr o, t;
    slong sz = ctx->sizeof_elem;
    slong k, k0;
    double dz, dim, dmu;
    int status = GR_SUCCESS;

    if (cnt <= 0)
        return status;

    if (cnt == 1)
        return gr_bessel_y(y, mu, z, ctx);

    GR_TMP_INIT2(o, t, ctx);

    /* The values at k0 and k0 + 1 are evaluated */
    k0 = 0;
    if (gr_im(t, z, ctx) == GR_SUCCESS && gr_get_d(&dim, t, ctx) == GR_SUCCESS
        && (dim >= 1 || dim <= -1)
        && gr_abs(t, z, ctx) == GR_SUCCESS && gr_get_d(&dz, t, ctx) == GR_SUCCESS
        && gr_re(t, mu, ctx) == GR_SUCCESS && gr_get_d(&dmu, t, ctx) == GR_SUCCESS)
    {
        double d = dz - dmu;

        if (d >= cnt - 2)
            k0 = cnt - 2;
        else if (d > 0)
            k0 = (slong) d;
    }

    status |= gr_add_si(o, mu, k0, ctx);
    status |= gr_bessel_y(GR_ENTRY(y, k0, sz), o, z, ctx);
    status |= gr_add_si(o, mu, k0 + 1, ctx);
    status |= gr_bessel_y(GR_ENTRY(y, k0 + 1, sz), o, z, ctx);

    /* y[k] = (2 (mu + k - 1) / z) y[k-1] - y[k-2] */
    for (k = k0 + 2; k < cnt && status == GR_SUCCESS; k++)
    {
        status |= gr_add_si(o, mu, k - 1, ctx);
        status |= gr_mul(t, o, GR_ENTRY(y, k - 1, sz), ctx);
        status |= gr_mul(t, t, zinv2, ctx);
        status |= gr_sub(GR_ENTRY(y, k, sz), t, GR_ENTRY(y, k - 2, sz), ctx);
    }

    /* y[k] = (2 (mu + k + 1) / z) y[k+1] - y[k+2] */
    for (k = k0 - 1; k >= 0 && status == GR_SUCCESS; k--)
    {
        status |= gr_add_si(o, mu, k + 1, ctx);
        status |= gr_mul(t, o, GR_ENTRY(y, k + 1, sz), ctx);
        status |= gr_mul(t, t, zinv2, ctx);
        status |= gr_sub(GR_ENTRY(y, k, sz), t, GR_ENTRY(y, k + 2, sz), ctx);
    }

    GR_TMP_CLEAR2(o, t, ctx);

    return status;
}

/*
    Uses the same formula as _bessel_jy_jet_direct, but computes the
    values C_{nu + j}(z), -n <= j <= n, n = len - 1, with the recurrence

        C_{mu-1}(z) + C_{mu+1}(z) = (2 mu / z) C_mu(z)

    instead of evaluating each of them. For the recurrence to be
    numerically stable it has to be used in the direction where the
    computed solution does not decrease compared to the other solutions.
    For J_mu(z) with mu >= 0 this is the direction of decreasing mu, and
    for Y_mu(z) with mu >= 0 the direction of increasing mu.

    With f an integer close to floor(re(nu)) we use the following:

    - C_{nu+j}(z) for -f <= j <= n is computed by recurrence in the
      stable direction. For J this is from j = n and j = n - 1, in the
      direction of decreasing order. For Y we use
      _bessel_y_order_recurrence, which for z with small imaginary part
      is by recurrence from j = -f and j = -f + 1, in the direction of
      increasing order.

    - For -n <= j < -f, with m = -j, we use

          J_{nu-m}(z) = (-1)^m (cos(pi nu) J_{m-nu}(z) + sin(pi nu) Y_{m-nu}(z))
          Y_{nu-m}(z) = (-1)^m (cos(pi nu) Y_{m-nu}(z) - sin(pi nu) J_{m-nu}(z))

      where J_{m-nu}(z) is computed by recurrence from m = n and
      m = n - 1, in the direction of decreasing order, and Y_{m-nu}(z)
      with _bessel_y_order_recurrence, which for z with small imaginary
      part is by recurrence from m = f + 1 and m = f + 2, in the
      direction of increasing order.

    This requires at most six evaluations of Bessel functions: for J
    four evaluations of J and two of Y, and for Y two evaluations of J
    and four of Y. The result is correct for any choice of f, which only
    affects the numerical stability.

    For integer nu the above simplifies to C_{-m}(z) = (-1)^m C_m(z). In
    this case we compute C_m(z) for max(|nu| - n, 0) <= m <= |nu| + n by
    recurrence in the stable direction, from the two largest m for J and
    the two smallest m for Y, which requires two evaluations.

    The recurrence involves division by z, so z must be nonzero.
*/
static int
_bessel_jy_jet_order_recurrence(gr_ptr res, gr_srcptr nu, gr_srcptr z, slong len, int kind, gr_ctx_t ctx)
{
    gr_ptr v, mu, t, c, s, zinv2;
    slong sz = ctx->sizeof_elem;
    slong n, i, j, m, f, ip;
    double d;
    int status = GR_SUCCESS;

    if (len <= 0)
        return status;

    if (gr_is_zero(z, ctx) != T_FALSE)
        return GR_UNABLE;

    if (len == 1)
        return _bessel_jy(res, nu, z, kind, ctx);

    n = len - 1;

    /* v holds C_{nu - n + i}(z) for 0 <= i <= 2n */
#define V(i) BESSEL_ORDER_ENTRY(v, i, len, sz)
    v = gr_heap_init_vec(2 * len - 1, ctx);
    GR_TMP_INIT5(mu, t, c, s, zinv2, ctx);

    /* zinv2 = 2 / z */
    status |= gr_inv(zinv2, z, ctx);
    status |= gr_mul_2exp_si(zinv2, zinv2, 1, ctx);

    if (status != GR_SUCCESS)
        goto cleanup;

    /* Integer nu, small enough for the orders |nu| + n to fit in a
       slong. An integer nu that is too large for this is handled by the
       general case below. */
    if (len < WORD_MAX / 4 && gr_get_si(&m, nu, ctx) == GR_SUCCESS
        && m > -WORD_MAX / 4 && m < WORD_MAX / 4)
    {
        /* w[j - L] = C_j(z) for L <= j <= M, which by C_{-j}(z) =
           (-1)^j C_j(z) are all the orders that are needed */
        slong M = FLINT_ABS(m) + n;
        slong L = FLINT_MAX(FLINT_ABS(m) - n, 0);
        gr_ptr w = gr_heap_init_vec(M - L + 1, ctx);

        if (kind == BESSEL_J)
        {
            status |= gr_set_si(mu, M, ctx);
            status |= gr_bessel_j(GR_ENTRY(w, M - L, sz), mu, z, ctx);
            status |= gr_set_si(mu, M - 1, ctx);
            status |= gr_bessel_j(GR_ENTRY(w, M - 1 - L, sz), mu, z, ctx);

            /* w[j - 1 - L] = (2 j / z) w[j - L] - w[j + 1 - L] */
            for (j = M - 1; j >= L + 1 && status == GR_SUCCESS; j--)
            {
                status |= gr_mul_si(t, GR_ENTRY(w, j - L, sz), j, ctx);
                status |= gr_mul(t, t, zinv2, ctx);
                status |= gr_sub(GR_ENTRY(w, j - 1 - L, sz), t, GR_ENTRY(w, j + 1 - L, sz), ctx);
            }
        }
        else
        {
            status |= gr_set_si(mu, L, ctx);
            status |= _bessel_y_order_recurrence(w, mu, z, zinv2, M - L + 1, ctx);
        }

        for (i = 0; i <= 2 * n && status == GR_SUCCESS; i++)
        {
            j = m - n + i;

            if (j >= 0)
                status |= gr_set(V(i), GR_ENTRY(w, j - L, sz), ctx);
            else if (j % 2 == 0)
                status |= gr_set(V(i), GR_ENTRY(w, -j - L, sz), ctx);
            else
                status |= gr_neg(V(i), GR_ENTRY(w, -j - L, sz), ctx);
        }

        gr_heap_clear_vec(w, M - L + 1, ctx);
    }
    else
    {
        /* Choose f as floor(re(nu)) clamped to [-n - 1, n + 1], which
           is the range where the choice makes a difference. This is
           only a heuristic for numerical stability, the result is
           correct for any f. It is therefore enough to use a double
           approximation of re(nu), which unlike an exact floor or
           comparison also works when nu is a ball containing an
           integer. Infinite values from numbers outside the range of
           a double are handled by the clamping, and if there is no
           approximation (or it is NaN) we use f = 0.

           The entries V(i) with i >= ip have order nu - f + (i - ip),
           the entries with i < ip are computed from J and Y of order
           (n - i) - nu >= f + 1 - nu. */
        f = 0;
        if (gr_re(t, nu, ctx) == GR_SUCCESS && gr_get_d(&d, t, ctx) == GR_SUCCESS)
        {
            if (d >= n + 1)
                f = n + 1;
            else if (d <= -n - 1)
                f = -n - 1;
            else if (d == d)
                f = (slong) floor(d);
        }

        ip = FLINT_MAX(n - f, 0);

        if (kind == BESSEL_J)
        {
            for (i = 2 * n; i >= ip && status == GR_SUCCESS; i--)
            {
                status |= gr_add_si(mu, nu, i - n, ctx);

                if (i >= 2 * n - 1)
                {
                    status |= gr_bessel_j(V(i), mu, z, ctx);
                }
                else
                {
                    /* V(i) = (2 (nu - n + i + 1) / z) V(i+1) - V(i+2) */
                    status |= gr_add_si(mu, mu, 1, ctx);
                    status |= gr_mul(t, mu, V(i + 1), ctx);
                    status |= gr_mul(t, t, zinv2, ctx);
                    status |= gr_sub(V(i), t, V(i + 2), ctx);
                }
            }
        }
        else
        {
            /* u[k] = Y_{nu - n + ip + k}(z) for 0 <= k <= 2n - ip */
            slong cnt = 2 * n - ip + 1;
            gr_ptr u = gr_heap_init_vec(cnt, ctx);

            status |= gr_add_si(mu, nu, ip - n, ctx);
            status |= _bessel_y_order_recurrence(u, mu, z, zinv2, cnt, ctx);

            for (i = ip; i <= 2 * n; i++)
                gr_swap(V(i), GR_ENTRY(u, i - ip, sz), ctx);

            gr_heap_clear_vec(u, cnt, ctx);
        }

        if (ip > 0 && status == GR_SUCCESS)
        {
            /* y[k] = Y_{n-ip+1-nu+k}(z) for 0 <= k < ip, which for
               i = ip - 1 - k is Y_{n-i-nu}(z) */
            gr_ptr y = gr_heap_init_vec(ip, ctx);
            gr_srcptr cj, cy;
            int have_j, have_y;

            /* C_{nu-m}(z) = (-1)^m (cj J_{m-nu}(z) + cy Y_{m-nu}(z)) */
            status |= gr_sin_cos_pi(s, c, nu, ctx);

            if (kind == BESSEL_J)
            {
                cj = c;
                cy = s;
            }
            else
            {
                status |= gr_neg(s, s, ctx);
                cj = s;
                cy = c;
            }

            /* Terms that are known to vanish are skipped, for example
               the one with sin(pi nu) for integer nu */
            have_j = (gr_is_zero(cj, ctx) != T_TRUE);
            have_y = (gr_is_zero(cy, ctx) != T_TRUE);

            /* First set V(i) = J_{n-i-nu}(z) */
            for (i = 0; have_j && i < ip && status == GR_SUCCESS; i++)
            {
                status |= gr_sub_si(mu, nu, n - i, ctx);
                status |= gr_neg(mu, mu, ctx);

                if (i <= 1)
                {
                    status |= gr_bessel_j(V(i), mu, z, ctx);
                }
                else
                {
                    /* V(i) = (2 (n - i + 1 - nu) / z) V(i-1) - V(i-2) */
                    status |= gr_add_si(mu, mu, 1, ctx);
                    status |= gr_mul(t, mu, V(i - 1), ctx);
                    status |= gr_mul(t, t, zinv2, ctx);
                    status |= gr_sub(V(i), t, V(i - 2), ctx);
                }
            }

            if (have_y && status == GR_SUCCESS)
            {
                status |= gr_sub_si(mu, nu, n - ip + 1, ctx);
                status |= gr_neg(mu, mu, ctx);
                status |= _bessel_y_order_recurrence(y, mu, z, zinv2, ip, ctx);
            }

            /* V(i) = (-1)^(n-i) (cj V(i) + cy Y_{n-i-nu}(z)) */
            for (i = 0; i < ip && status == GR_SUCCESS; i++)
            {
                if (have_j)
                    status |= gr_mul(V(i), V(i), cj, ctx);
                else
                    status |= gr_zero(V(i), ctx);
                if (have_y)
                    status |= gr_addmul(V(i), cy, GR_ENTRY(y, ip - 1 - i, sz), ctx);
                if ((n - i) % 2 != 0)
                    status |= gr_neg(V(i), V(i), ctx);
            }

            gr_heap_clear_vec(y, ip, ctx);
        }
    }
#undef V

    if (status == GR_SUCCESS)
        status |= _bessel_jy_jet_direct_sum(res, v, len, ctx);

cleanup:
    GR_TMP_CLEAR5(mu, t, c, s, zinv2, ctx);
    gr_heap_clear_vec(v, 2 * len - 1, ctx);

    return status;
}

/*
    Uses the relations

        z C_{nu}'(z) = nu C_{nu}(z) - z C_{nu+1}(z)
        z C_{nu+1}'(z) = z C_{nu}(z) - (nu + 1) C_{nu+1}(z)

    which hold for both J and Y. With a[k] and b[k] the Taylor
    coefficients of C_{nu}(z + x) and C_{nu+1}(z + x) this gives the
    coupled recurrence

        a[k+1] = (((nu - k) a[k] - b[k-1]) / z - b[k]) / (k + 1)
        b[k+1] = ((a[k-1] - (nu + 1 + k) b[k]) / z + a[k]) / (k + 1)

    with a[-1] = b[-1] = 0, starting from

        a[0] = C_{nu}(z)
        b[0] = C_{nu+1}(z)

    The recurrence involves division by z, so z must be nonzero.

    To allow nu and z to be aliased with entries of res, everything
    that depends on them is computed before anything is written to res.
*/
static int
_bessel_jy_jet_coupled(gr_ptr res, gr_srcptr nu, gr_srcptr z, slong len, int kind, gr_ctx_t ctx)
{
    gr_ptr b, zinv, nu0, nu1, t, u;
    slong sz = ctx->sizeof_elem;
    slong k, n;
    int status = GR_SUCCESS;
    int small_integer;

    if (len <= 0)
        return status;

    if (gr_is_zero(z, ctx) != T_FALSE)
        return GR_UNABLE;

    if (len == 1)
        return _bessel_jy(res, nu, z, kind, ctx);

    /* When nu is a small integer the multiplications by nu - k and
       nu + 1 + k are done with gr_mul_si. */
    small_integer = (len < WORD_MAX / 4
        && gr_get_si(&n, nu, ctx) == GR_SUCCESS
        && n > -WORD_MAX / 4 && n < WORD_MAX / 4);

    /* b[k] is only needed for k <= len - 2 */
    b = gr_heap_init_vec(len - 1, ctx);
    GR_TMP_INIT5(zinv, nu0, nu1, t, u, ctx);

    /* b[0] = C_{nu+1}(z) */
    status |= gr_set(nu0, nu, ctx);
    status |= gr_add_si(nu1, nu, 1, ctx);
    status |= _bessel_jy(b, nu1, z, kind, ctx);
    status |= gr_inv(zinv, z, ctx);

    /* res[0] = C_{nu}(z). After this nu and z are no longer used. */
    status |= _bessel_jy(res, nu, z, kind, ctx);

    if (status != GR_SUCCESS)
        goto cleanup;

    for (k = 0; k < len - 1; k++)
    {
        gr_ptr ak1 = GR_ENTRY(res, k + 1, sz);
        gr_srcptr ak = GR_ENTRY(res, k, sz);
        gr_srcptr bk = GR_ENTRY(b, k, sz);

        /* res[k+1] = (((nu - k) * res[k] - b[k-1]) / z - b[k]) / (k + 1) */
        if (small_integer)
        {
            status |= gr_mul_si(t, ak, n - k, ctx);
        }
        else
        {
            status |= gr_sub_si(u, nu0, k, ctx);
            status |= gr_mul(t, ak, u, ctx);
        }
        if (k >= 1)
            status |= gr_sub(t, t, GR_ENTRY(b, k - 1, sz), ctx);
        status |= gr_mul(t, t, zinv, ctx);
        status |= gr_sub(t, t, bk, ctx);
        status |= gr_div_si(ak1, t, k + 1, ctx);

        if (k < len - 2)
        {
            /* b[k+1] = ((res[k-1] - (nu + 1 + k) * b[k]) / z + res[k]) / (k + 1) */
            if (small_integer)
            {
                status |= gr_mul_si(t, bk, n + 1 + k, ctx);
            }
            else
            {
                status |= gr_add_si(u, nu1, k, ctx);
                status |= gr_mul(t, bk, u, ctx);
            }
            if (k >= 1)
                status |= gr_sub(t, GR_ENTRY(res, k - 1, sz), t, ctx);
            else
                status |= gr_neg(t, t, ctx);
            status |= gr_mul(t, t, zinv, ctx);
            status |= gr_add(t, t, ak, ctx);
            status |= gr_div_si(GR_ENTRY(b, k + 1, sz), t, k + 1, ctx);
        }
    }

cleanup:
    GR_TMP_CLEAR5(zinv, nu0, nu1, t, u, ctx);
    gr_heap_clear_vec(b, len - 1, ctx);

    return status;
}

/*
    For z known to be nonzero, uses the coupled recurrence when
    |z| >= 2 * len and the order recurrence otherwise.

    The coupled recurrence costs O(len) operations compared to O(len^2)
    for the order recurrence, but loses accuracy when |z| is small
    compared to len, in particular for nu at or near an integer. The
    cutoff is chosen so that the two have similar accuracy above it.
*/
static int
_bessel_jy_jet_nonzero(gr_ptr res, gr_srcptr nu, gr_srcptr z, slong len, int kind, gr_ctx_t ctx)
{
    int use_coupled = 0;

    if (len >= 2 && len < WORD_MAX / 2)
    {
        gr_ptr t;
        int cmp;

        GR_TMP_INIT(t, ctx);

        if (gr_set_si(t, 2 * len, ctx) == GR_SUCCESS
            && gr_cmpabs(&cmp, z, t, ctx) == GR_SUCCESS)
            use_coupled = (cmp >= 0);

        GR_TMP_CLEAR(t, ctx);
    }

    if (use_coupled)
        return _bessel_jy_jet_coupled(res, nu, z, len, kind, ctx);
    else
        return _bessel_jy_jet_order_recurrence(res, nu, z, len, kind, ctx);
}

int
gr_bessel_j_jet_direct(gr_ptr res, gr_srcptr nu, gr_srcptr z, slong len, gr_ctx_t ctx)
{
    return _bessel_jy_jet_direct(res, nu, z, len, BESSEL_J, ctx);
}

int
gr_bessel_y_jet_direct(gr_ptr res, gr_srcptr nu, gr_srcptr z, slong len, gr_ctx_t ctx)
{
    return _bessel_jy_jet_direct(res, nu, z, len, BESSEL_Y, ctx);
}

int
gr_bessel_j_jet_order_recurrence(gr_ptr res, gr_srcptr nu, gr_srcptr z, slong len, gr_ctx_t ctx)
{
    return _bessel_jy_jet_order_recurrence(res, nu, z, len, BESSEL_J, ctx);
}

int
gr_bessel_y_jet_order_recurrence(gr_ptr res, gr_srcptr nu, gr_srcptr z, slong len, gr_ctx_t ctx)
{
    return _bessel_jy_jet_order_recurrence(res, nu, z, len, BESSEL_Y, ctx);
}

int
gr_bessel_j_jet_coupled(gr_ptr res, gr_srcptr nu, gr_srcptr z, slong len, gr_ctx_t ctx)
{
    return _bessel_jy_jet_coupled(res, nu, z, len, BESSEL_J, ctx);
}

int
gr_bessel_y_jet_coupled(gr_ptr res, gr_srcptr nu, gr_srcptr z, slong len, gr_ctx_t ctx)
{
    return _bessel_jy_jet_coupled(res, nu, z, len, BESSEL_Y, ctx);
}

/*
    For z = 0 and integer nu = n, uses the series expansion

        J_n(z) = sum_{k=0}^{inf} (-1)^k / (k! * (k+n)! * 2^{2k+n}) * z^{2k+n}

    for non-negative n and J_{n}(z) = (-1)^n J_{-n}(z) for negative n.

    For z known to be nonzero, uses the coupled recurrence or the order
    recurrence as described above.

    Otherwise, in particular when it is unknown whether z is zero, uses
    the direct formula, which unlike the other two does not divide by z.
*/
int
gr_bessel_j_jet(gr_ptr res, gr_srcptr nu, gr_srcptr z, slong len, gr_ctx_t ctx)
{
    truth_t z_is_zero;

    if (len <= 0)
        return GR_SUCCESS;

    z_is_zero = gr_is_zero(z, ctx);

    if (z_is_zero == T_TRUE)
    {
        fmpz_t m, c;
        int is_integer;
        int status = GR_SUCCESS;

        /* The integer nu is not well defined in finite characteristic */
        if (gr_ctx_is_finite_characteristic(ctx) != T_FALSE)
            return GR_UNABLE;

        fmpz_init(m);
        fmpz_init(c);

        /* nu is known to be an integer if it can be converted to one */
        is_integer = (gr_get_fmpz(m, nu, ctx) == GR_SUCCESS);

        if (is_integer)
        {
            /* The series of J_nu at zero has the nonzero coefficients
               res[|nu| + 2 k] for k >= 0. We zero the entire vector
               and adjust the nonzero ones. If |nu| >= len, which is
               in particular the case when nu does not fit in a slong,
               all of the coefficients are zero. */
            status |= _gr_vec_zero(res, len, ctx);

            if (fmpz_cmp_si(m, len) < 0 && fmpz_cmp_si(m, -len) > 0)
            {
                slong sz = ctx->sizeof_elem;
                slong n = fmpz_get_si(m);
                slong abs_n = FLINT_ABS(n);
                slong k;

                /* Start: res[abs_n] = 1 / (abs_n! * 2^abs_n) */
                gr_ptr c_start = GR_ENTRY(res, abs_n, sz);
                status |= gr_fac_ui(c_start, abs_n, ctx);
                status |= gr_mul_2exp_si(c_start, c_start, abs_n, ctx);
                status |= gr_inv(c_start, c_start, ctx);

                for (k = 1; 2 * k + abs_n < len; k++)
                {
                    fmpz_set_si(c, -4 * k);
                    fmpz_mul_si(c, c, k + abs_n);

                    status |= gr_div_fmpz(
                        GR_ENTRY(res, abs_n + 2 * k, sz),
                        GR_ENTRY(res, abs_n + 2 * (k - 1), sz),
                        c,
                        ctx
                        );
                }

                if ((n < 0) && (abs_n % 2 != 0))
                    status |= _gr_vec_neg(res, res, len, ctx);
            }
        }

        fmpz_clear(m);
        fmpz_clear(c);

        if (is_integer)
            return status;
    }

    if (z_is_zero == T_FALSE)
        return _bessel_jy_jet_nonzero(res, nu, z, len, BESSEL_J, ctx);
    else
        return _bessel_jy_jet_direct(res, nu, z, len, BESSEL_J, ctx);
}

/*
    For z known to be nonzero, uses the coupled recurrence or the order
    recurrence as described above.

    Otherwise uses the direct formula. Since Y is singular at zero the
    result is then in general not finite.
*/
int
gr_bessel_y_jet(gr_ptr res, gr_srcptr nu, gr_srcptr z, slong len, gr_ctx_t ctx)
{
    if (len <= 0)
        return GR_SUCCESS;

    if (gr_is_zero(z, ctx) == T_FALSE)
        return _bessel_jy_jet_nonzero(res, nu, z, len, BESSEL_Y, ctx);
    else
        return _bessel_jy_jet_direct(res, nu, z, len, BESSEL_Y, ctx);
}
