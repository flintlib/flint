/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Gamma(x) for rational x = a/b of small height and large size, by
    saddle-point Taylor series of the Laplace integral

        Gamma*(s) = Gamma(s) / (sqrt(2 pi) s^(s-1/2) e^(-s))
                  = sqrt(s/(2 pi)) int_{-1}^{inf} (1+v)^(s-1) e^(-s v) dv.

    Two series are implemented (see the accompanying notes, "Saddle-point
    Taylor series and the evaluation of the gamma function uniformly in the
    argument"; the equation and theorem numbers below refer to them).

    (P3) Gaussian-factored series.  With g(v) = (1+v)^(s-1) e^(-s v + s v^2/2)
         = sum b_k v^k, b_{k+1} = (s b_{k-2} - (k+1) b_k) / (k+1),

             Gamma*(s) ~= A_J(s) = sum_{j<J} (2j-1)!! b_{2j} s^(-j),

         with the truncation error bounded by Theorem 5.7 (E1 + E2 + E3).
         About 6 p log(2) / log(e s / K) terms (K = 2J) for p bits.

    (P1) Symmetric window series.  With h(v) = (1+v)^(s-1) e^(-s v)
         = sum a_k v^k, a_{k+1} = -a_k - s a_{k-1} / (k+1),

             Gamma*(s) ~= 2 sqrt(s/(2 pi)) sum_{k<K, k even} a_k V^(k+1)/(k+1),

         with the error bounded by Theorem 5.5.  About 5 p terms.

    Both are evaluated as products of 2-step matrices with a running sum,
    in block lower triangular form

        [x_{l+1}]   1   [A_l  0  ] [x_l]
        [S_{l+1}] = --- [c_l  q_l] [S_l],
                    q_l

    stored as T_l = [A_l; c_l] ((d+1) x d integer matrix) and q_l.  The
    evaluation follows mp_real/linrec.c: [0, N) is cut into chunks whose
    exact products (binary splitting of integer matrices) have about
    CHUNK_FRAC times the working precision in bits, and each chunk is
    applied to a ball state (X, S) kept scaled by the product Q of the
    denominators so far, so that above the chunks there are only
    matrix-vector products and a single division at the end.
*/

#include <math.h>
#include "fmpz_mat.h"
#include "fmpz_poly.h"
#include "fmpq.h"
#include "arb.h"
#include "thread_support.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"

/* M_PI and M_LN2 are not part of C11 */
#define GS_PI 3.14159265358979323846
#define GS_LN2 0.69314718055994530942


/* tuning ******************************************************************/

/* below this many bits per entry, classical products skipping zeros;
   above, fft_small transformed products (each entry transformed once) */
#ifndef GS_FFT_CUTOFF
#define GS_FFT_CUTOFF 12000
#endif

/* ... but at least this many steps: each application of a chunk to the
   ball state propagates the radii by the absolute values of its matrix
   (the wrapping effect), which for these oscillating recurrences costs
   bits when the chunks are short (as for large denominators at low
   precision; 30 to 40 bits at 300 bits with 1 to 2 steps per chunk) */
#ifndef GS_CHUNK_MIN_LEN
#define GS_CHUNK_MIN_LEN 32
#endif

/* fork the exact products of a chunk (when threads are enabled) below
   nodes of about this many bits */
#ifndef GS_PAR_BITS
#define GS_PAR_BITS 200000
#endif

/* exact chunk products have about this times the working precision bits */
#ifndef GS_CHUNK_FRAC
#define GS_CHUNK_FRAC 0.5
#endif

/* generic engine ***********************************************************/

typedef void (* _gs_leaf_func)(fmpz_mat_t T, fmpz_t q, slong l, const void * ctx);

typedef struct
{
    slong d;
    _gs_leaf_func leaf;
    const void * ctx;
}
_gs_rec_struct;

typedef struct
{
    fmpz_mat_t T;   /* (d+1) x d */
    fmpz_t q;
}
_gs_node_struct;

static void
_gs_node_init(_gs_node_struct * N, slong d)
{
    fmpz_mat_init(N->T, d + 1, d);
    fmpz_init(N->q);
}

static void
_gs_node_clear(_gs_node_struct * N)
{
    fmpz_mat_clear(N->T);
    fmpz_clear(N->q);
}

/* P = L R, classical, skipping zero entries */
static void
_gs_sparse_mul(fmpz_mat_t P, const fmpz_mat_t L, const fmpz_mat_t R)
{
    slong i, j, k, n = fmpz_mat_ncols(L);

    for (i = 0; i < fmpz_mat_nrows(L); i++)
        for (j = 0; j < fmpz_mat_ncols(R); j++)
        {
            fmpz * c = fmpz_mat_entry(P, i, j);
            fmpz_zero(c);
            for (k = 0; k < n; k++)
            {
                const fmpz * x = fmpz_mat_entry(L, i, k);
                const fmpz * y = fmpz_mat_entry(R, k, j);
                if (!fmpz_is_zero(x) && !fmpz_is_zero(y))
                    fmpz_addmul(c, x, y);
            }
        }
}

/* N1 = N2 N1, where N1 covers the earlier steps:
   A = A2 A1, c = c2 A1 + q2 c1, q = q1 q2 */
static void
_gs_combine(_gs_node_struct * N1, const _gs_node_struct * N2, slong d)
{
    fmpz_mat_t P, R;
    slong j;

    fmpz_mat_init(P, d + 1, d);
    fmpz_mat_window_init(R, N1->T, 0, 0, d, d);

    if (FLINT_MIN(FLINT_ABS(fmpz_mat_max_bits(N1->T)),
                  FLINT_ABS(fmpz_mat_max_bits(N2->T))) < GS_FFT_CUTOFF
        || !fmpz_mat_mul_fft_small(P, N2->T, R))
    {
        _gs_sparse_mul(P, N2->T, R);
    }

    fmpz_mat_window_clear(R);

    for (j = 0; j < d; j++)
        fmpz_addmul(fmpz_mat_entry(P, d, j), N2->q, fmpz_mat_entry(N1->T, d, j));

    fmpz_mat_swap(N1->T, P);
    fmpz_mul(N1->q, N1->q, N2->q);
    fmpz_mat_clear(P);
}

static void
_gs_bsplit(_gs_node_struct * R, const _gs_rec_struct * rec, slong a, slong b)
{
    if (b - a == 1)
    {
        fmpz_mat_zero(R->T);
        rec->leaf(R->T, R->q, a, rec->ctx);
    }
    else
    {
        _gs_node_struct N2;
        slong m = a + (b - a) / 2;

        _gs_node_init(&N2, rec->d);
        _gs_bsplit(R, rec, a, m);
        _gs_bsplit(&N2, rec, m, b);
        _gs_combine(R, &N2, rec->d);
        _gs_node_clear(&N2);
    }
}

/* callbacks for flint_parallel_binary_splitting (left operand in place) */
static void
_gs_par_init(void * x, void * args)
{
    _gs_node_init(x, ((const _gs_rec_struct *) args)->d);
}

static void
_gs_par_clear(void * x, void * FLINT_UNUSED(args))
{
    _gs_node_clear(x);
}

static void
_gs_par_basecase(void * res, slong a, slong b, void * args)
{
    _gs_bsplit(res, args, a, b);
}

static void
_gs_par_merge(void * res, void * left, void * right, void * args)
{
    _gs_combine(left, right, ((const _gs_rec_struct *) args)->d);
    if (res != left)
    {
        fmpz_mat_swap(((_gs_node_struct *) res)->T, ((_gs_node_struct *) left)->T);
        fmpz_swap(((_gs_node_struct *) res)->q, ((_gs_node_struct *) left)->q);
    }
}

static slong
_gs_leaf_bits(const _gs_rec_struct * rec, slong l)
{
    _gs_node_struct N;
    slong lb;

    _gs_node_init(&N, rec->d);
    fmpz_mat_zero(N.T);
    rec->leaf(N.T, N.q, l, rec->ctx);
    lb = FLINT_MAX((slong) fmpz_bits(N.q), FLINT_ABS(fmpz_mat_max_bits(N.T)));
    _gs_node_clear(&N);
    return FLINT_MAX(lb, 1);
}

/* (X, S) <- (A X, q S + c X) for the chunk node N */
static void
_gs_apply(arb_ptr X, arb_t S, const _gs_node_struct * N, slong d, arb_ptr Y, slong prec)
{
    slong i;

    for (i = 0; i < d; i++)
        arb_dot_fmpz(Y + i, NULL, 0, X, 1, fmpz_mat_entry(N->T, i, 0), 1, d, prec);

    arb_mul_fmpz(S, S, N->q, prec);
    arb_dot_fmpz(S, S, 0, X, 1, fmpz_mat_entry(N->T, d, 0), 1, d, prec);

    _arb_vec_swap(X, Y, d);
}

/* Runs steps [0, N) from the state (X, S) (overwritten), dividing out the
   denominators at the end. */
static void
_gs_eval(arb_ptr X, arb_t S, const _gs_rec_struct * rec, slong N, slong prec)
{
    slong d = rec->d, l, len;
    slong chunk_bits = (slong) (GS_CHUNK_FRAC * prec) + 64;
    _gs_node_struct C;
    arb_ptr Y;
    arb_t Q;

    _gs_node_init(&C, d);
    Y = _arb_vec_init(d);
    arb_init(Q);
    arb_one(Q);

    for (l = 0; l < N; l += len)
    {
        len = chunk_bits / _gs_leaf_bits(rec, l);
        len = FLINT_MAX(len, GS_CHUNK_MIN_LEN);
        len = FLINT_MIN(len, N - l);

        if (flint_get_num_threads() > 1 && len > 1)
        {
            slong cutoff = GS_PAR_BITS / _gs_leaf_bits(rec, l);
            flint_parallel_binary_splitting(&C, _gs_par_basecase, _gs_par_merge,
                sizeof(_gs_node_struct), _gs_par_init, _gs_par_clear,
                (void *) rec, l, l + len, FLINT_MAX(cutoff, 1), -1,
                FLINT_PARALLEL_BSPLIT_LEFT_INPLACE);
        }
        else
        {
            _gs_bsplit(&C, rec, l, l + len);
        }

        _gs_apply(X, S, &C, d, Y, prec);
        arb_mul_fmpz(Q, Q, C.q, prec);
    }

    arb_inv(Q, Q, prec);
    _arb_vec_scalar_mul(X, X, d, Q, prec);
    arb_mul(S, S, Q, prec);

    _gs_node_clear(&C);
    _arb_vec_clear(Y, d);
    arb_clear(Q);
}

/* (P3): Gaussian-factored series ******************************************/

/* With beta_j = lambda_j (b_{2j}, b_{2j-1}, b_{2j-2}), lambda_j = (2j-1)!!/s^j,
   beta_{j+1} = ((2j+1)/s) M_j beta_j (eq. (4.7)); for s = a/b, over the
   denominator D = (2j+2) a,

       A_j = [ x   y  -z ]   x = (2j+1)(2j+2) b
             [-x   0   z ]   y = (2j+1) a
             [ x   0   0 ]   z = (2j+2) a = D

   and the running sum adds (beta_j)_1, i.e. c_j = (D, 0, 0). */

typedef struct
{
    const fmpz * a;
    const fmpz * b;
}
_gs_p3_ctx;

static void
_gs_p3_leaf(fmpz_mat_t T, fmpz_t q, slong j, const void * vctx)
{
    const _gs_p3_ctx * ctx = vctx;
    fmpz * E = T->entries;   /* 4 x 3, stride 3 */
    slong st = T->stride;

    /* x */
    fmpz_mul_ui(E + 0, ctx->b, 2 * j + 1);
    fmpz_mul_ui(E + 0, E + 0, 2 * j + 2);
    fmpz_neg(E + st, E + 0);
    fmpz_set(E + 2 * st, E + 0);
    /* y */
    fmpz_mul_ui(E + 1, ctx->a, 2 * j + 1);
    /* z = D */
    fmpz_mul_ui(q, ctx->a, 2 * j + 2);
    fmpz_neg(E + 2, q);
    fmpz_set(E + st + 2, q);
    /* c = (D, 0, 0) */
    fmpz_set(E + 3 * st, q);
}

/* f(w) = log(1 + w) - w + w^2/2 = sum_{j>=3} (-1)^(j+1) w^j / j, without
   cancellation for small |w| */
static double
_gs_log1p_m2_d(double w)
{
    double t, s;
    slong j;

    if (fabs(w) > 0.25)
        return log1p(w) - w + 0.5 * w * w;

    s = 0.0;
    t = w * w * w;
    for (j = 3; j < 40; j++)
    {
        s += t / j;
        t *= -w;
    }
    return s;
}

/* log M_r, where M_r bounds |g(v)| = |exp((s + eps) psi_3(v)) / (1 + v)| on
   |v| = r for |eps| <= rho, psi_3(v) = log(1 + v) - v + v^2/2. With
   c = cos(arg v), Re psi_3 = phi(c) = log(1 + 2rc + r^2)/2 - rc + r^2 (2c^2 - 1)/2,
   and phi'(c) = r^3 (4c^2 + 2rc - 1) / (1 + 2rc + r^2), so the maximum over
   the circle is at c = 1 or at the root c_ = -(r + sqrt(r^2 + 4))/4; for
   0 < r < 1 it is attained at c_ (near arg v = 2 pi / 3, where Re v^3 is
   also maximal) and equals r^3/3 + r^4/8 + O(r^5). This is much smaller
   than the bound sum_{j>=3} r^j / j = r^3/3 + r^4/4 + ... for |psi_3|.
   Without cancellation, phi(c) = f(2rc + r^2)/2 - r^3 c - r^4/4 with f as
   above, and phi(1) = f(r). The perturbation eps contributes at most
   rho |psi_3| <= rho sum_{j>=3} r^j/j = -rho f(-r), and 1/|1 + v| <= 1/(1 - r). */
static double
_gs_p3_logM_d(double s, double r, double rho)
{
    double c, phi_c, phi_1, a3, r2 = r * r;

    c = -(r + sqrt(r2 + 4.0)) / 4.0;
    phi_c = 0.5 * _gs_log1p_m2_d(2 * r * c + r2) - r2 * r * c - 0.25 * r2 * r2;
    phi_1 = _gs_log1p_m2_d(r);
    a3 = -_gs_log1p_m2_d(-r);

    return s * FLINT_MAX(phi_c, phi_1) + rho * a3 - log1p(-r);
}

/* log of the bound of Theorem 5.7 in double precision (for choosing
   parameters); returns +inf if the constraints fail.  With rho > 0, the
   bound for all s + eps, |eps| <= rho (Corollary 2.2 of the jets notes):
   s + rho in M, s - rho in the Gaussian and tail factors, and the factor
   sqrt((s + rho)/(s - rho)) on E1 and E3. */
static double
_gs_p3_log_bound_rho_d(double s, double K, double r, double V, double rho)
{
    double W, R, R2, logM, E1, E2, E3, t1, t2, m, sp, sm, lq;

    sp = s + rho;
    sm = s - rho;
    lq = 0.5 * log(sp / sm);
    W = sqrt(sm) * V;
    R2 = sm * r * r;
    R = sqrt(R2);

    if (!(V < r && r < 1.0 && sm * V > 1.0 && R2 > K - 1 + 1.0 && sm >= 1.0))
        return HUGE_VAL;

    logM = _gs_p3_logM_d(s, r, rho);

    E1 = logM + lgamma(K + 1) - 0.5 * K * log(2.0) - lgamma(0.5 * K + 1)
        - log1p(-V / r) - 0.5 * K * log(R2) + lq;

    t1 = -0.5 * W * W - log(W);
    t2 = log(R) - 0.5 * R2 - log(R2 - K + 1);
    m = FLINT_MAX(t1, t2);
    E3 = logM + log(2.0 * K / sqrt(2 * GS_PI)) + m + log(exp(t1 - m) + exp(t2 - m)) + lq;

    t1 = -sm * V * V / (2.0 * (1.0 + V)) - log1p(sm * V);
    t2 = -sm * V * V / 2.0 - log(sm * V - 1.0);
    m = FLINT_MAX(t1, t2);
    E2 = 0.5 * log(sp / (2 * GS_PI)) + m + log(exp(t1 - m) + exp(t2 - m));

    m = FLINT_MAX(E1, FLINT_MAX(E2, E3));
    return m + log(exp(E1 - m) + exp(E2 - m) + exp(E3 - m));
}

static double
_gs_p3_log_bound_d(double s, double K, double r, double V)
{
    return _gs_p3_log_bound_rho_d(s, K, r, V, 0.0);
}

/* res = f(w) = log(1 + w) - w + w^2/2, with the working precision raised
   to absorb the cancellation (about 2 log2(1/|w|) bits) */
static void
_gs_log1p_m2(arb_t res, const arb_t w, slong prec)
{
    slong e, wp;
    arb_t t;

    e = arf_abs_bound_lt_2exp_si(arb_midref(w));
    wp = prec + 2 * FLINT_MAX(0, -e) + 10;
    wp = FLINT_MIN(wp, 20 * prec + 1000);

    arb_init(t);
    arb_log1p(res, w, wp);
    arb_sub(res, res, w, wp);
    arb_mul(t, w, w, wp);
    arb_mul_2exp_si(t, t, -1);
    arb_add(res, res, t, prec);
    arb_clear(t);
}

/* res = log M_r as in _gs_p3_logM_d, rigorously, for all s in the ball x */
static void
_gs_p3_logM(arb_t res, const arb_t x, const arb_t r, double rhod, slong prec)
{
    arb_t c, r2, u, phi_c, phi_1;

    arb_init(c); arb_init(r2); arb_init(u); arb_init(phi_c); arb_init(phi_1);

    /* c = -(r + sqrt(r^2 + 4))/4 */
    arb_mul(r2, r, r, prec);
    arb_add_ui(c, r2, 4, prec);
    arb_sqrt(c, c, prec);
    arb_add(c, c, r, prec);
    arb_mul_2exp_si(c, c, -2);
    arb_neg(c, c);

    /* phi_c = f(2rc + r^2)/2 - r^3 c - r^4/4 */
    arb_mul(u, r, c, prec);
    arb_mul_2exp_si(u, u, 1);
    arb_add(u, u, r2, prec);
    _gs_log1p_m2(phi_c, u, prec);
    arb_mul_2exp_si(phi_c, phi_c, -1);
    arb_mul(u, r2, r, prec);
    arb_submul(phi_c, u, c, prec);
    arb_mul(u, r2, r2, prec);
    arb_mul_2exp_si(u, u, -2);
    arb_sub(phi_c, phi_c, u, prec);

    /* phi_1 = f(r) */
    _gs_log1p_m2(phi_1, r, prec);

    arb_max(phi_c, phi_c, phi_1, prec);
    arb_mul(res, phi_c, x, prec);

    /* + rho sum_{j>=3} r^j/j = -rho f(-r) */
    if (rhod != 0.0)
    {
        arb_neg(u, r);
        _gs_log1p_m2(u, u, prec);
        arb_set_d(phi_1, rhod);
        arb_submul(res, u, phi_1, prec);
    }

    /* - log(1 - r) */
    arb_neg(u, r);
    arb_log1p(u, u, prec);
    arb_sub(res, res, u, prec);

    arb_clear(c); arb_clear(r2); arb_clear(u); arb_clear(phi_c); arb_clear(phi_1);
}

/* the same bound, rigorously, with V, r and rho exact doubles, for all s
   in the ball x (and all s + eps, |eps| <= rho) */
static void
_gs_p3_bound_rho(mag_t res, const arb_t x, slong K, double rd, double Vd, double rhod)
{
    arb_t s, sp, lq, r, V, W, R2, R, logM, E1, E2, E3, t, u;
    slong prec = 64;

    arb_init(s); arb_init(sp); arb_init(lq); arb_init(r); arb_init(V);
    arb_init(W); arb_init(R2);
    arb_init(R); arb_init(logM); arb_init(E1); arb_init(E2); arb_init(E3);
    arb_init(t); arb_init(u);

    /* s - rho, s + rho, and lq = log((s + rho)/(s - rho))/2 */
    arb_set_d(t, rhod);
    arb_sub(s, x, t, prec);
    arb_add(sp, x, t, prec);
    arb_div(lq, sp, s, prec);
    arb_log(lq, lq, prec);
    arb_mul_2exp_si(lq, lq, -1);
    arb_set_d(r, rd);
    arb_set_d(V, Vd);

    arb_sqrt(W, s, prec); arb_mul(W, W, V, prec);
    arb_mul(R2, r, r, prec); arb_mul(R2, R2, s, prec);
    arb_sqrt(R, R2, prec);

    /* logM (Lemma: maximum of |g| on |v| = r) */
    _gs_p3_logM(logM, x, r, rhod, 2 * prec);

    /* E1 = logM + log((K-1)!!) - log(1 - V/r) - (K/2) log(s r^2) */
    arb_set_ui(t, K + 1); arb_hypgeom_lgamma(E1, t, prec);
    arb_set_ui(t, K / 2 + 1); arb_hypgeom_lgamma(t, t, prec);
    arb_sub(E1, E1, t, prec);
    arb_const_log2(t, prec); arb_mul_ui(t, t, K / 2, prec);
    arb_sub(E1, E1, t, prec);
    arb_div(t, V, r, prec); arb_sub_ui(t, t, 1, prec); arb_neg(t, t);
    arb_log(t, t, prec); arb_sub(E1, E1, t, prec);
    arb_log(t, R2, prec); arb_mul_ui(t, t, K / 2, prec);
    arb_sub(E1, E1, t, prec);
    arb_add(E1, E1, logM, prec);
    arb_add(E1, E1, lq, prec);
    arb_exp(E1, E1, prec);

    /* E3 = 2 K M / sqrt(2 pi) (e^(-W^2/2)/W + R e^(-R^2/2) / (R^2 - K + 1)) */
    arb_mul(t, W, W, prec); arb_mul_2exp_si(t, t, -1); arb_neg(t, t);
    arb_exp(t, t, prec); arb_div(t, t, W, prec);
    arb_mul_2exp_si(u, R2, -1); arb_neg(u, u); arb_exp(u, u, prec);
    arb_mul(u, u, R, prec);
    arb_sub_ui(E3, R2, K - 1, prec); arb_div(u, u, E3, prec);
    arb_add(E3, t, u, prec);
    arb_exp(t, logM, prec); arb_mul(E3, E3, t, prec);
    arb_mul_ui(E3, E3, 2 * K, prec);
    arb_const_pi(t, prec); arb_mul_2exp_si(t, t, 1); arb_rsqrt(t, t, prec);
    arb_mul(E3, E3, t, prec);
    arb_exp(t, lq, prec);
    arb_mul(E3, E3, t, prec);

    /* E2 = sqrt(s/(2 pi)) (e^(-s V^2 / (2(1+V))) / (1 + s V) + e^(-s V^2/2) / (s V - 1)) */
    arb_mul(u, V, V, prec); arb_mul(u, u, s, prec); arb_mul_2exp_si(u, u, -1);  /* s V^2/2 */
    arb_add_ui(t, V, 1, prec); arb_div(t, u, t, prec); arb_neg(t, t); arb_exp(t, t, prec);
    arb_mul(E2, s, V, prec); arb_add_ui(E2, E2, 1, prec); arb_div(t, t, E2, prec);
    arb_neg(u, u); arb_exp(u, u, prec);
    arb_mul(E2, s, V, prec); arb_sub_ui(E2, E2, 1, prec); arb_div(u, u, E2, prec);
    arb_add(E2, t, u, prec);
    arb_const_pi(t, prec); arb_mul_2exp_si(t, t, 1); arb_div(t, sp, t, prec); arb_sqrt(t, t, prec);
    arb_mul(E2, E2, t, prec);

    arb_add(t, E1, E2, prec);
    arb_add(t, t, E3, prec);

    /* constraints, checked rigorously (with s - rho in place of s):
       V < r < 1, s V > 1, s r^2 > K - 1, s >= 1 */
    {
        int ok = arb_is_finite(t) && arb_lt(V, r) && arf_cmp_si(arb_midref(r), 1) < 0;
        arb_sub_ui(u, s, 1, prec);
        ok = ok && arb_is_nonnegative(u);
        arb_mul(u, s, V, prec);
        arb_sub_ui(u, u, 1, prec);
        ok = ok && arb_is_positive(u);
        arb_sub_ui(u, R2, K - 1, prec);
        ok = ok && arb_is_positive(u);
        if (ok)
            arb_get_mag(res, t);
        else
            mag_inf(res);
    }

    arb_clear(s); arb_clear(sp); arb_clear(lq); arb_clear(r); arb_clear(V); arb_clear(W); arb_clear(R2);
    arb_clear(R); arb_clear(logM); arb_clear(E1); arb_clear(E2); arb_clear(E3);
    arb_clear(t); arb_clear(u);
}

void
_arb_hypgeom_gamma_star_p3_bound(mag_t res, const arb_t x, slong K, double rd, double Vd)
{
    _gs_p3_bound_rho(res, x, K, rd, Vd, 0.0);
}

static double
_gs_dyadic(double x)
{
    int e;
    double m = frexp(x, &e);
    return ldexp(floor(ldexp(m, 24)), e - 24);
}

/* the least even K (with parameters r, V) for which the bound is below
   2^-bits, or 0 if none is found */
slong
_arb_hypgeom_gamma_star_p3_choose(double * rbest, double * Vbest, double s, slong bits)
{
    double target = -bits * GS_LN2, W0;
    slong lo, hi, K, i, j;
    int found;

    W0 = sqrt(2.0 * bits * GS_LN2);

#define GS_P3_TRY(K) \
    do { \
        found = 0; \
        for (i = 0; i < 12 && !found; i++) \
        { \
            double V = (1.0 + 0.08 * i) * W0 / sqrt(s); \
            for (j = 0; j < 24 && !found; j++) \
            { \
                double r = (0.4 + 0.15 * j) * pow((K) / s, 1.0 / 3.0); \
                if (r >= 0.98) break; \
                if (_gs_p3_log_bound_d(s, (K), r, V) < target) \
                { found = 1; *rbest = r; *Vbest = V; } \
            } \
        } \
    } while (0)

    for (hi = 4; ; hi *= 2)
    {
        GS_P3_TRY(hi);
        if (found)
            break;
        if (hi > 64 * bits + 64 || hi > s)
            return 0;
    }

    lo = hi / 2;
    while (hi - lo > 2)
    {
        double r0 = *rbest, V0 = *Vbest;
        K = ((lo + hi) / 4) * 2;
        if (K <= lo) break;
        GS_P3_TRY(K);
        if (found)
            hi = K;
        else
        {
            lo = K;
            *rbest = r0; *Vbest = V0;
        }
    }

    /* re-find the parameters for hi */
    GS_P3_TRY(hi);
#undef GS_P3_TRY
    *rbest = _gs_dyadic(*rbest);
    *Vbest = _gs_dyadic(*Vbest);
    return found ? hi : 0;
}

/* Gamma*(x) by (P3) to absolute error about 2^-prec; returns 0 if x is too
   small for the bound of Theorem 5.7 */
int
_arb_hypgeom_gamma_star_fmpq_p3(arb_t res, const fmpq_t x, slong prec)
{
    double s, r, V;
    slong K, J, wp;
    mag_t err;
    _gs_rec_struct rec;
    _gs_p3_ctx ctx;
    arb_ptr X;
    arb_t S;

    s = fmpq_get_d(x);
    if (!(s >= 2.0))
        return 0;

    K = _arb_hypgeom_gamma_star_p3_choose(&r, &V, s, prec + 4);
    if (K == 0)
        return 0;

    mag_init(err);
    {
        arb_t xb;
        arb_init(xb);
        arb_set_fmpq(xb, x, 64);
        _arb_hypgeom_gamma_star_p3_bound(err, xb, K, r, V);
        arb_clear(xb);
    }
    if (mag_is_inf(err) || mag_cmp_2exp_si(err, -prec) > 0)
    {
        mag_clear(err);
        return 0;
    }

    J = K / 2;
    wp = prec + 2 * FLINT_BIT_COUNT(J) + 10;

    ctx.a = fmpq_numref(x);
    ctx.b = fmpq_denref(x);
    rec.d = 3;
    rec.leaf = _gs_p3_leaf;
    rec.ctx = &ctx;

    X = _arb_vec_init(3);
    arb_init(S);
    arb_one(X);

    _gs_eval(X, S, &rec, J, wp);

    arb_add_error_mag(S, err);
    arb_set_round(res, S, prec);

    _arb_vec_clear(X, 3);
    arb_clear(S);
    mag_clear(err);
    return 1;
}

/* (P3) jets: digamma ***********************************************************/

/* With the jet variable tau defined by 1/(s + eps) = (1 + tau)/s, the (P3)
   matrix of step j changes only in its first column, from x to x (1 + tau).
   The nodes are 4 x 3 matrices over Z[tau]/tau^n (row 3 the sum row) and
   an integer denominator; above GS_FFT_CUTOFF bits the entries are packed
   by Kronecker substitution and multiplied as integer matrices. */

typedef struct
{
    fmpz_poly_struct e[12];
    fmpz_t q;
}
_gs_jnode_struct;

typedef struct
{
    const fmpz * a;
    const fmpz * b;
    slong n;
}
_gs_jctx_struct;

static void
_gs_jnode_init(_gs_jnode_struct * N)
{
    slong i;
    for (i = 0; i < 12; i++)
        fmpz_poly_init(N->e + i);
    fmpz_init(N->q);
}

static void
_gs_jnode_clear(_gs_jnode_struct * N)
{
    slong i;
    for (i = 0; i < 12; i++)
        fmpz_poly_clear(N->e + i);
    fmpz_clear(N->q);
}

static void
_gs_p3_jleaf(_gs_jnode_struct * N, slong j, const _gs_jctx_struct * ctx)
{
    fmpz_t x, y;
    slong i;

    fmpz_init(x);
    fmpz_init(y);

    for (i = 0; i < 12; i++)
        fmpz_poly_zero(N->e + i);

    fmpz_mul_ui(x, ctx->b, 2 * j + 1);
    fmpz_mul_ui(x, x, 2 * j + 2);
    fmpz_mul_ui(y, ctx->a, 2 * j + 1);
    fmpz_mul_ui(N->q, ctx->a, 2 * j + 2);

    for (i = 0; i < 3; i++)
    {
        fmpz_poly_set_coeff_fmpz(N->e + 3 * i, 0, x);
        if (ctx->n > 1)
            fmpz_poly_set_coeff_fmpz(N->e + 3 * i, 1, x);
    }
    fmpz_poly_neg(N->e + 3, N->e + 3);
    fmpz_poly_set_fmpz(N->e + 1, y);
    fmpz_poly_set_fmpz(N->e + 2, N->q);
    fmpz_poly_neg(N->e + 2, N->e + 2);
    fmpz_poly_set_fmpz(N->e + 5, N->q);
    fmpz_poly_set_fmpz(N->e + 9, N->q);

    fmpz_clear(x);
    fmpz_clear(y);
}

static slong
_gs_jnode_bits(const _gs_jnode_struct * N, slong rows)
{
    slong i, b = 0;
    for (i = 0; i < 3 * rows; i++)
        b = FLINT_MAX(b, FLINT_ABS(fmpz_poly_max_bits(N->e + i)));
    return b;
}

/* N1 = N2 N1, where N1 covers the earlier steps */
static void
_gs_jcombine(_gs_jnode_struct * N1, const _gs_jnode_struct * N2, slong n)
{
    fmpz_poly_struct P[12];
    fmpz_poly_t t;
    slong i, j, k, b1, b2;

    fmpz_poly_init(t);
    for (i = 0; i < 12; i++)
        fmpz_poly_init(P + i);

    b1 = _gs_jnode_bits(N1, 3);
    b2 = _gs_jnode_bits(N2, 4);

    if (FLINT_MIN(b1, b2) >= GS_FFT_CUTOFF)
    {
        fmpz_mat_t L, R, M;
        slong w = b1 + b2 + FLINT_BIT_COUNT(3 * n) + 2;
        int ok;

        fmpz_mat_init(L, 4, 3);
        fmpz_mat_init(R, 3, 3);
        fmpz_mat_init(M, 4, 3);

        for (i = 0; i < 4; i++)
            for (j = 0; j < 3; j++)
                fmpz_poly_bit_pack(fmpz_mat_entry(L, i, j), N2->e + 3 * i + j, w);
        for (i = 0; i < 3; i++)
            for (j = 0; j < 3; j++)
                fmpz_poly_bit_pack(fmpz_mat_entry(R, i, j), N1->e + 3 * i + j, w);

        ok = fmpz_mat_mul_fft_small(M, L, R);
        if (!ok)
            fmpz_mat_mul(M, L, R);

        for (i = 0; i < 4; i++)
            for (j = 0; j < 3; j++)
            {
                fmpz_poly_bit_unpack(P + 3 * i + j, fmpz_mat_entry(M, i, j), w);
                fmpz_poly_truncate(P + 3 * i + j, n);
            }

        fmpz_mat_clear(L);
        fmpz_mat_clear(R);
        fmpz_mat_clear(M);
    }
    else
    {
        for (i = 0; i < 4; i++)
            for (k = 0; k < 3; k++)
                for (j = 0; j < 3; j++)
                {
                    if (fmpz_poly_is_zero(N2->e + 3 * i + j) ||
                        fmpz_poly_is_zero(N1->e + 3 * j + k))
                        continue;
                    fmpz_poly_mullow(t, N2->e + 3 * i + j, N1->e + 3 * j + k, n);
                    fmpz_poly_add(P + 3 * i + k, P + 3 * i + k, t);
                }
    }

    for (k = 0; k < 3; k++)
    {
        fmpz_poly_scalar_mul_fmpz(t, N1->e + 9 + k, N2->q);
        fmpz_poly_add(P + 9 + k, P + 9 + k, t);
    }

    for (i = 0; i < 12; i++)
    {
        fmpz_poly_swap(N1->e + i, P + i);
        fmpz_poly_clear(P + i);
    }

    fmpz_mul(N1->q, N1->q, N2->q);
    fmpz_poly_clear(t);
}

static void
_gs_jbsplit(_gs_jnode_struct * R, const _gs_jctx_struct * ctx, slong a, slong b)
{
    if (b - a == 1)
    {
        _gs_p3_jleaf(R, a, ctx);
    }
    else
    {
        _gs_jnode_struct N2;
        slong m = a + (b - a) / 2;

        _gs_jnode_init(&N2);
        _gs_jbsplit(R, ctx, a, m);
        _gs_jbsplit(&N2, ctx, m, b);
        _gs_jcombine(R, &N2, ctx->n);
        _gs_jnode_clear(&N2);
    }
}

static void
_gs_jpar_init(void * x, void * FLINT_UNUSED(args))
{
    _gs_jnode_init(x);
}

static void
_gs_jpar_clear(void * x, void * FLINT_UNUSED(args))
{
    _gs_jnode_clear(x);
}

static void
_gs_jpar_basecase(void * res, slong a, slong b, void * args)
{
    _gs_jbsplit(res, args, a, b);
}

static void
_gs_jpar_merge(void * res, void * left, void * right, void * args)
{
    _gs_jcombine(left, right, ((const _gs_jctx_struct *) args)->n);
    if (res != left)
    {
        slong i;
        for (i = 0; i < 12; i++)
            fmpz_poly_swap(((_gs_jnode_struct *) res)->e + i, ((_gs_jnode_struct *) left)->e + i);
        fmpz_swap(((_gs_jnode_struct *) res)->q, ((_gs_jnode_struct *) left)->q);
    }
}

/* res = f X mod tau^n, f integer polynomial, X a jet of length n */
static void
_gs_jet_addmul(arb_ptr res, const fmpz_poly_t f, arb_srcptr X, slong n, slong prec)
{
    slong i, k, fl = FLINT_MIN(fmpz_poly_length(f), n);

    for (k = 0; k < n; k++)
        for (i = 0; i <= k && i < fl; i++)
            if (!fmpz_is_zero(f->coeffs + i))
                arb_addmul_fmpz(res + k, X + k - i, f->coeffs + i, prec);
}

/* S = A_J(s(tau)) as a jet in tau of length n, s = a/b */
static void
_gs_p3_jet_eval(arb_ptr S, const fmpz_t a, const fmpz_t b, slong J, slong n, slong prec)
{
    slong chunk_bits = (slong) (GS_CHUNK_FRAC * prec) + 64;
    slong l, len, i, j, leafbits;
    _gs_jctx_struct ctx;
    _gs_jnode_struct C;
    arb_ptr X, Y;
    arb_t Q;

    ctx.a = a;
    ctx.b = b;
    ctx.n = n;

    X = _arb_vec_init(3 * n);
    Y = _arb_vec_init(3 * n);
    arb_init(Q);
    _gs_jnode_init(&C);

    arb_one(Q);
    arb_one(X);
    _arb_vec_zero(S, n);

    /* leaf entries: (2j+1)(2j+2) b and (2j+2) a */
    leafbits = 2 * FLINT_BIT_COUNT(2 * J + 2) + FLINT_MAX(fmpz_bits(a), fmpz_bits(b)) + 1;

    for (l = 0; l < J; l += len)
    {
        len = chunk_bits / leafbits;
        len = FLINT_MAX(len, GS_CHUNK_MIN_LEN);
        len = FLINT_MIN(len, J - l);

        if (flint_get_num_threads() > 1 && len > 1)
        {
            slong cutoff = GS_PAR_BITS / leafbits;
            flint_parallel_binary_splitting(&C, _gs_jpar_basecase, _gs_jpar_merge,
                sizeof(_gs_jnode_struct), _gs_jpar_init, _gs_jpar_clear,
                (void *) &ctx, l, l + len, FLINT_MAX(cutoff, 1), -1,
                FLINT_PARALLEL_BSPLIT_LEFT_INPLACE);
        }
        else
        {
            _gs_jbsplit(&C, &ctx, l, l + len);
        }

        /* (X, S) <- (A X, q S + c X) */
        _arb_vec_zero(Y, 3 * n);
        for (i = 0; i < 3; i++)
            for (j = 0; j < 3; j++)
                _gs_jet_addmul(Y + i * n, C.e + 3 * i + j, X + j * n, n, prec);

        _arb_vec_scalar_mul_fmpz(S, S, n, C.q, prec);
        for (j = 0; j < 3; j++)
            _gs_jet_addmul(S, C.e + 9 + j, X + j * n, n, prec);

        _arb_vec_swap(X, Y, 3 * n);
        arb_mul_fmpz(Q, Q, C.q, prec);
    }

    arb_inv(Q, Q, prec);
    _arb_vec_scalar_mul(S, S, n, Q, prec);

    _gs_jnode_clear(&C);
    _arb_vec_clear(X, 3 * n);
    _arb_vec_clear(Y, 3 * n);
    arb_clear(Q);
}

/* log of a bound for the error of the derivative of log A_J at s:
   by Lemma 2.3 of the jets notes, 2 B(rho) / (m rho) with
   m = exp(-1/(12 (s - rho))), if B(rho) <= m/2 */
static double
_gs_p3_jet_log_err_d(double s, double K, double r, double V, double rho)
{
    double lb, lm;

    lb = _gs_p3_log_bound_rho_d(s, K, r, V, rho);
    lm = -1.0 / (12.0 * (s - rho));

    if (!(lb < lm - GS_LN2))
        return HUGE_VAL;

    return GS_LN2 + lb - lm - log(rho);
}

/* the least even K (with parameters r, V, rho) for which the error of the
   derivative of log A_J is below 2^-bits, or 0 if none is found */
static slong
_gs_p3_jet_choose(double * rbest, double * Vbest, double * rhobest, double s, slong bits)
{
    double target = -bits * GS_LN2, W0;
    slong lo, hi, K, i, j, k;
    int found;

    W0 = sqrt(2.0 * bits * GS_LN2);

#define GS_P3J_TRY(K) \
    do { \
        found = 0; \
        for (k = 0; k < 7 && !found; k++) \
        { \
            double rho = s * ldexp(0.25, k) / (K); \
            if (rho > 0.5 * s) break; \
            for (i = 0; i < 12 && !found; i++) \
            { \
                double V = (1.0 + 0.08 * i) * W0 / sqrt(s - rho); \
                for (j = 0; j < 24 && !found; j++) \
                { \
                    double r = (0.4 + 0.15 * j) * pow((K) / s, 1.0 / 3.0); \
                    if (r >= 0.98) break; \
                    if (_gs_p3_jet_log_err_d(s, (K), r, V, rho) < target) \
                    { found = 1; *rbest = r; *Vbest = V; *rhobest = rho; } \
                } \
            } \
        } \
    } while (0)

    for (hi = 4; ; hi *= 2)
    {
        GS_P3J_TRY(hi);
        if (found)
            break;
        if (hi > 64 * bits + 64 || hi > s)
            return 0;
    }

    lo = hi / 2;
    while (hi - lo > 2)
    {
        K = ((lo + hi) / 4) * 2;
        if (K <= lo) break;
        GS_P3J_TRY(K);
        if (found)
            hi = K;
        else
            lo = K;
    }

    GS_P3J_TRY(hi);
#undef GS_P3J_TRY
    *rbest = _gs_dyadic(*rbest);
    *Vbest = _gs_dyadic(*Vbest);
    *rhobest = _gs_dyadic(*rhobest);
    return found ? hi : 0;
}

/* digamma(x) = log x - 1/(2x) + (log Gamma*)'(x) for large rational x,
   to absolute error about 2^-prec; returns 0 if x is too small */
int
_arb_hypgeom_digamma_fmpq_saddle(arb_t res, const fmpq_t x, slong prec)
{
    double s, r, V, rho;
    slong K, J, wp;
    mag_t err;
    arb_ptr S;
    arb_t t, u;
    int success = 0;

    s = fmpq_get_d(x);
    if (!(s >= 16.0))
        return 0;

    K = _gs_p3_jet_choose(&r, &V, &rho, s, prec + 4);
    if (K == 0)
        return 0;

    mag_init(err);
    arb_init(t);
    arb_init(u);
    S = _arb_vec_init(2);

    /* err = 2 B / (m rho), m = exp(-1/(12 (s - rho))), if B <= m/2 */
    {
        mag_t B;
        mag_init(B);
        arb_set_fmpq(t, x, 64);
        _gs_p3_bound_rho(B, t, K, r, V, rho);

        /* 1/m = exp(1/(12 (s - rho))) */
        arb_set_d(u, rho);
        arb_sub(u, t, u, 64);
        arb_mul_ui(u, u, 12, 64);
        arb_inv(u, u, 64);
        arb_exp(u, u, 64);           /* 1/m */
        arf_set_mag(arb_midref(t), B);
        mag_zero(arb_radref(t));
        arb_mul(t, t, u, 64);        /* B/m */
        if (arb_is_finite(t) && arf_cmp_2exp_si(arb_midref(t), -2) < 0
            && mag_cmp_2exp_si(arb_radref(t), -4) < 0)
        {
            arb_mul_2exp_si(t, t, 1);
            arb_set_d(u, rho);
            arb_div(t, t, u, 64);
            arb_get_mag(err, t);
            success = mag_cmp_2exp_si(err, -prec) <= 0;
        }
        mag_clear(B);
    }

    if (success)
    {
        J = K / 2;
        wp = prec + 2 * FLINT_BIT_COUNT(J) + 10;

        _gs_p3_jet_eval(S, fmpq_numref(x), fmpq_denref(x), J, 2, wp);

        /* (log Gamma*)' = -S_1 / (S_0 x) */
        arb_div(t, S + 1, S, wp);
        arb_set_fmpq(u, x, wp);
        arb_div(t, t, u, wp);
        arb_neg(t, t);
        arb_add_error_mag(t, err);

        /* log x - 1/(2x) */
        arb_log(S, u, wp);
        arb_inv(u, u, wp);
        arb_mul_2exp_si(u, u, -1);
        arb_sub(S, S, u, wp);
        arb_add(res, S, t, prec);
    }

    _arb_vec_clear(S, 2);
    arb_clear(t);
    arb_clear(u);
    mag_clear(err);
    return success;
}

/* whether arb_hypgeom_digamma_fmpq uses the saddle-point jet: measured
   crossovers with the Stirling series (warm Bernoulli cache) are about
   5.5 * 10^5 bits for x >= 100 p and 8 * 10^5 bits for x >= 25 p, for
   denominators of a few bits; the leaves grow with the denominator */
int
_arb_hypgeom_digamma_fmpq_saddle_use(const fmpq_t x, slong prec)
{
    double t;

    if (prec < 500000 || fmpz_sgn(fmpq_numref(x)) <= 0 ||
        fmpz_bits(fmpq_numref(x)) > 200)
        return 0;

    t = fmpq_get_d(x) / prec;
    if (t < 25.0)
        return 0;

    t = (t >= 100.0) ? 550000.0 : 800000.0;
    t *= (60.0 + fmpz_bits(fmpq_denref(x))) / 62.0;

    return prec >= t;
}

/* (P1): symmetric window series ********************************************/

/* With V = m 2^-e and at~_k = a_k V^k, the one-step matrix on
   (at~_k, at~_{k-1}) is [[-V, -s V^2/(k+1)], [1, 0]]; over the denominator
   den_k = (k+1) b 2^(2e) it is

       I_k = [ -(k+1) b m 2^e   -a m^2 ]
             [  (k+1) b 2^(2e)    0    ].

   A leaf is two steps (k = 2i, 2i+1): A = I_{2i+1} I_{2i},
   q = den_{2i+1} den_{2i}, and the sum increment at the even step,
   2 V at~_{2i} / (2i+1), is c = (den_{2i+1} b m 2^(e+1), 0) over q. */

typedef struct
{
    const fmpz * a;
    const fmpz * b;
    fmpz_t m;
    slong e;
}
_gs_p1_ctx;

static void
_gs_p1_step(fmpz * I, fmpz_t den, slong k, const _gs_p1_ctx * ctx)
{
    /* I = 2 x 2 row-major */
    fmpz_mul_ui(den, ctx->b, k + 1);
    fmpz_mul(I + 0, den, ctx->m);
    fmpz_mul_2exp(I + 0, I + 0, ctx->e);
    fmpz_neg(I + 0, I + 0);
    fmpz_mul(I + 1, ctx->m, ctx->m);
    fmpz_mul(I + 1, I + 1, ctx->a);
    fmpz_neg(I + 1, I + 1);
    fmpz_mul_2exp(I + 2, den, 2 * ctx->e);
    fmpz_zero(I + 3);
    fmpz_mul_2exp(den, den, 2 * ctx->e);
}

static void
_gs_p1_leaf(fmpz_mat_t T, fmpz_t q, slong i, const void * vctx)
{
    const _gs_p1_ctx * ctx = vctx;
    fmpz I0[4], I1[4];
    fmpz_t d0, d1;
    slong st = T->stride;
    fmpz * E = T->entries;

    fmpz_init(d0); fmpz_init(d1);
    fmpz_init(I0 + 0); fmpz_init(I0 + 1); fmpz_init(I0 + 2); fmpz_init(I0 + 3);
    fmpz_init(I1 + 0); fmpz_init(I1 + 1); fmpz_init(I1 + 2); fmpz_init(I1 + 3);

    _gs_p1_step(I0, d0, 2 * i, ctx);
    _gs_p1_step(I1, d1, 2 * i + 1, ctx);

    /* A = I1 I0 (I0[3] = I1[3] = 0) */
    fmpz_mul(E + 0, I1 + 0, I0 + 0);
    fmpz_addmul(E + 0, I1 + 1, I0 + 2);
    fmpz_mul(E + 1, I1 + 0, I0 + 1);
    fmpz_mul(E + st, I1 + 2, I0 + 0);
    fmpz_mul(E + st + 1, I1 + 2, I0 + 1);

    fmpz_mul(q, d0, d1);

    fmpz_mul(E + 2 * st, d1, ctx->b);
    fmpz_mul(E + 2 * st, E + 2 * st, ctx->m);
    fmpz_mul_2exp(E + 2 * st, E + 2 * st, ctx->e + 1);
    fmpz_zero(E + 2 * st + 1);

    fmpz_clear(d0); fmpz_clear(d1);
    fmpz_clear(I0 + 0); fmpz_clear(I0 + 1); fmpz_clear(I0 + 2); fmpz_clear(I0 + 3);
    fmpz_clear(I1 + 0); fmpz_clear(I1 + 1); fmpz_clear(I1 + 2); fmpz_clear(I1 + 3);
}

/* log of the bound of Theorem 5.5 (symmetric window) in doubles */
static double
_gs_p1_log_bound_d(double s, double K, double r, double V)
{
    double T1, T2, E, m, logT;

    if (!(V < r && r < 1.0 && s * V > 1.0))
        return HUGE_VAL;

    /* tails: h(V)(1+V)/(1+sV) <= e^(-s V^2/(2(1+V)))/(1+sV), etc. */
    T1 = -s * V * V / (2.0 * (1.0 + V)) - log1p(s * V);
    T2 = -s * V * V / 2.0 - log(s * V - 1.0);
    m = FLINT_MAX(T1, T2);
    logT = 0.5 * log(s / (2 * GS_PI)) + m + log(exp(T1 - m) + exp(T2 - m));

    E = log(2.0 * sqrt(s) * V / sqrt(2 * GS_PI)) + s * r * r / 2.0
        - log(K + 1.0) - log1p(-r) - log1p(-V / r) + K * log(V / r);

    m = FLINT_MAX(logT, E);
    return m + log(exp(logT - m) + exp(E - m));
}

static void
_gs_p1_bound_mag(mag_t res, const fmpq_t x, slong K, double rd, const fmpz_t mm, slong e)
{
    arb_t s, r, V, T, E, t, u;
    slong prec = 64;

    arb_init(s); arb_init(r); arb_init(V); arb_init(T); arb_init(E);
    arb_init(t); arb_init(u);

    arb_set_fmpq(s, x, prec);
    arb_set_d(r, rd);
    arb_set_fmpz(V, mm);
    arb_mul_2exp_si(V, V, -e);

    /* T = sqrt(s/2pi) (e^(-sV^2/(2(1+V)))/(1+sV) + e^(-sV^2/2)/(sV-1)) */
    arb_mul(u, V, V, prec); arb_mul(u, u, s, prec); arb_mul_2exp_si(u, u, -1);
    arb_add_ui(t, V, 1, prec); arb_div(t, u, t, prec); arb_neg(t, t); arb_exp(t, t, prec);
    arb_mul(T, s, V, prec); arb_add_ui(T, T, 1, prec); arb_div(t, t, T, prec);
    arb_neg(u, u); arb_exp(u, u, prec);
    arb_mul(T, s, V, prec); arb_sub_ui(T, T, 1, prec); arb_div(u, u, T, prec);
    arb_add(T, t, u, prec);
    arb_const_pi(t, prec); arb_mul_2exp_si(t, t, 1); arb_div(t, s, t, prec); arb_sqrt(t, t, prec);
    arb_mul(T, T, t, prec);

    /* E = 2 sqrt(s) V e^(s r^2/2) (V/r)^K / (sqrt(2pi) (K+1)(1-r)(1-V/r)) */
    arb_mul(E, r, r, prec); arb_mul(E, E, s, prec); arb_mul_2exp_si(E, E, -1);
    arb_exp(E, E, prec);
    arb_div(t, V, r, prec); arb_pow_ui(u, t, K, prec); arb_mul(E, E, u, prec);
    arb_sub_ui(t, t, 1, prec); arb_neg(t, t); arb_div(E, E, t, prec);
    arb_sub_ui(t, r, 1, prec); arb_neg(t, t); arb_div(E, E, t, prec);
    arb_div_ui(E, E, K + 1, prec);
    arb_sqrt(t, s, prec); arb_mul(E, E, t, prec); arb_mul(E, E, V, prec);
    arb_mul_2exp_si(E, E, 1);
    arb_const_pi(t, prec); arb_mul_2exp_si(t, t, 1); arb_rsqrt(t, t, prec);
    arb_mul(E, E, t, prec);

    arb_add(t, T, E, prec);

    arb_mul(u, s, V, prec);
    arb_sub_ui(u, u, 1, prec);
    if (arb_is_finite(t) && arb_lt(V, r) && arf_cmp_si(arb_midref(r), 1) < 0
        && arb_is_positive(u))
        arb_get_mag(res, t);
    else
        mag_inf(res);

    arb_clear(s); arb_clear(r); arb_clear(V); arb_clear(T); arb_clear(E);
    arb_clear(t); arb_clear(u);
}

/* Gamma*(x) by (P1) to absolute error about 2^-prec; returns 0 if not
   applicable */
int
_arb_hypgeom_gamma_star_fmpq_p1(arb_t res, const fmpq_t x, slong prec)
{
    double s, V, r, bestV = 0, bestr = 0, lb;
    slong K, bestK, bits = prec + 4, i, j, N;
    mag_t err;
    _gs_rec_struct rec;
    _gs_p1_ctx ctx;
    arb_ptr X;
    arb_t S, t;
    int e;

    s = fmpq_get_d(x);
    if (!(s >= 2.0))
        return 0;

    /* choose V (grid) and the least K for it */
    bestK = WORD_MAX;
    for (i = 0; i < 40; i++)
    {
        V = sqrt(2.0 * bits * GS_LN2 / s) * (0.95 + 0.02 * i);
        if (V >= 0.9)
            break;
        /* the tails alone must be small */
        if (_gs_p1_log_bound_d(s, 1e300, FLINT_MIN(0.999, 2 * V), V) > -bits * GS_LN2 - 1)
            continue;
        for (K = 16; K < 100 * bits + 100; K = K + K / 16 + 2)
        {
            int ok = 0;
            /* the optimum is r = sqrt(K/s) when this exceeds V */
            for (j = 0; j < 40 && !ok; j++)
            {
                if (j < 20)
                    r = sqrt(K / s) * (0.6 + 0.1 * j);
                else
                    r = V * (1.0 + 0.05 * (j - 19) * (j - 19));
                if (r <= V || r >= 1.0)
                    continue;
                lb = _gs_p1_log_bound_d(s, K, r, V);
                if (lb < -bits * GS_LN2)
                {
                    ok = 1;
                    if (K < bestK) { bestK = K; bestV = V; bestr = r; }
                }
            }
            if (ok)
                break;
        }
    }

    if (bestK == WORD_MAX)
        return 0;

    K = bestK + (bestK & 1);   /* even */
    N = K / 2;

    /* V = m 2^-e with a 20-bit m */
    frexp(bestV, &e);
    ctx.e = 20 - e;
    fmpz_init(ctx.m);
    fmpz_set_d(ctx.m, ceil(ldexp(bestV, ctx.e)));
    ctx.a = fmpq_numref(x);
    ctx.b = fmpq_denref(x);

    mag_init(err);
    _gs_p1_bound_mag(err, x, K, _gs_dyadic(bestr), ctx.m, ctx.e);
    if (mag_is_inf(err) || mag_cmp_2exp_si(err, -prec) > 0)
    {
        fmpz_clear(ctx.m);
        mag_clear(err);
        return 0;
    }

    rec.d = 2;
    rec.leaf = _gs_p1_leaf;
    rec.ctx = &ctx;

    X = _arb_vec_init(2);
    arb_init(S);
    arb_init(t);
    arb_one(X);

    /* the terms a_k V^k reach about e^(s V^2/2) (Lemma 5.3 with r = V) */
    _gs_eval(X, S, &rec, N, prec + (slong) (s * bestV * bestV / (2 * GS_LN2))
        + 2 * FLINT_BIT_COUNT(K) + 20);

    /* sqrt(s/(2 pi)) S */
    arb_set_fmpq(t, x, prec + 20);
    arb_const_pi(X, prec + 20);
    arb_mul_2exp_si(X, X, 1);
    arb_div(t, t, X, prec + 20);
    arb_sqrt(t, t, prec + 20);
    arb_mul(S, S, t, prec + 20);

    arb_add_error_mag(S, err);
    arb_set_round(res, S, prec);

    _arb_vec_clear(X, 2);
    arb_clear(S);
    arb_clear(t);
    fmpz_clear(ctx.m);
    mag_clear(err);
    return 1;
}

/* Gamma(x) from Gamma*(x) **************************************************/

/* Gamma(x) = Gamma*(x) sqrt(2 pi) x^(x - 1/2) e^(-x), x > 0; the logarithm
   of the factor in front of Gamma*(x): */
void
_arb_hypgeom_gamma_fmpq_stirling_main(arb_t res, const fmpq_t x, slong prec)
{
    slong wp;
    arb_t t, u;
    fmpz_t n;

    /* (x - 1/2) log x - x has about bits(x) + log2(log x) bits before the
       point; prec is the absolute precision wanted after the point */
    wp = prec + FLINT_MAX(0, (slong) fmpz_bits(fmpq_numref(x)) - (slong) fmpz_bits(fmpq_denref(x)))
        + FLINT_BIT_COUNT(prec) + 10;

    arb_init(t);
    arb_init(u);
    fmpz_init(n);

    arb_log_fmpz(t, fmpq_numref(x), wp);
    if (!fmpz_is_one(fmpq_denref(x)))
    {
        arb_log_fmpz(u, fmpq_denref(x), wp);
        arb_sub(t, t, u, wp);
    }

    /* (x - 1/2) = (2a - b) / (2b) */
    fmpz_mul_2exp(n, fmpq_numref(x), 1);
    fmpz_sub(n, n, fmpq_denref(x));
    arb_mul_fmpz(t, t, n, wp);
    arb_div_fmpz(t, t, fmpq_denref(x), wp);
    arb_mul_2exp_si(t, t, -1);

    arb_set_fmpq(u, x, wp);
    arb_sub(t, t, u, wp);

    arb_const_log_sqrt2pi(u, wp);
    arb_add(res, t, u, wp);

    arb_clear(t);
    arb_clear(u);
    fmpz_clear(n);
}

static void
_gs_gamma_from_star(arb_t res, const arb_t gstar, const fmpq_t x, slong prec)
{
    arb_t t;
    arb_init(t);
    _arb_hypgeom_gamma_fmpq_stirling_main(t, x, prec);
    arb_exp(t, t, prec + 10);
    arb_mul(res, t, gstar, prec);
    arb_clear(t);
}

/* Gamma(x) for x = a/b > 0; uses (P3) if method = 3, (P1) if method = 1,
   shifting x up by a rising factorial to at least xmin if needed.
   Returns 0 if the method is not applicable. */
int
_arb_hypgeom_gamma_fmpq_saddle(arb_t res, const fmpq_t x, slong prec,
    int method, double xmin)
{
    fmpq_t y;
    arb_t g, rf;
    ulong n = 0;
    int ok;
    slong wp = prec + 10;

    if (fmpq_sgn(x) <= 0)
        return 0;

    fmpq_init(y);
    arb_init(g);
    arb_init(rf);

    fmpq_set(y, x);
    if (fmpq_get_d(x) < xmin)
    {
        n = (ulong) ceil(xmin - fmpq_get_d(x));
        fmpz_addmul_ui(fmpq_numref(y), fmpq_denref(y), n);
    }

    if (method == 3)
        ok = _arb_hypgeom_gamma_star_fmpq_p3(g, y, wp);
    else
        ok = _arb_hypgeom_gamma_star_fmpq_p1(g, y, wp);

    if (ok)
    {
        _gs_gamma_from_star(g, g, y, wp);

        if (n != 0)
        {
            arb_rising_fmpq_ui(rf, x, n, wp);
            arb_div(res, g, rf, prec);
        }
        else
        {
            arb_set_round(res, g, prec);
        }
    }

    fmpq_clear(y);
    arb_clear(g);
    arb_clear(rf);
    return ok;
}

int
arb_hypgeom_gamma_fmpq_saddle(arb_t res, const fmpq_t x, slong prec)
{
    return _arb_hypgeom_gamma_fmpq_saddle(res, x, prec, 3, 0.0);
}
