/*
    Copyright (C) 2011 William Hart
    Copyright (C) 2011, 2016, 2023 Fredrik Johansson
    Copyright (C) 2011 Sebastian Pancratz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "nmod.h"
#include "nmod_vec.h"
#include "nmod_poly.h"
#include "nmod_poly/impl.h"
#include "gr_poly.h"

void
_nmod_poly_inv_series_basecase_preinv1(nn_ptr Qinv, nn_srcptr Q, slong Qlen, slong n, ulong q, nmod_t mod)
{
    Qlen = FLINT_MIN(Qlen, n);

    Qinv[0] = q;

    if (Qlen == 1)
    {
        _nmod_vec_zero(Qinv + 1, n - 1);
    }
    else if (Qlen == 2 || _nmod_vec_is_zero(Q + 1, Qlen - 2))
    {
        /* Binomial Q = Q[0] + c x^step: 1/Q = q sum_k t^k x^(k step) with
           t = -c q. The first B powers are computed serially; later blocks
           are obtained by scalar multiplication by t^B, which avoids the
           latency of a serial chain of multiplications. */
        slong i, k, K, B, step = Qlen - 1;
        ulong t, tB;

        t = nmod_neg(nmod_mul(q, Q[step], mod), mod);
        K = (n + step - 1) / step;
        B = FLINT_MIN(K, 32);

        /* Qinv[k] = q t^k for 0 <= k < K */
        if (NMOD_CAN_USE_SHOUP(mod))
        {
            const ulong t_pr = n_mulmod_precomp_shoup_preinv(t, mod.n, mod.ninv);
            for (k = 1; k < B; k++)
                Qinv[k] = n_mulmod_shoup(t, Qinv[k - 1], t_pr, mod.n);
        }
        else
            for (k = 1; k < B; k++)
                Qinv[k] = nmod_mul(Qinv[k - 1], t, mod);

        if (K > B)
        {
            /* t^B = Qinv[B - 1] t / q, and 1/q = Q[0] */
            tB = nmod_mul(Qinv[B - 1], t, mod);
            if (Q[0] != 1)
                tB = nmod_mul(tB, Q[0], mod);
            for (k = B; k < K; k += B)
                _nmod_vec_scalar_mul_nmod(Qinv + k, Qinv + k - B, FLINT_MIN(B, K - k), tB, mod);
        }

        /* spread out to Qinv[k step] */
        if (step > 1)
        {
            for (k = K - 1; k >= 1; k--)
            {
                Qinv[k * step] = Qinv[k];
                for (i = k * step + 1; i < FLINT_MIN(n, (k + 1) * step); i++)
                    Qinv[i] = 0;
            }
            for (i = 1; i < FLINT_MIN(n, step); i++)
                Qinv[i] = 0;
        }
    }
    else
    {
        slong i, l;
        ulong s;
        nn_ptr Qq;
        nn_srcptr Q1;
        const dot_params_t params = _nmod_vec_dot_params(FLINT_MIN(n, Qlen) - 1, mod);
        TMP_INIT;

        /* Qinv[i] = -q (Q[1] Qinv[i - 1] + ...): with Q[1], Q[2], ...
           multiplied by q beforehand, no multiplication by q on the chain
           of dependent coefficients. */
        TMP_START;
        if (q != 1)
        {
            Qq = TMP_ALLOC((Qlen - 1) * sizeof(ulong));
            _nmod_vec_scalar_mul_nmod(Qq, Q + 1, Qlen - 1, q, mod);
            Q1 = Qq;
        }
        else
            Q1 = Q + 1;

        /*
            The dot products form a chain: each one uses the coefficient
            Qinv[i - 1] just computed. Placing it last lets the other
            products start before it is known. Without AVX-512, the inline
            loop is faster than _nmod_vec_dot_rev for 12 to 64 terms (Dec 2026).
        */
        for (i = 1; i < n; i++)
        {
            l = FLINT_MIN(i, Qlen - 1);
#if !defined(__AVX512F__)
            if (l >= 12 && l <= 64)
            {
                slong j;
                NMOD_VEC_DOT(s, j, l, Q1[l - 1 - j], Qinv[i - l + j], mod, params);
            }
            else
#endif
                s = _nmod_vec_dot_rev(Qinv + i - l, Q1, l, mod, params);
            Qinv[i] = nmod_neg(s, mod);
        }
        TMP_END;
    }
}

void
_nmod_poly_inv_series_basecase(nn_ptr Qinv, nn_srcptr Q, slong Qlen, slong n, nmod_t mod)
{
    ulong q;

    q = Q[0];
    if (q != 1)
        q = nmod_inv(q, mod);

    _nmod_poly_inv_series_basecase_preinv1(Qinv, Q, Qlen, n, q, mod);
}

void
_nmod_poly_inv_series(nn_ptr Qinv, nn_srcptr Q, slong Qlen, slong n, nmod_t mod)
{
    Qlen = FLINT_MIN(Qlen, n);

    /* the basecase at once for the shortest series, and for Q of length
       at most 2 (whose inverse is a geometric progression); otherwise the
       tables of gr/nmod.c choose, also for short Q, for which Newton's
       iteration can be the faster one on long series */
    if (Qlen <= 2 || n <= 10)
    {
        _nmod_poly_inv_series_basecase(Qinv, Q, Qlen, n, mod);
    }
    else
    {
        gr_ctx_t ctx;
        _gr_ctx_init_nmod(ctx, &mod);
        GR_MUST_SUCCEED(_gr_poly_inv_series(Qinv, Q, Qlen, n, ctx));
    }
}

void
nmod_poly_inv_series(nmod_poly_t Qinv, const nmod_poly_t Q, slong n)
{
    slong Qlen = Q->length;

    Qlen = FLINT_MIN(Qlen, n);

    if (Qlen == 0)
    {
        flint_throw(FLINT_DIVZERO, "Exception (nmod_poly_inv_series). Division by zero.\n");
    }

    if (Qinv != Q)
    {
        nmod_poly_fit_length(Qinv, n);
        _nmod_poly_inv_series(Qinv->coeffs, Q->coeffs, Qlen, n, Qinv->mod);
    }
    else
    {
        nmod_poly_t t;
        nmod_poly_init2(t, Qinv->mod.n, n);
        _nmod_poly_inv_series(t->coeffs, Q->coeffs, Qlen, n, Qinv->mod);
        nmod_poly_swap(Qinv, t);
        nmod_poly_clear(t);
    }

    Qinv->length = n;
    _nmod_poly_normalise(Qinv);
}

void
nmod_poly_inv_series_basecase(nmod_poly_t Qinv, const nmod_poly_t Q, slong n)
{
    slong Qlen = Q->length;

    Qlen = FLINT_MIN(Qlen, n);

    if (Qlen == 0)
    {
        flint_throw(FLINT_DIVZERO, "Exception (nmod_poly_inv_series_basecase). Division by zero.\n");
    }

    if (Qinv != Q)
    {
        nmod_poly_fit_length(Qinv, n);
        _nmod_poly_inv_series_basecase(Qinv->coeffs, Q->coeffs, Qlen, n, Qinv->mod);
    }
    else
    {
        nmod_poly_t t;
        nmod_poly_init2(t, Qinv->mod.n, n);
        _nmod_poly_inv_series_basecase(t->coeffs, Q->coeffs, Qlen, n, Qinv->mod);
        nmod_poly_swap(Qinv, t);
        nmod_poly_clear(t);
    }

    Qinv->length = n;
    _nmod_poly_normalise(Qinv);
}

void
_nmod_poly_inv_series_newton(nn_ptr Qinv, nn_srcptr Q, slong Qlen, slong n, nmod_t mod)
{
    _nmod_poly_inv_series(Qinv, Q, Qlen, n, mod);
}

void
nmod_poly_inv_series_newton(nmod_poly_t Qinv, const nmod_poly_t Q, slong n)
{
    nmod_poly_inv_series(Qinv, Q, n);
}
