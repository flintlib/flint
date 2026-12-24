/*
    Copyright (C) 2025, 2026 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "nmod_vec.h"

void _nmod_vec_invert_naive(nn_ptr res, nn_srcptr vec, ulong len, nmod_t mod)
{
    for (ulong k = 0; k < len; k++)
        res[k] = nmod_inv(vec[k], mod);
}

void _nmod_vec_invert_generic(nn_ptr res, nn_srcptr vec, ulong len, nmod_t mod)
{
    if (len > 1)
    {
        ulong k;
        nn_ptr tmp;
        TMP_INIT;

        /* fill tmp with tmp[k] = vec[0] * ... * vec[k] */
        TMP_START;
        tmp = TMP_ALLOC(len * sizeof(ulong));
        tmp[0] = vec[0];
        if (NMOD_IS_HALFLIMB(mod))
            for (k = 1; k < len; k++)
                tmp[k] = _nmod_mul_halflimb(vec[k], tmp[k-1], mod);
        else if (NMOD_CAN_USE_MUL_BOUNDED(mod))
            for (k = 1; k < len; k++)
                tmp[k] = _nmod_mul_bounded(vec[k], tmp[k-1], mod);
        else
            for (k = 1; k < len; k++)
                tmp[k] = nmod_mul(vec[k], tmp[k-1], mod);

        /* current inverse is (vec[0] * ... * vec[len-1])^{-1} */
        k = len - 1;
        ulong inv = nmod_inv(tmp[k], mod);

        /* at the end of iteration k, 
         * res[k] = (vec[0] * ... * vec[k-1]) * (vec[0] * ... * vec[k])^{-1}
         *        = vec[k]^{-1}
         * inv = (vec[0] * ... * vec[k-1])^{-1}
         **/
        if (NMOD_IS_HALFLIMB(mod))
        {
            for (; k > 0; k--)
            {
                /* read vec[k] before writing res[k], to allow aliasing */
                ulong v = vec[k];
                res[k] = _nmod_mul_halflimb(inv, tmp[k-1], mod);
                inv = _nmod_mul_halflimb(inv, v, mod);
            }
        }
        else if (NMOD_CAN_USE_MUL_BOUNDED(mod))
        {
            for (; k > 0; k--)
            {
                /* read vec[k] before writing res[k], to allow aliasing */
                ulong v = vec[k];
                res[k] = _nmod_mul_bounded(inv, tmp[k-1], mod);
                inv = _nmod_mul_bounded(inv, v, mod);
            }
        }
        else
        {
            for (; k > 0; k--)
            {
                /* read vec[k] before writing res[k], to allow aliasing */
                ulong v = vec[k];
                res[k] = nmod_mul(inv, tmp[k-1], mod);
                inv = nmod_mul(inv, v, mod);
            }
        }
        res[0] = inv;
        TMP_END;
    }
    else if (len == 1)
    {
        res[0] = nmod_inv(vec[0], mod);
    }
}

void _nmod_vec_invert_shoup(nn_ptr res, nn_srcptr vec, ulong len, nmod_t mod)
{
    if (len > 1)
    {
        ulong k;

        /* fill tmp with 
         *    tmp[3*k+0] = precomp quo for mul by vec[k]
         *    tmp[3*k+1] = vec[0] * ... * vec[k]
         *    tmp[3*k+2] = precomp quo for mul by tmp[3*k+1]
         * temporary rem = precomp rem for mul by vec[k]
         */
        ulong rem;
        nn_ptr tmp;
        TMP_INIT;

        TMP_START;
        tmp = TMP_ALLOC(3 * len * sizeof(ulong));

        tmp[0] = _nmod_mulmod_precomp_shoup(vec[0], mod);
        tmp[1] = vec[0];
        tmp[2] = tmp[0];
        for (k = 1; k < len; k++)
        {
            _nmod_mulmod_precomp_shoup_quo_rem(tmp+3*k, &rem, vec[k], mod);
            n_mulmod_and_precomp_shoup(tmp+3*k+1, tmp+3*k+2, vec[k], tmp[3*k-2], tmp[3*k], rem, tmp[3*k-1], mod.n);
        }

        /* current inverse is (vec[0] * ... * vec[len-1])^{-1} */
        ulong inv = nmod_inv(tmp[3*len-2], mod);

        /* at the end of iteration k, 
         * res[k] = (vec[0] * ... * vec[k-1]) * (vec[0] * ... * vec[k])^{-1}
         *        = vec[k]^{-1}
         * inv = (vec[0] * ... * vec[k-1])^{-1}
         **/
        for (k = len-1; k > 0; k--)
        {
            /* read vec[k] before writing res[k], to allow aliasing */
            ulong v = vec[k];
            res[k] = n_mulmod_shoup(tmp[3*k-2], inv, tmp[3*k-1], mod.n);
            inv = n_mulmod_shoup(v, inv, tmp[3*k], mod.n);
        }
        res[0] = inv;
        TMP_END;
    }
    else if (len == 1)
    {
        res[0] = nmod_inv(vec[0], mod);
    }
}

/*
    Four interleaved chains of prefix products, len >= 8 (doc:
    nmod_vec/invert#chains): tmp[k] = vec[k] tmp[k - 4] for k >= 4, so that
    consecutive products of each pass do not wait on each other, as they do
    in the single chain of _generic and _shoup. The last products T_0, ..., T_3
    of the chains share one inversion. Against the faster of _generic and
    _shoup: 0.95-1.40x at 8 entries (below 1 only at 63 bits), 1.16-3.94x
    from 64 entries (Ice Lake, Cascade Lake, Zen 4, Meteor Lake, Apple M4,
    Dec 2026). Mode as in _nmod_vec_invert_generic: 0 for n <= 2^32, 1 for
    NMOD_CAN_USE_MUL_BOUNDED, 2 otherwise.
*/
FLINT_FORCE_INLINE ulong
_invert_mul(ulong a, ulong b, nmod_t mod, int mode)
{
    if (mode == 0)
        return _nmod_mul_halflimb(a, b, mod);
    else if (mode == 1)
        return _nmod_mul_bounded(a, b, mod);
    else
        return nmod_mul(a, b, mod);
}

FLINT_FORCE_INLINE void
_invert_chains(nn_ptr res, nn_srcptr vec, slong len, nmod_t mod, int mode)
{
    nn_ptr tmp;
    ulong T[4], w[4], a, b, u, u01, u23;
    slong j, k;
    TMP_INIT;

    TMP_START;
    tmp = TMP_ALLOC(len * sizeof(ulong));
    for (k = 0; k < 4; k++)
        tmp[k] = vec[k];
    for (k = 4; k < len; k++)
        tmp[k] = _invert_mul(vec[k], tmp[k - 4], mod, mode);

    /* T_j: the last product of chain j (indices k = j mod 4); w_j its inverse,
       from u = (T_0 T_1 T_2 T_3)^{-1} */
    for (j = 0; j < 4; j++)
        T[j] = tmp[len - 1 - ((len - 1 - j) & 3)];
    a = _invert_mul(T[0], T[1], mod, mode);
    b = _invert_mul(T[2], T[3], mod, mode);
    u = nmod_inv(_invert_mul(a, b, mod, mode), mod);
    u01 = _invert_mul(u, b, mod, mode);
    u23 = _invert_mul(u, a, mod, mode);
    w[0] = _invert_mul(u01, T[1], mod, mode);
    w[1] = _invert_mul(u01, T[0], mod, mode);
    w[2] = _invert_mul(u23, T[3], mod, mode);
    w[3] = _invert_mul(u23, T[2], mod, mode);

    /* w_j = tmp[k]^{-1} for the current index k of chain j; each step gives
       res[k] = w_j tmp[k - 4] = vec[k]^{-1}, then w_j = tmp[k - 4]^{-1}.
       vec[k] is read before res[k] is written, so that res may be vec.
       First the indices above the last k = 3 mod 4, one by one */
    for (k = len - 1; (k & 3) != 3; k--)
    {
        ulong v = vec[k];
        res[k] = _invert_mul(w[k & 3], tmp[k - 4], mod, mode);
        w[k & 3] = _invert_mul(w[k & 3], v, mod, mode);
    }
    /* then the four chains together */
    for ( ; k >= 7; k -= 4)
    {
        ulong v3 = vec[k], v2 = vec[k - 1], v1 = vec[k - 2], v0 = vec[k - 3];
        res[k] = _invert_mul(w[3], tmp[k - 4], mod, mode);
        res[k - 1] = _invert_mul(w[2], tmp[k - 5], mod, mode);
        res[k - 2] = _invert_mul(w[1], tmp[k - 6], mod, mode);
        res[k - 3] = _invert_mul(w[0], tmp[k - 7], mod, mode);
        w[3] = _invert_mul(w[3], v3, mod, mode);
        w[2] = _invert_mul(w[2], v2, mod, mode);
        w[1] = _invert_mul(w[1], v1, mod, mode);
        w[0] = _invert_mul(w[0], v0, mod, mode);
    }
    for (j = 0; j < 4; j++)
        res[j] = w[j];
    TMP_END;
}

/*
    Below 8 entries: _shoup from 4 entries for n > 2^32, faster than _generic
    there (1.0-1.2x at 4-6 entries, 40 to 63 bits); _generic otherwise, faster
    up to 32 bits (1.03-1.30x at 2-6 entries) and level or faster at 2-3
    entries above (Dec 2026).
*/
#define NMOD_VEC_INVERT_CHAINS_MIN_LEN 8

void _nmod_vec_invert(nn_ptr res, nn_srcptr vec, ulong len, nmod_t mod)
{
    if (len >= NMOD_VEC_INVERT_CHAINS_MIN_LEN)
    {
        if (NMOD_IS_HALFLIMB(mod))
            _invert_chains(res, vec, len, mod, 0);
        else if (NMOD_CAN_USE_MUL_BOUNDED(mod))
            _invert_chains(res, vec, len, mod, 1);
        else
            _invert_chains(res, vec, len, mod, 2);
    }
    else if (len >= 4 && !NMOD_IS_HALFLIMB(mod) && NMOD_CAN_USE_SHOUP(mod))
        _nmod_vec_invert_shoup(res, vec, len, mod);
    else
        _nmod_vec_invert_generic(res, vec, len, mod);
}
