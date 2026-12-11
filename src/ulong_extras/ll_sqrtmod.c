/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "mpn_extras.h"
#include "ulong_extras.h"
#include "ll_mont2.h"

/* Jacobi symbol (z / n) for a single-limb z >= 1 and odd n, by reciprocity */
static int
_n_ll_jacobi_ui(ulong z, ulong n1, ulong n0)
{
    int j = 1;
    slong e;

    e = flint_ctz(z);
    z >>= e;
    if ((e & 1) && ((n0 & 7) == 3 || (n0 & 7) == 5))
        j = -j;

    if (z == 1)
        return j;

    if ((z & 3) == 3 && (n0 & 3) == 3)
        j = -j;

    return j * n_jacobi_unsigned(n_ll_mod_preinv(n1, n0, z, n_preinvert_limb(z)), z);
}

#define EQ(x, y) ((x)[0] == (y)[0] && (x)[1] == (y)[1])

int
n_ll_sqrtmod(nn_ptr r, ulong ahi, ulong alo, ulong nhi, ulong nlo)
{
    ll_mont_t M;
    ulong n1 = nhi, n0 = nlo, np;
    ulong nm1[2], Q[2], e[2], X[2], R[2], T[2], B[2], C[2], b[2];
    slong s, i, j, m;

    FLINT_ASSERT(nhi != 0);
    FLINT_ASSERT(nlo % 2 != 0);
    FLINT_ASSERT(ahi < nhi || (ahi == nhi && alo < nlo));

    if (ahi == 0 && alo <= 1)
    {
        r[0] = alo;
        r[1] = 0;
        return 1;
    }

    /* n - 1 = 2^s Q with Q odd */
    sub_ddmmss(nm1[1], nm1[0], n1, n0, 0, 1);
    if (nm1[0] == 0)
    {
        s = FLINT_BITS + flint_ctz(nm1[1]);
        Q[0] = nm1[1] >> (s - FLINT_BITS);
        Q[1] = 0;
    }
    else
    {
        s = flint_ctz(nm1[0]);
        Q[0] = (nm1[0] >> s) | (nm1[1] << (FLINT_BITS - s));
        Q[1] = nm1[1] >> s;
    }

    ll_mont_init(M, n1, n0);
    np = M->np;
    ll_to_mont(X, ahi, alo, M);

    if (s == 1)
    {
        /* R = a^((n + 1)/4) = a^((Q + 1)/2) */
        add_ssaaaa(e[1], e[0], Q[1], Q[0], 0, 1);
        e[0] = (e[0] >> 1) | (e[1] << (FLINT_BITS - 1));
        e[1] >>= 1;
        _n_ll_mont_powmod(R, X, e, 2, M);
    }
    else if (s == 2)
    {
        /* Atkin: v = (2a)^((n - 5)/8), i = 2 a v^2, R = a v (i - 1) */
        ulong A2[2], v[2], w[2];

        e[0] = (Q[0] >> 1) | (Q[1] << (FLINT_BITS - 1));
        e[1] = Q[1] >> 1;
        LL_ADDMOD(A2[1], A2[0], X[1], X[0], X[1], X[0], n1, n0);
        _n_ll_mont_powmod(v, A2, e, 2, M);
        LL_SQRMOD(w[1], w[0], v[1], v[0], n1, n0, np);
        LL_MULMOD(w[1], w[0], w[1], w[0], A2[1], A2[0], n1, n0, np);
        LL_SUBMOD(w[1], w[0], w[1], w[0], M->one[1], M->one[0], n1, n0);
        LL_MULMOD(R[1], R[0], X[1], X[0], v[1], v[0], n1, n0, np);
        LL_MULMOD(R[1], R[0], R[1], R[0], w[1], w[0], n1, n0, np);
    }
    else
    {
        /* Tonelli-Shanks with a small nonresidue z (for a prime n, the
           least nonresidue is tiny; a composite n is caught by the final
           check); O(s^2) products on top of two exponentiations. As in
           _flint_mpn_sqrtmod, the search gives up at 2^20, which for a
           prime n would need n to be a pseudosquare beyond L_(2^20). */
        ulong z;

        for (z = 2; z < (UWORD(1) << 20); z++)
            if (_n_ll_jacobi_ui(z, n1, n0) == -1)
                break;

        if (z == (UWORD(1) << 20))
            goto fail;

        /* C = z^Q, T = a^((Q - 1)/2), R = a^((Q + 1)/2), B = a^Q */
        ll_to_mont(C, 0, z, M);
        _n_ll_mont_powmod(C, C, Q, 2, M);
        e[0] = (Q[0] >> 1) | (Q[1] << (FLINT_BITS - 1));
        e[1] = Q[1] >> 1;
        _n_ll_mont_powmod(T, X, e, 2, M);
        LL_MULMOD(R[1], R[0], X[1], X[0], T[1], T[0], n1, n0, np);
        LL_MULMOD(B[1], B[0], R[1], R[0], T[1], T[0], n1, n0, np);
        m = s;

        while (!EQ(B, M->one))
        {
            /* least i with B^(2^i) = 1 */
            b[0] = B[0];
            b[1] = B[1];
            for (i = 1; i < m; i++)
            {
                LL_SQRMOD(b[1], b[0], b[1], b[0], n1, n0, np);
                if (EQ(b, M->one))
                    break;
            }

            if (i >= m)
                goto fail;

            b[0] = C[0];
            b[1] = C[1];
            for (j = 0; j < m - i - 1; j++)
                LL_SQRMOD(b[1], b[0], b[1], b[0], n1, n0, np);

            m = i;
            LL_SQRMOD(C[1], C[0], b[1], b[0], n1, n0, np);
            LL_MULMOD(B[1], B[0], B[1], B[0], C[1], C[0], n1, n0, np);
            LL_MULMOD(R[1], R[0], R[1], R[0], b[1], b[0], n1, n0, np);
        }
    }

    /* check the root: n is only assumed to be prime */
    LL_SQRMOD(T[1], T[0], R[1], R[0], n1, n0, np);
    if (EQ(T, X))
    {
        ll_from_mont(r, R, M);
        return 1;
    }

fail:
    r[0] = r[1] = 0;
    {
        ulong a[2] = { alo, ahi }, n[2] = { nlo, nhi };
        return flint_mpn_is_square_mod(a, n, 2) ? -1 : 0;
    }
}
