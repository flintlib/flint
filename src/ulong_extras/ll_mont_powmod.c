/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "ll_mont2.h"

/* r = x^e in Montgomery form; binary for short exponents, otherwise
   fixed 4-bit windows (FLINT_BITS is a multiple of 4, so a window never
   straddles two limbs) */
void
_n_ll_mont_powmod(nn_ptr r, nn_srcptr x, nn_srcptr e, slong elen, const ll_mont_t M)
{
    ulong n1 = M->n1, n0 = M->n0, np = M->np;
    ulong r1, r0;
    slong i, bits;

    while (elen > 0 && e[elen - 1] == 0)
        elen--;

    if (elen == 0)
    {
        r[0] = M->one[0];
        r[1] = M->one[1];
        return;
    }

    bits = (elen - 1) * FLINT_BITS + FLINT_BIT_COUNT(e[elen - 1]);

    if (bits <= 16)
    {
        ulong x1 = x[1], x0 = x[0];

        r1 = x1;
        r0 = x0;
        for (i = bits - 2; i >= 0; i--)
        {
            LL_SQRMOD(r1, r0, r1, r0, n1, n0, np);
            if ((e[0] >> i) & 1)
                LL_MULMOD(r1, r0, r1, r0, x1, x0, n1, n0, np);
        }
    }
    else
    {
        ulong tab[16][2];
        ulong w;

        tab[1][0] = x[0];
        tab[1][1] = x[1];
        LL_SQRMOD(tab[2][1], tab[2][0], x[1], x[0], n1, n0, np);
        for (i = 3; i < 16; i++)
            LL_MULMOD(tab[i][1], tab[i][0], tab[i - 1][1], tab[i - 1][0],
                x[1], x[0], n1, n0, np);

        i = ((bits - 1) / 4) * 4;
        w = (e[i / FLINT_BITS] >> (i % FLINT_BITS)) & 15;
        r0 = tab[w][0];
        r1 = tab[w][1];

        for (i -= 4; i >= 0; i -= 4)
        {
            LL_SQRMOD(r1, r0, r1, r0, n1, n0, np);
            LL_SQRMOD(r1, r0, r1, r0, n1, n0, np);
            LL_SQRMOD(r1, r0, r1, r0, n1, n0, np);
            LL_SQRMOD(r1, r0, r1, r0, n1, n0, np);
            w = (e[i / FLINT_BITS] >> (i % FLINT_BITS)) & 15;
            if (w != 0)
                LL_MULMOD(r1, r0, r1, r0, tab[w][1], tab[w][0], n1, n0, np);
        }
    }

    r[0] = r0;
    r[1] = r1;
}
