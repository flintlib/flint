/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_vec.h"
#include "ecpp/impl.h"

/*
    Smooth parts by remainder trees [Bernstein, "How to find smooth parts
    of integers"]: with P the product of the primes <= B, compute
    r_i = P mod m_i for all i at once (P modulo the product of the m_i,
    then down a product tree), and then the B-smooth part of m_i is
    gcd(m_i, r_i^(2^e) mod m_i) as soon as 2^e is at least the largest
    exponent of a prime in m_i, which is at most log2(m_i).

    Trial division of one candidate costs O(pi(B)) word operations; here
    the cost of a batch is dominated by one division of P (about B / log 2
    bits) by the product of the batch, so that large bounds B become cheap
    once the batch is large.
*/

void
ecpp_smooth_init(ecpp_smooth_t S, ulong B)
{
    S->B = B;
    fmpz_init(S->P);
    fmpz_primorial(S->P, B);
}

void
ecpp_smooth_clear(ecpp_smooth_t S)
{
    fmpz_clear(S->P);
}

void
ecpp_smooth_parts(fmpz * s, const fmpz * m, slong k, const ecpp_smooth_t S)
{
    fmpz * tree[FLINT_BITS];
    slong len[FLINT_BITS];
    slong nlev, i, j;
    fmpz_t y;

    if (k <= 0)
        return;

    /* product tree */
    tree[0] = _fmpz_vec_init(k);
    _fmpz_vec_set(tree[0], m, k);
    len[0] = k;
    nlev = 1;
    while (len[nlev - 1] > 1)
    {
        slong l = len[nlev - 1], nl = (l + 1) / 2;
        fmpz * a = tree[nlev - 1];
        fmpz * b = _fmpz_vec_init(nl);

        for (i = 0; i < l / 2; i++)
            fmpz_mul(b + i, a + 2 * i, a + 2 * i + 1);
        if (l % 2)
            fmpz_set(b + nl - 1, a + l - 1);

        tree[nlev] = b;
        len[nlev] = nl;
        nlev++;
    }

    /* remainder tree, overwriting each level once its parent is reduced */
    fmpz_init(y);
    fmpz_mod(y, S->P, tree[nlev - 1]);
    fmpz_swap(y, tree[nlev - 1]);
    for (j = nlev - 2; j >= 0; j--)
    {
        for (i = 0; i < len[j]; i++)
        {
            if (j == 0)
                fmpz_mod(s + i, tree[1] + i / 2, m + i);
            else
            {
                fmpz_mod(y, tree[j + 1] + i / 2, tree[j] + i);
                fmpz_swap(y, tree[j] + i);
            }
        }
    }
    if (nlev == 1)
        fmpz_set(s, tree[0]);

    /* s_i = gcd(m_i, (P mod m_i)^(2^e)) */
    for (i = 0; i < k; i++)
    {
        slong e, b = fmpz_bits(m + i);

        for (e = 0; (WORD(1) << e) < b; e++)
        {
            fmpz_mul(y, s + i, s + i);
            fmpz_mod(s + i, y, m + i);
        }
        fmpz_gcd(s + i, s + i, m + i);
    }
    fmpz_clear(y);

    for (j = 0; j < nlev; j++)
        _fmpz_vec_clear(tree[j], len[j]);
}
