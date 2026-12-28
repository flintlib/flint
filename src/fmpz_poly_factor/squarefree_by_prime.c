/*
    Copyright (C) 2026 Fredrik Johansson
    Copyright (C) 2026 Xuda Ye
    Copyright (C) 2026 Zhihan Zhang

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "ulong_extras.h"
#include "nmod_poly.h"
#include "nmod_poly_factor.h"
#include "fmpz.h"
#include "fmpz_poly.h"
#include "fmpz_poly_factor.h"

/*
    Return 1 if some prime p not dividing the leading coefficient gives a
    squarefree image of f, which proves that f is squarefree over Z up to
    content (a repeated factor g^2 | f would survive reduction mod p since
    deg(g mod p) = deg(g)). Return 0 if no such prime is found among the
    first few candidates; f may or may not be squarefree then.
    The primes tried grow geometrically after a failure, since products of
    many small factors collide mod small primes.
*/
int
_fmpz_poly_factor_squarefree_by_prime(const fmpz_poly_t f)
{
    slong n = f->length - 1, tries;
    ulong p = 1;

    if (n < 2)
        return 1;

    for (tries = 0; tries < 6; tries++)
    {
        nmod_poly_t t;
        int sqf;

        p = n_nextprime(p, 0);

        if (fmpz_fdiv_ui(fmpz_poly_lead(f), p) != 0)
        {
            nmod_poly_init(t, p);
            fmpz_poly_get_nmod_poly(t, f);
            sqf = nmod_poly_is_squarefree(t);
            nmod_poly_clear(t);

            if (sqf)
                return 1;
        }

        if (p < (ulong) n)
            p = n;
        else if (p < (UWORD(1) << (FLINT_BITS / 2 + 8)))
            p = 2 * p;
    }

    return 0;
}
