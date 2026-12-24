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
#include "ecpp/impl.h"

/*
    Modified Cornacchia algorithm: given an odd N, D < 0 with D = 0, 1 mod 4
    and s with s^2 = D mod N, find t, v > 0 with 4 N = t^2 + |D| v^2 if
    such a solution exists (with t = s mod N up to sign). Returns 1 on
    success. The Euclidean algorithm on (2N, x0) stops at the first
    remainder below 2 sqrt(N), which is exactly what fmpz_xgcd_partial
    (Lehmer's algorithm) computes.
*/
int
ecpp_solve_norm_equation(fmpz_t t, fmpz_t v, const fmpz_t N, slong D, const fmpz_t s)
{
    fmpz_t a, b, l, c, co1, co2;
    int ok = 0;

    fmpz_init(a);
    fmpz_init(b);
    fmpz_init(l);
    fmpz_init(c);
    fmpz_init(co1);
    fmpz_init(co2);

    fmpz_mod(b, s, N);
    /* x0 = D mod 2 */
    if ((int) fmpz_is_odd(b) != (int) (D & 1))
        fmpz_sub(b, N, b);

    fmpz_mul_2exp(a, N, 1);
    fmpz_mul_2exp(l, N, 2);
    fmpz_sqrt(l, l);            /* floor(2 sqrt(N)) */

    /* Euclid on (2N, b) until the first remainder <= l */
    if (fmpz_cmp(b, l) > 0)
        fmpz_xgcd_partial(co2, co1, a, b, l);

    /* c = (4N - b^2) / |D| must be a square */
    fmpz_mul_2exp(c, N, 2);
    fmpz_submul(c, b, b);
    if (fmpz_sgn(c) > 0 && fmpz_fdiv_ui(c, -D) == 0)
    {
        fmpz_divexact_ui(c, c, -D);
        if (fmpz_is_square(c))
        {
            fmpz_sqrt(v, c);
            fmpz_set(t, b);
            ok = 1;
        }
    }

    fmpz_clear(a);
    fmpz_clear(b);
    fmpz_clear(l);
    fmpz_clear(c);
    fmpz_clear(co1);
    fmpz_clear(co2);
    return ok;
}
