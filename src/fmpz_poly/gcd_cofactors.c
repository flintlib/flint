/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_vec.h"
#include "fmpz_poly.h"

/* G = gcd, then the cofactors by exact division */
static slong
_gcd_cofactors_divide(fmpz * G, fmpz * Abar, fmpz * Bbar,
                      const fmpz * A, slong lenA, const fmpz * B, slong lenB)
{
    slong lenG = lenB;

    _fmpz_poly_gcd(G, A, lenA, B, lenB);
    while (lenG > 1 && fmpz_is_zero(G + lenG - 1))
        lenG--;

    _fmpz_poly_divexact(Abar, A, lenA, G, lenG);
    _fmpz_poly_divexact(Bbar, B, lenB, G, lenG);
    _fmpz_vec_zero(Abar + lenA - lenG + 1, lenG - 1);
    _fmpz_vec_zero(Bbar + lenB - lenG + 1, lenG - 1);

    return lenG;
}

slong
_fmpz_poly_gcd_cofactors(fmpz * G, fmpz * Abar, fmpz * Bbar,
                         const fmpz * A, slong lenA, const fmpz * B, slong lenB)
{
    slong val1 = 0, val2 = 0;

    FLINT_ASSERT(lenA >= lenB && lenB >= 1);

    /* remove powers of x, as in _fmpz_poly_gcd */
    while (val1 < lenA - 1 && fmpz_is_zero(A + val1))
        val1++;
    while (val2 < lenB - 1 && fmpz_is_zero(B + val2))
        val2++;

    if (val1 != 0 || val2 != 0)
    {
        slong d = FLINT_MIN(val1, val2), lenG;
        slong lenA2 = lenA - val1, lenB2 = lenB - val2;

        _fmpz_vec_zero(G, lenB);
        _fmpz_vec_zero(Abar, lenA);
        _fmpz_vec_zero(Bbar, lenB);

        /* G = x^d G2, Abar = x^(val1 - d) Abar2, Bbar = x^(val2 - d) Bbar2 */
        if (lenA2 >= lenB2)
            lenG = _fmpz_poly_gcd_cofactors(G + d, Abar + val1 - d,
                        Bbar + val2 - d, A + val1, lenA2, B + val2, lenB2);
        else
            lenG = _fmpz_poly_gcd_cofactors(G + d, Bbar + val2 - d,
                        Abar + val1 - d, B + val2, lenB2, A + val1, lenA2);

        return lenG + d;
    }

    if (lenA >= 6)
    {
        slong b1, b2, lenG;

        b1 = _fmpz_vec_max_bits(A, lenA);
        b2 = _fmpz_vec_max_bits(B, lenB);
        b1 = FLINT_ABS(b1);
        b2 = FLINT_ABS(b2);

        /* the same choice of algorithm as in _fmpz_poly_gcd (for lenB <= 2
           the heuristic gcd divides; so do we) */
        if (b1 + b2 <= 40)
        {
            if (lenB <= 2)
                return _gcd_cofactors_divide(G, Abar, Bbar, A, lenA, B, lenB);

            if (_fmpz_poly_gcd_heuristic_cofactors(G, Abar, Bbar, A, lenA, B, lenB))
            {
                lenG = lenB;
                while (lenG > 1 && fmpz_is_zero(G + lenG - 1))
                    lenG--;
                return lenG;
            }
        }

        return _fmpz_poly_gcd_modular_cofactors(G, Abar, Bbar, A, lenA, B, lenB);
    }

    return _gcd_cofactors_divide(G, Abar, Bbar, A, lenA, B, lenB);
}

void
fmpz_poly_gcd_cofactors(fmpz_poly_t G, fmpz_poly_t Abar, fmpz_poly_t Bbar,
                        const fmpz_poly_t A, const fmpz_poly_t B)
{
    slong lenA = A->length, lenB = B->length, lenG;
    fmpz_poly_t G2, A2, B2;

    if (lenA < lenB)
    {
        fmpz_poly_gcd_cofactors(G, Bbar, Abar, B, A);
        return;
    }

    /* lenA >= lenB */
    if (lenA == 0)
    {
        fmpz_poly_zero(G);
        fmpz_poly_zero(Abar);
        fmpz_poly_zero(Bbar);
        return;
    }

    if (lenB == 0)
    {
        /* G = +-A, Abar = +-1 */
        int neg = (fmpz_sgn(A->coeffs + lenA - 1) < 0);

        if (neg)
            fmpz_poly_neg(G, A);
        else
            fmpz_poly_set(G, A);
        fmpz_poly_set_si(Abar, neg ? -1 : 1);
        fmpz_poly_zero(Bbar);
        return;
    }

    /* the outputs may alias the inputs */
    fmpz_poly_init2(G2, lenB);
    fmpz_poly_init2(A2, lenA);
    fmpz_poly_init2(B2, lenB);

    lenG = _fmpz_poly_gcd_cofactors(G2->coeffs, A2->coeffs, B2->coeffs,
                                    A->coeffs, lenA, B->coeffs, lenB);

    _fmpz_poly_set_length(G2, lenG);
    _fmpz_poly_set_length(A2, lenA - lenG + 1);
    _fmpz_poly_set_length(B2, lenB - lenG + 1);

    fmpz_poly_swap(G, G2);
    fmpz_poly_swap(Abar, A2);
    fmpz_poly_swap(Bbar, B2);

    fmpz_poly_clear(G2);
    fmpz_poly_clear(A2);
    fmpz_poly_clear(B2);
}
