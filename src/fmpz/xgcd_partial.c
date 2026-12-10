/*
    Copyright (C) 2012 William Hart
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <gmp.h>
#include "fmpz.h"

/* floor(x / 2^b) for 0 <= x < 2^(b + FLINT_BITS), without allocating */
static ulong
_fmpz_top_word(const fmpz_t x, flint_bitcnt_t b)
{
    if (!COEFF_IS_MPZ(*x))
    {
        return (b >= FLINT_BITS) ? 0 : ((ulong) *x) >> b;
    }
    else
    {
        mpz_srcptr z = COEFF_TO_PTR(*x);
        slong n = z->_mp_size;
        slong k = b / FLINT_BITS;
        unsigned int s = b % FLINT_BITS;
        ulong t;

        if (k >= n)
            return 0;
        t = z->_mp_d[k] >> s;
        if (s != 0 && k + 1 < n)
            t |= z->_mp_d[k + 1] << (FLINT_BITS - s);
        return t;
    }
}

/*
    Lehmer's algorithm with Jebelean's condition: the quotients of the
    leading words rr2, rr1 (the remainders shifted right by `bits`) are
    those of the full remainders as long as the condition holds, and the
    2x2 matrix (bb2 aa2; bb1 aa1) collects them, so that the current full
    remainders are bb2 r2 + aa2 r1 and bb1 r2 + aa1 r1.

    To stop exactly at the first remainder <= L, a step is only taken in
    single precision if the current remainder is certainly > L. With
    r_i = rr_i 2^bits + l_i, 0 <= l_i < 2^bits, the current remainder is
    rr1 2^bits + bb1 l2 + aa1 l1 > (rr1 - |aa1| - |bb1|) 2^bits, which is
    > L when rr1 - |aa1| - |bb1| > floor(L / 2^bits). Near the bound the
    remaining steps are done one at a time with full division.
*/
void
fmpz_xgcd_partial(fmpz_t co2, fmpz_t co1, fmpz_t r2, fmpz_t r1, const fmpz_t L)
{
    fmpz_t q, r;
    slong aa2, aa1, bb2, bb1, rr1, rr2, qq, bb, t1, t2, t3, i;
    slong bits, bits1, bits2;
    ulong err;

    fmpz_init(q);
    fmpz_init(r);

    fmpz_zero(co2);
    fmpz_set_si(co1, -1);

    while (!fmpz_is_zero(r1) && fmpz_cmp(r1, L) > 0)
    {
        bits2 = fmpz_bits(r2);
        bits1 = fmpz_bits(r1);
        bits = FLINT_MAX(bits2, bits1) - FLINT_BITS + 1;
        if (bits < 0)
            bits = 0;

        rr2 = _fmpz_top_word(r2, bits);
        rr1 = _fmpz_top_word(r1, bits);
        /* L < r1, so this fits; a negative L never stops the loop */
        bb = (fmpz_sgn(L) < 0) ? -1 : (slong) _fmpz_top_word(L, bits);

        aa2 = 0; aa1 = 1;
        bb2 = 1; bb1 = 0;

        for (i = 0; rr1 != 0; i++)
        {
            /* is the current remainder certainly > L? (exact if bits = 0) */
            err = (bits == 0) ? 0 : (ulong) FLINT_ABS(aa1) + (ulong) FLINT_ABS(bb1);
            if ((ulong) rr1 <= err || (slong) ((ulong) rr1 - err) <= bb)
                break;

            qq = rr2 / rr1;

            t1 = rr2 - qq*rr1;
            t2 = aa2 - qq*aa1;
            t3 = bb2 - qq*bb1;

            if (i & 1)
            {
                if (t1 < -t3 || rr1 - t1 < t2 - aa1) break;
            }
            else
            {
                if (t1 < -t2 || rr1 - t1 < t3 - bb1) break;
            }

            rr2 = rr1; rr1 = t1;
            aa2 = aa1; aa1 = t2;
            bb2 = bb1; bb1 = t3;
        }

        if (i == 0)
        {
            fmpz_fdiv_qr(q, r2, r2, r1);
            fmpz_swap(r2, r1);

            fmpz_submul(co2, co1, q);
            fmpz_swap(co2, co1);
        }
        else
        {
            fmpz_mul_si(r, r2, bb2);
            fmpz_addmul_si(r, r1, aa2);
            fmpz_mul_si(r1, r1, aa1);
            fmpz_addmul_si(r1, r2, bb1);
            fmpz_swap(r2, r);

            fmpz_mul_si(r, co2, bb2);
            fmpz_addmul_si(r, co1, aa2);
            fmpz_mul_si(co1, co1, aa1);
            fmpz_addmul_si(co1, co2, bb1);
            fmpz_swap(co2, r);

            if (fmpz_sgn(r1) < 0) { fmpz_neg(co1, co1); fmpz_neg(r1, r1); }
            if (fmpz_sgn(r2) < 0) { fmpz_neg(co2, co2); fmpz_neg(r2, r2); }
        }
    }

    if (fmpz_sgn(r2) < 0)
    {
        fmpz_neg(co2, co2); fmpz_neg(co1, co1);
        fmpz_neg(r2, r2);
    }

    fmpz_clear(q);
    fmpz_clear(r);
}
