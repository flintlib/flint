/*
    Copyright (C) 2022 Daniel Schultz
    Copyright (C) 2023 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz.h"
#include "nmod.h"
#include "nmod_vec.h"
#include "nmod_poly.h"
#include "fft_small.h"

TEST_FUNCTION_START(_nmod_poly_divrem_mpn_ctx, state)
{
    flint_bitcnt_t nbits;
    mpn_ctx_t R;
    nmod_t mod;

    mpn_ctx_init(R, UWORD(0x0003f00000000001));

    {
        ulong * a, * b, * q1, * q2, * q3, * r1, * r2, * r3;
        ulong an, bn, qn, i, reps;
        nmod_poly_divrem_precomp_struct M[1];
        /* two primes transformed directly (n - 1 divisible by 2^23 and by
           2^25), the first prime of the context, and a prime with n - 1 not
           divisible by 4 */
        const ulong primes[4] = { UWORD(998244353), UWORD(1125898195566593),
                                  UWORD(1108307720798209), UWORD(1000000007) };

        for (reps = 0; reps < 1000 * flint_test_multiplier(); reps++)
        {
            /* (each new thread count recreates the pool's threads) */
            if (reps % 8 == 0)
                flint_set_num_threads(1 + n_randint(state, 10));

            /* 2 <= nbits <= FLINT_BITS */
            nbits = 2 + n_randint(state, FLINT_BITS - 1);
            nmod_init(&mod, n_randbits(state, nbits));

            bn = 2 + n_randint(state, 5000);
            qn = 1 + n_randint(state, 5000);

            /* lengths around the shortest direct transforms (100) and the
               powers of two, where the transform length changes */
            if (n_randint(state, 4) == 0)
            {
                nmod_init(&mod, primes[n_randint(state, 4)]);
                bn = (n_randint(state, 4) == 0) ? 100
                                : UWORD(1) << n_randint(state, 12);
                bn = n_max(2, bn + 3 - n_min(bn, n_randint(state, 6)));
                qn = (n_randint(state, 4) == 0) ? 100
                                : UWORD(1) << n_randint(state, 12);
                qn = n_max(1, qn + 3 - n_min(qn, n_randint(state, 6)));
            }

            an = bn + qn - 1;

            a = FLINT_ARRAY_ALLOC(an, ulong);
            b = FLINT_ARRAY_ALLOC(bn, ulong);
            q1 = FLINT_ARRAY_ALLOC(qn, ulong);
            q2 = FLINT_ARRAY_ALLOC(qn, ulong);
            q3 = FLINT_ARRAY_ALLOC(qn, ulong);
            r1 = FLINT_ARRAY_ALLOC(bn, ulong);
            r2 = FLINT_ARRAY_ALLOC(bn, ulong);
            r3 = FLINT_ARRAY_ALLOC(bn, ulong);

            for (i = 0; i < an; i++)
                a[i] = n_randint(state, mod.n);

            for (i = 0; i < bn; i++)
                b[i] = n_randint(state, mod.n);

            while (n_gcd(b[bn-1], mod.n) != 1)
                b[bn-1] = n_randint(state, mod.n);

            /* the largest coefficients in the product of the quotient and
               the divisor */
            if (n_randint(state, 4) == 0)
            {
                for (i = 0; i < bn; i++)
                    b[i] = mod.n - 1;
                for (i = 0; i < qn; i++)
                    q1[i] = mod.n - 1;
                if (bn >= qn)
                    _nmod_poly_mul(a, b, bn, q1, qn, mod);
                else
                    _nmod_poly_mul(a, q1, qn, b, bn, mod);
            }

            _nmod_poly_divrem(q1, r1, a, an, b, bn, mod);

            _nmod_poly_divrem_mpn_ctx(q2, r2, a, an, b, bn, mod, R);

            /* sometimes an inverse too short for the quotient: then
               the precomputed division must return 0 */
            ulong prec;
            int status;
            if (qn > 1 && n_randint(state, 4) == 0)
                prec = 1 + n_randint(state, qn - 1);
            else
                prec = qn + n_randint(state, 200);
            _nmod_poly_divrem_precomp_init(M, b, bn, prec, mod, R);
            status = _nmod_poly_divrem_precomp(q3, r3, a, an, M, mod, R);
            _nmod_poly_divrem_precomp_clear(M);

            if (status != (prec >= qn))
            {
                flint_printf("precomp status %d, qn=%wu, prec=%wu, bn=%wu\n",
                             status, qn, prec, bn);
                flint_abort();
            }

            if (status == 0)
            {
                _nmod_vec_set(q3, q1, qn);
                _nmod_vec_set(r3, r1, bn - 1);
            }

            for (i = qn; i > 0; i--)
            {
                if (q1[i-1] != q2[i-1] || q1[i-1] != q3[i-1])
                {
                    flint_printf("quotient error at index %wu\n", i-1);
                    flint_printf("qn=%wu, an=%wu, bn=%wu\n", qn, an, bn);
                    flint_printf("mod: %wu\n", mod.n);
                    flint_abort();
                }
            }

            for (i = bn-1; i > 0; i--)
            {
                if (r1[i-1] != r2[i-1] || r1[i-1] != r3[i-1])
                {
                    flint_printf("remainder error at index %wu\n", i-1);
                    flint_printf("r1[i]=%wu, r2[i]=%wu, bn=%wu\n", r1[i-1], r2[i-1]);
                    flint_printf("qn=%wu, an=%wu, bn=%wu\n", qn, an, bn);
                    flint_printf("mod: %wu\n", mod.n);
                    flint_abort();
                }
            }

            flint_free(a);
            flint_free(b);
            flint_free(q1);
            flint_free(q2);
            flint_free(q3);
            flint_free(r1);
            flint_free(r2);
            flint_free(r3);
        }
    }

    /* The largest coefficients in the product giving the quotient in the
       stored division: the inverse of rev(b) = x - 1 has all its coefficients
       n - 1, and so has a. One or two primes are just enough for the
       coefficients qn (n - 1)^2, or just not. */
    for (slong iter = 0; iter < 50 * flint_test_multiplier(); iter++)
    {
        nmod_poly_divrem_precomp_struct M[1];
        ulong * a, * b, * q1, * q2, * r1, * r2;
        ulong qn = 1 + n_randint(state, 1000);
        ulong bn = 2 + n_randint(state, 400);
        ulong an = bn + qn - 1;
        ulong n, i;
        fmpz_t t;

        fmpz_init_set_ui(t, R->ffts[0].mod.n);
        if (n_randint(state, 2))
            fmpz_mul_ui(t, t, R->ffts[1].mod.n);
        fmpz_fdiv_q_ui(t, t, qn);
        fmpz_sqrt(t, t);
        n = fmpz_get_ui(t);
        if (n_randint(state, 2))
            n += 2 + n_randint(state, 1 + (n >> 10));
        else
            n -= n_randint(state, 1 + (n >> 14));
        fmpz_clear(t);
        nmod_init(&mod, n);

        a = FLINT_ARRAY_ALLOC(an, ulong);
        b = FLINT_ARRAY_ALLOC(bn, ulong);
        q1 = FLINT_ARRAY_ALLOC(qn, ulong);
        q2 = FLINT_ARRAY_ALLOC(qn, ulong);
        r1 = FLINT_ARRAY_ALLOC(bn, ulong);
        r2 = FLINT_ARRAY_ALLOC(bn, ulong);

        for (i = 0; i < an; i++)
            a[i] = n - 1;
        _nmod_vec_zero(b, bn);
        b[bn - 1] = n - 1;
        b[bn - 2] = 1;

        _nmod_poly_divrem(q1, r1, a, an, b, bn, mod);
        _nmod_poly_divrem_precomp_init(M, b, bn, qn, mod, R);
        _nmod_poly_divrem_precomp(q2, r2, a, an, M, mod, R);
        _nmod_poly_divrem_precomp_clear(M);

        if (!_nmod_vec_equal(q1, q2, qn) || !_nmod_vec_equal(r1, r2, bn - 1))
            TEST_FUNCTION_FAIL("largest coefficients: n = %wu, qn = %wu, bn = %wu\n",
                               n, qn, bn);

        flint_free(a);
        flint_free(b);
        flint_free(q1);
        flint_free(q2);
        flint_free(r1);
        flint_free(r2);
    }

    mpn_ctx_clear(R);

    TEST_FUNCTION_END(state);
}
