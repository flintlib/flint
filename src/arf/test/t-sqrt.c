/*
    Copyright (C) 2012 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "mpfr.h"
#include "arf.h"

int
arf_sqrt_naive(arf_t z, const arf_t x, slong prec, arf_rnd_t rnd)
{
    if (arf_is_special(x))
    {
        return _arf_call_mpfr_func(z, NULL, (int (*)(void)) mpfr_sqrt, x, NULL, prec, rnd);
    }
    else
    {
        fmpz_t t;
        int res;
        fmpz_init(t);
        fmpz_tdiv_q_2exp(t, ARF_EXPREF(x), 1);
        fmpz_mul_2exp(t, t, 1);
        fmpz_neg(t, t);
        arf_mul_2exp_fmpz(z, x, t);
        res = _arf_call_mpfr_func(z, NULL, (int (*)(void)) mpfr_sqrt, z, NULL, prec, rnd);
        fmpz_neg(t, t);
        fmpz_tdiv_q_2exp(t, t, 1);
        arf_mul_2exp_fmpz(z, z, t);
        fmpz_clear(t);
        return res;
    }
}

TEST_FUNCTION_START(arf_sqrt, state)
{
    slong iter, iter2;

    for (iter = 0; iter < 10000 * 0.1 * flint_test_multiplier(); iter++)
    {
        arf_t x, z, v;
        slong prec, r1, r2;
        arf_rnd_t rnd;

        arf_init(x);
        arf_init(z);
        arf_init(v);

        for (iter2 = 0; iter2 < 100; iter2++)
        {
            arf_randtest_special(x, state, 2000, 100);
            prec = 2 + n_randint(state, 2000);

            if (n_randint(state, 20) == 0)
                arf_mul(x, x, x, prec, ARF_RND_DOWN);
            else if (n_randint(state, 20) == 0)
                arf_mul(x, x, x, prec, ARF_RND_UP);

            switch (n_randint(state, 5))
            {
                case 0:  rnd = ARF_RND_DOWN; break;
                case 1:  rnd = ARF_RND_UP; break;
                case 2:  rnd = ARF_RND_FLOOR; break;
                case 3:  rnd = ARF_RND_NEAR; break;
                default: rnd = ARF_RND_CEIL; break;
            }

            switch (n_randint(state, 2))
            {
            case 0:
                r1 = arf_sqrt(z, x, prec, rnd);
                r2 = arf_sqrt_naive(v, x, prec, rnd);
                if (!arf_equal(z, v) || r1 != r2)
                {
                    flint_printf("FAIL!\n");
                    flint_printf("prec = %wd, rnd = %d\n\n", prec, rnd);
                    flint_printf("x = "); arf_print(x); flint_printf("\n\n");
                    flint_printf("z = "); arf_print(z); flint_printf("\n\n");
                    flint_printf("v = "); arf_print(v); flint_printf("\n\n");
                    flint_printf("r1 = %wd, r2 = %wd\n", r1, r2);
                    flint_abort();
                }
                break;

            default:
                r2 = arf_sqrt_naive(v, x, prec, rnd);
                r1 = arf_sqrt(x, x, prec, rnd);
                if (!arf_equal(v, x) || r1 != r2)
                {
                    flint_printf("FAIL (aliasing)!\n");
                    flint_printf("prec = %wd, rnd = %d\n\n", prec, rnd);
                    flint_printf("x = "); arf_print(x); flint_printf("\n\n");
                    flint_printf("v = "); arf_print(v); flint_printf("\n\n");
                    flint_printf("r1 = %wd, r2 = %wd\n", r1, r2);
                    flint_abort();
                }
                break;
            }
        }

        arf_clear(x);
        arf_clear(z);
        arf_clear(v);
    }

    /* x = 2^e - 2^f: roots just below a power of two */
    {
        const slong precs[] = { 2, FLINT_BITS - 1, FLINT_BITS, FLINT_BITS + 1, 2 * FLINT_BITS };
        const arf_rnd_t rnds[] = { ARF_RND_DOWN, ARF_RND_UP, ARF_RND_NEAR };
        arf_t x, z, v;
        slong e, f, i, j, r1, r2;

        arf_init(x);
        arf_init(z);
        arf_init(v);

        for (e = 1; e <= 2 * FLINT_BITS + 4; e++)
        {
            for (f = 0; f < e; f++)
            {
                arf_one(x);
                arf_mul_2exp_si(x, x, e - f);
                arf_sub_ui(x, x, 1, ARF_PREC_EXACT, ARF_RND_DOWN);
                arf_mul_2exp_si(x, x, f);

                for (i = 0; i < 5; i++)
                {
                    for (j = 0; j < 3; j++)
                    {
                        r1 = arf_sqrt(z, x, precs[i], rnds[j]);
                        r2 = arf_sqrt_naive(v, x, precs[i], rnds[j]);
                        if (!arf_equal(z, v) || r1 != r2)
                        {
                            flint_printf("FAIL (2^%wd - 2^%wd)!\n", e, f);
                            flint_printf("prec = %wd, rnd = %d\n\n", precs[i], rnds[j]);
                            flint_printf("z = "); arf_print(z); flint_printf("\n\n");
                            flint_printf("v = "); arf_print(v); flint_printf("\n\n");
                            flint_printf("r1 = %wd, r2 = %wd\n", r1, r2);
                            flint_abort();
                        }
                    }
                }
            }
        }

        arf_clear(x);
        arf_clear(z);
        arf_clear(v);
    }

    TEST_FUNCTION_END(state);
}
