/*
    Copyright (C) 2013 William Hart
                  2020 Julian Rüth

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz_vec.h"
#include "nf_elem.h"

/* multiply numerator and denominator of a by k > 0 */
static void
_nf_elem_scale_num_den(nf_elem_t a, const fmpz_t k, const nf_t nf)
{
    if (nf->flag & NF_LINEAR)
    {
        fmpz_mul(LNF_ELEM_NUMREF(a), LNF_ELEM_NUMREF(a), k);
        fmpz_mul(LNF_ELEM_DENREF(a), LNF_ELEM_DENREF(a), k);
    }
    else if (nf->flag & NF_QUADRATIC)
    {
        _fmpz_vec_scalar_mul_fmpz(QNF_ELEM_NUMREF(a), QNF_ELEM_NUMREF(a), 2, k);
        fmpz_mul(QNF_ELEM_DENREF(a), QNF_ELEM_DENREF(a), k);
    }
    else
    {
        _fmpz_vec_scalar_mul_fmpz(NF_ELEM_NUMREF(a), NF_ELEM_NUMREF(a), NF_ELEM(a)->length, k);
        fmpz_mul(NF_ELEM_DENREF(a), NF_ELEM_DENREF(a), k);
    }
}

TEST_FUNCTION_START(nf_elem_set_equal, state)
{
    int i, result;

    /* set a = b, check a == b */
    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        nf_t nf;
        nf_elem_t a, b;

        nf_init_randtest(nf, state, 40, 200);

        nf_elem_init(a, nf);
        nf_elem_init(b, nf);

        nf_elem_randtest(b, state, 200, nf);

        nf_elem_set(a, b, nf);

        result = (nf_elem_equal(a, b, nf));
        if (!result)
        {
           printf("FAIL:\n");
           printf("a = "); nf_elem_print_pretty(a, nf, "x"); printf("\n");
           printf("b = "); nf_elem_print_pretty(b, nf, "x"); printf("\n");
           flint_abort();
        }

        nf_elem_clear(a, nf);
        nf_elem_clear(b, nf);

        nf_clear(nf);
    }

    /* test aliasing a and b */
    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        nf_t nf;
        nf_elem_t a;

        nf_init_randtest(nf, state, 40, 200);

        nf_elem_init(a, nf);

        nf_elem_randtest(a, state, 200, nf);

        nf_elem_set(a, a, nf);

        result = (nf_elem_equal(a, a, nf));
        if (!result)
        {
           printf("FAIL:\n");
           printf("a = "); nf_elem_print_pretty(a, nf, "x"); printf("\n");
           flint_abort();
        }

        nf_elem_clear(a, nf);

        nf_clear(nf);
    }

    /* _nf_elem_equal with non-canonical representations */
    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        nf_t nf;
        nf_elem_t a, b, c;
        fmpz_t k;
        int r1, r2, r3, r4;

        nf_init_randtest(nf, state, 40, 200);

        nf_elem_init(a, nf);
        nf_elem_init(b, nf);
        nf_elem_init(c, nf);
        fmpz_init(k);

        nf_elem_randtest(a, state, 200, nf);
        if (n_randint(state, 2))
            nf_elem_set(b, a, nf);
        else
            nf_elem_randtest(b, state, 200, nf);

        nf_elem_set(c, b, nf);
        fmpz_randtest_not_zero(k, state, 100);
        fmpz_abs(k, k);
        _nf_elem_scale_num_den(c, k, nf);

        r1 = nf_elem_equal(a, b, nf);
        r2 = _nf_elem_equal(a, c, nf);
        r3 = _nf_elem_equal(c, a, nf);
        r4 = _nf_elem_equal(b, c, nf);

        if (r1 != r2 || r1 != r3 || !r4)
        {
           printf("FAIL (_nf_elem_equal):\n");
           printf("a = "); nf_elem_print_pretty(a, nf, "x"); printf("\n");
           printf("b = "); nf_elem_print_pretty(b, nf, "x"); printf("\n");
           printf("k = "); fmpz_print(k); printf("\n");
           printf("%d %d %d %d\n", r1, r2, r3, r4);
           flint_abort();
        }

        nf_elem_clear(a, nf);
        nf_elem_clear(b, nf);
        nf_elem_clear(c, nf);
        fmpz_clear(k);

        nf_clear(nf);
    }

    TEST_FUNCTION_END(state);
}
