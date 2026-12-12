/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "ulong_extras.h"
#include "fmpz.h"
#include "ecpp/impl.h"

/* Tampering with any field of a valid certificate must be detected. */
TEST_FUNCTION_START(ecpp_verify, state)
{
    slong iter;

    for (iter = 0; iter < 10 * flint_test_multiplier(); iter++)
    {
        fmpz_t n, m;
        ecpp_cert_t c;
        ecpp_step_struct * s;
        slong i, field;

        fmpz_init(n);
        fmpz_init(m);
        ecpp_cert_init(c);

        fmpz_randprime(n, state, 80 + n_randint(state, 120), 1);

        if (ecpp_prove(c, n) != 1 || !ecpp_verify(c, n))
            TEST_FUNCTION_FAIL("n = %{fmpz}\n", n);

        /* wrong number */
        fmpz_add_ui(m, n, 2);
        if (ecpp_verify(c, m))
            TEST_FUNCTION_FAIL("verified the wrong number\n");

        i = n_randint(state, c->length);
        s = c->steps + i;
        field = n_randint(state, 7);

        switch (field)
        {
            case 0: fmpz_add_ui(s->a, s->a, 1); break;
            case 1: fmpz_add_ui(s->b, s->b, 1); break;
            case 2: fmpz_add_ui(s->m, s->m, 2); break;
            case 3: fmpz_add_ui(s->q, s->q, 2); break;
            case 4: fmpz_add_ui(&s->P->x, &s->P->x, 1); break;
            case 5: fmpz_add_ui(&s->P->y, &s->P->y, 1); break;
            default:
                /* q too small for the bound: replace q by a small prime factor */
                fmpz_set_ui(s->q, 3);
                fmpz_set_ui(s->m, 3);
        }

        if (ecpp_verify(c, n))
            TEST_FUNCTION_FAIL("tampered certificate (step %wd, field %wd) accepted, n = %{fmpz}\n", i, field, n);

        /* composite with a fake certificate structure */
        if (ecpp_verify_step(s))
            TEST_FUNCTION_FAIL("tampered step verified\n");

        fmpz_clear(n);
        fmpz_clear(m);
        ecpp_cert_clear(c);
    }

    TEST_FUNCTION_END(state);
}
