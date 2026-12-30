/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "acb.h"
#include "acb_hypgeom.h"

/* aliasing of the inputs with entries of the outputs */
TEST_FUNCTION_START(acb_hypgeom_coulomb_jet, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_ptr R[4], A[4];
        acb_struct x[3];
        slong prec, len, i, j, k, which;

        prec = 2 + n_randint(state, 100);
        len = 1 + n_randint(state, 6);

        for (i = 0; i < 4; i++)
        {
            R[i] = _acb_vec_init(len);
            A[i] = _acb_vec_init(len);
        }

        for (i = 0; i < 3; i++)
        {
            acb_init(x + i);
            acb_randtest(x + i, state, 1 + n_randint(state, 100), 3);
        }

        acb_hypgeom_coulomb_jet(R[0], R[1], R[2], R[3], x, x + 1, x + 2, len, prec);

        /* input j aliasing entry k of output which */
        j = n_randint(state, 3);
        which = n_randint(state, 4);
        k = n_randint(state, len);

        for (i = 0; i < 4; i++)
            _acb_vec_zero(A[i], len);

        acb_set(A[which] + k, x + j);

        acb_hypgeom_coulomb_jet(A[0], A[1], A[2], A[3],
            (j == 0) ? A[which] + k : x,
            (j == 1) ? A[which] + k : x + 1,
            (j == 2) ? A[which] + k : x + 2, len, prec);

        for (i = 0; i < 4; i++)
        {
            if (!_acb_vec_equal(R[i], A[i], len))
            {
                flint_printf("FAIL: aliasing\n\n");
                flint_printf("prec = %wd, len = %wd, input %wd = output %wd entry %wd\n\n",
                    prec, len, j, which, k);
                flint_printf("l = "); acb_printd(x, 30); flint_printf("\n\n");
                flint_printf("eta = "); acb_printd(x + 1, 30); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(x + 2, 30); flint_printf("\n\n");
                flint_abort();
            }
        }

        for (i = 0; i < 4; i++)
        {
            _acb_vec_clear(R[i], len);
            _acb_vec_clear(A[i], len);
        }

        for (i = 0; i < 3; i++)
            acb_clear(x + i);
    }

    TEST_FUNCTION_END(state);
}
