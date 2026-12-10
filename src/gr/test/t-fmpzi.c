/*
    Copyright (C) 2023 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpzi.h"
#include "gr.h"

TEST_FUNCTION_START(gr_fmpzi, state)
{
    gr_ctx_t ZZi;
    int flags = GR_TEST_ALWAYS_ABLE;

    gr_ctx_init_fmpzi(ZZi);
    ZZi->size_limit = 1000;
    gr_test_ring(ZZi, 100000, flags);

    /* generated using Claude Opus 5.5 */
    {
        slong iter;
        fmpzi_t x, y;
        int c, status;

        fmpzi_init(x);
        fmpzi_init(y);

        for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
        {
            fmpzi_randtest(x, state, 100);
            fmpzi_randtest(y, state, 100);
            if (n_randint(state, 2))
                fmpz_zero(fmpzi_imagref(x));
            if (n_randint(state, 2))
                fmpz_zero(fmpzi_imagref(y));
            if (n_randint(state, 4) == 0)
                fmpz_set(fmpzi_realref(y), fmpzi_realref(x));

            status = gr_cmp(&c, x, y, ZZi);

            if (fmpz_is_zero(fmpzi_imagref(x)) && fmpz_is_zero(fmpzi_imagref(y)))
            {
                int c2 = fmpz_cmp(fmpzi_realref(x), fmpzi_realref(y));
                c2 = (c2 > 0) - (c2 < 0);
                if (status != GR_SUCCESS || c != c2)
                {
                    flint_printf("FAIL: cmp (real)\n");
                    fmpzi_print(x); flint_printf("\n");
                    fmpzi_print(y); flint_printf("\n");
                    flint_abort();
                }
            }
            else if (status != GR_DOMAIN)
            {
                flint_printf("FAIL: cmp (non-real)\n");
                fmpzi_print(x); flint_printf("\n");
                fmpzi_print(y); flint_printf("\n");
                flint_abort();
            }
        }

        fmpzi_clear(x);
        fmpzi_clear(y);
    }

    gr_ctx_clear(ZZi);

    TEST_FUNCTION_END(state);
}
