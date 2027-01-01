/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <stdio.h>
#include <string.h>
#include "test_helpers.h"
#include "nmod_poly.h"
#include "fq_nmod.h"

TEST_FUNCTION_START(fq_nmod_ctx_fprint, state)
{
    /* assume tmpfile() is broken on windows */
#if !defined(_MSC_VER) && !defined(__MINGW32__)
    slong i;

    for (i = 0; i < 3; i++)
    {
        FILE * tmp = tmpfile();
        fq_nmod_ctx_t ctx;
        nmod_poly_t f;
        char buf[64] = { 0 };
        size_t len;

        if (tmp == NULL)
            break;

        /* 3x, x + 1 and x^2 + 2 over GF(5) */
        nmod_poly_init(f, 5);
        if (i == 0)
            nmod_poly_set_coeff_ui(f, 1, 3);
        else if (i == 1)
        {
            nmod_poly_set_coeff_ui(f, 1, 1);
            nmod_poly_set_coeff_ui(f, 0, 1);
        }
        else
        {
            nmod_poly_set_coeff_ui(f, 2, 1);
            nmod_poly_set_coeff_ui(f, 0, 2);
        }

        fq_nmod_ctx_init_modulus(ctx, f, "a");
        fq_nmod_ctx_fprint(tmp, ctx);
        rewind(tmp);
        len = fread(buf, 1, sizeof(buf) - 1, tmp);
        buf[len] = 0;

        if (strcmp(buf, (i == 0) ? "p = 5\nd = 1\nf(X) = 0 + X\n" :
                         (i == 1) ? "p = 5\nd = 1\nf(X) = 1 + X\n" :
                                    "p = 5\nd = 2\nf(X) = 2 + X^2\n") != 0)
            TEST_FUNCTION_FAIL("printed \"%s\"\n", buf);

        fclose(tmp);
        fq_nmod_ctx_clear(ctx);
        nmod_poly_clear(f);
    }
#endif

    TEST_FUNCTION_END(state);
}
