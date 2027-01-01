/*
    Copyright (C) 2026 Spilios Dimakopoulos

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "gr.h"
#include "gr_series.h"

static int
apply(gr_series_t res, int which, const gr_series_t u, const gr_series_t v, const gr_series_t c, gr_ctx_t ctx)
{
    switch (which)
    {
        case 0: return gr_series_gamma_upper(res, v, u, 0, ctx);
        case 1: return gr_series_gamma_lower(res, v, u, 0, ctx);
        case 2: return gr_series_beta_lower(res, v, c, u, 0, ctx);
        case 3: return gr_series_beta_lower(res, c, v, u, 0, ctx);
        case 4: return gr_series_polylog(res, u, v, ctx);
        case 5: return gr_series_hurwitz_zeta(res, u, v, ctx);
        case 6: return gr_series_jacobi_theta_3(res, u, v, ctx);
        default: return gr_series_weierstrass_p(res, u, v, ctx);
    }
}

/* These functions are only implemented for a constant parameter v, possibly
   with an error term. */
TEST_FUNCTION_START(gr_series_constant_params, state)
{
    gr_ctx_t CC, CCx;
    gr_series_t u, v, c, res;
    int which, i, j, status;

    const char * us[] = { "2 + i", "2 + i + x" };
    const char * vs[] = { "3 + 2*i", "3 + 2*i + x", "3 + 2*i + O(x^2)", "3 + 2*i + x + O(x^2)", "O(x^0)" };
    /* expected error term, or -1 where the function should be unable */
    slong error[2][5] = { { GR_SERIES_ERR_EXACT, -1, 2, -1, 0 }, { 5, -1, 2, -1, 0 } };

    gr_ctx_init_complex_acb(CC, 64);
    gr_series_ctx_init(CCx, CC, 5);
    GR_MUST_SUCCEED(gr_ctx_set_gen_name(CCx, "x"));

    gr_series_init(u, CCx);
    gr_series_init(v, CCx);
    gr_series_init(c, CCx);
    gr_series_init(res, CCx);

    GR_MUST_SUCCEED(gr_set_str(c, "2", CCx));

    for (which = 0; which < 8; which++)
    {
        for (i = 0; i < 2; i++)
        {
            for (j = 0; j < 5; j++)
            {
                GR_MUST_SUCCEED(gr_set_str(u, us[i], CCx));
                GR_MUST_SUCCEED(gr_set_str(v, vs[j], CCx));

                status = apply(res, which, u, v, c, CCx);

                if (status != (error[i][j] == -1 ? GR_UNABLE : GR_SUCCESS)
                    || (status == GR_SUCCESS && GR_SERIES_ERROR(res) != error[i][j]))
                    TEST_FUNCTION_FAIL("function %d, u = %s, v = %s: status %d, error term O(x^%wd)\n",
                        which, us[i], vs[j], status, GR_SERIES_ERROR(res));
            }
        }
    }

    gr_series_clear(u, CCx);
    gr_series_clear(v, CCx);
    gr_series_clear(c, CCx);
    gr_series_clear(res, CCx);

    gr_ctx_clear(CCx);
    gr_ctx_clear(CC);

    TEST_FUNCTION_END(state);
}
