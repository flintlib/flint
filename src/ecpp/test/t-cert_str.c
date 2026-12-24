/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <string.h>
#include "test_helpers.h"
#include "ulong_extras.h"
#include "fmpz.h"
#include "ecpp/impl.h"

/* certificates in both formats as written by earlier versions of FLINT */
static const char * _old_flint =
    "ecpp certificate, 1 steps\n"
    "[0] n = 618970019642690137449562111\n"
    "    D = -11\n"
    "    a = 348510964892535930757768666\n"
    "    b = 570837187330285593857721740\n"
    "    m = 618970019642738432681316687\n"
    "    q = 188169619226938529\n"
    "    x = 539809610488435967593336439\n"
    "    y = 120251637602683700725324363\n";

static const char * _old_pari =
    "[[618970019642690137449562111, -48295231754575, 3289425903, "
    "348510964892535930757768666, [539809610488435967593336439, "
    "120251637602683700725324363]]]";

TEST_FUNCTION_START(ecpp_cert_str, state)
{
    slong iter;

    /* fixed strings */
    {
        ecpp_cert_t c;
        fmpz_t n;
        char * s;

        ecpp_cert_init(c);
        fmpz_init(n);
        fmpz_set_str(n, "618970019642690137449562111", 10);

        if (!ecpp_cert_set_str(c, _old_flint) || !ecpp_verify(c, n))
            TEST_FUNCTION_FAIL("FLINT format\n");
        s = ecpp_cert_get_str(c, ECPP_CERT_FORMAT_FLINT);
        if (strcmp(s, _old_flint) != 0)
            TEST_FUNCTION_FAIL("FLINT format output:\n%s\n", s);
        flint_free(s);
        s = ecpp_cert_get_str(c, ECPP_CERT_FORMAT_PARI);
        if (strcmp(s, _old_pari) != 0)
            TEST_FUNCTION_FAIL("PARI format output:\n%s\n", s);
        flint_free(s);

        if (!ecpp_cert_set_str(c, _old_pari) || !ecpp_verify(c, n) || c->steps[0].D != 0)
            TEST_FUNCTION_FAIL("PARI format\n");

        if (!ecpp_cert_set_str(c, "ecpp certificate, 0 steps\n") || c->length != 0 ||
            !ecpp_cert_set_str(c, " [ ] ") || c->length != 0)
            TEST_FUNCTION_FAIL("empty certificates\n");

        if (ecpp_cert_set_str(c, "") || ecpp_cert_set_str(c, "[") ||
            ecpp_cert_set_str(c, "ecpp certificate, 1 steps\n[0] n = 5") ||
            ecpp_cert_set_str(c, "[[5, 1, 2, 3, [4, 5]]") ||
            ecpp_cert_set_str(c, "[[5, 1, 2, 3, [4, 5]]] x"))
            TEST_FUNCTION_FAIL("malformed strings accepted\n");

        ecpp_cert_clear(c);
        fmpz_clear(n);
    }

    for (iter = 0; iter < 10 * flint_test_multiplier(); iter++)
    {
        fmpz_t n;
        ecpp_cert_t c1, c2;
        char * s, * t;
        int format = n_randint(state, 2) ? ECPP_CERT_FORMAT_FLINT : ECPP_CERT_FORMAT_PARI;

        fmpz_init(n);
        ecpp_cert_init(c1);
        ecpp_cert_init(c2);

        fmpz_randprime(n, state, 70 + n_randint(state, 150), 1);

        if (ecpp_prove(c1, n) != 1)
            TEST_FUNCTION_FAIL("prove failed for n = %{fmpz}\n", n);

        s = ecpp_cert_get_str(c1, format);
        if (!ecpp_cert_set_str(c2, s))
            TEST_FUNCTION_FAIL("set_str failed:\n%s\n", s);

        if (!ecpp_verify(c2, n))
            TEST_FUNCTION_FAIL("verify after round trip failed:\n%s\n", s);

        t = ecpp_cert_get_str(c2, format);
        if (strcmp(s, t) != 0)
            TEST_FUNCTION_FAIL("round trip mismatch:\n%s\n%s\n", s, t);

        /* corrupted strings are rejected */
        t[strlen(t) / 2] = '?';
        if (ecpp_cert_set_str(c2, t) && ecpp_verify(c2, n))
            TEST_FUNCTION_FAIL("corrupted certificate accepted:\n%s\n", t);

        flint_free(s);
        flint_free(t);
        fmpz_clear(n);
        ecpp_cert_clear(c1);
        ecpp_cert_clear(c2);
    }

    TEST_FUNCTION_END(state);
}
