/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Timings of ecpp_prove and ecpp_verify on random primes.

    usage: p-prove [maxbits [count [threads [verbose]]]]
*/

#include <stdlib.h>
#include "profiler.h"
#include "fmpz.h"
#include "ecpp.h"

int main(int argc, char * argv[])
{
    slong maxbits = (argc > 1) ? atol(argv[1]) : 1024;
    slong count = (argc > 2) ? atol(argv[2]) : 3;
    slong threads = (argc > 3) ? atol(argv[3]) : 1;
    int verbose = (argc > 4) ? atoi(argv[4]) : 0;
    slong bits, i;
    flint_rand_t state;
    fmpz_t n;

    flint_set_num_threads(threads);
    ecpp_set_verbose(verbose);
    flint_rand_init(state);
    fmpz_init(n);

    flint_printf("%8s %12s %12s %8s\n", "bits", "prove (s)", "verify (s)", "steps");

    for (bits = 128; bits <= maxbits; bits *= 2)
    {
        double tp = 0.0, tv = 0.0, steps = 0.0;
        timeit_t t;

        for (i = 0; i < count; i++)
        {
            ecpp_cert_t cert;
            ecpp_cert_init(cert);

            fmpz_randbits_unsigned(n, state, bits);
            fmpz_setbit(n, bits - 1);
            fmpz_nextprime(n, n, 0);

            timeit_start(t);
            if (ecpp_prove(cert, n) != 1)
                flint_printf("FAIL: ecpp_prove did not prove %{fmpz}\n", n);
            timeit_stop(t);
            tp += t->wall * 0.001;

            timeit_start(t);
            if (!ecpp_verify(cert, n))
                flint_printf("FAIL: ecpp_verify\n");
            timeit_stop(t);
            tv += t->wall * 0.001;

            steps += cert->length;
            ecpp_cert_clear(cert);
        }

        flint_printf("%8wd %12.4f %12.4f %8.1f\n", bits, tp / count, tv / count, steps / count);
    }

    fmpz_clear(n);
    flint_rand_clear(state);
    flint_cleanup_master();
    return 0;
}
