/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <gmp.h>
#include "thread_support.h"
#include "ulong_extras.h"
#include "fmpz.h"
#include "ulong_extras/ll_miller.h"

/*
    Miller's test with the prime bases up to (ln n)^2: a proof of primality
    given GRH (see n_ll_is_prime_miller). With AVX-512 IFMA, n < 2^256 is
    tested with 2 to 5 limbs of 52 bits, 8 bases per vector, and the bases
    are spread over the available threads. Otherwise two-limb n use
    n_ll_is_prime_miller and larger n one strong probable prime test per
    base, which is slow; the bases are then spread over the threads one by
    one.
*/
typedef struct
{
    const fmpz * n;
    const ulong * bases;
    unsigned char * ok;
}
miller_work_t;

static void
miller_worker(slong i, void * arg)
{
    miller_work_t * w = (miller_work_t *) arg;
    fmpz b = w->bases[i];
    w->ok[i] = fmpz_is_strong_probabprime(w->n, &b);
}

int
fmpz_is_prime_miller(const fmpz_t n)
{
    mpz_ptr z;
    slong size;
    nn_srcptr d;

    if (!COEFF_IS_MPZ(*n))
        return (*n <= 1) ? 0 : n_is_prime(*n);

    z = COEFF_TO_PTR(*n);
    size = z->_mp_size;
    d = z->_mp_d;

    if (size < 0)
        return 0;
    if (size == 1)
        return n_is_prime(d[0]);
    if (d[0] % 2 == 0)
        return 0;
    if (size == 2)
        return n_ll_is_prime_miller(d[1], d[0]);

#if N_LL_MILLER_HAVE_IFMA
    if (size <= N_LL_MILLER_MAXLIMBS)
    {
        n_ll_miller_struct P;
        const ulong * bases;
        slong nb;

        nb = _n_ll_miller_bases(&bases, d, size);
        _n_ll_miller_init_mpn(&P, d, size, bases, nb);
        return _n_ll_miller_ifma(&P, 0, flint_get_num_threads());
    }
#endif

    {
        const ulong * bases;
        slong i, nb, threads;

        nb = _n_ll_miller_bases(&bases, d, size);
        threads = flint_get_num_threads();

        if (threads <= 1)
        {
            for (i = 0; i < nb; i++)
            {
                fmpz b = bases[i];
                if (!fmpz_is_strong_probabprime(n, &b))
                    return 0;
            }
            return 1;
        }
        else
        {
            /* every base is tested (callers have normally done a base-2
               test, so early exits matter little); each writes its own
               status */
            miller_work_t w;
            int result = 1;

            w.n = n;
            w.bases = bases;
            w.ok = flint_malloc(nb);
            flint_parallel_do(miller_worker, &w, nb, threads, FLINT_PARALLEL_STRIDED);
            for (i = 0; i < nb; i++)
                result &= w.ok[i];
            flint_free(w.ok);
            return result;
        }
    }
}
