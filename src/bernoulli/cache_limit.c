/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpq.h"
#include "bernoulli.h"

/* about 3.7 GB (0.8 GB on 32-bit systems) of cached numbers */
#if FLINT_BITS == 64
slong bernoulli_cache_max_num = 100000;
#else
slong bernoulli_cache_max_num = 50000;
#endif

void
bernoulli_cached_rev_init(bernoulli_cached_rev_t B, ulong nmax)
{
    slong i, limit;

    /* at least 128 entries, so that the odd indices above the cache are > 1 */
    limit = FLINT_MAX(bernoulli_cache_max_num, 128);

    B->nmax = nmax;
    B->have_rev = 0;

    if (nmax < (ulong) limit)
    {
        bernoulli_cache_compute(nmax + 1);
    }
    else
    {
        bernoulli_cache_compute(limit);

        if (nmax >= (ulong) bernoulli_cache_num)
        {
            bernoulli_rev_init(B->rev, nmax);
            B->have_rev = 1;
        }
    }

    B->cache_num = bernoulli_cache_num;

    for (i = 0; i < BERNOULLI_CACHED_REV_WINDOW; i++)
        fmpq_init(B->buf + i);
    fmpq_init(&B->zero);
}

/* not inline: the thread-local cache cannot be read from outside the
   library on all platforms */
const fmpq *
bernoulli_cached_rev_get(bernoulli_cached_rev_t B, ulong n)
{
    fmpq * b;

    if (n < (ulong) B->cache_num)
        return bernoulli_cache + n;

    if (n > B->nmax)
        flint_throw(FLINT_ERROR, "bernoulli_cached_rev_get: index %wu > nmax = %wu\n", n, B->nmax);

    /* the cache holds at least 128 entries, so odd n is > 1 */
    if (n & 1)
        return &B->zero;

    /* generate down to n */
    while (B->rev->n >= n)
    {
        b = B->buf + (B->rev->n / 2) % BERNOULLI_CACHED_REV_WINDOW;
        bernoulli_rev_next(fmpq_numref(b), fmpq_denref(b), B->rev);
    }

    if (n > B->rev->n + 2 * BERNOULLI_CACHED_REV_WINDOW)
        flint_throw(FLINT_ERROR, "bernoulli_cached_rev_get: index %wu is outside the window\n", n);

    return B->buf + (n / 2) % BERNOULLI_CACHED_REV_WINDOW;
}

void
bernoulli_cached_rev_clear(bernoulli_cached_rev_t B)
{
    slong i;

    if (B->have_rev)
        bernoulli_rev_clear(B->rev);

    for (i = 0; i < BERNOULLI_CACHED_REV_WINDOW; i++)
        fmpq_clear(B->buf + i);
    fmpq_clear(&B->zero);
}
