/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
   Internal: strong probable prime tests of one modulus n of two to four
   limbs to many small bases at once, used by n_ll_is_prime_miller,
   n_ll_is_prime and fmpz_is_prime_miller.
   All bases share the exponent t = (n - 1) / 2^s, so the kernels run the
   same left-to-right sliding-window schedule on every base.

   Kernels (each returns 1 iff n is a strong probable prime to every base):
     AVX-512 IFMA, 52-bit limbs, 8 bases per vector:
       _n_ll_miller_ifma    n < 2^258: NL = 2, 3, 4, 5 limbs of 52 bits by
                            size, groups of bases spread over threads
       _n_ll_miller_ifma2s  n < 2^102, for at most 16 bases (less interleave)
     portable, two 64-bit limbs, two bases interleaved:
       _n_ll_miller_scalar  any n < 2^128
*/

#ifndef LL_MILLER_H
#define LL_MILLER_H

#include "ulong_extras.h"

#if FLINT_BITS == 64 && defined(__AVX512F__) && defined(__AVX512IFMA__)
# define N_LL_MILLER_HAVE_IFMA 1
#else
# define N_LL_MILLER_HAVE_IFMA 0
#endif

/* An AVX2 kernel (four 32-bit limbs, 4 bases per vector) was 20-35% slower
   than the portable kernel at every size from 94 to 125 bits, so there is
   none. */

#define N_LL_MILLER_WINDOW 4
#define N_LL_MILLER_TAB (1 << (N_LL_MILLER_WINDOW - 1))
#define N_LL_MILLER_MAXSTEPS 300
#define N_LL_MILLER_MAXLIMBS 4

/* spread the bases over threads from this size, where the three-limb IFMA
   kernel takes over (below it, two threads were no faster on Sapphire
   Rapids) */
#define N_LL_MILLER_THREAD_BITS 103

typedef struct
{
    ulong n[N_LL_MILLER_MAXLIMBS];   /* odd modulus, n[nlimbs - 1] != 0 */
    ulong t[N_LL_MILLER_MAXLIMBS];   /* n - 1 = 2^s t, t odd */
    slong nlimbs;                    /* 2 to 4 */
    slong s;
    const ulong * bases;         /* bases, all < n */
    slong nb;
    int d0, nsteps;              /* schedule: x = b^d0; then for each step */
    unsigned char sq[N_LL_MILLER_MAXSTEPS];   /* square sq[k] times, then */
    unsigned char dig[N_LL_MILLER_MAXSTEPS];  /* multiply by b^dig[k] if != 0 */
}
n_ll_miller_struct;

void _n_ll_miller_init(n_ll_miller_struct * P, ulong nhi, ulong nlo,
                       const ulong * bases, slong nb);
void _n_ll_miller_init_mpn(n_ll_miller_struct * P, nn_srcptr n, slong nlimbs,
                       const ulong * bases, slong nb);

/* Miller's bases for n: the primes up to (ln n)^2; returns their number */
slong _n_ll_miller_bases(const ulong ** bases, nn_srcptr n, slong nlimbs);

/* r = 2^e mod n, n with nlimbs limbs (2^e < B^9) */
void _n_ll_miller_pow2_mod(nn_ptr r, slong e, nn_srcptr n, slong nlimbs);

int _n_ll_miller_scalar(const n_ll_miller_struct * P);

/* run one kernel (0 = 1.5-limb, 1 = portable, 3 = IFMA, 4 = IFMA with 3
   limbs); -1 if not compiled in or not applicable. For testing. */
int _n_ll_is_prime_miller_kernel(ulong nhi, ulong nlo, int kernel);
#if N_LL_MILLER_HAVE_IFMA
/* nl = 0: the fewest 52-bit limbs for n; otherwise nl limbs (for testing) */
int _n_ll_miller_ifma(const n_ll_miller_struct * P, int nl, slong threads);
int _n_ll_miller_ifma2s(const n_ll_miller_struct * P);
#endif

#endif
