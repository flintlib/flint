/*
    Copyright 2010 William Hart

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "profiler.h"
#include "ulong_extras.h"
#include "nmod.h"
#include "nmod_vec.h"

/* The calls pair vec1 with NUM_SHIFTS windows of vec2, 8 entries apart so
   that each window keeps the 64-byte alignment of the buffers. With one
   repeated pair of vectors the branch predictor learns the data (with clang
   at 63-64 bits on Intel, this read 2 to 3 times faster), and the SIMD
   kernels depend on the placement of their operands. */
#define NUM_SHIFTS 16
#define WIN(i) (vec2 + 8 * ((i) % NUM_SHIFTS))

typedef struct
{
   flint_bitcnt_t bits;
   int fullword;
} info_t;

static nn_ptr vec_init_aligned(slong len)
{
   return flint_aligned_alloc(64, ((len + 7) & ~(slong) 7) * sizeof(ulong));
}

void sample(void * arg, ulong count)
{
   ulong n;
   nmod_t mod;
   info_t * info = (info_t *) arg;
   flint_bitcnt_t bits = info->bits;
   int fullword = info->fullword;
   slong j;
   slong i;
   nn_ptr vec1, vec2, res;
   FLINT_TEST_INIT(state);

   n = n_randbits(state, bits);
   if (n == UWORD(0)) n++;

   nmod_init(&mod, n);

   vec1 = vec_init_aligned(1000);
   vec2 = vec_init_aligned(1000 + 8 * (NUM_SHIFTS - 1));
   res = vec_init_aligned(1000);

   for (j = 0; j < 1000; j++)
      vec1[j] = n_randint(state, n);

   for (j = 0; j < 1000 + 8 * (NUM_SHIFTS - 1); j++)
      vec2[j] = n_randint(state, n);

   switch (fullword)
   {
   case 0:
      prof_start();
      for (i = 0; i < count; i++)
         for (j = 0; j < 1000; j++)
           res[j] = nmod_mul(vec1[j], WIN(i)[j], mod);
      prof_stop();
      break;

   case 1:
      prof_start();
      for (i = 0; i < count; i++)
         for (j = 0; j < 1000; j++)
           res[j] = _nmod_mul_fullword(vec1[j], WIN(i)[j], mod);
      prof_stop();
      break;

   case 2:
      prof_start();
      for (i = 0; i < count; i++)
         _nmod_vec_mul(res, vec1, WIN(i), 1000, mod);
      prof_stop();
      break;

   case 3:
      prof_start();
      for (i = 0; i < count; i++)
         _nmod_vec_mul_lazy(res, vec1, WIN(i), 1000, mod);
      prof_stop();
      break;
   }

   flint_aligned_free(vec1);
   flint_aligned_free(vec2);
   flint_aligned_free(res);
   FLINT_TEST_CLEAR(state);
}

int main(void)
{
   double min1, min2, min3, min4, max;
   info_t info;
   flint_bitcnt_t i;

   for (i = 2; i <= FLINT_BITS; i++)
   {
      info.bits = i;

      info.fullword = 0;
      prof_repeat(&min1, &max, sample, (void *) &info);
      info.fullword = 2;
      prof_repeat(&min3, &max, sample, (void *) &info);

      if (i <= 62)
      {
        info.fullword = 3;
        prof_repeat(&min4, &max, sample, (void *) &info);
        flint_printf("bits %wd, mul = %.1lf c/l, _nmod_vec_mul = %.2lf c/l, _lazy = %.2lf c/l\n",
           i, (min1/(double)FLINT_CLOCK_SCALE_FACTOR)/1000,
              (min3/(double)FLINT_CLOCK_SCALE_FACTOR)/1000,
              (min4/(double)FLINT_CLOCK_SCALE_FACTOR)/1000);
      }
      else if (i != FLINT_BITS)
      {
        flint_printf("bits %wd, mul = %.1lf c/l, _nmod_vec_mul = %.2lf c/l\n",
           i, (min1/(double)FLINT_CLOCK_SCALE_FACTOR)/1000,
              (min3/(double)FLINT_CLOCK_SCALE_FACTOR)/1000);
      }
      else
      {
        info.fullword = 1;
        prof_repeat(&min2, &max, sample, (void *) &info);

        flint_printf("bits %wd, mul = %.1lf c/l, mul_fullword = %.1lf c/l, _nmod_vec_mul = %.2lf c/l\n",
           i, (min1/(double)FLINT_CLOCK_SCALE_FACTOR)/1000,
              (min2/(double)FLINT_CLOCK_SCALE_FACTOR)/1000,
              (min3/(double)FLINT_CLOCK_SCALE_FACTOR)/1000);
      }
   }

   return 0;
}
