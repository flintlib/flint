/*
    Copyright (C) 2014 William Hart
    Copyright (C) 2020 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "mpn_extras.h"
#include "ulong_extras.h"
#include "nmod_vec.h"
#include "fmpz.h"
#include "thread_support.h"
#include "aprcl.h"
#include "ecpp.h"

/*
    ECPP versus APRCL for the final proof: with one or two threads, ECPP is
    the faster at every size beyond the reach of the certified Miller-Rabin
    test of n_ll_is_prime_sw (which covers all n < 2^81 and the 82-bit n below
    3.3 * 10^24, so that ECPP is used for every 82-bit n it does not
    certify): by 1.6x at 96 bits and 2x at 400 bits with one thread, and
    still by 1.05-1.35x with two (means over random primes). With 32-bit
    limbs, n_ll_is_prime_sw decides every two-limb n (n < 2^64), and ECPP is
    faster than APRCL for all larger n (2-3x at 65 to 81 bits). APRCL parallelises better (its Jacobi sums are independent),
    while in ECPP only the probable prime tests of the down-run and the
    up-run run in parallel, so the crossover moves up with more threads
    (the values for three or more threads were measured with an earlier
    version of ECPP and are probably conservative).
*/
static slong
_fmpz_is_prime_ecpp_bits(void)
{
    slong t = flint_get_num_available_threads();
    if (t <= 2) return (FLINT_BITS == 64) ? 82 : 65;
    if (t == 3) return 1000;
    if (t == 4) return 2000;
    if (t <= 8) return 8000;
    return 12000;   /* heuristic, neither APRCL nor ECPP is currently tuned for larger bit sizes */
}

static int
_fmpz_is_prime_proof(const fmpz_t n)
{
    if ((slong) fmpz_bits(n) >= _fmpz_is_prime_ecpp_bits())
    {
        int r = ecpp_is_prime(n);
        if (r >= 0)
            return r;
    }
    return aprcl_is_prime(n);
}

static int _fmpz_is_prime(const fmpz_t n, int proved)
{
   double logd;
   ulong p, ppi, limit;
   ulong * pp1, * pm1;
   slong i, l, num, num_pp1, num_pm1;
   const ulong * primes;
   const double * pinv;

   fmpz_t F1, Fsqr, Fcub, R;
   int res = -1, ecpp_mode;

    if (!COEFF_IS_MPZ(*n))
    {
       slong v = *n;
       if (v <= 1)
           return 0;

       /* Note: n_is_prime and n_is_probabprime are currently identical,
          so we ignore the proved flag. */
       return n_is_prime(v);
   }
   else
   {
      mpz_ptr z;
      nn_ptr d;
      slong size, bits, trial_primes;

      z = COEFF_TO_PTR(*n);
      size = z->_mp_size;
      d = z->_mp_d;

      if (size < 0)
          return 0;
      if (size == 1)
          return n_is_prime(d[0]);   /* As above */

      if (d[0] % 2 == 0)
          return 0;

      if (size == 2)
      {
#if FLINT_BITS == 64 && defined(__AVX512F__) && defined(__AVX512IFMA__)
         /* With AVX-512 IFMA, n_ll_is_prime decides every two-limb n
            (above the Sorenson-Webster bound by Miller's test with the
            prime bases up to (ln n)^2, a proof given GRH, the bases spread
            over the threads from 103 bits), and does so faster than ECPP:
            on one thread, 20-55 us at 82-102 bits and 115-170 us at
            110-128 bits on random primes, against 95-400 us. */
         if (proved)
            return n_ll_is_prime(d[1], d[0]);
#endif
         /* n_ll_is_prime_sw does trial division, a base-2 sprp test, and
            certifies every n below the Sorenson-Webster bound 3.3 * 10^24
            (all of them with 32-bit limbs); these certifications are
            faster than a Lucas test, so use it even when !proved. Without
            IFMA, Miller's test is slower than ECPP above that bound. */
         res = n_ll_is_prime_sw(d[1], d[0]);
         if (res != -1)
            return res;
      }
      else
      {
          bits = size * FLINT_BITS + FLINT_BIT_COUNT(d[size-1]);
          trial_primes = bits;

          if (flint_mpn_factor_trial(d, size, 1, trial_primes))
               return 0;

           /* todo: use fmpz_is_perfect_power? */
           if (fmpz_is_square(n))
              return 0;

           /* Do a single base-2 test to rule out most composites */
           fmpz base2 = 2;
           if (!fmpz_is_strong_probabprime(n, &base2))
             return 0;

#if FLINT_BITS == 64 && defined(__AVX512F__) && defined(__AVX512IFMA__)
           /* With AVX-512 IFMA, Miller's test (a proof given GRH) is faster
              than ECPP up to 256 bits on random primes: on one thread by
              2.4x at 129-154 bits, 1.5-1.7x at 155-206 bits and 1.05-1.2x
              at 207-256 bits. Its bases are spread over all threads, and
              ECPP gains little from a second thread at these sizes, so with
              two threads the margin is 2-3.9x. The n +/- 1 tests are
              skipped: Miller's test costs no more than trial factoring. */
           if (proved && size <= 4)
              return fmpz_is_prime_miller(n);
#endif
      }
   }

   /* At this point n has no small factor and is at least a base-2 sprp.
      Adding a Lucas test makes this a BPSW test. */
   if (!proved)
     return fmpz_is_probabprime_lucas(n);

   logd = fmpz_dlog(n);
   limit = (ulong) (logd*logd*logd/100.0) + 20;

   ecpp_mode = ((slong) fmpz_bits(n) >= _fmpz_is_prime_ecpp_bits());

   if (ecpp_mode)
   {
      /* The proof will be done by ECPP, which is cheaper on average than
         attempting the n +- 1 tests first (1.4 against 3.7 million
         instructions at 96 bits, 3.5 against 8.8 million at 128 bits,
         for random primes). Only numbers of special form, for which
         the primes below 100 already give F1 > sqrt(n) with F1 | n - 1
         (such as k 2^e + 1 with k < 2^e), are proved by the Pocklington
         test (see the feasibility check below). */
      limit = 100;
   }
   else if (logd < 180.0)
   {
      /* Below about 260 bits, a 10x larger trial factor base measurably
         increases the fraction of inputs proven by the n +- 1 tests alone
         (for instance from 43% to 69% of random 96-bit primes) while the
         scan remains far cheaper than the APRCL fallback it avoids, for
         10-15% faster average proving times at 96-128 bits. Above that
         size the n +- 1 route essentially never completes for random
         inputs and a larger factor base is pure overhead. */
      limit *= 10;
   }

   fmpz_init(F1);
   fmpz_init(R);
   fmpz_init(Fsqr);
   fmpz_init(Fcub);

   for (l = 0; l < (ecpp_mode ? 1 : 4) && res == -1; l++, limit *= 10)
   {
      num_pm1 = num_pp1 = 0;

      /* number of primes multiplied that will fit in a word */
      num = FLINT_BITS/FLINT_BIT_COUNT(limit);

      /* compute remainders of n mod p for primes p up to limit (approx.) */

      n_prime_pi_bounds(&ppi, &ppi, limit); /* precompute primes */
      primes = n_primes_arr_readonly(ppi + FLINT_BITS);
      pinv = n_prime_inverses_arr_readonly(ppi + FLINT_BITS);

      pm1 = _nmod_vec_init(2 + (ulong) logd); /* space for primes dividing n - 1 */
      pp1 = _nmod_vec_init(2 + (ulong) logd); /* space for primes dividing n + 1 */

      while (primes[0] < limit)
      {
         /* multiply batch of primes */

         p = primes[0];
         for (i = 1; i < num; i++)
            p *= primes[i];

         /* multi-modular reduction */

         p = fmpz_tdiv_ui(n, p);

         /* check for factors */
         for (i = 0; i < num; i++)
         {
            ulong r = n_mod2_precomp(p, primes[i], pinv[i]);

            if (r == 1) /* n - 1 = 0 mod p */
               pm1[num_pm1++] = primes[i];

            if (r == primes[i] - 1) /* n + 1 = 0 mod p */
               pp1[num_pp1++] = primes[i];
         }

         /* get next batch of primes */
         primes += num;
         pinv += num;
      }

      /* Feasibility check: with F1 | n - 1 and F2 | n + 1 the fully
         factored parts, every proof below requires lcm(F1, F2)^3 > n
         (Lenstra's divisors in residue classes being the weakest such
         condition), except when a cofactor of n - 1 or n + 1 is itself
         prime. Both the smooth parts arising from the trial factor bases
         and the probable primality of the cofactors can be determined for
         a fraction of the cost of the Pocklington and Morrison tests, so
         work them out first and skip straight to APRCL when the p - 1
         and p + 1 machinery cannot possibly complete a proof. */
      {
         fmpz_t Fc, Rc, t;
         fmpz base2 = 2;
         int feasible = 0, side;

         fmpz_init(Fc);
         fmpz_init(Rc);
         fmpz_init(t);

         fmpz_set_ui(Fc, 1);

         if (ecpp_mode)
         {
            /* only the Pocklington test with F1 > sqrt(n) (numbers such
               as k 2^e + 1): for anything weaker, the Morrison and
               Brillhart-Lehmer-Selfridge tests and the recursive proofs
               of cofactors cost more than ECPP (on average several times
               more at 40 bits with 32-bit limbs) */
            fmpz_sub_ui(Rc, n, 1);
            for (i = 0; i < num_pm1; i++)
            {
               fmpz_set_ui(t, pm1[i]);
               fmpz_pow_ui(t, t, fmpz_remove(Rc, Rc, t));
               fmpz_mul(Fc, Fc, t);
            }
            fmpz_mul(t, Fc, Fc);
            feasible = (fmpz_cmp(t, n) > 0);
            side = 2;
         }
         else
         for (side = 0; side < 2 && !feasible; side++)
         {
            ulong * pf = (side == 0) ? pm1 : pp1;
            slong npf = (side == 0) ? num_pm1 : num_pp1;

            if (side == 0)
               fmpz_sub_ui(Rc, n, 1);
            else
               fmpz_add_ui(Rc, n, 1);

            for (i = 0; i < npf; i++)
            {
               slong e;

               fmpz_set_ui(t, pf[i]);
               e = fmpz_remove(Rc, Rc, t);
               fmpz_pow_ui(t, t, e);
               fmpz_mul(Fc, Fc, t);
            }

            /* prime cofactor makes n -+ 1 fully factorable */
            if (fmpz_is_one(Rc) || (!ecpp_mode && fmpz_is_strong_probabprime(Rc, &base2)))
               feasible = 1;
         }

         if (!feasible && !ecpp_mode)
         {
            /* both 2-parts were included, so lcm(F1, F2) >= Fc / 2 */
            fmpz_tdiv_q_2exp(Fc, Fc, 1);
            fmpz_mul(t, Fc, Fc);
            fmpz_mul(t, t, Fc);
            feasible = (fmpz_cmp(t, n) > 0);
         }

         fmpz_clear(Fc);
         fmpz_clear(Rc);
         fmpz_clear(t);

         if (!feasible)
         {
            res = _fmpz_is_prime_proof(n);
            _nmod_vec_clear(pm1);
            _nmod_vec_clear(pp1);
            break;
         }
      }

      /* p - 1 test */
      res = fmpz_is_prime_pocklington(F1, R, n, pm1, num_pm1);

      if (res == 1)
      {
         fmpz_mul(Fsqr, F1, F1);
         if (fmpz_cmp(Fsqr, n) < 0)
         {
            fmpz_mul(Fcub, Fsqr, F1);
            if (fmpz_cmp(Fcub, n) >= 0) /* Brillhart, Lehmer, Selfridge test */
            {
               fmpz_t n1, c2, c1;

               fmpz_init(n1);
               fmpz_init(c2);
               fmpz_init(c1);

               fmpz_sub_ui(n1, n, 1); /* n is 1 mod F1 */
               fmpz_tdiv_q(n1, n1, F1);

               fmpz_tdiv_qr(c2, c1, n1, F1); /* Let n = c2*F^2 + c1*F + 1 */

               fmpz_mul(c1, c1, c1); /* check if c1^2 - 4*c2 is a square */
               fmpz_submul_ui(c1, c2, 4);

               if (fmpz_is_square(c1))
                  res = 0;
               /* else n is prime (res == 1) */

               fmpz_clear(n1);
               fmpz_clear(c2);
               fmpz_clear(c1);
            } else /* p + 1 test */
            {
               fmpz_t F2, Fm1;

               fmpz_init(F2);
               fmpz_init(Fm1);

               res = fmpz_is_prime_morrison(F2, R, n, pp1, num_pp1);

               if (res == 1)
               {
                  fmpz_sub_ui(Fm1, F2, 1); /* need F2 - 1 > sqrt(n) */
                  fmpz_mul(Fsqr, Fm1, Fm1);

                  if (fmpz_cmp(Fsqr, n) <= 0)
                  {
                     fmpz_mul(Fcub, Fsqr, Fm1);

                     if (fmpz_cmp(Fcub, n) > 0) /* Improved n + 1 test */
                     {
                        fmpz_t r1, r0, b, r, t;

                        fmpz_init(r1);
                        fmpz_init(r0);
                        fmpz_init(b);
                        fmpz_init(r);
                        fmpz_init(t);

                        fmpz_tdiv_qr(r1, r0, R, F2); /* R = r1*F2 + r0 */

                        /* check if x^2 + r0*x - r1 has positive integral root */
                        fmpz_mul(t, r0, r0); /* b = sqrt(r0^2 - 4(-r1)) */
                        fmpz_addmul_ui(t, r1, 4);
                        fmpz_sqrtrem(b, r, t);

                        if (fmpz_is_zero(r) && fmpz_cmp(b, r0) > 0) /* if so, composite */
                           res = 0;

                        /* check if x^2 + (r0 - F2)*x - r1 - 1 has positive integral root */
                        fmpz_sub(r0, r0, F2);
                        fmpz_add_ui(r1, r1, 1);

                        fmpz_mul(t, r0, r0); /* b = sqrt((r0 - F2)^2 - 4(-r1 - 1)) */
                        fmpz_addmul_ui(t, r1, 4);
                        fmpz_sqrtrem(b, r, t);

                        if (fmpz_is_zero(r) && fmpz_cmp(b, r0) > 0) /* if so, composite */
                           res = 0;

                        fmpz_clear(t);
                        fmpz_clear(b);
                        fmpz_clear(r);
                        fmpz_clear(r1);
                        fmpz_clear(r0);
                     } else /* Brillhart, Lehmer, Selfridge combined p-1, p+1 test */
                     {
                        fmpz_t F, nmodF;

                        fmpz_init(F);

                        fmpz_mul(F, F1, F2); /* F = lcm(F1, F2), F1 | n - 1, F2 | n + 1 */
                        if (fmpz_is_even(F1) && fmpz_is_even(F2))
                           fmpz_tdiv_q_2exp(F, F, 1);

                        fmpz_mul(Fsqr, F, F);

                        if (fmpz_cmp(Fsqr, n) > 0) /* lcm(F1, F2) > sqrt(n) */
                        {
                            fmpz_init(nmodF);

                            fmpz_mod(nmodF, n, F); /* check n mod F not factor of n */

                            if (!fmpz_equal(nmodF, n) && !fmpz_is_one(nmodF)
                              && fmpz_divisible(n, nmodF))
                               res = 0;

                            fmpz_clear(nmodF);
                        } else
                        {
                           fmpz_t d;

                           fmpz_init(d);

                           fmpz_mul(Fcub, Fsqr, F);

                           if (fmpz_cmp(Fcub, n) > 0) /* Lenstra's divisors in residue class */
                           {
                              fmpz_t r;

                              fmpz_init(r);

                              fmpz_set_ui(r, 1);
                              if (fmpz_divisor_in_residue_class_lenstra(d, n, r, F))
                                 res = 0;

                              fmpz_mod(r, n, F);
                              if (fmpz_divisor_in_residue_class_lenstra(d, n, r, F))
                                 res = 0;

                              fmpz_clear(r);
                           } else /* apr-cl primality test */
                           {
                              res = _fmpz_is_prime_proof(n);
                           }

                           fmpz_clear(d);
                        }

                        fmpz_clear(F);
                     }
                  }
                  /* else n is prime, i.e. res = 1 */
               }

               fmpz_clear(F2);
               fmpz_clear(Fm1);
            }
         }
      }

      _nmod_vec_clear(pm1);
      _nmod_vec_clear(pp1);

   }

   /* the n +- 1 tests with the small factor base were inconclusive */
   if (res < 0 && ecpp_mode)
      res = _fmpz_is_prime_proof(n);

   /* aprcl_is_prime() actually throws, but it does not hurt to have
      this fallback here */
   if (res < 0)
   {
      flint_throw(FLINT_ERROR, "Failed to prove %s prime or composite\n", fmpz_get_str(NULL, 10, n));
   }

   fmpz_clear(F1);
   fmpz_clear(R);
   fmpz_clear(Fsqr);
   fmpz_clear(Fcub);

   return res;
}

int
fmpz_is_probabprime(const fmpz_t n)
{
    return _fmpz_is_prime(n, 0);
}

int
fmpz_is_prime(const fmpz_t n)
{
    return _fmpz_is_prime(n, 1);
}
