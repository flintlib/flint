/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <string.h>
#include "test_helpers.h"
#include "ulong_extras.h"
#include "machine_vectors.h"

#if defined(__clang__)
# if defined(__has_warning)
#  if __has_warning("-Wpsabi")
#   pragma clang diagnostic ignored "-Wpsabi"
#  endif
# endif
#elif defined(__GNUC__)
# pragma GCC diagnostic ignored "-Wpsabi"
#endif

/* The vec4n operations used by the radix-2^56 shift-and-add loops of
   mp_real (loads and stores, add, sub, bitwise and/or, shifts by a
   common count, the lane shift) and, with AVX2 or NEON, the 32 x 32 ->
   64-bit products (used on AVX2 by nmod_vec and by the Karatsuba of
   nmod_poly) and the sum modulo n <= 2^31 (used by that Karatsuba), lane
   by lane against scalar references, with the backend that
   machine_vectors.h selects for this build.  Only meaningful with 64-bit
   lanes. */

#define T_CHECK(name, z, ref) \
    do { \
        ulong _o[4]; \
        int _i; \
        vec4n_store_unaligned(_o, z); \
        for (_i = 0; _i < 4; _i++) \
            if (_o[_i] != (ref)[_i]) \
                TEST_FUNCTION_FAIL("%s: lane %d: %wu != %wu\n", name, _i, \
                    _o[_i], (ref)[_i]); \
    } while (0)

TEST_FUNCTION_START(machine_vectors_vec4n, state)
{
#if FLINT_BITS == 64
    slong iter;

    for (iter = 0; iter < 10000 * flint_test_multiplier(); iter++)
    {
        ulong a[4], b[4], al[8], ref[4];
        vec4n va, vb;
        ulong s = n_randint(state, FLINT_BITS);
        int i;

        /* aligned storage for the aligned load/store */
        ulong * ap = (ulong *) (((uintptr_t) al + 31) & ~(uintptr_t) 31);

        for (i = 0; i < 4; i++)
        {
            a[i] = n_randtest(state);
            b[i] = n_randtest(state);
        }
        va = vec4n_load_unaligned(a);
        vb = vec4n_load_unaligned(b);

        T_CHECK("load_unaligned", va, a);
        memcpy(ap, a, sizeof(a));
        T_CHECK("load_aligned", vec4n_load_aligned(ap), a);
        vec4n_store_aligned(ap, vb);
        T_CHECK("store_aligned", vec4n_load_unaligned(ap), b);

        for (i = 0; i < 4; i++) ref[i] = a[i] + b[i];
        T_CHECK("add", vec4n_add(va, vb), ref);
        for (i = 0; i < 4; i++) ref[i] = a[i] - b[i];
        T_CHECK("sub", vec4n_sub(va, vb), ref);
        for (i = 0; i < 4; i++) ref[i] = a[i] & b[i];
        T_CHECK("bit_and", vec4n_bit_and(va, vb), ref);
        for (i = 0; i < 4; i++) ref[i] = a[i] | b[i];
        T_CHECK("bit_or", vec4n_bit_or(va, vb), ref);
        for (i = 0; i < 4; i++) ref[i] = a[i] >> s;
        T_CHECK("bit_shift_right", vec4n_bit_shift_right(va, s), ref);
        for (i = 0; i < 4; i++) ref[i] = a[i] << s;
        T_CHECK("bit_shift_left", vec4n_bit_shift_left(va, s), ref);

        ref[0] = b[3]; ref[1] = a[0]; ref[2] = a[1]; ref[3] = a[2];
        T_CHECK("shift_lanes_up", vec4n_shift_lanes_up(va, vb), ref);

#if (defined(__AVX2__) || (defined(__ARM_NEON) && defined(__aarch64__))) \
        && !defined(FLINT_MACHINE_VECTORS_GENERIC)
        /* AVX2 and NEON only */
        for (i = 0; i < 4; i++)
            ref[i] = (ulong) (uint32_t) a[i] * (ulong) (uint32_t) b[i];
        T_CHECK("mul", vec4n_mul(va, vb), ref);
        for (i = 0; i < 4; i++)
            ref[i] = (ulong) ((slong) (int32_t) (uint32_t) a[i]
                              * (slong) (int32_t) (uint32_t) b[i]);
        T_CHECK("mul_signed", vec4n_mul_signed(va, vb), ref);
        {
            /* n <= 2^31 and a, b < n, with n - 1 and 2^31 often */
            ulong n = (iter % 4 == 0) ? UWORD(1) << 31
                    : 1 + n_randint(state, UWORD(1) << (1 + n_randint(state, 31)));
            ulong x[4], y[4];

            for (i = 0; i < 4; i++)
            {
                x[i] = (n_randint(state, 4) == 0) ? n - 1 : n_randint(state, n);
                y[i] = (n_randint(state, 4) == 0) ? n - 1 : n_randint(state, n);
                ref[i] = (x[i] + y[i] >= n) ? x[i] + y[i] - n : x[i] + y[i];
            }
            T_CHECK("addmod_31", vec4n_addmod_31(vec4n_load_unaligned(x),
                    vec4n_load_unaligned(y), vec4n_set_n(n)), ref);
        }
#endif

        for (i = 0; i < 4; i++) ref[i] = a[0];
        T_CHECK("set_n", vec4n_set_n(a[0]), ref);
        for (i = 0; i < 4; i++) ref[i] = 0;
        T_CHECK("zero", vec4n_zero(), ref);
    }
#endif

    TEST_FUNCTION_END(state);
}
