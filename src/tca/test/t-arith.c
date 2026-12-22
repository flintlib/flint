/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpq.h"
#include "qqbar.h"
#include "gr_vec.h"
#include "acb.h"
#include "acb_hypgeom.h"
#include "acb_poly.h"
#include "gr_poly.h"
#include "fmpz_vec.h"
#include "gr_special.h"
#include "gr_tower.h"
#include "tca.h"

/* Fractions whose denominators involve an algebraic generator of large
   degree next to transcendental ones. The norm of such a denominator is
   not worth computing (a determinant of size 42, 30 or 36 here, with
   polynomial entries): the elements stay fractions, and the identities
   are decided on numerators. The first and the third ran for more than a
   minute when the norm was attempted by its degree alone (up to 64). The
   second and the fourth did not finish either way: the square root of
   x^2 took the inverse of the denominator of x in the nested field, and
   the zero tests, of numerators linear in a root whose modulus is not
   irreducible, the inverse of a coefficient there. */
static void
check_large_denominators(gr_ctx_t QQ)
{
    int real;
    slong i;
    const char * id[4] = {
        "7*pi/5 / (7*pi/5 - 2*(sin(20*pi/49) - atan(-7/2)))"
            " - 2*(sin(20*pi/49) - atan(-7/2)) / (7*pi/5 - 2*(sin(20*pi/49) - atan(-7/2))) - 1",
        "sqrt((2*log(28/3)/(atan(7) - sin(59*pi/62)))^2) - abs(2*log(28/3)/(atan(7) - sin(59*pi/62)))",
        "1/((sin(50*pi/63) - exp(-1/5))*(sin(50*pi/63) - atan(-6/5)))"
            " - (1/(sin(50*pi/63) - exp(-1/5)) - 1/(sin(50*pi/63) - atan(-6/5)))/(exp(-1/5) - atan(-6/5))",
        "((pi - sin(32*pi/67))*5^(1/3))^(1/4) - (pi - sin(32*pi/67))^(1/4)*(5^(1/3))^(1/4)" };

    for (real = 0; real < 2; real++)
    {
        for (i = 0; i < 4; i++)
        {
            gr_ctx_t K;
            gr_ptr x;

            gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS | (real ? TCA_REAL : 0));
            GR_TMP_INIT(x, K);

            GR_MUST_SUCCEED(gr_set_str(x, id[i], K));
            if (gr_is_zero(x, K) != T_TRUE)
            {
                flint_printf("FAIL: large denominator, identity %wd (real = %d)\n", i, real);
                gr_println(x, K);
                flint_abort();
            }

            GR_TMP_CLEAR(x, K);
            gr_ctx_clear(K);
        }
    }
}

/* A numerator u a + v linear in a root a = sqrt(x^2), where u is
   expensive to invert: zero or not, and which of the two roots. */
static void
check_linear_root(gr_ctx_t QQ)
{
    gr_ctx_t K;
    gr_ptr x, y, r;

    gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
    GR_TMP_INIT3(x, y, r, K);

    GR_MUST_SUCCEED(gr_set_str(x, "2*log(28/3)/(atan(7) - sin(59*pi/34))", K));
    GR_MUST_SUCCEED(gr_sqr(y, x, K));
    GR_MUST_SUCCEED(gr_sqrt(r, y, K));

    /* r = +-x, and not the other one */
    GR_MUST_SUCCEED(gr_sub(y, r, x, K));
    if (gr_is_zero(y, K) != T_TRUE)
    {
        GR_MUST_SUCCEED(gr_add(y, r, x, K));
        if (gr_is_zero(y, K) != T_TRUE)
            flint_throw(FLINT_TEST_FAIL, "sqrt(x^2) is neither x nor -x\n");
        GR_MUST_SUCCEED(gr_sub(y, r, x, K));
        if (gr_is_zero(y, K) != T_FALSE)
            flint_throw(FLINT_TEST_FAIL, "sqrt(x^2) = -x, and sqrt(x^2) - x not found nonzero\n");
    }
    else
    {
        GR_MUST_SUCCEED(gr_add(y, r, x, K));
        if (gr_is_zero(y, K) != T_FALSE)
            flint_throw(FLINT_TEST_FAIL, "sqrt(x^2) = x, and sqrt(x^2) + x not found nonzero\n");
    }

    /* a perturbation of the right root, exactly */
    GR_MUST_SUCCEED(gr_set_str(y, "exp(-200)", K));
    GR_MUST_SUCCEED(gr_add(y, y, r, K));
    if (gr_equal(y, r, K) != T_FALSE)
        flint_throw(FLINT_TEST_FAIL, "sqrt(x^2) + exp(-200) = sqrt(x^2)\n");

    GR_TMP_CLEAR3(x, y, r, K);
    gr_ctx_clear(K);
}

/* Conjugates of roots and logarithms whose argument is a negative real
   number written with non-real generators (cos(19 pi/26) through
   e^(2 pi i/13)): no enclosure shows that it is on the branch cut, and
   conj() was unable. */
static void
check_conj_on_cut(gr_ctx_t QQ)
{
    gr_ctx_t K;
    gr_ptr x, y, z;
    slong i;
    const char * id[4] = {
        "conj(sqrt(cos(19*pi/26))) + sqrt(cos(19*pi/26))",
        "conj(3/5 * sqrt(cos(19*pi/26))) - conj(3/5) * conj(sqrt(cos(19*pi/26)))",
        "conj(cos(19*pi/26)^(1/3)) - cos(19*pi/26)^(1/3) * exp(-2*pi*i/3)",
        "conj(log(cos(19*pi/26))) - log(cos(19*pi/26)) + 2*pi*i" };

    gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
    GR_TMP_INIT3(x, y, z, K);

    for (i = 0; i < 4; i++)
    {
        GR_MUST_SUCCEED(gr_set_str(x, id[i], K));
        if (gr_is_zero(x, K) != T_TRUE)
            flint_throw(FLINT_TEST_FAIL, "conjugate on a branch cut, identity %wd\n", i);
    }

    /* next to the cut: conj(sqrt(z)) = sqrt(conj(z)) */
    GR_MUST_SUCCEED(gr_set_str(x, "cos(19*pi/26) + i*exp(-100)", K));
    GR_MUST_SUCCEED(gr_sqrt(y, x, K));
    GR_MUST_SUCCEED(gr_conj(y, y, K));
    GR_MUST_SUCCEED(gr_conj(x, x, K));
    GR_MUST_SUCCEED(gr_sqrt(z, x, K));
    if (gr_equal(y, z, K) != T_TRUE)
        flint_throw(FLINT_TEST_FAIL, "conjugate next to a branch cut\n");
    GR_MUST_SUCCEED(gr_add(z, y, z, K));
    if (gr_is_zero(z, K) != T_FALSE)
        flint_throw(FLINT_TEST_FAIL, "conjugate next to a branch cut: the other root\n");

    GR_TMP_CLEAR3(x, y, z, K);
    gr_ctx_clear(K);
}

/* Conjugates, real and imaginary parts, absolute values and arguments:
   special functions on branch cuts of the real axis (the value is a
   limit from one side, and its conjugate the limit from the other),
   arguments next to a cut, absolute values of fractions and of
   inverses, and square roots found among the absolute values of a
   field. The identities are evaluated one after the other in one field
   (im( must also parse when i is a generator of the field). */
static void
check_complex_parts(gr_ctx_t QQ)
{
    gr_ctx_t K;
    gr_ptr x, y, z;
    fmpz_t k;
    slong i;
    const char * id[20] = {
        /* (a real argument on the cut of W, written with exp(3i/4): the
           generator has its value at the real point) */
        "lambertw(-(cos(3/4) + 2)) * exp(lambertw(-(cos(3/4) + 2))) + cos(3/4) + 2",
        "sgn(im(lambertw(-(cos(3/4) + 2)))) - 1",
        /* (relations with a coefficient other than +-1 on w: 4 w = 2 pi i,
           2 w = 1, 2 w = log 2; the first in a tower which gets i) */
        "lambertw(-pi/2) - pi*i/2",
        "abs(lambertw(-pi/2)) - pi/2",
        "lambertw(-pi/2) * conj(lambertw(-pi/2)) - pi^2/4",
        "lambertw(sqrt(exp(1))/2) - 1/2",
        "lambertw(sqrt(2)*log(2)/2) - log(2)/2",
        "conj(lambertw(-2)) * exp(conj(lambertw(-2))) + 2",
        "sgn(im(lambertw(-1))) - 1",
        "conj(lambertw(-1 + i/10^30)) - lambertw(-1 - i/10^30)",
        "conj(elliptic_k(3)) + elliptic_k(3) - 2*elliptic_k(1/3)/sqrt(3)",
        "re(elliptic_e(3)) - (sqrt(3)*elliptic_e(1/3) - 2*elliptic_k(1/3)/sqrt(3))",
        "sgn(im(elliptic_k(3))) + 1",
        "sgn(im(elliptic_e(3))) - 1",
        "conj(elliptic_k(3 + i/10^30)) - elliptic_k(3 - i/10^30)",
        /* (the inverse of a monomial denominator in a field with
           transcendental generators) */
        "abs(1/(-gamma(11/6) - atan(1/10^18) + i*exp(-144))) - 1/abs(-gamma(11/6) - atan(1/10^18) + i*exp(-144))",
        /* (conjugates of the generators of asin next to its cut) */
        "im(re(asin(1 + abs(cos(atan(-5)/4)) + 1/3 + i/10^46)))",
        /* (|z + w| and |z - w|, then |z/w| and |z w| among four
           absolute values) */
        "abs(atan(-2 + i/2) + gamma(1/2 + 4*i)) - abs(gamma(1/2 + 4*i) + atan(-2 + i/2))"
            " + abs(atan(-2 + i/2) - gamma(1/2 + 4*i)) - abs(gamma(1/2 + 4*i) - atan(-2 + i/2))",
        "abs(atan(-2 + i/2)/gamma(1/2 + 4*i)) - abs(atan(-2 + i/2))/abs(gamma(1/2 + 4*i))",
        "abs(atan(-2 + i/2)*gamma(1/2 + 4*i)) - abs(atan(-2 + i/2))*abs(gamma(1/2 + 4*i))" };

    gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
    GR_TMP_INIT3(x, y, z, K);
    fmpz_init(k);

    for (i = 0; i < 20; i++)
    {
        if (gr_set_str(x, id[i], K) != GR_SUCCESS || gr_is_zero(x, K) != T_TRUE)
            flint_throw(FLINT_TEST_FAIL, "complex parts, identity %wd\n", i);
    }

    /* (the other solution of w e^w = -pi/2 is not W_0) */
    if (gr_set_str(x, "lambertw(-pi/2) + pi*i/2", K) != GR_SUCCESS || gr_is_zero(x, K) != T_FALSE)
        flint_throw(FLINT_TEST_FAIL, "W_0(-pi/2) != -pi i/2\n");

    /* conj(W_0(-1)) = W_{-1}(-1), conj(W_1(3)) = W_{-1}(3),
       conj(W_2(-1/5)) = W_{-3}(-1/5), and W_{-1}(-1/5) is real */
    {
        const slong arg[4][2] = { {-1, 1}, {3, 1}, {-1, 5}, {-1, 5} };
        const slong br[4][2] = { {0, -1}, {1, -1}, {2, -3}, {-1, -1} };

        for (i = 0; i < 4; i++)
        {
            GR_MUST_SUCCEED(gr_set_si(x, arg[i][0], K));
            GR_MUST_SUCCEED(gr_div_si(x, x, arg[i][1], K));
            fmpz_set_si(k, br[i][0]);
            GR_MUST_SUCCEED(gr_lambertw_fmpz(y, x, k, K));
            GR_MUST_SUCCEED(gr_conj(y, y, K));
            fmpz_set_si(k, br[i][1]);
            GR_MUST_SUCCEED(gr_lambertw_fmpz(z, x, k, K));
            if (gr_equal(y, z, K) != T_TRUE)
                flint_throw(FLINT_TEST_FAIL, "conjugate of a branch of W on the real axis, case %wd\n", i);
        }
    }

    /* the same with arguments written with generators which are not
       real: conj(W_k(u)) for u = -cos(1)/5 in (-1/e, 0) and k = -1 (real),
       k = 2 (-> -3), and for u = -(cos(3/4) + 2) < -1/e, k = 0 (-> -1);
       the values are compared numerically too */
    {
        const char * arg[3] = { "-cos(1)/5", "-cos(1)/5", "-(cos(3/4) + 2)" };
        const slong br[3][2] = { {-1, -1}, {2, -3}, {0, -1} };
        acb_t v, w;

        acb_init(v);
        acb_init(w);
        for (i = 0; i < 3; i++)
        {
            GR_MUST_SUCCEED(gr_set_str(x, arg[i], K));
            fmpz_set_si(k, br[i][0]);
            GR_MUST_SUCCEED(gr_lambertw_fmpz(y, x, k, K));
            GR_MUST_SUCCEED(tca_get_acb(v, y, 128, K));
            GR_MUST_SUCCEED(tca_get_acb(w, x, 128, K));
            arb_zero(acb_imagref(w));
            acb_lambertw(w, w, k, 0, 128);
            if (!acb_overlaps(v, w) || acb_rel_accuracy_bits(v) < 100)
                flint_throw(FLINT_TEST_FAIL, "W at a real argument with generators which are not real, case %wd\n", i);
            GR_MUST_SUCCEED(gr_conj(y, y, K));
            fmpz_set_si(k, br[i][1]);
            GR_MUST_SUCCEED(gr_lambertw_fmpz(z, x, k, K));
            if (gr_equal(y, z, K) != T_TRUE)
                flint_throw(FLINT_TEST_FAIL, "conjugate of W at such an argument, case %wd\n", i);
        }
        acb_clear(v);
        acb_clear(w);
    }

    /* |1/z| = 1/|z| for z = Li_2(1/4 + 5i/3), a polynomial in i and
       logarithms of Gaussian primes whose inverse has the denominator
       rationalized */
    GR_MUST_SUCCEED(gr_set_str(x, "1/4 + 5*i/3", K));
    GR_MUST_SUCCEED(gr_set_ui(y, 2, K));
    GR_MUST_SUCCEED(gr_polylog(z, y, x, K));
    GR_MUST_SUCCEED(gr_abs(x, z, K));
    GR_MUST_SUCCEED(gr_inv(x, x, K));
    GR_MUST_SUCCEED(gr_inv(y, z, K));
    GR_MUST_SUCCEED(gr_abs(y, y, K));
    if (gr_equal(x, y, K) != T_TRUE)
        flint_throw(FLINT_TEST_FAIL, "|1/z| = 1/|z|\n");

    GR_TMP_CLEAR3(x, y, z, K);
    gr_ctx_clear(K);

    /* |z| exp(i arg z) = z with z = (cos(29 pi/37) + 4)/cosh(sqrt 22) +
       i sqrt 26: the zero test ran through inversions in the nested
       field for more than ten minutes. exp(i arg z) is now |z|/conj(z)
       up to a sign, as the exponential of (log z - log conj z)/2. */
    gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
    GR_TMP_INIT3(x, y, z, K);
    GR_MUST_SUCCEED(gr_set_str(z, "(cos(29*pi/37) + 4)/cosh(sqrt(22)) + i*sqrt(26)", K));
    GR_MUST_SUCCEED(gr_abs(x, z, K));
    GR_MUST_SUCCEED(gr_arg(y, z, K));
    GR_MUST_SUCCEED(gr_i(z, K));
    GR_MUST_SUCCEED(gr_mul(y, y, z, K));
    GR_MUST_SUCCEED(gr_exp(y, y, K));
    GR_MUST_SUCCEED(gr_mul(x, x, y, K));
    GR_MUST_SUCCEED(gr_set_str(z, "(cos(29*pi/37) + 4)/cosh(sqrt(22)) + i*sqrt(26)", K));
    if (gr_equal(x, z, K) != T_TRUE)
        flint_throw(FLINT_TEST_FAIL, "|z| exp(i arg z) = z\n");

    /* exponentials of rational combinations of logarithms of elements
       which are not algebraic numbers: one root of the product, times
       the root of unity which the values determine */
    {
        const char * el[6] = {
            "exp(log(pi)/2) - sqrt(pi)",
            "exp(3*log(pi)/2) - pi*sqrt(pi)",
            "exp(-log(pi + i)/2) - 1/sqrt(pi + i)",
            "exp((log(pi + i) + log(exp(1) - i))/2) - sqrt(pi + i)*sqrt(exp(1) - i)",
            "exp((log(-pi + i) + log(-exp(1) + i/2))/2) + sqrt((-pi + i)*(-exp(1) + i/2))",
            "exp((log(-pi + i) - 2*log(-exp(1) + i/2))/3) - (-pi + i)^(1/3)/((-exp(1) + i/2)^(1/3))^2" };
        slong i;

        for (i = 0; i < 6; i++)
        {
            if (gr_set_str(x, el[i], K) != GR_SUCCESS || gr_is_zero(x, K) != T_TRUE)
                flint_throw(FLINT_TEST_FAIL, "exponential of logarithms, identity %wd\n", i);
        }
    }

    GR_TMP_CLEAR3(x, y, z, K);
    gr_ctx_clear(K);

    /* denominators with many transcendental generators over a field of
       degree 16: kept as they are when the norms decline them (the
       nested inversion did not finish), so that 1/conj(z) = conj(1/z)
       and |z| exp(i arg z) = z are decided; and the argument of a
       logarithm which is 1 to 64 bits, whose comparison with 1 is that
       of a numerator (each in a field of its own) */
    {
        const char * zs[2] = {
            "(-(cos(3*pi/20) + 1) + i*(log(2) + log(3) + log(5) + log(7) + zeta(3) + exp(1) + pi))",
            "(-(cos(3*pi/20) + 1) + i*atan(1/10^18))" };
        slong i, j;

        for (i = 0; i < 2; i++)
        {
            for (j = 0; j < 2; j++)
            {
                gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
                GR_TMP_INIT3(x, y, z, K);
                GR_MUST_SUCCEED(gr_set_str(x, zs[i], K));
                if (j == 0)
                {
                    /* 1/conj(x) = conj(1/x) */
                    if (gr_conj(y, x, K) != GR_SUCCESS || gr_inv(y, y, K) != GR_SUCCESS ||
                        gr_inv(z, x, K) != GR_SUCCESS || gr_conj(z, z, K) != GR_SUCCESS || gr_equal(y, z, K) != T_TRUE)
                        flint_throw(FLINT_TEST_FAIL, "inverse of a conjugate, number %wd\n", i);
                }
                else
                {
                    /* |x| exp(i arg x) = x */
                    if (gr_arg(y, x, K) != GR_SUCCESS || gr_i(z, K) != GR_SUCCESS || gr_mul(y, y, z, K) != GR_SUCCESS ||
                        gr_exp(y, y, K) != GR_SUCCESS || gr_abs(z, x, K) != GR_SUCCESS || gr_mul(y, y, z, K) != GR_SUCCESS ||
                        gr_equal(y, x, K) != T_TRUE)
                        flint_throw(FLINT_TEST_FAIL, "polar form, number %wd\n", i);
                }
                GR_TMP_CLEAR3(x, y, z, K);
                gr_ctx_clear(K);
            }
        }

        gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
        GR_TMP_INIT(x, K);
        if (gr_set_str(x, "log(1 + atan(1/10^18)^2/(cos(3*pi/20) + 1 + i*atan(1/10^18)))", K) != GR_SUCCESS || gr_is_zero(x, K) != T_FALSE)
            flint_throw(FLINT_TEST_FAIL, "logarithm of an argument next to 1\n");
        GR_TMP_CLEAR(x, K);
        gr_ctx_clear(K);
    }

    /* logarithms whose arguments differ by a root of unity which is a
       power of a generator: 7 log(z) - 7 log(conj(z)) + 10 pi i = 0 is
       verified by z / conj(z) = exp(2 pi i / 7)^2 and not by the 7th
       power of the quotient, which is beyond the cost limit for a z
       with a denominator (each identity in a field of its own) */
    {
        const char * el[3] = {
            "arg((pi/(log(21/2)^2 + 1) + 3/4)*exp(-19*pi*i/7)) + 5*pi/7",
            "arg(exp(8*pi*i/21)*(sin(pi/25) + sqrt(22) + i*sinh(7/20))) - 8*pi/21 - arg(sin(pi/25) + sqrt(22) + i*sinh(7/20))",
            "log((log(15/8)/(log(21/2)^2 + 1) + 3/4)*exp(2*pi*i/9)) - log((log(15/8)/(log(21/2)^2 + 1) + 3/4)*exp(-2*pi*i/9)) - 4*pi*i/9" };
        slong i;

        for (i = 0; i < 3; i++)
        {
            gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
            GR_TMP_INIT(x, K);
            if (gr_set_str(x, el[i], K) != GR_SUCCESS || gr_is_zero(x, K) != T_TRUE)
                flint_throw(FLINT_TEST_FAIL, "logarithms related by a root of unity of the tower, identity %wd\n", i);
            GR_TMP_CLEAR(x, K);
            gr_ctx_clear(K);
        }
    }

    fmpz_clear(k);
}

/*
    Conjugation as a map of the tower: the classes of generators whose
    conjugates are monomials in the generator (exp(u) with conj(u) = -u,
    logarithms and roots of numbers of absolute value one, square roots
    of negative numbers, real values written with generators which are
    not real), realness decided by this map, and special functions at
    real arguments written with generators which are not real, on and
    off their branch cuts.
*/
int _tca_fixed_by_conj_map(const tca_t x, gr_ctx_t ctx);
slong _tca_prec_limit(const tca_t x, gr_ctx_t ctx);

static void
check_conj_map(gr_ctx_t QQ, flint_rand_t state)
{
    gr_ctx_t K;
    gr_ptr x, y, z, w;
    acb_t u, v;
    slong i, j, iter;
    const char * id[22] = {
        /* (square roots of negative real numbers which are squares in
           the field and are written with logarithms of Gaussian
           integers: the sign of the root from the exact realness) */
        "sqrt(-atan(1/3)^2) - i*atan(1/3)",
        "sqrt(-atan(1/10^28)^2) - i*atan(1/10^28)",
        "conj(exp(3*i/4)) * exp(3*i/4) - 1",
        "conj(cos(3/4) + sin(5/7)*cos(1/3)) - (cos(3/4) + sin(5/7)*cos(1/3))",
        "conj(exp(i*sqrt(2)) + 1/exp(i*sqrt(2))) - (exp(i*sqrt(2)) + 1/exp(i*sqrt(2)))",
        "conj(log((3 + 4*i)/5)) + log((3 + 4*i)/5)",
        "conj(((3 + 4*i)/5)^(1/3)) * ((3 + 4*i)/5)^(1/3) - 1",
        "conj(sqrt(-(cos(3/4) + 2))) + sqrt(-(cos(3/4) + 2))",
        "conj(log(-(cos(3/4) + 2))) - log(-(cos(3/4) + 2)) + 2*pi*i",
        "im(exp(cos(3/4)))",
        "im(log(cos(3/4) + 2))",
        "im(sqrt(cos(3/4) + 2))",
        "im(gamma(cos(3/4)))",
        "im(lambertw(cos(3/4)))",
        "im(1/(cos(sqrt(2))*sin(log(3)) + cos(pi^2)^2 + 3))",
        "re(i*(exp(i*sqrt(3)) - 1/exp(i*sqrt(3))) * (exp(2*i/7) + 1/exp(2*i/7))) - i*(exp(i*sqrt(3)) - 1/exp(i*sqrt(3))) * (exp(2*i/7) + 1/exp(2*i/7))",
        /* (K on its cut at a real point written with exp(3i/4): the
           value is the limit from below, and K(m + i0) - K(m - i0) =
           2 i K(1 - m)) */
        "conj(elliptic_k(cos(3/4) + 2)) - elliptic_k(cos(3/4) + 2) - 2*i*elliptic_k(-1 - cos(3/4))",
        "sgn(im(elliptic_k(cos(3/4) + 2))) + 1",
        "conj(elliptic_e(cos(3/4) + 2)) + elliptic_e(cos(3/4) + 2) - 2*re(elliptic_e(cos(3/4) + 2))",
        "im(dilog(cos(3/4)))",
        "conj(dilog(cos(3/4) + 2)) - dilog(cos(3/4) + 2) - 2*pi*i*log(cos(3/4) + 2)",
        "abs(exp(3*i/4) + exp(5*i/7)) ^ 2 - (2 + exp(3*i/4)/exp(5*i/7) + exp(5*i/7)/exp(3*i/4))" };
    const char * fixed[6] = {
        "cos(3/4) + sin(5/7)*cos(1/3)",
        "1/(cos(sqrt(2))*sin(log(3)) + cos(pi^2)^2 + 3)",
        "i*log((1 + i*pi)/(1 - i*pi)) + ((1 + i*pi)/(1 - i*pi))^(1/5) + 1/((1 + i*pi)/(1 - i*pi))^(1/5)",
        "i*sqrt(-(cos(3/4) + 2)) + exp(cos(3/4))",
        "gamma(cos(3/4))*lambertw(cos(1)) + zeta(cos(2) + 3)",
        "(exp(i*sqrt(2))^5 + 1/exp(i*sqrt(2))^5)/(exp(i*sqrt(3))^2 + 1/exp(i*sqrt(3))^2 + 3)" };
    /* (logarithms and roots of Gaussian rationals are written with
       log(2 + i), log(5) and roots of 3 + 4i and 5, whose conjugates
       are not monomials in one generator: the general construction) */
    const char * gens[10] = { "exp(3*i/4)", "exp(i*sqrt(2))", "log((3 + 4*i)/5)", "((3 + 4*i)/5)^(1/3)",
        "sqrt(-2 - cos(1))", "i", "exp(sqrt(2))", "exp(2*pi*i/7)",
        "log((1 + i*pi)/(1 - i*pi))", "((1 + i*pi)/(1 - i*pi))^(1/5)" };

    gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
    GR_TMP_INIT4(x, y, z, w, K);
    acb_init(u);
    acb_init(v);

    for (i = 0; i < 22; i++)
    {
        if (gr_set_str(x, id[i], K) != GR_SUCCESS || gr_is_zero(x, K) != T_TRUE)
            flint_throw(FLINT_TEST_FAIL, "conjugation map, identity %wd\n", i);
    }

    /* real numbers recognized by the map of exponents (no enclosure, no
       adjunction), the second time at the latest: the first conjugation
       decides the classes of the generators */
    for (i = 0; i < 6; i++)
    {
        GR_MUST_SUCCEED(gr_set_str(x, fixed[i], K));
        if (tca_is_real(x, K) != T_TRUE || !_tca_fixed_by_conj_map(x, K))
            flint_throw(FLINT_TEST_FAIL, "conjugation map, real element %wd\n", i);
        GR_MUST_SUCCEED(gr_i(y, K));
        GR_MUST_SUCCEED(gr_add(y, x, y, K));
        if (tca_is_real(y, K) != T_FALSE || _tca_fixed_by_conj_map(y, K))
            flint_throw(FLINT_TEST_FAIL, "conjugation map, element %wd + i\n", i);
    }

    /* random polynomials in generators of all classes, over a
       denominator in the transcendental ones (a denominator with
       algebraic generators is rationalized, in a field of degree 1080
       over the transcendental generators here; each costs about as much
       as the identities above) */
    for (iter = 0; iter < 20 * flint_test_multiplier(); iter++)
    {
        gr_ptr P[2];
        P[0] = x;
        P[1] = y;
        for (j = 0; j < 2; j++)
        {
            slong terms = 1 + n_randint(state, 4), t;
            GR_MUST_SUCCEED(gr_zero(P[j], K));
            for (t = 0; t < terms; t++)
            {
                slong f, nf = 1 + n_randint(state, 3);
                GR_MUST_SUCCEED(gr_set_si(z, (slong) n_randint(state, 7) - 3, K));
                for (f = 0; f < nf; f++)
                {
                    const slong tr[5] = { 0, 1, 5, 6, 8 };
                    GR_MUST_SUCCEED(gr_set_str(w, gens[(j == 0) ? n_randint(state, 10) : tr[n_randint(state, 5)]], K));
                    GR_MUST_SUCCEED(gr_pow_si(w, w, (slong) n_randint(state, 5) - 2, K));
                    GR_MUST_SUCCEED(gr_mul(z, z, w, K));
                }
                GR_MUST_SUCCEED(gr_add(P[j], P[j], z, K));
            }
        }
        if (gr_is_zero(y, K) != T_FALSE)
            continue;
        GR_MUST_SUCCEED(gr_div(x, x, y, K));

        /* conj(x) against the enclosure, conj(conj(x)) = x, and the
           real numbers x + conj(x), i (x - conj(x)), x conj(x) */
        GR_MUST_SUCCEED(gr_conj(y, x, K));
        GR_MUST_SUCCEED(tca_get_acb(u, x, 128, K));
        GR_MUST_SUCCEED(tca_get_acb(v, y, 128, K));
        acb_conj(u, u);
        if (!acb_overlaps(u, v) || acb_rel_accuracy_bits(v) < 64)
            flint_throw(FLINT_TEST_FAIL, "conjugation map, value (iteration %wd)\n", iter);
        GR_MUST_SUCCEED(gr_conj(z, y, K));
        if (gr_equal(z, x, K) != T_TRUE)
            flint_throw(FLINT_TEST_FAIL, "conjugation map, conj(conj(x)) (iteration %wd)\n", iter);
        GR_MUST_SUCCEED(gr_add(z, x, y, K));
        GR_MUST_SUCCEED(gr_mul(w, x, y, K));
        if (tca_is_real(z, K) != T_TRUE || tca_is_real(w, K) != T_TRUE)
            flint_throw(FLINT_TEST_FAIL, "conjugation map, x + conj(x), x conj(x) (iteration %wd)\n", iter);
        GR_MUST_SUCCEED(gr_sub(z, x, y, K));
        GR_MUST_SUCCEED(gr_i(w, K));
        GR_MUST_SUCCEED(gr_mul(z, z, w, K));
        if (tca_is_real(z, K) != T_TRUE)
            flint_throw(FLINT_TEST_FAIL, "conjugation map, i (x - conj(x)) (iteration %wd)\n", iter);
        /* (x is real exactly when x = conj(x)) */
        {
            truth_t r = tca_is_real(x, K), e = gr_equal(x, y, K);
            if (r == T_UNKNOWN || r != e)
                flint_throw(FLINT_TEST_FAIL, "conjugation map, realness (iteration %wd)\n", iter);
        }
    }

    /* log Gamma on its cut at real points written with exp(3i/4): the
       imaginary part is -pi ceil(-x) (the limit from above) */
    GR_MUST_SUCCEED(gr_set_str(x, "-(cos(3/4) + 2)", K));
    GR_MUST_SUCCEED(gr_lgamma(y, x, K));
    GR_MUST_SUCCEED(gr_im(z, y, K));
    GR_MUST_SUCCEED(gr_set_str(w, "-3*pi", K));
    if (gr_equal(z, w, K) != T_TRUE)
        flint_throw(FLINT_TEST_FAIL, "lgamma at a real point written with exp(3i/4)\n");
    GR_MUST_SUCCEED(gr_conj(z, y, K));
    GR_MUST_SUCCEED(gr_sub(z, z, y, K));
    GR_MUST_SUCCEED(gr_set_str(w, "6*pi*i", K));
    if (gr_equal(z, w, K) != T_TRUE)
        flint_throw(FLINT_TEST_FAIL, "conj(lgamma) at a real point written with exp(3i/4)\n");

    /* Li_3 at a real point of the unit disc written with exp(3i/4) (a
       complex ball there has no useful image under acb_polylog) */
    GR_MUST_SUCCEED(gr_set_str(x, "cos(3/4)", K));
    GR_MUST_SUCCEED(gr_set_ui(y, 3, K));
    GR_MUST_SUCCEED(gr_polylog(z, y, x, K));
    GR_MUST_SUCCEED(tca_get_acb(u, z, 128, K));
    arb_set_ui(acb_realref(v), 3);
    arb_div_ui(acb_realref(v), acb_realref(v), 4, 256);
    arb_cos(acb_realref(v), acb_realref(v), 256);
    arb_zero(acb_imagref(v));
    acb_polylog_si(v, 3, v, 256);
    if (!acb_overlaps(u, v) || acb_rel_accuracy_bits(u) < 100 || tca_is_real(z, K) != T_TRUE)
        flint_throw(FLINT_TEST_FAIL, "Li_3 at a real point written with exp(3i/4)\n");

    /* 2F1 on its cut z > 1: the value (the limit from below) and its
       conjugate against acb_hypgeom_2f1 at the real point; real and
       complex parameters, c - a - b an integer of either sign, z
       rational, algebraic and written with exp(3i/4) */
    {
        const char * par[5][3] = { {"1/3", "1/2", "5/4"}, {"1/3 + i", "2", "5/4 - i/7"}, {"1/3", "1/2", "11/6"},
                                   {"4/3", "3/2", "5/6"}, {"-1/2", "1/2", "1"} };
        const char * zs[3] = { "11/4", "sqrt(2) + 1", "cos(3/4) + 2" };
        gr_ptr a, b, c;
        acb_t za, zb, zc, zz;

        GR_TMP_INIT3(a, b, c, K);
        acb_init(za);
        acb_init(zb);
        acb_init(zc);
        acb_init(zz);
        for (i = 0; i < 5; i++)
        {
            for (j = 0; j < 3; j++)
            {
                GR_MUST_SUCCEED(gr_set_str(a, par[i][0], K));
                GR_MUST_SUCCEED(gr_set_str(b, par[i][1], K));
                GR_MUST_SUCCEED(gr_set_str(c, par[i][2], K));
                GR_MUST_SUCCEED(gr_set_str(x, zs[j], K));
                GR_MUST_SUCCEED(gr_hypgeom_2f1(y, a, b, c, x, 0, K));
                GR_MUST_SUCCEED(gr_conj(z, y, K));
                GR_MUST_SUCCEED(tca_get_acb(za, a, 256, K));
                GR_MUST_SUCCEED(tca_get_acb(zb, b, 256, K));
                GR_MUST_SUCCEED(tca_get_acb(zc, c, 256, K));
                GR_MUST_SUCCEED(tca_get_acb(zz, x, 256, K));
                arb_zero(acb_imagref(zz));
                acb_hypgeom_2f1(v, za, zb, zc, zz, 0, 256);
                GR_MUST_SUCCEED(tca_get_acb(u, y, 128, K));
                if (!acb_overlaps(u, v) || acb_rel_accuracy_bits(u) < 100)
                    flint_throw(FLINT_TEST_FAIL, "2F1 on its cut, value (%wd, %wd)\n", i, j);
                GR_MUST_SUCCEED(tca_get_acb(u, z, 128, K));
                acb_conj(v, v);
                if (!acb_overlaps(u, v) || acb_rel_accuracy_bits(u) < 100)
                    flint_throw(FLINT_TEST_FAIL, "2F1 on its cut, conjugate (%wd, %wd)\n", i, j);
                GR_MUST_SUCCEED(gr_conj(w, z, K));
                if (gr_equal(w, y, K) != T_TRUE)
                    flint_throw(FLINT_TEST_FAIL, "2F1 on its cut, conj(conj) (%wd, %wd)\n", i, j);
            }
        }
        GR_TMP_CLEAR3(a, b, c, K);
        acb_clear(za);
        acb_clear(zb);
        acb_clear(zc);
        acb_clear(zz);
    }

    acb_clear(u);
    acb_clear(v);
    GR_TMP_CLEAR4(x, y, z, w, K);
    gr_ctx_clear(K);
}

/* The options which choose generators: how far integers in logarithms
   and radicals are factored, and whether exponentials of sums are
   split. Identities which hold by construction with one value are
   found by the relation search or at a merge with another, and hold
   with every value. */
static void
check_generator_options(gr_ctx_t QQ)
{
    const char * logs[8] = {
        "log(6) - log(2) - log(3)",
        "log(1741824) - 10*log(2) - 5*log(3) - log(7)",
        "4*atan(1/5) - atan(1/239) - pi/4",
        "12*atan(1/18) + 8*atan(1/57) - 5*atan(1/239) - pi/4",
        "log(1208925819660808663073173) - log(1099511627791) - log(1099511627803)",
        "conj(log(10^24 + i)) - log(10^24 - i)",
        "atan(1/10^24) + atan(10^24) - pi/2",
        "exp(log(1001)/3)^3 - 1001" };
    const char * rads[6] = {
        "sqrt(12) - 2*sqrt(3)",
        "sqrt(6)*sqrt(10)*sqrt(15) - 30",
        "sqrt(1208925819660808663073173) - sqrt(1099511627791)*sqrt(1099511627803)",
        "12^(1/3)*18^(1/3) - 6",
        "sqrt(-12)^2 + 12",
        "sqrt(3/8)*sqrt(6) - 3/2" };
    const char * exps[5] = {
        "exp(sqrt(2) + sqrt(3)) - exp(sqrt(2))*exp(sqrt(3))",
        "log(exp(sqrt(2) + 5*i)) - sqrt(2) - 5*i + 2*pi*i",
        "log(3*exp(sqrt(2))/exp(sqrt(3) + 7*i)) - log(3) - sqrt(2) + sqrt(3) + 7*i - 2*pi*i",
        "cos(sqrt(2) + sqrt(3)) - cos(sqrt(2))*cos(sqrt(3)) + sin(sqrt(2))*sin(sqrt(3))",
        "exp(1 + pi + pi*i/3) - exp(1)*exp(pi)*(1 + sqrt(-3))/2" };
    gr_ctx_t K;
    gr_ptr x;
    slong mode, i;

    for (mode = 0; mode <= 3; mode++)
    {
        for (i = 0; i < 8; i++)
        {
            gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
            GR_MUST_SUCCEED(tca_ctx_set_option(K, GR_TOWER_OPT_LOG_FACTOR, mode));
            GR_TMP_INIT(x, K);
            if (gr_set_str(x, logs[i], K) != GR_SUCCESS || gr_is_zero(x, K) != T_TRUE)
                flint_throw(FLINT_TEST_FAIL, "log_factor = %wd, identity %wd\n", mode, i);
            GR_TMP_CLEAR(x, K);
            gr_ctx_clear(K);
        }

        for (i = 0; i < 6; i++)
        {
            gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
            GR_MUST_SUCCEED(tca_ctx_set_option(K, GR_TOWER_OPT_RADICAL_FACTOR, mode));
            GR_TMP_INIT(x, K);
            if (gr_set_str(x, rads[i], K) != GR_SUCCESS || gr_is_zero(x, K) != T_TRUE)
                flint_throw(FLINT_TEST_FAIL, "radical_factor = %wd, identity %wd\n", mode, i);
            GR_TMP_CLEAR(x, K);
            gr_ctx_clear(K);
        }
    }

    for (mode = 0; mode <= 1; mode++)
    {
        for (i = 0; i < 5; i++)
        {
            gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
            GR_MUST_SUCCEED(tca_ctx_set_option(K, GR_TOWER_OPT_EXP_SPLIT, mode));
            GR_TMP_INIT(x, K);
            if (gr_set_str(x, exps[i], K) != GR_SUCCESS || gr_is_zero(x, K) != T_TRUE)
                flint_throw(FLINT_TEST_FAIL, "exp_split = %wd, identity %wd\n", mode, i);
            GR_TMP_CLEAR(x, K);
            gr_ctx_clear(K);
        }
    }

    /* the values of the options are checked */
    gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
    if (tca_ctx_set_option(K, GR_TOWER_OPT_LOG_FACTOR, 4) != GR_DOMAIN ||
        tca_ctx_set_option(K, GR_TOWER_OPT_EXP_SPLIT, 2) != GR_DOMAIN ||
        tca_ctx_get_option(K, GR_TOWER_OPT_LOG_FACTOR) != GR_TOWER_FACTOR_PARTIAL ||
        tca_ctx_get_option(K, GR_TOWER_OPT_RADICAL_FACTOR) != GR_TOWER_FACTOR_PARTIAL)
        flint_throw(FLINT_TEST_FAIL, "values of the generator options\n");
    gr_ctx_clear(K);
}

/* Signs and comparisons of real and imaginary parts and of absolute
   values (gr_sgn_re, gr_cmp_re, gr_cmpabs_re, their counterparts for
   the imaginary part, gr_cmpabs): pairs with known answers, among them
   equal parts of numbers in different towers, parts which are zero by
   the conjugation map, and differences below 64 bits; then random
   elements against enclosures and against the comparison of the parts
   computed explicitly. Also log Gamma next to its cut, where the
   relation search meets near-relations, and the precision limit of
   elements with large coefficients. */
static void
check_cmp_parts(gr_ctx_t QQ, flint_rand_t state)
{
    gr_ctx_t K, R;
    gr_ptr x, y, z, w;
    acb_t u, v;
    arb_t a, b;
    slong i, j, iter;
    int c[5], s[2];
    /* x, y: cmp_re, cmp_im, cmpabs_re, cmpabs_im, cmpabs */
    const char * pairs[13][2] = {
        { "pi + i*exp(1)", "exp(1) - i*pi" },
        { "exp(3*i/4)", "conj(exp(3*i/4))" },
        { "cos(1) + i*sin(1)", "exp(i)" },
        { "sqrt(2) + sqrt(3)", "sqrt(5 + 2*sqrt(6))" },
        { "i*(sqrt(2) + sqrt(3))", "-i*sqrt(5 + 2*sqrt(6))" },
        { "exp(i*sqrt(2)) + 1/exp(i*sqrt(2))", "2*cos(sqrt(2))" },
        { "1 + i/10^30", "1" },
        { "exp(i*pi/5)", "exp(3*i*pi/5)" },
        { "(3 + 4*i)/5", "exp(i)" },
        { "-sqrt(2)", "exp(log(2)/2)" },
        { "gamma(1/2)^2 * i", "pi" },
        { "log(-1 - i/10^30)", "-i*pi" },
        { "atan(1/10^28) + i*exp(-267)", "exp(-267) + i*atan(1/10^28)" } };
    const int want[13][5] = {
        { 1, 1, 1, -1, 0 }, { 0, 1, 0, 0, 0 }, { 0, 0, 0, 0, 0 }, { 0, 0, 0, 0, 0 },
        { 0, 1, 0, 0, 0 }, { 0, 0, 0, 0, 0 }, { 0, 1, 0, 1, 1 }, { 1, -1, 1, -1, 0 },
        { 1, -1, 1, -1, 0 }, { -1, 0, 0, 0, 0 }, { -1, 1, -1, 1, 0 }, { 1, 1, 1, -1, -1 },
        { 1, -1, 1, -1, 0 } };
    /* x: sgn_re, sgn_im */
    const char * sg[8] = {
        "exp(i*sqrt(2))", "exp(i*sqrt(2)) + 1/exp(i*sqrt(2))", "exp(i*sqrt(2)) - 1/exp(i*sqrt(2))",
        "i*(sqrt(2) + sqrt(3)) - i*sqrt(5 + 2*sqrt(6))", "atan(1/10^28) - i*atan(1/10^28)",
        "cos(3/4) + sin(5/7)*cos(1/3)", "i*log((3 + 4*i)/5)", "exp(-267) - 1/10^116 + i*(exp(-267) - 1/10^115)" };
    const int sgw[8][2] = { { 1, 1 }, { 1, 0 }, { 0, 1 }, { 0, 0 }, { 1, -1 }, { 1, 0 }, { -1, 0 }, { 1, -1 } };
    const char * gens[8] = { "exp(3*i/4)", "exp(i*sqrt(2))", "log((3 + 4*i)/5)", "sqrt(-2 - cos(1))",
        "i", "exp(sqrt(2))", "exp(2*pi*i/7)", "pi" };
    gr_method_binary_op_get_int cmpf[5] = { (gr_method_binary_op_get_int) gr_cmp_re, (gr_method_binary_op_get_int) gr_cmp_im,
        (gr_method_binary_op_get_int) gr_cmpabs_re, (gr_method_binary_op_get_int) gr_cmpabs_im, (gr_method_binary_op_get_int) gr_cmpabs };

    gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
    GR_TMP_INIT4(x, y, z, w, K);
    acb_init(u);
    acb_init(v);
    arb_init(a);
    arb_init(b);

    for (i = 0; i < 13; i++)
    {
        GR_MUST_SUCCEED(gr_set_str(x, pairs[i][0], K));
        GR_MUST_SUCCEED(gr_set_str(y, pairs[i][1], K));
        for (j = 0; j < 5; j++)
        {
            if (cmpf[j](c + j, x, y, K) != GR_SUCCESS || c[j] != want[i][j])
                flint_throw(FLINT_TEST_FAIL, "comparison of parts: pair %wd, function %wd\n", i, j);
            if (cmpf[j](c + j, y, x, K) != GR_SUCCESS || c[j] != -want[i][j])
                flint_throw(FLINT_TEST_FAIL, "comparison of parts: pair %wd reversed, function %wd\n", i, j);
        }
    }

    for (i = 0; i < 8; i++)
    {
        GR_MUST_SUCCEED(gr_set_str(x, sg[i], K));
        if (gr_sgn_re(s, x, K) != GR_SUCCESS || gr_sgn_im(s + 1, x, K) != GR_SUCCESS || s[0] != sgw[i][0] || s[1] != sgw[i][1])
            flint_throw(FLINT_TEST_FAIL, "signs of parts: element %wd\n", i);
        /* csgn */
        GR_MUST_SUCCEED(gr_csgn(y, x, K));
        GR_MUST_SUCCEED(gr_set_si(z, s[0] ? s[0] : s[1], K));
        if (gr_equal(y, z, K) != T_TRUE)
            flint_throw(FLINT_TEST_FAIL, "csgn: element %wd\n", i);
    }

    /* random elements: against enclosures at 256 bits where they
       decide, and against the comparison of the parts and absolute
       values computed as elements */
    for (iter = 0; iter < 60 * flint_test_multiplier(); iter++)
    {
        gr_ptr P[2];
        gr_ptr re[2], im;
        P[0] = x;
        P[1] = y;
        for (j = 0; j < 2; j++)
        {
            slong terms = 1 + n_randint(state, 3), t;
            GR_MUST_SUCCEED(gr_zero(P[j], K));
            for (t = 0; t < terms; t++)
            {
                slong f, nf = 1 + n_randint(state, 2);
                GR_MUST_SUCCEED(gr_set_si(z, (slong) n_randint(state, 7) - 3, K));
                for (f = 0; f < nf; f++)
                {
                    GR_MUST_SUCCEED(gr_set_str(w, gens[n_randint(state, 8)], K));
                    GR_MUST_SUCCEED(gr_pow_si(w, w, (slong) n_randint(state, 5) - 2, K));
                    GR_MUST_SUCCEED(gr_mul(z, z, w, K));
                }
                GR_MUST_SUCCEED(gr_add(P[j], P[j], z, K));
            }
        }
        /* (related pairs: conjugates, negatives, equal real parts) */
        switch (n_randint(state, 6))
        {
            case 0: GR_MUST_SUCCEED(gr_conj(y, x, K)); break;
            case 1: GR_MUST_SUCCEED(gr_neg(y, x, K)); break;
            case 2: GR_MUST_SUCCEED(gr_conj(z, y, K)); GR_MUST_SUCCEED(gr_sub(z, y, z, K)); GR_MUST_SUCCEED(gr_add(y, x, z, K)); break;
            case 3: GR_MUST_SUCCEED(gr_i(z, K)); GR_MUST_SUCCEED(gr_mul(y, x, z, K)); break;
            default: break;
        }

        GR_MUST_SUCCEED(tca_get_acb(u, x, 256, K));
        GR_MUST_SUCCEED(tca_get_acb(v, y, 256, K));

        for (j = 0; j < 5; j++)
        {
            if (cmpf[j](c + j, x, y, K) != GR_SUCCESS)
                flint_throw(FLINT_TEST_FAIL, "comparison of parts: random pair, function %wd undecided (iteration %wd)\n", j, iter);
            if (j == 4)
            {
                acb_abs(a, u, 256);
                acb_abs(b, v, 256);
            }
            else
            {
                arb_set(a, (j & 1) ? acb_imagref(u) : acb_realref(u));
                arb_set(b, (j & 1) ? acb_imagref(v) : acb_realref(v));
                if (j >= 2)
                {
                    arb_abs(a, a);
                    arb_abs(b, b);
                }
            }
            if ((arb_lt(a, b) && c[j] != -1) || (arb_gt(a, b) && c[j] != 1) || (c[j] == 0 && !arb_overlaps(a, b)))
                flint_throw(FLINT_TEST_FAIL, "comparison of parts: random pair, function %wd against the enclosures (iteration %wd)\n", j, iter);
        }

        if (gr_sgn_re(s, x, K) != GR_SUCCESS || gr_sgn_im(s + 1, x, K) != GR_SUCCESS)
            flint_throw(FLINT_TEST_FAIL, "signs of parts: random element undecided (iteration %wd)\n", iter);
        if ((arb_is_positive(acb_realref(u)) && s[0] != 1) || (arb_is_negative(acb_realref(u)) && s[0] != -1) ||
            (arb_is_positive(acb_imagref(u)) && s[1] != 1) || (arb_is_negative(acb_imagref(u)) && s[1] != -1))
            flint_throw(FLINT_TEST_FAIL, "signs of parts: random element against the enclosure (iteration %wd)\n", iter);

        /* the long way: Re, Im and |.| as elements, then gr_cmp */
        if (iter % 4 == 0)
        {
            int d;
            GR_TMP_INIT3(re[0], re[1], im, K);
            GR_MUST_SUCCEED(gr_re(re[0], x, K));
            GR_MUST_SUCCEED(gr_re(re[1], y, K));
            if (gr_cmp(&d, re[0], re[1], K) != GR_SUCCESS || d != c[0])
                flint_throw(FLINT_TEST_FAIL, "comparison of parts: cmp_re against cmp(re, re) (iteration %wd)\n", iter);
            if (gr_cmpabs(&d, re[0], re[1], K) != GR_SUCCESS || d != c[2])
                flint_throw(FLINT_TEST_FAIL, "comparison of parts: cmpabs_re against cmpabs(re, re) (iteration %wd)\n", iter);
            GR_MUST_SUCCEED(gr_im(re[0], x, K));
            GR_MUST_SUCCEED(gr_im(re[1], y, K));
            if (gr_cmp(&d, re[0], re[1], K) != GR_SUCCESS || d != c[1])
                flint_throw(FLINT_TEST_FAIL, "comparison of parts: cmp_im against cmp(im, im) (iteration %wd)\n", iter);
            if (gr_cmpabs(&d, re[0], re[1], K) != GR_SUCCESS || d != c[3])
                flint_throw(FLINT_TEST_FAIL, "comparison of parts: cmpabs_im against cmpabs(im, im) (iteration %wd)\n", iter);
            GR_MUST_SUCCEED(gr_set_si(im, 0, K));
            if (gr_cmp(&d, re[0], im, K) != GR_SUCCESS || d != s[1])
                flint_throw(FLINT_TEST_FAIL, "signs of parts: sgn_im against cmp(im, 0) (iteration %wd)\n", iter);
            if ((gr_is_real(x, K) == T_TRUE) != (s[1] == 0))
                flint_throw(FLINT_TEST_FAIL, "signs of parts: sgn_im against is_real (iteration %wd)\n", iter);
            GR_TMP_CLEAR3(re[0], re[1], im, K);
        }
    }

    /* log Gamma next to its cut: z = log Gamma(w) for Im(w) below 64
       bits. log(v) and its conjugate + 2 pi i are a near-relation there
       (it must not hide exp(conj z) = Gamma(conj w)), and the argument
       of the logarithm in conj(z) has no finite enclosure below 400
       bits for Im(w) = exp(-267) */
    {
        const char * imw[4] = { "1/10^19", "exp(-267)", "exp(-1000)", "atan(1/10^19)" };
        const slong rew[4] = { -7, -3, -7, -7 };
        const ulong red[4] = { 3, 1, 3, 3 };

        for (i = 0; i < 4; i++)
        {
            GR_MUST_SUCCEED(gr_set_str(x, imw[i], K));
            GR_MUST_SUCCEED(gr_i(y, K));
            GR_MUST_SUCCEED(gr_mul(x, x, y, K));
            GR_MUST_SUCCEED(gr_set_si(y, rew[i], K));
            GR_MUST_SUCCEED(gr_div_ui(y, y, red[i], K));
            GR_MUST_SUCCEED(gr_add(w, x, y, K));     /* w */
            GR_MUST_SUCCEED(gr_lgamma(x, w, K));     /* z */
            GR_MUST_SUCCEED(gr_conj(y, x, K));
            GR_MUST_SUCCEED(gr_conj(z, y, K));
            if (gr_equal(z, x, K) != T_TRUE)
                flint_throw(FLINT_TEST_FAIL, "log Gamma next to its cut: conj(conj(z)), case %wd\n", i);
            /* exp(conj(z)) = Gamma(conj(w)) */
            GR_MUST_SUCCEED(gr_exp(z, y, K));
            GR_MUST_SUCCEED(gr_conj(y, w, K));
            GR_MUST_SUCCEED(gr_gamma(y, y, K));
            if (gr_equal(z, y, K) != T_TRUE)
                flint_throw(FLINT_TEST_FAIL, "log Gamma next to its cut: exp(conj(z)), case %wd\n", i);
            /* Im(z) < -pi (w is above the axis, between two poles) */
            GR_MUST_SUCCEED(gr_pi(y, K));
            GR_MUST_SUCCEED(gr_i(z, K));
            GR_MUST_SUCCEED(gr_mul(y, y, z, K));
            GR_MUST_SUCCEED(gr_neg(y, y, K));
            if (gr_cmp_im(c, x, y, K) != GR_SUCCESS || c[0] != -1 || gr_sgn_im(s, x, K) != GR_SUCCESS || s[0] != -1)
                flint_throw(FLINT_TEST_FAIL, "log Gamma next to its cut: Im(z), case %wd\n", i);
            /* |exp(z)| = exp(Re(z)) */
            if (i < 3)
            {
                GR_MUST_SUCCEED(gr_exp(y, x, K));
                GR_MUST_SUCCEED(gr_abs(y, y, K));
                GR_MUST_SUCCEED(gr_re(z, x, K));
                GR_MUST_SUCCEED(gr_exp(z, z, K));
                if (gr_equal(y, z, K) != T_TRUE)
                    flint_throw(FLINT_TEST_FAIL, "log Gamma next to its cut: |exp(z)|, case %wd\n", i);
            }
        }
    }

    /* a dense trigonometric polynomial with a value of 2^(-165) and
       coefficients of 160 bits: separated from zero numerically, by the
       precision limit of the element (512 bits) */
    {
        GR_MUST_SUCCEED(gr_set_str(x, "(cos(1) + cos(sqrt(2)) + cos(log(2)) - 1611317690076/1099511627776)^4", K));
        if (_tca_prec_limit(x, K) < 200 || gr_is_zero(x, K) != T_FALSE || gr_sgn_re(s, x, K) != GR_SUCCESS || s[0] != 1)
            flint_throw(FLINT_TEST_FAIL, "precision limit: dense trigonometric polynomial\n");
        GR_MUST_SUCCEED(gr_set_str(y, "cos(1) + 3*cos(sqrt(2)) - 2", K));
        if (_tca_prec_limit(y, K) > 128)
            flint_throw(FLINT_TEST_FAIL, "precision limit: small element\n");
    }

    GR_TMP_CLEAR4(x, y, z, w, K);
    gr_ctx_clear(K);

    /* the rounding functions act on the real part: arguments which are
       not real, with real parts at, next to and away from the jumps (the
       integers; the half-integers for the nearest integer, ties to even) */
    {
        const char * arg[16] = {
            "5/2 + i*sqrt(2)", "7/2 + i*pi", "-5/2 - i", "-1/2 + i*sqrt(3)",
            "(sqrt(2) + sqrt(3))^2 - 2*sqrt(6) + i*pi",
            "(sqrt(2) + sqrt(3))^2 - 2*sqrt(6) - 9/2 + i*exp(1)",
            "3 - exp(-1000) + i*log(2)", "-3 + exp(-1000) - i*log(2)",
            "exp(i*pi/5)*exp(-i*pi/5)*7/2 + i*zeta(3)",
            "3/2 + exp(-800) + i", "5/2 - exp(-800) + i",
            "exp(-900) + i", "-exp(-900) + i",
            "exp(pi*sqrt(163)) + i*pi",
            "-exp(1000)/exp(1000) + i/3",
            "atan(1)*4/pi*5/2 - i*sqrt(5)" };
        /* floor, ceil, trunc, nint */
        const char * val[16][4] = {
            { "2", "3", "2", "2" }, { "3", "4", "3", "4" }, { "-3", "-2", "-2", "-2" }, { "-1", "0", "0", "0" },
            { "5", "5", "5", "5" }, { "0", "1", "0", "0" },
            { "2", "3", "2", "3" }, { "-3", "-2", "-2", "-3" },
            { "3", "4", "3", "4" },
            { "1", "2", "1", "2" }, { "2", "3", "2", "2" },
            { "0", "1", "0", "0" }, { "-1", "0", "0", "0" },
            { "262537412640768743", "262537412640768744", "262537412640768743", "262537412640768744" },
            { "-1", "-1", "-1", "-1" },
            { "2", "3", "2", "2" } };
        gr_method_unary_op rnd[4] = { (gr_method_unary_op) gr_floor, (gr_method_unary_op) gr_ceil,
                                      (gr_method_unary_op) gr_trunc, (gr_method_unary_op) gr_nint };
        fmpz_t n, e;

        fmpz_init(n);
        fmpz_init(e);
        for (i = 0; i < 16; i++)
        {
            for (j = 0; j < 4; j++)
            {
                gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
                GR_TMP_INIT2(x, y, K);
                GR_MUST_SUCCEED(gr_set_str(x, arg[i], K));
                fmpz_set_str(e, val[i][j], 10);
                if (rnd[j](y, x, K) != GR_SUCCESS || gr_get_fmpz(n, y, K) != GR_SUCCESS || !fmpz_equal(n, e))
                    flint_throw(FLINT_TEST_FAIL, "rounding of the real part: argument %wd, function %wd\n", i, j);
                GR_TMP_CLEAR2(x, y, K);
                gr_ctx_clear(K);
            }
        }
        fmpz_clear(n);
        fmpz_clear(e);
    }

    /* a real field: the imaginary parts are zero */
    gr_ctx_init_tca(R, QQ, GR_TOWER_MERGE_EXPRESS | TCA_REAL);
    GR_TMP_INIT2(x, y, R);
    GR_MUST_SUCCEED(gr_set_str(x, "-sqrt(2) - sqrt(3)", R));
    GR_MUST_SUCCEED(gr_set_str(y, "pi", R));
    for (j = 0; j < 5; j++)
    {
        const int wr[5] = { -1, 0, 1, 0, 1 };
        if (cmpf[j](c + j, x, y, R) != GR_SUCCESS || c[j] != wr[j])
            flint_throw(FLINT_TEST_FAIL, "comparison of parts: real field, function %wd\n", j);
    }
    if (gr_sgn_re(s, x, R) != GR_SUCCESS || gr_sgn_im(s + 1, x, R) != GR_SUCCESS || s[0] != -1 || s[1] != 0 || gr_is_real(x, R) != T_TRUE)
        flint_throw(FLINT_TEST_FAIL, "signs of parts: real field\n");
    GR_TMP_CLEAR2(x, y, R);
    gr_ctx_clear(R);

    acb_clear(u);
    acb_clear(v);
    arb_clear(a);
    arb_clear(b);
}

TEST_FUNCTION_START(tca_arith, state)
{
    gr_ctx_t QQ, K, QQbar;
    slong iter;

    gr_ctx_init_fmpq(QQ);
    gr_ctx_init_complex_qqbar(QQbar);

    check_large_denominators(QQ);
    check_linear_root(QQ);
    check_conj_on_cut(QQ);
    check_complex_parts(QQ);
    check_conj_map(QQ, state);
    check_cmp_parts(QQ, state);
    check_generator_options(QQ);

    /* Generic ring tests, with and without express-on-merge */
    gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
    gr_test_ring(K, 5 * flint_test_multiplier(), GR_TEST_ALWAYS_ABLE);
    gr_ctx_clear(K);

    gr_ctx_init_tca(K, QQ, 0);
    gr_test_ring(K, 5 * flint_test_multiplier(), GR_TEST_ALWAYS_ABLE);
    gr_ctx_clear(K);

    /* Square roots: sqrt(2) sqrt(3) == sqrt(6), sqrt(4) == 2, sqrt(8) == 2 sqrt(2),
       and the towers involved. */
    {
        gr_ptr a, b, c, d, e;
        gr_tower_struct * T;
        slong level;

        gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
        GR_TMP_INIT5(a, b, c, d, e, K);

        GR_MUST_SUCCEED(gr_set_ui(a, 2, K));
        GR_MUST_SUCCEED(gr_sqrt(a, a, K));
        GR_MUST_SUCCEED(gr_set_ui(b, 3, K));
        GR_MUST_SUCCEED(gr_sqrt(b, b, K));
        GR_MUST_SUCCEED(gr_set_ui(c, 6, K));
        GR_MUST_SUCCEED(gr_sqrt(c, c, K));
        GR_MUST_SUCCEED(gr_mul(d, a, b, K));

        if (gr_equal(c, d, K) != T_TRUE)
        {
            flint_printf("FAIL: sqrt(2) sqrt(3) != sqrt(6)\n");
            gr_println(c, K); gr_println(d, K);
            flint_abort();
        }

        GR_MUST_SUCCEED(gr_set_ui(e, 4, K));
        GR_MUST_SUCCEED(gr_sqrt(e, e, K));
        tca_get_tower(&level, e, K);
        if (level != 0 || gr_sub_ui(e, e, 2, K) != GR_SUCCESS || gr_is_zero(e, K) != T_TRUE)
        {
            flint_printf("FAIL: sqrt(4)\n");
            gr_println(e, K);
            flint_abort();
        }

        /* sqrt(8) computed from an element in the tower of sqrt(2) should be expressed */
        GR_MUST_SUCCEED(gr_mul_ui(e, a, 4, K));    /* 4 sqrt(2) */
        GR_MUST_SUCCEED(gr_sqr(e, e, K));           /* 32 */
        GR_MUST_SUCCEED(gr_sqrt(e, e, K));          /* sqrt(32) = 4 sqrt(2), a rational so a new tower */
        GR_MUST_SUCCEED(gr_mul_ui(d, a, 4, K));
        if (gr_equal(e, d, K) != T_TRUE)
        {
            flint_printf("FAIL: sqrt(32) != 4 sqrt(2)\n");
            flint_abort();
        }

        /* sqrt(2 + sqrt(2)) then squared */
        GR_MUST_SUCCEED(gr_add_ui(e, a, 2, K));
        GR_MUST_SUCCEED(gr_sqrt(e, e, K));
        T = tca_get_tower(&level, e, K);
        if (level != 2 || gr_tower_degree(T) != 4)
        {
            flint_printf("FAIL: tower of sqrt(2 + sqrt(2))\n");
            gr_tower_print(T);
            flint_abort();
        }
        GR_MUST_SUCCEED(gr_sqr(e, e, K));
        GR_MUST_SUCCEED(gr_sub_ui(e, e, 2, K));
        if (gr_equal(e, a, K) != T_TRUE)
        {
            flint_printf("FAIL: sqrt(2 + sqrt(2))^2 - 2 != sqrt(2)\n");
            flint_abort();
        }
        tca_get_tower(&level, e, K);
        if (level != 1)
        {
            flint_printf("FAIL: expected shrink to level 1, got %wd\n", level);
            flint_abort();
        }

        GR_TMP_CLEAR5(a, b, c, d, e, K);
        gr_ctx_clear(K);
    }

    /* Random expressions compared against qqbar arithmetic */
    for (iter = 0; iter < 10 * flint_test_multiplier(); iter++)
    {
        qqbar_t x, y, z, w;
        gr_ptr a, b, c;
        int flags = n_randint(state, 2) ? GR_TOWER_MERGE_EXPRESS : 0;

        gr_ctx_init_tca(K, QQ, flags);
        qqbar_init(x); qqbar_init(y); qqbar_init(z); qqbar_init(w);
        GR_TMP_INIT3(a, b, c, K);

        qqbar_randtest(x, state, 1 + n_randint(state, 3), 6);
        qqbar_randtest(y, state, 1 + n_randint(state, 3), 6);

        GR_MUST_SUCCEED(gr_set_other(a, x, QQbar, K));
        GR_MUST_SUCCEED(gr_set_other(b, y, QQbar, K));

        /* c = (a + 1)^2 * b - a / (b^2 + 1) */
        GR_MUST_SUCCEED(gr_add_ui(c, a, 1, K));
        GR_MUST_SUCCEED(gr_sqr(c, c, K));
        GR_MUST_SUCCEED(gr_mul(c, c, b, K));
        {
            gr_ptr t;
            GR_TMP_INIT(t, K);
            GR_MUST_SUCCEED(gr_sqr(t, b, K));
            GR_MUST_SUCCEED(gr_add_ui(t, t, 1, K));
            if (gr_is_zero(t, K) == T_TRUE)   /* y = +/- i */
                GR_MUST_SUCCEED(gr_one(t, K));
            GR_MUST_SUCCEED(gr_div(t, a, t, K));
            GR_MUST_SUCCEED(gr_sub(c, c, t, K));
            GR_TMP_CLEAR(t, K);
        }

        qqbar_add_ui(z, x, 1);
        qqbar_pow_ui(z, z, 2);
        qqbar_mul(z, z, y);
        qqbar_pow_ui(w, y, 2);
        qqbar_add_ui(w, w, 1);
        if (qqbar_is_zero(w))
            qqbar_one(w);
        qqbar_div(w, x, w);
        qqbar_sub(z, z, w);

        GR_MUST_SUCCEED(tca_get_qqbar(w, c, K));
        if (!qqbar_equal(z, w))
        {
            flint_printf("FAIL: tca arithmetic vs qqbar\n");
            qqbar_print(z); flint_printf("\n");
            qqbar_print(w); flint_printf("\n");
            flint_abort();
        }

        /* and equality with an independently constructed copy of the same number */
        GR_MUST_SUCCEED(gr_set_other(a, z, QQbar, K));
        if (gr_equal(a, c, K) != T_TRUE)
        {
            flint_printf("FAIL: equality across towers\n");
            gr_println(a, K); gr_println(c, K);
            flint_abort();
        }

        GR_TMP_CLEAR3(a, b, c, K);
        qqbar_clear(x); qqbar_clear(y); qqbar_clear(z); qqbar_clear(w);
        gr_ctx_clear(K);
    }

    /* Transcendental functions: identities which hold in the field of
       rational functions of the generators, numerical separation, and
       identities requiring the relation search. */
    {
        gr_ctx_t K;
        gr_ptr e, p, s, t, u;
        acb_t z, w;

        acb_init(z);
        acb_init(w);
        gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
        GR_TMP_INIT5(e, p, s, t, u, K);

        GR_MUST_SUCCEED(gr_one(e, K));
        GR_MUST_SUCCEED(gr_exp(e, e, K));           /* e */
        GR_MUST_SUCCEED(gr_pi(p, K));               /* pi */
        GR_MUST_SUCCEED(gr_set_ui(s, 2, K));
        GR_MUST_SUCCEED(gr_sqrt(s, s, K));          /* sqrt(2) */

        /* (pi + e)^2 - pi^2 - 2 pi e == e^2 */
        GR_MUST_SUCCEED(gr_add(t, p, e, K));
        GR_MUST_SUCCEED(gr_sqr(t, t, K));
        GR_MUST_SUCCEED(gr_sqr(u, p, K));
        GR_MUST_SUCCEED(gr_sub(t, t, u, K));
        GR_MUST_SUCCEED(gr_mul(u, p, e, K));
        GR_MUST_SUCCEED(gr_mul_ui(u, u, 2, K));
        GR_MUST_SUCCEED(gr_sub(t, t, u, K));
        GR_MUST_SUCCEED(gr_sqr(u, e, K));
        if (gr_equal(t, u, K) != T_TRUE)
        {
            flint_printf("FAIL: (pi + e)^2\n");
            gr_println(t, K); gr_println(u, K);
            flint_abort();
        }

        /* exp(sqrt(2)) exp(-sqrt(2)) = 1: an identity requiring a relation
           between two generators */
        GR_MUST_SUCCEED(gr_exp(t, s, K));
        GR_MUST_SUCCEED(gr_neg(u, s, K));
        GR_MUST_SUCCEED(gr_exp(u, u, K));
        GR_MUST_SUCCEED(gr_mul(t, t, u, K));
        GR_MUST_SUCCEED(gr_sub_ui(t, t, 1, K));
        if (gr_is_zero(t, K) != T_TRUE)
        {
            flint_printf("FAIL: exp(s2) exp(-s2) - 1\n");
            flint_abort();
        }

        /* the same argument gives the same generator */
        GR_MUST_SUCCEED(gr_exp(t, s, K));
        GR_MUST_SUCCEED(gr_exp(u, s, K));
        if (gr_equal(t, u, K) != T_TRUE)
        {
            flint_printf("FAIL: exp(s2) == exp(s2)\n");
            flint_abort();
        }
        GR_MUST_SUCCEED(gr_one(t, K));
        GR_MUST_SUCCEED(gr_exp(t, t, K));
        if (gr_equal(t, e, K) != T_TRUE)
        {
            flint_printf("FAIL: exp(1) == exp(1)\n");
            flint_abort();
        }

        /* exp(0) = 1, log(1) = 0, log(0) fails */
        GR_MUST_SUCCEED(gr_zero(t, K));
        GR_MUST_SUCCEED(gr_exp(t, t, K));
        if (gr_is_one(t, K) != T_TRUE)
        {
            flint_printf("FAIL: exp(0)\n");
            flint_abort();
        }
        GR_MUST_SUCCEED(gr_one(t, K));
        GR_MUST_SUCCEED(gr_log(t, t, K));
        if (gr_is_zero(t, K) != T_TRUE)
        {
            flint_printf("FAIL: log(1)\n");
            flint_abort();
        }
        GR_MUST_SUCCEED(gr_zero(t, K));
        if (gr_log(t, t, K) != GR_DOMAIN)
        {
            flint_printf("FAIL: log(0)\n");
            flint_abort();
        }

        /* numerical separation: e^2 != exp(3), and division by pi - e */
        GR_MUST_SUCCEED(gr_sqr(t, e, K));
        GR_MUST_SUCCEED(gr_set_ui(u, 3, K));
        GR_MUST_SUCCEED(gr_exp(u, u, K));
        if (gr_equal(t, u, K) != T_FALSE)
        {
            flint_printf("FAIL: e^2 != exp(3)\n");
            flint_abort();
        }
        GR_MUST_SUCCEED(gr_sub(t, p, e, K));
        GR_MUST_SUCCEED(gr_inv(t, t, K));
        GR_MUST_SUCCEED(tca_get_acb(z, t, 64, K));
        acb_const_pi(w, 64);
        {
            acb_t ee;
            acb_init(ee);
            acb_one(ee); acb_exp(ee, ee, 64);
            acb_sub(w, w, ee, 64);
            acb_inv(w, w, 64);
            acb_clear(ee);
        }
        if (!acb_overlaps(z, w))
        {
            flint_printf("FAIL: 1/(pi - e)\n");
            flint_abort();
        }

        /* log(e + 1) + log(pi) - log(pi (e + 1)) = 0 */
        GR_MUST_SUCCEED(gr_add_ui(t, e, 1, K));
        GR_MUST_SUCCEED(gr_log(t, t, K));
        GR_MUST_SUCCEED(gr_log(u, p, K));
        GR_MUST_SUCCEED(gr_add(t, t, u, K));
        GR_MUST_SUCCEED(gr_add_ui(u, e, 1, K));
        GR_MUST_SUCCEED(gr_mul(u, u, p, K));
        GR_MUST_SUCCEED(gr_log(u, u, K));
        GR_MUST_SUCCEED(gr_sub(t, t, u, K));
        if (gr_is_zero(t, K) != T_TRUE)
        {
            flint_printf("FAIL: log(e+1) + log(pi) - log(pi(e+1))\n");
            flint_abort();
        }

        /* log(e + e^2) - 1 - log(1 + e) = 0 */
        GR_MUST_SUCCEED(gr_sqr(t, e, K));
        GR_MUST_SUCCEED(gr_add(t, t, e, K));
        GR_MUST_SUCCEED(gr_log(t, t, K));
        GR_MUST_SUCCEED(gr_sub_ui(t, t, 1, K));
        GR_MUST_SUCCEED(gr_add_ui(u, e, 1, K));
        GR_MUST_SUCCEED(gr_log(u, u, K));
        GR_MUST_SUCCEED(gr_sub(t, t, u, K));
        if (gr_is_zero(t, K) != T_TRUE)
        {
            flint_printf("FAIL: log(e + e^2) - 1 - log(1 + e)\n");
            flint_abort();
        }

        /* exp(1/2) exp(1/3) = exp(5/6) */
        {
            fmpq_t q;
            fmpq_init(q);
            fmpq_set_si(q, 1, 2);
            GR_MUST_SUCCEED(gr_set_fmpq(t, q, K));
            GR_MUST_SUCCEED(gr_exp(t, t, K));
            fmpq_set_si(q, 1, 3);
            GR_MUST_SUCCEED(gr_set_fmpq(u, q, K));
            GR_MUST_SUCCEED(gr_exp(u, u, K));
            GR_MUST_SUCCEED(gr_mul(t, t, u, K));
            fmpq_set_si(q, 5, 6);
            GR_MUST_SUCCEED(gr_set_fmpq(u, q, K));
            GR_MUST_SUCCEED(gr_exp(u, u, K));
            if (gr_equal(t, u, K) != T_TRUE)
            {
                flint_printf("FAIL: exp(1/2) exp(1/3) = exp(5/6)\n");
                flint_abort();
            }
            fmpq_clear(q);
        }

        /* 3^(log 2 / log 3) = exp((log 2 / log 3) log 3) = 2 */
        GR_MUST_SUCCEED(gr_set_ui(t, 2, K));
        GR_MUST_SUCCEED(gr_log(t, t, K));
        GR_MUST_SUCCEED(gr_set_ui(u, 3, K));
        GR_MUST_SUCCEED(gr_log(u, u, K));
        GR_MUST_SUCCEED(gr_div(t, t, u, K));
        GR_MUST_SUCCEED(gr_mul(t, t, u, K));
        GR_MUST_SUCCEED(gr_exp(t, t, K));
        GR_MUST_SUCCEED(gr_sub_ui(t, t, 2, K));
        if (gr_is_zero(t, K) != T_TRUE)
        {
            flint_printf("FAIL: 3^(log2/log3) = 2\n");
            flint_abort();
        }

        /* exp(pi i) + 1 = 0 and log(-1) = pi i */
        {
            gr_ptr im;
            GR_TMP_INIT(im, K);
            GR_MUST_SUCCEED(gr_set_si(im, -1, K));
            GR_MUST_SUCCEED(gr_sqrt(im, im, K));
            GR_MUST_SUCCEED(gr_mul(t, p, im, K));
            GR_MUST_SUCCEED(gr_exp(u, t, K));
            GR_MUST_SUCCEED(gr_add_ui(u, u, 1, K));
            if (gr_is_zero(u, K) != T_TRUE)
            {
                flint_printf("FAIL: exp(pi i) + 1 = 0\n");
                flint_abort();
            }
            GR_MUST_SUCCEED(gr_set_si(u, -1, K));
            GR_MUST_SUCCEED(gr_log(u, u, K));
            if (gr_equal(u, t, K) != T_TRUE)
            {
                flint_printf("FAIL: log(-1) = pi i\n");
                flint_abort();
            }
            /* and a non-identity of the same shape */
            GR_MUST_SUCCEED(gr_mul_ui(t, t, 2, K));
            if (gr_equal(u, t, K) != T_FALSE)
            {
                flint_printf("FAIL: log(-1) != 2 pi i\n");
                flint_abort();
            }
            GR_TMP_CLEAR(im, K);
        }

        GR_TMP_CLEAR5(e, p, s, t, u, K);
        gr_ctx_clear(K);
        acb_clear(z);
        acb_clear(w);
    }

    /* Polynomial roots requiring new generators: x^2 - e and x^3 - 2 */
    {
        gr_ctx_t K;
        gr_poly_t f;
        gr_vec_t roots;
        fmpz_vec_t mult;
        gr_ptr e, t, u;

        gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
        gr_poly_init(f, K);
        gr_vec_init(roots, 0, K);
        fmpz_vec_init(mult, 0);
        GR_TMP_INIT3(e, t, u, K);

        GR_MUST_SUCCEED(gr_one(e, K));
        GR_MUST_SUCCEED(gr_exp(e, e, K));
        GR_MUST_SUCCEED(gr_poly_set_coeff_si(f, 2, 1, K));
        GR_MUST_SUCCEED(gr_neg(t, e, K));
        GR_MUST_SUCCEED(gr_poly_set_coeff_scalar(f, 0, t, K));
        GR_MUST_SUCCEED(gr_poly_roots(roots, mult, f, 0, K));
        if (roots->length != 2)
        {
            flint_printf("FAIL: roots of x^2 - e\n");
            flint_abort();
        }
        GR_MUST_SUCCEED(gr_add(t, gr_vec_entry_ptr(roots, 0, K), gr_vec_entry_ptr(roots, 1, K), K));
        GR_MUST_SUCCEED(gr_sqr(u, gr_vec_entry_ptr(roots, 0, K), K));
        if (gr_is_zero(t, K) != T_TRUE || gr_equal(u, e, K) != T_TRUE)
        {
            flint_printf("FAIL: roots of x^2 - e (values)\n");
            gr_println(gr_vec_entry_ptr(roots, 0, K), K);
            gr_println(gr_vec_entry_ptr(roots, 1, K), K);
            flint_abort();
        }
        /* sqrt(e) computed independently is one of them */
        GR_MUST_SUCCEED(gr_sqrt(t, e, K));
        if (gr_equal(t, gr_vec_entry_ptr(roots, 0, K), K) == T_FALSE && gr_equal(t, gr_vec_entry_ptr(roots, 1, K), K) == T_FALSE)
        {
            flint_printf("FAIL: sqrt(e) is not among the roots of x^2 - e\n");
            flint_abort();
        }

        GR_MUST_SUCCEED(gr_poly_zero(f, K));
        GR_MUST_SUCCEED(gr_poly_set_coeff_si(f, 3, 1, K));
        GR_MUST_SUCCEED(gr_poly_set_coeff_si(f, 0, -2, K));
        GR_MUST_SUCCEED(gr_poly_roots(roots, mult, f, 0, K));
        if (roots->length != 3)
        {
            flint_printf("FAIL: roots of x^3 - 2\n");
            flint_abort();
        }
        GR_MUST_SUCCEED(gr_mul(t, gr_vec_entry_ptr(roots, 0, K), gr_vec_entry_ptr(roots, 1, K), K));
        GR_MUST_SUCCEED(gr_mul(t, t, gr_vec_entry_ptr(roots, 2, K), K));
        GR_MUST_SUCCEED(gr_sub_ui(t, t, 2, K));
        if (gr_is_zero(t, K) != T_TRUE)
        {
            flint_printf("FAIL: product of the roots of x^3 - 2\n");
            gr_println(t, K);
            flint_abort();
        }

        GR_TMP_CLEAR3(e, t, u, K);
        gr_vec_clear(roots, K);
        fmpz_vec_clear(mult);
        gr_poly_clear(f, K);
        gr_ctx_clear(K);
    }

    /* Polynomial roots: random polynomials with coefficients in the tca
       field, built as products of known linear factors (possibly with
       repetition); the roots must be recovered with multiplicities. */
    for (iter = 0; iter < 10 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t K;
        gr_poly_t f, lin;
        gr_vec_t roots;
        fmpz_vec_t mult;
        gr_ptr r, s2, e;
        slong i, n = 1 + n_randint(state, 3), j;
        int status;

        gr_ctx_init_tca(K, QQ, GR_TOWER_MERGE_EXPRESS);
        gr_poly_init(f, K);
        gr_poly_init(lin, K);
        gr_vec_init(roots, 0, K);
        fmpz_vec_init(mult, 0);
        GR_TMP_INIT3(r, s2, e, K);

        GR_MUST_SUCCEED(gr_set_ui(s2, 2 + n_randint(state, 3), K));
        GR_MUST_SUCCEED(gr_sqrt(s2, s2, K));
        GR_MUST_SUCCEED(gr_set_ui(e, 1 + n_randint(state, 2), K));
        GR_MUST_SUCCEED(gr_exp(e, e, K));

        GR_MUST_SUCCEED(gr_poly_one(f, K));
        for (i = 0; i < n; i++)
        {
            /* root: a small rational, a multiple of sqrt(2) or of e */
            switch (n_randint(state, 3))
            {
                case 0: GR_MUST_SUCCEED(gr_set_si(r, (slong) n_randint(state, 5) - 2, K)); break;
                case 1: GR_MUST_SUCCEED(gr_mul_si(r, s2, (slong) n_randint(state, 3) - 1, K)); break;
                default: GR_MUST_SUCCEED(gr_mul_si(r, e, (slong) n_randint(state, 3) - 1, K)); break;
            }
            GR_MUST_SUCCEED(gr_poly_zero(lin, K));
            GR_MUST_SUCCEED(gr_poly_set_coeff_si(lin, 1, 1, K));
            GR_MUST_SUCCEED(gr_neg(r, r, K));
            GR_MUST_SUCCEED(gr_poly_set_coeff_scalar(lin, 0, r, K));
            GR_MUST_SUCCEED(gr_poly_mul(f, f, lin, K));
            if (n_randint(state, 3) == 0)
                GR_MUST_SUCCEED(gr_poly_mul(f, f, lin, K));   /* repeated root */
        }
        /* a non-monic leading coefficient */
        GR_MUST_SUCCEED(gr_poly_mul_scalar(f, f, s2, K));

        status = gr_poly_roots(roots, mult, f, 0, K);

        if (status != GR_SUCCESS)
        {
            flint_printf("FAIL: roots status %d\n", status);
            gr_poly_print(f, K); flint_printf("\n");
            flint_abort();
        }

        /* the roots are roots, and their multiplicities add up to the degree */
        {
            slong total = 0;
            for (i = 0; i < roots->length; i++)
            {
                GR_MUST_SUCCEED(gr_poly_evaluate(r, f, gr_vec_entry_ptr(roots, i, K), K));
                if (gr_is_zero(r, K) != T_TRUE)
                {
                    flint_printf("FAIL: root %wd is not a root\n", i);
                    gr_poly_print(f, K); flint_printf("\n");
                    gr_println(gr_vec_entry_ptr(roots, i, K), K);
                    flint_abort();
                }
                total += fmpz_get_si(mult->entries + i);
                for (j = 0; j < i; j++)
                {
                    if (gr_equal(gr_vec_entry_ptr(roots, i, K), gr_vec_entry_ptr(roots, j, K), K) != T_FALSE)
                    {
                        flint_printf("FAIL: roots %wd and %wd not distinct\n", i, j);
                        flint_abort();
                    }
                }
            }
            if (total != f->length - 1)
            {
                flint_printf("FAIL: multiplicities %wd != degree %wd\n", total, f->length - 1);
                gr_poly_print(f, K); flint_printf("\n");
                flint_abort();
            }
        }

        GR_TMP_CLEAR3(r, s2, e, K);
        gr_vec_clear(roots, K);
        fmpz_vec_clear(mult);
        gr_poly_clear(f, K);
        gr_poly_clear(lin, K);
        gr_ctx_clear(K);
    }

    /* Principal roots next to the branch cut: x = (e + i)^n with
       e = sqrt(2) - 1.41421356237309504880168872 (about 4e-27) has an
       enclosure straddling the negative real axis at low precision; the
       n-th root must still be e + i. */
    {
        gr_ptr e, w, x, r;
        ulong n;
        fmpq_t c;

        gr_ctx_init_tca(K, QQ, 0);
        GR_TMP_INIT4(e, w, x, r, K);
        fmpq_init(c);
        fmpz_set_str(fmpq_numref(c), "141421356237309504880168872", 10);
        fmpz_set_str(fmpq_denref(c), "100000000000000000000000000", 10);
        GR_MUST_SUCCEED(gr_set_ui(e, 2, K));
        GR_MUST_SUCCEED(gr_sqrt(e, e, K));
        GR_MUST_SUCCEED(gr_sub_fmpq(e, e, c, K));
        GR_MUST_SUCCEED(gr_i(w, K));
        GR_MUST_SUCCEED(gr_add(w, w, e, K));

        for (n = 2; n <= 5; n++)
        {
            int status;
            gr_ptr wn, zeta;
            qqbar_t q;

            /* w_n = (e + i) zeta_{4n}^(2-n) has argument pi/n - tiny, so
               that w_n^n straddles the cut and w_n is its principal root */
            GR_TMP_INIT2(wn, zeta, K);
            qqbar_init(q);
            qqbar_root_of_unity(q, (slong) 2 - (slong) n, 4 * n);
            GR_MUST_SUCCEED(gr_set_other(zeta, q, QQbar, K));
            GR_MUST_SUCCEED(gr_mul(wn, w, zeta, K));
            qqbar_clear(q);

            GR_MUST_SUCCEED(gr_pow_ui(x, wn, n, K));
            status = (n == 2) ? gr_sqrt(r, x, K) : tca_root_ui(r, x, n, K);
            if (status != GR_SUCCESS && status != GR_UNABLE)
            {
                flint_printf("FAIL: root %wu status %d\n", n, status);
                flint_abort();
            }
            if (status == GR_SUCCESS && gr_equal(r, wn, K) != T_TRUE)
            {
                flint_printf("FAIL: non-principal root %wu\n", n);
                gr_println(r, K);
                flint_abort();
            }
            GR_TMP_CLEAR2(wn, zeta, K);
        }

        fmpq_clear(c);
        GR_TMP_CLEAR4(e, w, x, r, K);
        gr_ctx_clear(K);
    }

    /* Roots in the field of the radicand: the radicand is a power at all
       the places of the proof of irreducibility of X^n - x, and the
       principal root is found by factoring (no new generator; with
       GR_TOWER_OPT_POWER_CHECK_DEGREE_LIMIT = 0, a new generator, equal
       to it by the zero test) */
    {
        static const char * radicand[] = {
            "1/((pi^(1/6))^6 + 1 + (pi^(1/6))^6 + pi^(1/6))^2",
            "pi^3 + 3*pi^2*2^(1/3) + 3*pi*2^(2/3) + 2",
            "exp(2) - 2*exp(1)*sqrt(2) + 2",
            "(1 + pi^(1/3))^4",
            "(1 - pi^(1/3))^4",
            "(-1 - pi^(1/3))^6",
            "-(1 + pi^(1/3))^2",
            "(2*sqrt(3) - 1)^2*(1 + sqrt(3))^4",
        };
        static const ulong order[] = { 2, 3, 2, 4, 4, 6, 2, 2 };
        /* (the root of -(1 + pi^(1/3))^2 needs i) */
        static const int in_field[] = { 1, 1, 1, 1, 1, 1, 0, 1 };
        static const char * root[] = {
            "1/(2*pi + 1 + pi^(1/6))",
            "pi + 2^(1/3)",
            "exp(1) - sqrt(2)",
            "1 + pi^(1/3)",
            "pi^(1/3) - 1",
            "1 + pi^(1/3)",
            "i*(1 + pi^(1/3))",
            "(2*sqrt(3) - 1)*(4 + 2*sqrt(3))",
        };
        slong k, off;

        for (off = 0; off < 2; off++)
        {
            for (k = 0; k < (slong) (sizeof(order) / sizeof(ulong)); k++)
            {
                gr_ptr x, r, y;
                slong lx, lr;
                gr_tower_struct * Tx, * Tr;

                gr_ctx_init_tca(K, QQ, 0);
                if (off)
                    GR_MUST_SUCCEED(tca_ctx_set_option(K, GR_TOWER_OPT_POWER_CHECK_DEGREE_LIMIT, 0));
                GR_TMP_INIT3(x, r, y, K);

                GR_MUST_SUCCEED(gr_set_str(x, radicand[k], K));
                GR_MUST_SUCCEED((order[k] == 2) ? gr_sqrt(r, x, K) : tca_root_ui(r, x, order[k], K));
                GR_MUST_SUCCEED(gr_set_str(y, root[k], K));

                if (gr_equal(r, y, K) != T_TRUE)
                {
                    flint_printf("FAIL: root in the field (%s, n = %wu, off = %wd)\n", radicand[k], order[k], off);
                    gr_println(r, K); gr_println(y, K);
                    flint_abort();
                }

                Tx = tca_get_tower(&lx, x, K);
                Tr = tca_get_tower(&lr, r, K);
                if (!off && in_field[k] && (Tr != Tx || lr > lx))
                {
                    flint_printf("FAIL: root in the field: new generator (%s, n = %wu)\n", radicand[k], order[k]);
                    gr_println(x, K); gr_println(r, K);
                    flint_abort();
                }

                GR_TMP_CLEAR3(x, r, y, K);
                gr_ctx_clear(K);
            }
        }

        /* random powers: y in Q(pi^(1/3), sqrt(2)) (an element of small
           height), x = +-y^n, the root principal and in the field when
           X^n - x has its principal root there */
        for (iter = 0; iter < 4 * flint_test_multiplier(); iter++)
        {
            gr_ptr c, s2, x, y, r, t;
            ulong n = 2 + n_randint(state, 5);
            slong i, lx, lr, ly;
            int with_s2;
            acb_t ax, ar;
            gr_tower_struct * Tx, * Tr;

            gr_ctx_init_tca(K, QQ, 0);
            GR_TMP_INIT4(c, s2, x, y, K);
            GR_TMP_INIT2(r, t, K);
            acb_init(ax);
            acb_init(ar);

            GR_MUST_SUCCEED(gr_set_str(c, "pi^(1/3)", K));
            GR_MUST_SUCCEED(gr_set_ui(s2, 2, K));
            GR_MUST_SUCCEED(gr_sqrt(s2, s2, K));
            GR_MUST_SUCCEED(gr_set_si(y, n_randint(state, 7) - 3, K));
            with_s2 = n_randint(state, 2);
            for (i = 0; i < 1 + with_s2; i++)
            {
                GR_MUST_SUCCEED(gr_mul_si(t, (i == 0) ? c : s2, n_randint(state, 5) - 2, K));
                GR_MUST_SUCCEED(gr_add(y, y, t, K));
            }
            if (with_s2 && n_randint(state, 2))
            {
                GR_MUST_SUCCEED(gr_mul(t, c, s2, K));
                GR_MUST_SUCCEED(gr_add(y, y, t, K));
            }
            if (gr_is_zero(y, K) == T_TRUE)
                GR_MUST_SUCCEED(gr_add(y, y, c, K));

            (void) tca_get_tower(&ly, y, K);
            GR_MUST_SUCCEED(gr_pow_ui(x, y, n, K));
            if (n_randint(state, 3) == 0)
                GR_MUST_SUCCEED(gr_neg(x, x, K));
            if (n_randint(state, 3) == 0)
                GR_MUST_SUCCEED(gr_inv(x, x, K));

            GR_MUST_SUCCEED(tca_root_ui(r, x, n, K));

            /* r^n = x, and r is the principal root */
            GR_MUST_SUCCEED(gr_pow_ui(t, r, n, K));
            GR_MUST_SUCCEED(tca_get_acb(ax, x, 128, K));
            GR_MUST_SUCCEED(tca_get_acb(ar, r, 128, K));
            acb_root_ui(ax, ax, n, 128);
            if (gr_equal(t, x, K) != T_TRUE || !acb_overlaps(ax, ar))
            {
                flint_printf("FAIL: random power, n = %wu\n", n);
                gr_println(x, K); gr_println(r, K);
                flint_abort();
            }

            /* y in Q(pi^(1/3)) and r = +-y or +-1/y: the root is in the
               field of x, without a new generator, unless x lies in a
               smaller field than y (with sqrt(2) in y: 2 (pi^(1/3) + 2)^2;
               or x = pi^2 for y = pi^(1/3) and n = 6, whose root needs
               pi^(1/3) again); Tx, Tr taken before the products below,
               which may move r to another tower */
            Tx = tca_get_tower(&lx, x, K);
            Tr = tca_get_tower(&lr, r, K);
            GR_MUST_SUCCEED(gr_div(t, r, y, K));
            i = (gr_is_one(t, K) == T_TRUE || gr_is_neg_one(t, K) == T_TRUE);
            GR_MUST_SUCCEED(gr_mul(t, r, y, K));
            i = i || (gr_is_one(t, K) == T_TRUE || gr_is_neg_one(t, K) == T_TRUE);
            if (i && !with_s2 && lx >= ly && (Tr != Tx || lr > lx))
            {
                flint_printf("FAIL: random power, new generator, n = %wu\n", n);
                gr_println(x, K); gr_println(r, K);
                flint_abort();
            }

            acb_clear(ax);
            acb_clear(ar);
            GR_TMP_CLEAR4(c, s2, x, y, K);
            GR_TMP_CLEAR2(r, t, K);
            gr_ctx_clear(K);
        }
    }

    /* Roots of rational polynomials in the real field: only the real
       roots are isolated (as many as the real roots found in the complex
       field, with the same multiplicities and values) */
    {
        static const char * polys[] = {
            "(x^2 + 1)*(x^2 - 2)*(x^3 - x - 1)*(x^4 + 1)*(x - 3)^2",
            "x^2 + x + 1",
            "x^20 - 2*(101*x - 1)^2",
            "(x^5 - x - 1)^3*(x^2 - 5)",
        };
        static const slong nreal[] = { 4, 0, 4, 3 };
        slong k;
        gr_ctx_t KR, KC;

        gr_ctx_init_tca(KC, QQ, 0);
        gr_ctx_init_tca(KR, QQ, TCA_REAL);

        for (k = 0; k < (slong) (sizeof(nreal) / sizeof(slong)); k++)
        {
            gr_ctx_t PR, PC;
            gr_ptr fr, fc;
            gr_vec_t rr, rc;
            fmpz_vec_t mr, mc;
            slong i, j, nrc = 0;

            gr_ctx_init_gr_poly(PR, KR);
            gr_ctx_init_gr_poly(PC, KC);
            fr = gr_heap_init(PR);
            fc = gr_heap_init(PC);
            gr_vec_init(rr, 0, KR);
            gr_vec_init(rc, 0, KC);
            fmpz_vec_init(mr, 0);
            fmpz_vec_init(mc, 0);
            GR_MUST_SUCCEED(gr_ctx_set_gen_name(PR, "x"));
            GR_MUST_SUCCEED(gr_ctx_set_gen_name(PC, "x"));
            GR_MUST_SUCCEED(gr_set_str(fr, polys[k], PR));
            GR_MUST_SUCCEED(gr_set_str(fc, polys[k], PC));

            GR_MUST_SUCCEED(gr_poly_roots(rr, mr, fr, 0, KR));
            GR_MUST_SUCCEED(gr_poly_roots(rc, mc, fc, 0, KC));

            if (rr->length != nreal[k])
            {
                flint_printf("FAIL: real roots of %s: %wd, expected %wd\n", polys[k], rr->length, nreal[k]);
                flint_abort();
            }

            /* each real root of the complex field, with its multiplicity,
               among the roots of the real field */
            for (i = 0; i < rc->length; i++)
            {
                gr_srcptr z = gr_vec_entry_srcptr(rc, i, KC);
                int found = 0;

                if (tca_is_real(z, KC) != T_TRUE)
                    continue;
                nrc++;
                for (j = 0; j < rr->length && !found; j++)
                {
                    acb_t a, b;
                    acb_init(a); acb_init(b);
                    GR_MUST_SUCCEED(tca_get_acb(a, z, 128, KC));
                    GR_MUST_SUCCEED(tca_get_acb(b, gr_vec_entry_srcptr(rr, j, KR), 128, KR));
                    if (acb_overlaps(a, b) && fmpz_equal(mc->entries + i, mr->entries + j))
                        found = 1;
                    acb_clear(a); acb_clear(b);
                }
                if (!found)
                {
                    flint_printf("FAIL: real root %wd of %s missing in the real field\n", i, polys[k]);
                    flint_abort();
                }
            }
            if (nrc != rr->length)
            {
                flint_printf("FAIL: real roots of %s: %wd in the real field, %wd in the complex field\n", polys[k], rr->length, nrc);
                flint_abort();
            }

            /* the roots are roots */
            for (j = 0; j < rr->length; j++)
            {
                gr_ptr v;
                GR_TMP_INIT(v, KR);
                GR_MUST_SUCCEED(gr_poly_evaluate(v, fr, gr_vec_entry_srcptr(rr, j, KR), KR));
                if (gr_is_zero(v, KR) != T_TRUE)
                {
                    flint_printf("FAIL: not a root of %s\n", polys[k]);
                    flint_abort();
                }
                GR_TMP_CLEAR(v, KR);
            }

            gr_vec_clear(rr, KR);
            gr_vec_clear(rc, KC);
            fmpz_vec_clear(mr);
            fmpz_vec_clear(mc);
            gr_heap_clear(fr, PR);
            gr_heap_clear(fc, PC);
            gr_ctx_clear(PR);
            gr_ctx_clear(PC);
        }

        gr_ctx_clear(KR);
        gr_ctx_clear(KC);
    }

    /* Transfer between two tca contexts and string round trips must be
       exact even for roots that are closer than their printed approximations
       would suggest: x^20 - 2 (101 x - 1)^2 has two real roots about
       1.3e-22 apart near 1/101. */
    {
        gr_ctx_t K1, K2;
        gr_poly_t f, lin;
        gr_vec_t roots;
        fmpz_vec_t mult;
        gr_ptr y1, y2, z;
        slong i, j, nreal;
        gr_ptr xs[2];
        char * str;

        gr_ctx_init_tca(K1, QQ, 0);
        gr_ctx_init_tca(K2, QQ, 0);

        gr_poly_init(f, K1);
        gr_poly_init(lin, K1);
        gr_vec_init(roots, 0, K1);
        fmpz_vec_init(mult, 0);
        GR_TMP_INIT3(y1, y2, z, K2);

        /* f = x^20 - 2 (101 x - 1)^2 */
        GR_MUST_SUCCEED(gr_poly_zero(lin, K1));
        GR_MUST_SUCCEED(gr_poly_set_coeff_si(lin, 1, 101, K1));
        GR_MUST_SUCCEED(gr_poly_set_coeff_si(lin, 0, -1, K1));
        GR_MUST_SUCCEED(gr_poly_mul(f, lin, lin, K1));
        GR_MUST_SUCCEED(gr_poly_neg(f, f, K1));
        GR_MUST_SUCCEED(gr_poly_add(f, f, f, K1));
        GR_MUST_SUCCEED(gr_poly_set_coeff_si(f, 20, 1, K1));
        GR_MUST_SUCCEED(gr_poly_roots(roots, mult, f, 0, K1));

        /* pick the two real roots closest to 1/101 */
        nreal = 0;
        for (i = 0; i < roots->length && nreal < 2; i++)
        {
            gr_ptr r = gr_vec_entry_ptr(roots, i, K1);
            gr_ptr t;
            GR_TMP_INIT(t, K1);
            GR_MUST_SUCCEED(gr_mul_si(t, r, 101, K1));
            GR_MUST_SUCCEED(gr_sub_ui(t, t, 1, K1));
            GR_MUST_SUCCEED(gr_abs(t, t, K1));
            GR_MUST_SUCCEED(gr_mul_2exp_si(t, t, 60, K1));
            /* real root with |101 r - 1| < 2^-60 */
            if (tca_is_real(r, K1) == T_TRUE)
            {
                gr_ptr one;
                GR_TMP_INIT(one, K1);
                GR_MUST_SUCCEED(gr_one(one, K1));
                if (gr_lt(t, one, K1) == T_TRUE)
                    xs[nreal++] = r;
                GR_TMP_CLEAR(one, K1);
            }
            GR_TMP_CLEAR(t, K1);
        }

        if (nreal != 2)
        {
            flint_printf("FAIL: expected two close roots near 1/101, found %wd\n", nreal);
            gr_poly_print(f, K1); flint_printf("\n");
            flint_abort();
        }

        /* transfer both roots into K2: they must stay distinct and map back */
        GR_MUST_SUCCEED(gr_set_other(y1, xs[0], K1, K2));
        GR_MUST_SUCCEED(gr_set_other(y2, xs[1], K1, K2));

        if (gr_equal(y1, y2, K2) != T_FALSE)
        {
            flint_printf("FAIL: close roots became equal after transfer\n");
            gr_println(y1, K2); gr_println(y2, K2);
            flint_abort();
        }

        for (j = 0; j < 2; j++)
        {
            gr_ptr back;
            GR_TMP_INIT(back, K1);
            GR_MUST_SUCCEED(gr_set_other(back, j == 0 ? y1 : y2, K2, K1));
            if (gr_equal(back, xs[j], K1) != T_TRUE)
            {
                flint_printf("FAIL: transfer K1 -> K2 -> K1 is not the identity (root %wd)\n", j);
                gr_println(xs[j], K1); gr_println(back, K1);
                flint_abort();
            }
            GR_TMP_CLEAR(back, K1);

            /* string round trip within K1 */
            GR_MUST_SUCCEED(gr_get_str(&str, xs[j], K1));
            GR_MUST_SUCCEED(gr_set_str(z, str, K2));
            /* compare via the transferred copies */
            if (gr_equal(z, j == 0 ? y1 : y2, K2) != T_TRUE)
            {
                flint_printf("FAIL: string round trip of root %wd: %s\n", j, str);
                gr_println(z, K2);
                flint_abort();
            }
            flint_free(str);
        }

        GR_TMP_CLEAR3(y1, y2, z, K2);
        gr_vec_clear(roots, K1);
        fmpz_vec_clear(mult);
        gr_poly_clear(f, K1);
        gr_poly_clear(lin, K1);
        gr_ctx_clear(K1);
        gr_ctx_clear(K2);
    }

    gr_ctx_clear(QQ);
    gr_ctx_clear(QQbar);

    TEST_FUNCTION_END(state);
}
