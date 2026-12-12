---
title: ecpp.h
header: ecpp.h
description: Elliptic curve primality proving with verifiable certificates.
category: Integers
order: 10
---

This module proves the primality of integers by elliptic curve primality
proving (ECPP) [@GolKil1986; @AtkMor1993] and produces certificates that
can be checked independently in a small fraction of the time needed to
find them. It follows the fastECPP organisation of the search
[@FKMW2004; @Morain2007]: square roots of small prime discriminants are
shared by all discriminants of a step, the class field of the chosen
discriminant is handled as a tower of extensions of prime degree
[@EngeMorain2003], solved by radicals for very large $n$
[@HanrotMorain2001], and the class invariants are Weber's functions and
$\gamma_2, \gamma_3$, with conjugates given by Shimura's reciprocity law
[@Gee1999]. Heuristically, proving costs $\tilde O(\log^4 n)$ and
verifying costs $\tilde O(\log^3 n)$.

Most users should call `fmpz_is_prime`, which uses `ecpp_is_prime` for
its final proof from 82 bits on (with one or two threads; from 65 bits
with 32-bit limbs) and APRCL below. Use
`ecpp_prove` when a certificate is wanted.

The algorithms are described in [](algorithms/number-theory/primality-proving).

::: summary algorithms/number-theory/primality-proving :::

## Types {#types}

::: type
ecpp_point_struct
ecpp_point_t

An affine point $(x, y)$ with coordinates of type `fmpz`, or the point at
infinity when the field `zero` is set.
:::

::: type
ecpp_step_struct

One step of a certificate, with fields `n`, `a`, `b`, `m`, `q` (of type
`fmpz_t`), the point `P` (of type `ecpp_point_t`) and the discriminant `D`
(an `slong`). The conditions checked are that $\gcd(4a^3 + 27b^2, n) = 1$,
that $P$ lies on the curve $y^2 = x^3 + a x + b$ over $\Z/n\Z$, that
$q \mid m$ with $q > (n^{1/4} + 1)^2$, and that $Q = (m/q) P$ is not the
point at infinity modulo any prime factor of $n$ while $q Q$ is. If $q$ is
prime, these conditions imply that $n$ is prime ($m$ is the order of the
curve when $n$ is prime, but this does not need to be checked). The verification accepts
$q = m$, but `ecpp_prove` only makes steps with $m/q \ge 2$ (such a step
would make no progress, and earlier versions of FLINT reject it). The value of `D` is the
CM discriminant that was used to construct the curve; it is not needed
for the verification.
:::

::: type
ecpp_cert_struct
ecpp_cert_t

A certificate: an array `steps` of `length` steps (with `alloc` allocated)
such that `steps[0].n` is the proved number, `steps[i + 1].n` equals
`steps[i].q`, and the last `q` is below $2^{64}$, where its primality is
checked directly. The certificates made by `ecpp_prove` end with a `q` that
fits in a `ulong` (below $2^{32}$ on 32-bit systems), and a number that
fits in a `ulong` has the empty certificate; certificates made on 64-bit
systems are also accepted on 32-bit systems.
:::

## Points and certificates {#memory}

::: function
void ecpp_point_init(ecpp_point_t P)
void ecpp_point_clear(ecpp_point_t P)
void ecpp_point_set(ecpp_point_t P, const ecpp_point_t Q)
void ecpp_point_set_affine(ecpp_point_t P, const fmpz_t x, const fmpz_t y)
void ecpp_point_zero(ecpp_point_t P)
int ecpp_point_is_zero(const ecpp_point_t P)

Memory management and assignment of points. A point is initialised to the
point at infinity.
:::

::: function
void ecpp_cert_init(ecpp_cert_t cert)
void ecpp_cert_clear(ecpp_cert_t cert)
void ecpp_cert_reset(ecpp_cert_t cert)

Initialise a certificate to length zero, free its memory, or set its
length to zero (keeping the memory).
:::

::: function
ecpp_step_struct * ecpp_cert_push(ecpp_cert_t cert)
void ecpp_cert_pop(ecpp_cert_t cert)

Append a step (with all fields zero) and return a pointer to it, or remove
the last step.
:::

## Input and output {#io}

::: macro
ECPP_CERT_FORMAT_FLINT
ECPP_CERT_FORMAT_PARI

The values 0 and 1 of the `format` argument below.
:::

::: function
char * ecpp_cert_get_str(const ecpp_cert_t cert, int format)
void ecpp_cert_fprint(FILE * file, const ecpp_cert_t cert, int format)
void ecpp_cert_print(const ecpp_cert_t cert, int format)

Write the certificate as text. With `format` equal to
`ECPP_CERT_FORMAT_FLINT` (0; also any value other than 1), the text is

```
ecpp certificate, 2 steps
[0] n = ...
    D = ...
    a = ...
    b = ...
    m = ...
    q = ...
    x = ...
    y = ...
[1] n = ...
```

with all values in decimal and a final newline. With
`ECPP_CERT_FORMAT_PARI` (1), it is the certificate syntax of PARI/GP's
`primecert`, a vector of $[N, t, s, a_4, [x, y]]$ with $m = N + 1 - t = s q$
(without a final newline), in which $b$ is implied by the point and $D$ is
not recorded. These are the formats of earlier versions of FLINT. The
string returned by `ecpp_cert_get_str` must be freed with `flint_free`.
:::

::: function
int ecpp_cert_set_str(ecpp_cert_t cert, const char * str)

Read a certificate in either of the formats above (with any white space
between the items); $D$ is set to 0 for the PARI/GP format. Return 1 on
success; on failure, return 0 and set the certificate to length zero.
Reading does not check the certificate; use `ecpp_verify`.
:::

## Proving and verifying {#prove}

::: function
int ecpp_prove(ecpp_cert_t cert, const fmpz_t n)
int ecpp_is_prime(const fmpz_t n)

Prove or disprove the primality of $n$. Return 1 if $n$ is proved prime,
0 if $n$ is proved composite (including $n < 2$), and $-1$ if the method
failed (which is possible but very rare, for example if a probable prime
in the chain is composite). `ecpp_prove` stores a certificate in `cert`
when it returns 1, and sets it to length zero otherwise; the certificate
can be checked with `ecpp_verify`. Inputs of more than 512 limbs are not
supported and give $-1$.

The up-run of the algorithm runs in parallel when threads are available
(see `flint_set_num_threads`); in the down-run, only the square roots and
the probable prime tests of the cofactors do so, from 400 bits.
:::

::: function
int ecpp_verify(const ecpp_cert_t cert, const fmpz_t n)

Return 1 if `cert` is a valid certificate for the primality of $n$, and 0
otherwise. The check is rigorous: it does not rely on the primality of
any number other than the last $q$ (which is checked deterministically),
and it is correct also when the numbers in the certificate are composite.
:::

::: function
int ecpp_verify_step(const ecpp_step_struct * s)

Return 1 if the conditions of the step `s` hold (so that `s->n` is prime
if `s->q` is prime), and 0 otherwise.
:::

::: function
void ecpp_set_verbose(int verbose)

Set the verbosity of `ecpp_prove`: 0 (the default) prints nothing, 1
prints a summary with timings, and 2 or 3 print details for each step.
:::

## Internal functions {#internal}

The internal functions of the module are declared in `src/ecpp/impl.h`,
which is not installed: arithmetic modulo $n$ with the preinverted
multiplication of `mpn_extras` (`ecpp_fp_*`), arithmetic on curves in Jacobian coordinates and the
rigorous check of a certificate step (`ecpp_jac_*`, `ecpp_check_point`),
square roots modulo a probable prime (`ecpp_sqrt_*`), Cornacchia's
algorithm (`ecpp_solve_norm_equation`), the table of discriminants
(`ecpp_disc_table`), the trial division of candidate orders
(`ecpp_sieve_*`) and batch smoothness tests (`ecpp_smooth_*`), class groups of binary quadratic forms
(`ecpp_clgrp_*`), the class invariants (`ecpp_invariant_*`), the towers
(`ecpp_tower_*`), root finding (`ecpp_poly_find_root`, with `gr_poly`
over an `mpn_mod` or `fmpz_mod` context that pretends to be a field, so
that a composite $n$ makes it fail cleanly), roots in
$\mathbb{F}_n^*$ and in the norm one torus of $\mathbb{F}_{n^2}$
(`ecpp_grp_*`, `ecpp_fq2_*`), and the steps of
the down-run and the up-run (`ecpp_down_step`, `ecpp_up_step`).

## Example {#example}

```c example name=ecpp_prove_basic
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/ecpp.h>

int main(void)
{
    fmpz_t n;
    ecpp_cert_t cert;
    char * s;

    fmpz_init(n);
    ecpp_cert_init(cert);

    /* the first prime after 10^50 */
    fmpz_ui_pow_ui(n, 10, 50);
    fmpz_add_ui(n, n, 151);

    if (ecpp_prove(cert, n) == 1)
    {
        flint_printf("proved prime with %wd steps, verified: %d\n",
            cert->length, ecpp_verify(cert, n));
        s = ecpp_cert_get_str(cert, ECPP_CERT_FORMAT_FLINT);
        flint_printf("%s", s);
        flint_free(s);
    }

    ecpp_cert_clear(cert);
    fmpz_clear(n);
    return 0;
}
```
