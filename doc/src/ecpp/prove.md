---
title: Elliptic curve primality proving
functions: ecpp_prove ecpp_is_prime ecpp_verify
---

`ecpp_prove` proves or disproves the primality of $n$ by elliptic curve
primality proving and, for a prime, produces a certificate that
`ecpp_verify` checks in a small fraction of the proving time.
`ecpp_is_prime` does the same without keeping the certificate. For general
use, `fmpz_is_prime` is preferable: it disposes of small inputs and of
inputs with easily factored $n \pm 1$ first, and it chooses between APRCL
and ECPP depending on the size and the number of threads.

::: summary algorithms/number-theory/primality-proving :::

## Cost {#cost}

Proving takes heuristically $\tilde O(\log^4 n)$ operations. The work is
dominated by the probable prime tests of candidate group orders and the
square roots of small discriminants in the down-run, and by the root
finding and scalar multiplications in the up-run; the latter are
independent for each step and run in parallel when threads are available.
On one core of a 2.3 GHz Xeon, random primes of 128, 256, 512, 1024 and
2048 bits take about 0.5 ms, 5 ms, 30 ms, 0.4 s and 5 s, and a prime of
1000 digits about 35 s. Verification takes about a tenth of the proving time.

Precomputed data (the class number table, the trial division primes, and
the class field towers of the discriminants met so far) are cached per
thread, which makes repeated calls faster.

## Example {#example}

```c example name=ecpp_prove_cert
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/ecpp.h>

int main(void)
{
    fmpz_t n;
    ecpp_cert_t cert, cert2;
    char * s;

    fmpz_init(n);
    ecpp_cert_init(cert);
    ecpp_cert_init(cert2);

    /* the Mersenne prime 2^521 - 1 */
    fmpz_ui_pow_ui(n, 2, 521);
    fmpz_sub_ui(n, n, 1);

    flint_printf("prove: %d\n", ecpp_prove(cert, n));

    /* round trip through a string, and independent verification */
    s = ecpp_cert_get_str(cert, ECPP_CERT_FORMAT_PARI);
    ecpp_cert_set_str(cert2, s);
    flint_printf("steps: %wd, verify: %d\n", cert2->length, ecpp_verify(cert2, n));

    /* 2^523 - 1 is composite */
    fmpz_mul_2exp(n, n, 2);
    fmpz_add_ui(n, n, 3);
    flint_printf("2^523 - 1: %d\n", ecpp_is_prime(n));

    flint_free(s);
    ecpp_cert_clear(cert);
    ecpp_cert_clear(cert2);
    fmpz_clear(n);
    return 0;
}
```
