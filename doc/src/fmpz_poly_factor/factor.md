---
title: Factoring polynomials over the integers
functions: fmpz_poly_factor fmpz_poly_factor_zassenhaus fmpz_poly_factor_squarefree
---

`fmpz_poly_factor` writes a polynomial $f \in \Z[x]$ as $f = c
\prod_i f_i^{e_i}$, where $c$ is the content of $f$ with the sign of its
leading coefficient and the $f_i$ are the distinct irreducible
primitive factors of positive degree, with positive leading
coefficients. The factors are stored in `fac->p[i]` with
multiplicities `fac->exp[i]` for $0 \le i <$ `fac->num`, and $c$ in
`fac->c`. The integer content is not factored; use `fmpz_factor` on
`fac->c` for that. `fmpz_poly_factor_squarefree` computes only the
squarefree factorisation, which is much cheaper.

::: summary algorithms/polynomials/factoring-integers :::

## How it works {#how}

After removing powers of $x$, recognising sums of radicals (which are
irreducible), deflating, and computing a squarefree factorisation (or
certifying squarefreeness by one squarefree image modulo a prime), each
squarefree part $g$ is factored modulo a small prime $p$. Several
primes are examined by distinct-degree factorisation alone, as many as
pay off, and the one with fewest modular factors is used; the degree
patterns of all of them restrict the possible degrees of factors. A
modular factorisation into $r$ factors corresponds to at most $r$ true
factors, each the product of a subset of the modular factors.

The modular factors are lifted to factors modulo $p^a$ by
[Hensel lifting](algorithms/polynomials/hensel-lifting), first in word
arithmetic and then with doubling precision. Along the way, following
the Prism implementation of Ye and Zhang [@YZ2026], single modular
factors, pairs and small blocks found by their traces are tested as
true factors, which finds factors at about twice their size, however
large the leading coefficient. Whatever remains is recombined:

- by one lattice reduction in machine words with an exact certificate
  for 14 to 128 modular factors, which usually proves the remaining
  cofactor irreducible or finds the subsets directly;
- otherwise by van Hoeij's algorithm, which finds the subsets as the
  short vectors of a lattice built from the logarithmic derivatives of
  the modular factors, so that the time is polynomial in $r$ instead of
  exponential;
- or, for very few modular factors, by the Zassenhaus algorithm, which
  tries the subsets in order of increasing size after lifting far
  enough that a true factor is recovered exactly from its image modulo
  $p^a$ (the Mignotte bound).

Most polynomials are irreducible, and most irreducible polynomials of
degree $n$ have about $\log n$ factors modulo a random prime, so the
typical cost is that of the modular factorisation and a short lift.
The hard cases are polynomials with many modular factors modulo every
prime, such as the Swinnerton-Dyer polynomials (factors of degree at
most 2 modulo every prime) or products of many polynomials with
abelian Galois groups; for those, the lattice methods are essential.
See [](algorithms/polynomials/factoring-integers#ladder) for the
details.

## Examples {#examples}

$x^{12} - 1$ is the product of the cyclotomic polynomials $\Phi_d$
for $d \mid 12$. Deflation reduces the problem to factoring $x - 1$
and certifying or factoring the inflations. A repeated factor and a
content show up in the factorisation of $2 (x^2 - 1)^3 (x^2 + 1)$:

```c example name=fmpz_poly_factor_basic
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>

static void print_factors(const fmpz_poly_factor_t fac)
{
    slong i;

    fmpz_print(&fac->c);
    for (i = 0; i < fac->num; i++)
    {
        flint_printf(" * (");
        fmpz_poly_print_pretty(fac->p + i, "x");
        flint_printf(")^%wd", fac->exp[i]);
    }
    flint_printf("\n");
}

int main(void)
{
    fmpz_poly_t f, g;
    fmpz_poly_factor_t fac;

    fmpz_poly_init(f);
    fmpz_poly_init(g);

    fmpz_poly_set_coeff_si(f, 12, 1);
    fmpz_poly_set_coeff_si(f, 0, -1);         /* x^12 - 1 */
    fmpz_poly_factor_init(fac);
    fmpz_poly_factor(fac, f);
    flint_printf("x^12 - 1: %wd factors\n", fac->num);
    fmpz_poly_factor_clear(fac);

    fmpz_poly_set_str(f, "3  -1 0 1");        /* x^2 - 1 */
    fmpz_poly_pow(f, f, 3);
    fmpz_poly_set_str(g, "3  2 0 2");         /* 2x^2 + 2 */
    fmpz_poly_mul(f, f, g);

    fmpz_poly_factor_init(fac);
    fmpz_poly_factor(fac, f);
    print_factors(fac);
    fmpz_poly_factor_clear(fac);

    fmpz_poly_factor_init(fac);
    fmpz_poly_factor_squarefree(fac, f);
    print_factors(fac);
    fmpz_poly_factor_clear(fac);

    fmpz_poly_clear(f);
    fmpz_poly_clear(g);
    return 0;
}
```
```output
x^12 - 1: 6 factors
2 * (x^2+1)^1 * (x-1)^3 * (x+1)^3
2 * (x^2+1)^1 * (x^2-1)^3
```

The Swinnerton-Dyer polynomial $S_4$ of degree 16 is irreducible but
splits into eight quadratic factors modulo every prime, and the
product $S_4 \cdot S_4(x + 1)$ of degree 32 has at least 16 modular factors, so
that the Zassenhaus algorithm would have to try tens of thousands of subsets;
`fmpz_poly_factor` uses van Hoeij's algorithm and finds the two
factors at once.

```c example name=fmpz_poly_factor_swinnerton_dyer
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>

int main(void)
{
    fmpz_poly_t f, g;
    fmpz_poly_factor_t fac;
    fmpz_t one;

    fmpz_poly_init(f);
    fmpz_poly_init(g);
    fmpz_init_set_ui(one, 1);

    fmpz_poly_swinnerton_dyer(f, 4);
    fmpz_poly_factor_init(fac);
    fmpz_poly_factor(fac, f);
    flint_printf("S_4: degree %wd, %wd factor(s)\n", fmpz_poly_degree(f), fac->num);
    fmpz_poly_factor_clear(fac);

    fmpz_poly_taylor_shift(g, f, one);
    fmpz_poly_mul(f, f, g);
    fmpz_poly_factor_init(fac);
    fmpz_poly_factor(fac, f);
    flint_printf("S_4(x) S_4(x+1): degree %wd, %wd factors of degrees %wd and %wd\n",
        fmpz_poly_degree(f), fac->num,
        fmpz_poly_degree(fac->p + 0), fmpz_poly_degree(fac->p + 1));
    fmpz_poly_factor_clear(fac);

    fmpz_poly_clear(f);
    fmpz_poly_clear(g);
    fmpz_clear(one);
    return 0;
}
```
```output
S_4: degree 16, 1 factor(s)
S_4(x) S_4(x+1): degree 32, 2 factors of degrees 16 and 16
```
