# Legendre polynomials

## Prerequisite

See [C-Misc/NumericalMethod/SpectralMethod/Legendre/README.md](https://github.com/NaokiHori/C-Misc/blob/main/NumericalMethod/SpectralMethod/Legendre/README.md).

For later convenience, the inner product satisfies the following relation:

```math
\begin{aligned}
{{
  sum_over(
    k,
    arbitrary_variable(k)
    *
    integrate_domain(
      arbitrary_coefficient(m, k)
        * legendre_function(k + m, x)
        * arbitrary_coefficient(n, l)
        * legendre_function(l + n, x)
    )
  )
}}
& =
{{
  sum_over(
    k,
    arbitrary_variable(k)
      * arbitrary_coefficient(m, k)
      * arbitrary_coefficient(n, l)
      * fraction(2, 2 * l + 2 * n + 1)
      * kronecker_delta(k + m, l + n)
  )
}} \\
& =
{{
  arbitrary_variable(l - m + n)
  *
  arbitrary_coefficient(m, l - m + n)
  *
  arbitrary_coefficient(n, l)
  *
  fraction(
    2,
    2 * l + 2 * n + 1
  )
}}.
\end{aligned}
```

## Temperature

To enforce homogeneous Dirichlet boundary conditions, using Legendre polynomials ${{ legendre_function(k, x) }}$, we consider

```math
{{
  temperature_basis_function(k, x)
}}
\equiv
{{
  legendre_function(k, x)
  -
  legendre_function(k + 2, x)
}}
```

to expand ${{ phys_temperature_symbol }}$ (shifted temperature):

```math
{{
  temperature_function(x)
  =
  sum_over(k, spec_temperature(k) * temperature_basis_function(k, x))
}},
```

where ${{ temperature_function(-1) = 0 }}$ and ${{ temperature_function(1) = 0 }}$ are inherently satisfied.

Note that

```math
{{
  temperature_basis_function_differentiated(k, 1, x)
  =
  - (2 * k + 3) * legendre_function(k + 1, x)
}}
```

holds.

The discrete relation leads to

```math
{{
  phys_temperature(i)
}}
=
{{
  sum_over(k, temperature_basis_operator(i, k) * spec_temperature(k))
}}
=
{{
  sum_over(
    k,
    (
      legendre_operator(i, k)
      -
      legendre_operator(i, k + 2)
    )
    * spec_temperature(k)
  )
}}.
```

The forward transform is obtained by computing

```math
{{
  integrate_domain(
    temperature_function(x) * temperature_basis_function(l, x)
  )
}}
=
{{
  integrate_domain(
    sum_over(
      k, spec_temperature(k) * temperature_basis_function(k, x) * temperature_basis_function(l, x)
    )
  )
}}
\equiv
{{
  sum_over(
    k,
    spec_temperature(k) * inner_product(temperature_basis_function(k, x), temperature_basis_function(l, x))
  )
}},
```

leading to

```math
{{
  sum_between(
    i,
    0,
    dof - 1,
    gauss_legendre_quadrature_weight(i) * temperature_basis_operator(i, k) * phys_temperature(i)
  )
  =
  -
  fraction(2, 2 * k + 1)
  *
  spec_temperature(k - 2)
  +
  (
    fraction(2, 2 * k + 1)
    +
    fraction(2, 2 * k + 5)
  )
  *
  spec_temperature(k)
  -
  fraction(2, 2 * k + 5)
  *
  spec_temperature(k + 2)
}},
```

and two tridiagonal systems are to be solved to get ${{ spec_temperature(k) }}$.

Differentiating the expansion by $x$ for $n$ times yields:

```math
{{
  temperature_function_differentiated(n, x)
  =
  sum_over(
    k,
    spec_temperature(k) * temperature_basis_function_differentiated(k, n, x)
  )
}},
```

or discretely at the collocation nodes ${{ gauss_legendre_quadrature_node(i) }}$:

```math
{{
  differentiate(phys_temperature(i), n)
  =
  sum_over(
    k,
    (
      differentiate(legendre_operator(i, k), n)
      -
      differentiate(legendre_operator(i, k + 2), n)
    )
    *
    spec_temperature(k)
  )
}}.
```

The weak form of the second-order derivative:

```math
{{
  integrate_domain(
    temperature_function_differentiated(2, x) * temperature_basis_function(k, x)
  )
  =
  sum_over(
    l,
    spec_temperature(l) * inner_product(
      temperature_basis_function_differentiated(l, 2, x),
      temperature_basis_function(k, x)
    )
  )
}},
```

leads to

```math
{{
  sum_over(
    l,
    spec_temperature(l) * evaluated_between(
      temperature_basis_function_differentiated(l, 1, x) * temperature_basis_function(k, x),
      -1,
      1
    )
  )
  -
  sum_over(
    l,
    spec_temperature(l) * inner_product(
      temperature_basis_function_differentiated(l, 1, x),
      temperature_basis_function_differentiated(k, 1, x)
    )
  )
}}.
```

The first term is zero due to the boundary conditions, whereas the second term leads to

```math
{{
  -
  sum_over(
    l,
    spec_temperature(l)
    *
    integrate_domain(
      (2 * l + 3) * legendre_function(l + 1, x) * (2 * k + 3) * legendre_function(k + 1, x)
    )
  )
  =
  -
  (
    4 * k + 6
  )
  *
  spec_temperature(k)
}}.
```

Note that

```math
{{
  sum_over(
    k,
    sum_over(
      l,
      spec_temperature(l)
      *
      conjugate(spec_temperature(k))
      *
      inner_product(
        temperature_basis_function(l, x),
        temperature_basis_function(k, x)
      )
    )
  )
  =
  sum_over(
    k,
    (
      spec_temperature(k)
      -
      spec_temperature(k - 2)
    )
    *
    conjugate(
      spec_temperature(k)
      -
      spec_temperature(k - 2)
    )
    *
    fraction(
      2,
      2 * k + 1
    )
  )
}},
```

by utilizing

```math
{{
  sum_over(
    k,
    spec_temperature(k)
    *
    temperature_basis_function(k, x)
  )
  =
  sum_over(
    k,
    (
      spec_temperature(k)
      -
      spec_temperature(k - 2)
    )
    *
    legendre_function(k, x)
  )
}}.
```

## Streamfunction

We consider

```math
{{
  streamfunction_basis_function(k, x)
  =
  legendre_function(k, x)
  +
  arbitrary_coefficient(2, k)
  *
  legendre_function(k + 2, x)
  +
  arbitrary_coefficient(4, k)
  *
  legendre_function(k + 4, x)
}}
```

with

```math
{{
  arbitrary_coefficient(2, k)
  =
  -
  fraction(
    4 * k + 10,
    2 * k + 7
  )
}}
```

and

```math
{{
  arbitrary_coefficient(4, k)
  =
  fraction(
    2 * k + 3,
    2 * k + 7
  )
}}
```

to expand ${{ phys_streamfunction_symbol }}$:

```math
{{
  streamfunction_function(x)
  =
  sum_over(k, spec_streamfunction(k) * streamfunction_basis_function(k, x))
}},
```

which satisfies homogeneous Dirichlet and Neumann boundary conditions.

Note that

```math
\begin{aligned}
{{
  streamfunction_basis_function_differentiated(k, 1, x)
}}
& =
{{
  - (2 * k + 3)
  *
  (
    legendre_function(k + 1, x)
    -
    legendre_function(k + 3, x)
  )
}} \\
& =
{{
  - (2 * k + 3)
  *
  temperature_basis_function(k + 1, x)
}}
\end{aligned}
```

holds.

The discrete relation is

```math
{{
  phys_streamfunction(i)
  =
  sum_over(k, streamfunction_basis_operator(i, k) * spec_streamfunction(k))
}}.
```

The forward transform is

```math
{{
  integrate_domain(
    streamfunction_function(x) * streamfunction_basis_function(l, x)
  )
}}
=
{{
  integrate_domain(
    sum_over(
      k, spec_streamfunction(k) * streamfunction_basis_function(k, x) * streamfunction_basis_function(l, x)
    )
  )
}}
\equiv
{{
  sum_over(
    k,
    spec_streamfunction(k) * inner_product(streamfunction_basis_function(k, x), streamfunction_basis_function(l, x))
  )
}}.
```

The left-hand-side integral is computed by means of Gauss-Legendre quadrature:

```math
{{
  sum_between(
    i,
    0,
    dof - 1,
    gauss_legendre_quadrature_weight(i) * streamfunction_basis_operator(i, k) * phys_streamfunction(i)
  )
}},
```

whereas the inner product leads to the sum of

```math
{{
  spec_streamfunction(k - 4)
    * fraction(2, 2 * k + 1)
    * arbitrary_coefficient(4, k - 4)
}},
```

```math
{{
  spec_streamfunction(k - 2)
  *
  (
    fraction(2, 2 * k + 1) 
      * arbitrary_coefficient(2, k - 2)
    +
    fraction(2, 2 * k + 5) 
      * arbitrary_coefficient(4, k - 2)
      * arbitrary_coefficient(2, k)
  )
}},
```

```math
{{
  spec_streamfunction(k)
  *
  (
    fraction(2, 2 * k + 1) 
    +
    fraction(2, 2 * k + 5) 
      * arbitrary_coefficient(2, k)
      * arbitrary_coefficient(2, k)
    +
    fraction(2, 2 * k + 9) 
      * arbitrary_coefficient(4, k)
      * arbitrary_coefficient(4, k)
  )
}},
```

```math
{{
  spec_streamfunction(k + 2)
  *
  (
    fraction(2, 2 * k + 5) 
      * arbitrary_coefficient(2, k)
    +
    fraction(2, 2 * k + 9) 
      * arbitrary_coefficient(2, k + 2)
      * arbitrary_coefficient(4, k)
  )
}},
```

```math
{{
  spec_streamfunction(k + 4)
    * fraction(2, 2 * k + 9) 
    * arbitrary_coefficient(4, k)
}}.
```

Note that

```math
{{
  sum_over(
    k,
    sum_over(
      l,
      spec_streamfunction(l)
      *
      conjugate(spec_streamfunction(k))
      *
      inner_product(
        streamfunction_basis_function(l, x),
        streamfunction_basis_function(k, x)
      )
    )
  )
  =
  sum_over(
    k,
    (
      spec_streamfunction(k)
      +
      arbitrary_coefficient(2, k - 2)
      *
      spec_streamfunction(k - 2)
      +
      arbitrary_coefficient(4, k - 4)
      *
      spec_streamfunction(k - 4)
    )
    *
    conjugate(
      spec_streamfunction(k)
      +
      arbitrary_coefficient(2, k - 2)
      *
      spec_streamfunction(k - 2)
      +
      arbitrary_coefficient(4, k - 4)
      *
      spec_streamfunction(k - 4)
    )
    *
    fraction(
      2,
      2 * k + 1
    )
  )
}},
```

by utilizing

```math
{{
  sum_over(
    k,
    spec_streamfunction(k)
    *
    streamfunction_basis_function(k, x)
  )
  =
  sum_over(
    k,
    (
      spec_streamfunction(k)
      +
      arbitrary_coefficient(2, k - 2)
      *
      spec_streamfunction(k - 2)
      +
      arbitrary_coefficient(4, k - 4)
      *
      spec_streamfunction(k - 4)
    )
    *
    legendre_function(k, x)
  )
}}.
```

The weak form of the second-order derivative:

```math
{{
  integrate_domain(
    streamfunction_function_differentiated(2, x) * streamfunction_basis_function(k, x)
  )
  =
  sum_over(
    l,
    spec_streamfunction(l) * inner_product(
      streamfunction_basis_function_differentiated(l, 2, x),
      streamfunction_basis_function(k, x)
    )
  )
}}
```

leads to

```math
\begin{aligned}
{{
  -
  sum_over(
    l,
    spec_streamfunction(l) * inner_product(
      streamfunction_basis_function_differentiated(l, 1, x),
      streamfunction_basis_function_differentiated(k, 1, x)
    )
  )
}}
& =
{{
  (
    2 * k + 3
  )
  *
  (
    fraction(
      2,
      2 * k + 3
    )
    *
    spec_modulated_streamfunction(k - 2)
    -
    (
      fraction(
        2,
        2 * k + 3
      )
      +
      fraction(
        2,
        2 * k + 7
      )
    )
    *
    spec_modulated_streamfunction(k)
    +
    fraction(
      2,
      2 * k + 7
    )
    *
    spec_modulated_streamfunction(k + 2)
  )
}} \\
& =
{{
  2
  *
  (
    2 * k - 1
  )
  *
  spec_streamfunction(k - 2)
  -
  fraction(
    4 * (2 * k + 3) * (2 * k + 5),
    2 * k + 7
  )
  *
  spec_streamfunction(k)
  +
  2
  *
  (2 * k + 3)
  *
  spec_streamfunction(k + 2)
}},
\end{aligned}
```

with

```math
{{
  spec_modulated_streamfunction(k)
  =
  (
    2 * k + 3
  )
  *
  spec_streamfunction(k)
}}
```

for brevity.

Also, since the first derivative of the basis function is proportional to ${{ temperature_basis_function(k + 1, x) }}$ as shown above, the same relation as in the temperature leads to

```math
{{
  sum_over(
    k,
    sum_over(
      l,
      spec_streamfunction(l)
      *
      conjugate(spec_streamfunction(k))
      *
      inner_product(
        streamfunction_basis_function_differentiated(l, 1, x),
        streamfunction_basis_function_differentiated(k, 1, x)
      )
    )
  )
  =
  sum_over(
    k,
    fraction(
      2,
      2 * k + 3
    )
    *
    (
      (2 * k + 3)
      *
      spec_streamfunction(k)
      -
      (2 * k - 1)
      *
      spec_streamfunction(k - 2)
    )
    *
    conjugate(
      (2 * k + 3)
      *
      spec_streamfunction(k)
      -
      (2 * k - 1)
      *
      spec_streamfunction(k - 2)
    )
  )
}}.
```

The weak form of the fourth-order derivative:

```math
{{
  integrate_domain(
    streamfunction_function_differentiated(4, x) * streamfunction_basis_function(k, x)
  )
  =
  sum_over(
    l,
    spec_streamfunction(l) * inner_product(
      streamfunction_basis_function_differentiated(l, 4, x),
      streamfunction_basis_function(k, x)
    )
  )
}}
```

leads to, by utilizing the integration by parts, 

```math
{{
  sum_over(
    l,
    spec_streamfunction(l) * inner_product(
      streamfunction_basis_function_differentiated(l, 2, x),
      streamfunction_basis_function_differentiated(k, 2, x)
    )
  )
}}.
```

Due to the identity

```math
\begin{aligned}
  {{
    streamfunction_basis_function_differentiated(k, 2, x)
  }}
  & =
  {{
    - (2 * k + 3)
    *
    (
      legendre_function_differentiated(k + 1, 1, x)
      -
      legendre_function_differentiated(k + 3, 1, x)
    )
  }} \\
  & =
  {{
    (2 * k + 3)
    *
    (2 * k + 5)
    *
    legendre_function(k + 2, x)
  }},
\end{aligned}
```

we obtain

```math
{{
  integrate_domain(
    streamfunction_function_differentiated(4, x)
    *
    streamfunction_basis_function(k, x)
  )
  =
  2
  *
  (
    2 * k + 3
  )^2
  *
  (
    2 * k + 5
  )
  *
  spec_streamfunction(k)
}}.
```

## Mixed mass matrices

Inner products between ${{ streamfunction_basis_function(k, x) }}$ and ${{ temperature_basis_function(k, x) }}$ appear, which have the following sparse relations:

```math
{{
  sum_over(
    l,
    spec_streamfunction(l)
    *
    inner_product(
      streamfunction_basis_function(l, x),
      temperature_basis_function(n, x)
    )
  )
  =
  fraction(
    2 * arbitrary_coefficient(4, n - 4),
    2 * n + 1
  )
  *
  spec_streamfunction(n - 4)
  +
  (
    fraction(
      2 * arbitrary_coefficient(2, n - 2),
      2 * n + 1
    )
    -
    fraction(
      2 * arbitrary_coefficient(4, n - 2),
      2 * n + 5
    )
  )
  *
  spec_streamfunction(n - 2)
  +
  (
    fraction(
      2,
      2 * n + 1
    )
    -
    fraction(
      2 * arbitrary_coefficient(2, n),
      2 * n + 5
    )
  )
  *
  spec_streamfunction(n)
  -
  fraction(
    2,
    2 * n + 5
  )
  *
  spec_streamfunction(n + 2)
}},
```

```math
{{
  sum_over(
    l,
    spec_temperature(l)
    *
    inner_product(
      temperature_basis_function(l, x),
      streamfunction_basis_function(n, x)
    )
  )
  =
  -
  fraction(
    2,
    2 * n + 1
  )
  *
  spec_temperature(n - 2)
  +
  (
    fraction(
      2,
      2 * n + 1
    )
    -
    fraction(
      2 * arbitrary_coefficient(2, n),
      2 * n + 5
    )
  )
  *
  spec_temperature(n)
  +
  (
    fraction(
      2 * arbitrary_coefficient(2, n),
      2 * n + 5
    )
    -
    fraction(
      2 * arbitrary_coefficient(4, n),
      2 * n + 9
    )
  )
  *
  spec_temperature(n + 2)
  +
  fraction(
    2 * arbitrary_coefficient(4, n),
    2 * n + 9
  )
  *
  spec_temperature(n + 4)
}}.
```

## Reference

- [Legendre polynomials - Wikipedia](https://en.wikipedia.org/w/index.php?title=Legendre_polynomials&oldid=1370673668)
- Shen, _SIAM J. Sci. Comput._ **15**, 1994

