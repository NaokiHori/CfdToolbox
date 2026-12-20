# Conservation

## Temperature

We define quadratic quantity:

```math
{{
  temperature_quadratic_quantity
}}
\equiv
{{
  fraction(
    phys_temperature_symbol^2,
    2
  )
}},
```

and consider the integral of it:

```math
{{
  volume_integrated_temperature_quadratic_quantity
}}
\equiv
{{
  indefinite_integral(
    indefinite_integral(
      temperature_quadratic_quantity,
      x
    ),
    y
  )
}}
```

to verify the global conservation law.

Series expansion of it:

```math
{{
  indefinite_integral(
    indefinite_integral(
      1
      /
      2
      *
      sum_over(
        k,
        sum_over(
          l,
          sum_over(
            m,
            sum_over(
              n,
              spec_temperature(k, l)
              *
              spec_temperature(m, n)
              *
              x_basis(k)
              *
              temperature_y_basis(l)
              *
              x_basis(m)
              *
              temperature_y_basis(n)
            )
          )
        )
      ),
      x
    ),
    y
  )
}}
```

yields

```math
{{
  1
  /
  2
  *
  x_length
  *
  sum_over(
    k,
    sum_over(
      l,
      sum_over(
        n,
        spec_temperature(k, l)
        *
        conjugate(spec_temperature(k, n))
        *
        inner_product(
          temperature_y_basis(l),
          temperature_y_basis(n)
        )
      )
    )
  )
}}.
```

The time derivative of ${{ volume_integrated_temperature_quadratic_quantity }}$ leads to

```math
{{
  total_derivative(
    volume_integrated_temperature_quadratic_quantity,
    time
  )
  =
  1
  /
  2
  *
  x_length
  *
  sum_over(
    k,
    sum_over(
      l,
      sum_over(
        n,
        (
          total_derivative(spec_temperature(k, l), time)
          *
          conjugate(spec_temperature(k, n))
          +
          spec_temperature(k, l)
          *
          total_derivative(conjugate(spec_temperature(k, n)), time)
        )
        *
        inner_product(
          temperature_y_basis(l),
          temperature_y_basis(n)
        )
      )
    )
  )
}},
```

where the second term is, due to the complex-conjugate nature of $\tau$ and the symmetry of the mass matrix, identical to the first one, giving

```math
{{
  total_derivative(
    volume_integrated_temperature_quadratic_quantity,
    time
  )
  =
  x_length
  *
  sum_over(
    k,
    sum_over(
      l,
      sum_over(
        n,
        total_derivative(spec_temperature(k, l), time)
        *
        inner_product(
          temperature_y_basis(l),
          temperature_y_basis(n)
        )
        *
        conjugate(spec_temperature(k, n))
      )
    )
  )
}}.
```

Note that this term appears by multiplying the advection-diffusion equation of temperature by ${{ conjugate(spec_temperature(k, n)) }}$ and summing over all wavenumbers.

The advective terms lead to

```math
\begin{aligned}
{{
  x_length
  *
  sum_over(
    k,
    sum_over(
      n,
      fraction(
        temperature_advective_terms(k, n),
        x_length
      )
      *
      conjugate(spec_temperature(k, n))
    )
  )
}}
& =
{{
  sum_over(
    k,
    sum_over(
      n,
      (
        -
        indefinite_integral(
          indefinite_integral(
            partial_derivative(phys_streamfunction_symbol, y)
            *
            partial_derivative(phys_temperature_symbol, x)
            *
            conjugate(spec_temperature(k, n))
            *
            x_basis(-k)
            *
            temperature_y_basis(n),
            x
          ),
          y
        )
        +
        indefinite_integral(
          indefinite_integral(
            partial_derivative(phys_streamfunction_symbol, x)
            *
            partial_derivative(phys_temperature_symbol, y)
            *
            conjugate(spec_temperature(k, n))
            *
            x_basis(-k)
            *
            temperature_y_basis(n),
            x
          ),
          y
        )
      )
    )
  )
}} \\
& =
{{
  sum_over(
    k,
    sum_over(
      n,
      (
        -
        indefinite_integral(
          indefinite_integral(
            partial_derivative(phys_streamfunction_symbol, y)
            *
            partial_derivative(phys_temperature_symbol, x)
            *
            spec_temperature(k, n)
            *
            x_basis(k)
            *
            temperature_y_basis(n),
            x
          ),
          y
        )
        +
        indefinite_integral(
          indefinite_integral(
            partial_derivative(phys_streamfunction_symbol, x)
            *
            partial_derivative(phys_temperature_symbol, y)
            *
            spec_temperature(k, n)
            *
            x_basis(k)
            *
            temperature_y_basis(n),
            x
          ),
          y
        )
      )
    )
  )
}} \\
& =
{{
  -
  indefinite_integral(
    indefinite_integral(
      partial_derivative(phys_streamfunction_symbol, y)
      *
      partial_derivative(phys_temperature_symbol, x)
      *
      phys_temperature_symbol,
      x
    ),
    y
  )
  +
  indefinite_integral(
    indefinite_integral(
      partial_derivative(phys_streamfunction_symbol, x)
      *
      partial_derivative(phys_temperature_symbol, y)
      *
      phys_temperature_symbol,
      x
    ),
    y
  )
}} \\
& =
{{
  -
  indefinite_integral(
    indefinite_integral(
      partial_derivative(phys_streamfunction_symbol, y)
      *
      partial_derivative(temperature_quadratic_quantity, x),
      x
    ),
    y
  )
  +
  indefinite_integral(
    indefinite_integral(
      partial_derivative(phys_streamfunction_symbol, x)
      *
      partial_derivative(temperature_quadratic_quantity, y),
      x
    ),
    y
  )
}},
\end{aligned}
```

which is the volume-integrated advection of quadratic quantity, which is zero due to the boundary conditions and the incompressibility.

The ${{ x }}$ component of diffusive term leads to

```math
{{
  x_length
  *
  sum_over(
    k,
    sum_over(
      n,
      -
      temperature_diffusivity
      *
      (
        fraction(
          2 * pi * k,
          x_length
        )
      )^2
      *
      sum_over(
        l,
        spec_temperature(k, l)
        *
        inner_product(
          temperature_y_basis(l),
          temperature_y_basis(n) 
        )
      )
      *
      conjugate(spec_temperature(k, n))
    )
  )
  =
  -
  x_length
  *
  temperature_diffusivity
  *
  sum_over(
    k,
    sum_over(
      n,
      (
        fraction(
          2 * pi * k,
          x_length
        )
      )^2
      *
      (
        spec_temperature(k, n)
        -
        spec_temperature(k, n - 2)
      )
      *
      conjugate(
        spec_temperature(k, n)
        -
        spec_temperature(k, n - 2)
      )
      *
      fraction(
        2,
        2 * n + 1
      )
    )
  )
}},
```

while the ${{ y }}$ component leads to

```math
{{
  x_length
  *
  sum_over(
    k,
    sum_over(
      n,
      temperature_diffusivity
      *
      sum_over(
        l,
        spec_temperature(k, l)
        *
        inner_product(
          temperature_y_basis_differentiated(l, 2),
          temperature_y_basis(n)
        )
      )
      *
      conjugate(spec_temperature(k, n))
    )
  )
  =
  -
  x_length
  *
  temperature_diffusivity
  *
  sum_over(
    k,
    sum_over(
      n,
      (
        4 * n + 6
      )
      *
      spec_temperature(k, n)
      *
      conjugate(spec_temperature(k, n))
    )
  )
}},
```

which are non-positive.

The shift term leads to

```math
{{
  x_length
  *
  sum_over(
    k,
    sum_over(
      n,
      fraction(original_temperature_difference, y_length)
      *
      fraction(2 * pi * k, x_length)
      *
      imaginary_unit
      *
      sum_over(
        l,
        spec_streamfunction(k, l)
        *
        inner_product(
          streamfunction_y_basis(l),
          temperature_y_basis(n)
        )
      )
      *
      conjugate(spec_temperature(k, n))
    )
  )
  =
  fraction(original_temperature_difference, y_length)
  *
  indefinite_integral(
    indefinite_integral(
      partial_derivative(phys_streamfunction_symbol, x)
      *
      phys_temperature_symbol,
      x
    ),
    y
  )
}}.
```

## Streamfunction

We define quadratic quantity:

```math
\begin{aligned}
{{
  streamfunction_quadratic_quantity
}}
& \equiv
{{
  fraction(
    1,
    2
  )
  *
  (
    velocity(x)^2
    +
    velocity(y)^2
  )
}} \\
& =
{{
  fraction(
    1,
    2
  )
  *
  (
    (
      partial_derivative(phys_streamfunction_symbol, y)
    )^2
    +
    (
      - partial_derivative(phys_streamfunction_symbol, x)
    )^2
  )
}},
\end{aligned}
```

and consider the integral of it:

```math
{{
  volume_integrated_streamfunction_quadratic_quantity
}}
\equiv
{{
  indefinite_integral(
    indefinite_integral(
      streamfunction_quadratic_quantity,
      x
    ),
    y
  )
}}
```

to verify the global conservation law.

Series expansion of it:

```math
{{
  indefinite_integral(
    indefinite_integral(
      1
      /
      2
      *
      sum_over(
        k,
        sum_over(
          l,
          sum_over(
            m,
            sum_over(
              n,
              spec_streamfunction(k, l)
              *
              spec_streamfunction(m, n)
              *
              x_basis(k)
              *
              streamfunction_y_basis_differentiated(l, 1)
              *
              x_basis(m)
              *
              streamfunction_y_basis_differentiated(n, 1)
            )
          )
        )
      )
      -
      1
      /
      2
      *
      sum_over(
        k,
        sum_over(
          l,
          sum_over(
            m,
            sum_over(
              n,
              spec_streamfunction(k, l)
              *
              spec_streamfunction(m, n)
              *
              fraction(
                2 * pi * k,
                x_length
              )
              *
              fraction(
                2 * pi * m,
                x_length
              )
              *
              x_basis(k)
              *
              streamfunction_y_basis(l)
              *
              x_basis(m)
              *
              streamfunction_y_basis(n)
            )
          )
        )
      ),
      x
    ),
    y
  )
}}
```

yields

```math
{{
  1
  /
  2
  *
  x_length
  *
  sum_over(
    k,
    sum_over(
      l,
      sum_over(
        n,
        spec_streamfunction(k, l)
        *
        conjugate(spec_streamfunction(k, n))
        *
        inner_product(
          streamfunction_y_basis_differentiated(l, 1),
          streamfunction_y_basis_differentiated(n, 1)
        )
      )
    )
  )
  +
  1
  /
  2
  *
  x_length
  *
  sum_over(
    k,
    sum_over(
      l,
      sum_over(
        n,
        spec_streamfunction(k, l)
        *
        conjugate(spec_streamfunction(k, n))
        *
        (
          fraction(
            2 * pi * k,
            x_length
          )
        )^2
        *
        inner_product(
          streamfunction_y_basis(l),
          streamfunction_y_basis(n)
        )
      )
    )
  )
}}.
```

The time derivative of ${{ volume_integrated_streamfunction_quadratic_quantity }}$ leads to, in the same manner as the temperature (the two terms are identical due to the symmetry of the matrix),

```math
{{
  total_derivative(
    volume_integrated_streamfunction_quadratic_quantity,
    time
  )
  =
  -
  x_length
  *
  sum_over(
    k,
    sum_over(
      l,
      sum_over(
        n,
        total_derivative(spec_streamfunction(k, l), time)
        *
        inner_product(
          streamfunction_y_basis_differentiated(l, 2),
          streamfunction_y_basis(n)
        )
        *
        conjugate(spec_streamfunction(k, n))
      )
    )
  )
  +
  x_length
  *
  sum_over(
    k,
    sum_over(
      l,
      sum_over(
        n,
        total_derivative(spec_streamfunction(k, l), time)
        *
        (
          fraction(
            2 * pi * k,
            x_length
          )
        )^2
        *
        inner_product(
          streamfunction_y_basis(l),
          streamfunction_y_basis(n)
        )
        *
        conjugate(spec_streamfunction(k, n))
      )
    )
  )
}}.
```

This expression is obtained by multiplying the equation of ${{ laplacian(phys_streamfunction_symbol) }}$ by ${{ - conjugate(spec_streamfunction(k, n)) }}$ (note the minus sign) and summing over all wavenumbers.

The advective terms lead to

```math
\begin{aligned}
{{
  -
  x_length
  *
  sum_over(
    k,
    sum_over(
      n,
      fraction(
        streamfunction_advective_terms(k, n),
        x_length
      )
      *
      conjugate(spec_streamfunction(k, n))
    )
  )
}}
& =
{{
  sum_over(
    k,
    sum_over(
      n,
      indefinite_integral(
        indefinite_integral(
          (
            partial_derivative(
              phys_streamfunction_symbol,
              y
            )
            *
            partial_derivative_operator(
              laplacian(phys_streamfunction_symbol),
              x
            )
            -
            partial_derivative(
              phys_streamfunction_symbol,
              x
            )
            *
            partial_derivative_operator(
              laplacian(phys_streamfunction_symbol),
              y
            )
          )
          *
          conjugate(spec_streamfunction(k, n))
          *
          x_basis(- k)
          *
          streamfunction_y_basis(n),
          x
        ),
        y
      )
    )
  )
}} \\
& =
{{
  indefinite_integral(
    indefinite_integral(
      (
        partial_derivative(
          phys_streamfunction_symbol,
          y
        )
        *
        partial_derivative_operator(
          laplacian(phys_streamfunction_symbol),
          x
        )
        -
        partial_derivative(
          phys_streamfunction_symbol,
          x
        )
        *
        partial_derivative_operator(
          laplacian(phys_streamfunction_symbol),
          y
        )
      )
      *
      phys_streamfunction_symbol,
      x
    ),
    y
  )
}}.
\end{aligned}
```

Since the integrand can be reformulated as

```math
{{
  -
  partial_derivative(
    phys_streamfunction_symbol,
    y
  )
  *
  partial_derivative_operator(
    -
    phys_streamfunction_symbol
    *
    laplacian(phys_streamfunction_symbol),
    x
  )
  +
  partial_derivative(
    phys_streamfunction_symbol,
    x
  )
  *
  partial_derivative_operator(
    -
    phys_streamfunction_symbol
    *
    laplacian(phys_streamfunction_symbol),
    y
  )
  -
  laplacian(phys_streamfunction_symbol)
  *
  (
    partial_derivative(
      phys_streamfunction_symbol,
      y
    )
    *
    partial_derivative(
      phys_streamfunction_symbol,
      x
    )
    -
    partial_derivative(
      phys_streamfunction_symbol,
      x
    )
    *
    partial_derivative(
      phys_streamfunction_symbol,
      y
    )
  )
}},
```

we see that the term represents the advection of ${{ - phys_streamfunction_symbol * laplacian(phys_streamfunction_symbol) }}$, which is zero due to the boundary conditions and the incompressibility.

The diffusive terms lead to

```math
{{
  -
  x_length
  *
  sum_over(
    k,
    sum_over(
      n,
      momentum_diffusivity
      *
      (
        fraction(
          2 * pi * k,
          x_length
        )
      )^4
      *
      sum_over(
        l,
        spec_streamfunction(k, l)
        *
        inner_product(
          streamfunction_y_basis(l),
          streamfunction_y_basis(n)
        )
      )
      *
      conjugate(spec_streamfunction(k, n))
    )
  )
  =
  -
  momentum_diffusivity
  *
  x_length
  *
  sum_over(
    k,
    sum_over(
      n,
      (
        fraction(
          2 * pi * k,
          x_length
        )
      )^4
      *
      (
        spec_streamfunction(k, n)
        +
        arbitrary_coefficient(2, n - 2)
        *
        spec_streamfunction(k, n - 2)
        +
        arbitrary_coefficient(4, n - 4)
        *
        spec_streamfunction(k, n - 4)
      )
      *
      conjugate(
        spec_streamfunction(k, n)
        +
        arbitrary_coefficient(2, n - 2)
        *
        spec_streamfunction(k, n - 2)
        +
        arbitrary_coefficient(4, n - 4)
        *
        spec_streamfunction(k, n - 4)
      )
      *
      fraction(
        2,
        2 * n + 1
      )
    )
  )
}},
```

```math
{{
  -
  x_length
  *
  sum_over(
    k,
    sum_over(
      n,
      -
      2
      *
      momentum_diffusivity
      *
      (
        fraction(
          2 * pi * k,
          x_length
        )
      )^2
      *
      sum_over(
        l,
        spec_streamfunction(k, l)
        *
        inner_product(
          streamfunction_y_basis_differentiated(l, 2),
          streamfunction_y_basis(n)
        )
      )
      *
      conjugate(spec_streamfunction(k, n))
    )
  )
  =
  -
  2
  *
  momentum_diffusivity
  *
  x_length
  *
  sum_over(
    k,
    sum_over(
      n,
      (
        fraction(
          2 * pi * k,
          x_length
        )
      )^2
      *
      fraction(
        2,
        2 * n + 3
      )
      *
      (
        (2 * n + 3)
        *
        spec_streamfunction(k, n)
        -
        (2 * n - 1)
        *
        spec_streamfunction(k, n - 2)
      )
      *
      conjugate(
        (2 * n + 3)
        *
        spec_streamfunction(k, n)
        -
        (2 * n - 1)
        *
        spec_streamfunction(k, n - 2)
      )
    )
  )
}},
```

```math
{{
  -
  x_length
  *
  sum_over(
    k,
    sum_over(
      n,
      momentum_diffusivity
      *
      sum_over(
        l,
        spec_streamfunction(k, l)
        *
        inner_product(
          streamfunction_y_basis_differentiated(l, 4),
          streamfunction_y_basis(n)
        )
      )
      *
      conjugate(spec_streamfunction(k, n))
    )
  )
  =
  -
  momentum_diffusivity
  *
  x_length
  *
  sum_over(
    k,
    sum_over(
      n,
      2
      *
      (2 * n + 3)^2
      *
      (2 * n + 5)
      *
      spec_streamfunction(k, n)
      *
      conjugate(spec_streamfunction(k, n))
    )
  )
}},
```

which are non-positive.

The buoyancy term leads to

```math
{{
  -
  x_length
  *
  sum_over(
    k,
    sum_over(
      n,
      -
      fraction(
        2 * pi * k,
        x_length
      )
      *
      imaginary_unit
      *
      sum_over(
        l,
        spec_temperature(k, l)
        *
        inner_product(
          temperature_y_basis(l),
          streamfunction_y_basis(n)
        )
      )
      *
      conjugate(spec_streamfunction(k, n))
    )
  )
  =
  indefinite_integral(
    indefinite_integral(
      partial_derivative(phys_temperature_symbol, x)
      *
      phys_streamfunction_symbol,
      x
    ),
    y
  )
}},
```

which is, by integration by parts:

```math
{{
  indefinite_integral(
    indefinite_integral(
      -
      partial_derivative(phys_streamfunction_symbol, x)
      *
      phys_temperature_symbol,
      x
    ),
    y
  )
  =
  indefinite_integral(
    indefinite_integral(
      velocity(y)
      *
      phys_temperature_symbol,
      x
    ),
    y
  )
}}.
```

## Conditions for exact conservation

The diffusive and shift terms are analytically evaluated, and thus are always exact.
The advective terms, on the other hand, are computed by multiplying fields at grid points in the physical space, followed by numerical integration.
The quadratic conservation of the advective term shown above requires that these integrals are evaluated exactly.

An ${{ y_dof_physical }}$-point Gauss-Legendre quadrature has ${{ 2 * y_dof_physical }}$ degrees of freedom (nodes and weights), and integrates polynomials up to degree ${{ 2 * y_dof_physical - 1 }}$ exactly.
The integrands in the advective terms are products of three fields (e.g., ${{ phys_temperature_symbol }}$, the derivative of ${{ phys_streamfunction_symbol }}$, and the derivative of ${{ phys_temperature_symbol }}$), whose polynomial degrees in ${{ y }}$ are summed up.
With ${{ y_dof_spectral }}$ modes in ${{ y }}$, the highest degree is ${{ 3 * y_dof_spectral + 4 }}$ for the temperature, and ${{ 3 * y_dof_spectral + 8 }}$ for the streamfunction.
Requiring ${{ 2 * y_dof_physical - 1 }} \ge {{ 3 * y_dof_spectral + 8 }}$ yields the number of points in the physical space in ${{ y }}$:

```math
{{ y_dof_physical }}
\ge
{{
  fraction(
    3 * y_dof_spectral + 9,
    2
  )
}},
```

indicating that the $3/2$ rule, which is sufficient for the products of two fields, is not enough.

