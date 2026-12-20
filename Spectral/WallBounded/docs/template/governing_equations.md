# Governing equations

## Physical space

### Streamfunction

We consider streamfunction ${{ phys_streamfunction_symbol }}$ satisfying:

```math
{{ velocity(x) = partial_derivative(phys_streamfunction_symbol, y) }},
```

```math
{{ velocity(y) = - partial_derivative(phys_streamfunction_symbol, x) }}.
```

By definition, we see

```math
{{
  partial_derivative(velocity(x), x)
  +
  partial_derivative(velocity(y), y)
  =
  0
}}
```

holds.

### Temperature

The temperature field ${{ original_temperature }}$ is governed by the advection-diffusion equation:

```math
{{
  partial_derivative(original_temperature, time)
  =
  - velocity(x) * partial_derivative(original_temperature, x)
  - velocity(y) * partial_derivative(original_temperature, y)
  + temperature_diffusivity * partial_derivative_operator(partial_derivative(original_temperature, x), x)
  + temperature_diffusivity * partial_derivative_operator(partial_derivative(original_temperature, y), y)
}}
```

with the Dirichlet boundary conditions ${{ original_temperature_function(time, x, - y_length / 2) }}$, ${{ original_temperature_function(time, x, y_length / 2) }}$, which for simplicity satisfy:

```math
{{
  original_temperature_function(time, x, - y_length / 2)
  +
  original_temperature_function(time, x, y_length / 2)
  =
  0
}}.
```

Instead of the temperature itself, for later convenience, we consider

```math
{{
  phys_temperature_symbol
}}
\equiv
{{
  original_temperature
  -
  fraction(
    original_temperature_function(time, x, y_length / 2)
    -
    original_temperature_function(time, x, - y_length / 2),
    y_length
  )
  *
  y
  -
  fraction(
    original_temperature_function(time, x, y_length / 2)
    +
    original_temperature_function(time, x, - y_length / 2),
    2
  )
}}
=
{{
  original_temperature
  -
  fraction(
    original_temperature_difference,
    y_length
  )
  *
  y
}},
```

yielding

```math
{{
  partial_derivative(phys_temperature_symbol, time)
  =
  - partial_derivative(phys_streamfunction_symbol, y) * partial_derivative(phys_temperature_symbol, x)
  + partial_derivative(phys_streamfunction_symbol, x) * partial_derivative(phys_temperature_symbol, y)
  + temperature_diffusivity * partial_derivative_operator(partial_derivative(phys_temperature_symbol, x), x)
  + temperature_diffusivity * partial_derivative_operator(partial_derivative(phys_temperature_symbol, y), y)
  + fraction(original_temperature_difference, y_length) * partial_derivative(phys_streamfunction_symbol, x)
}},
```

with

```math
\begin{aligned}
  & {{ phys_temperature_function(time, x, - y_length / 2) = 0 }}, \\
  & {{ phys_temperature_function(time, x, y_length / 2) = 0 }}.
\end{aligned}
```

### Momentum

With

```math
{{
  laplacian(phys_streamfunction_symbol)
  =
  partial_derivative(velocity(x), y)
  -
  partial_derivative(velocity(y), x)
}}
```

and the incompressibility constraint, the momentum balance:

```math
{{
  partial_derivative(velocity(x), time)
  =
  - velocity(x) * partial_derivative(velocity(x), x)
  - velocity(y) * partial_derivative(velocity(x), y)
  - partial_derivative(pressure, x)
  + momentum_diffusivity * partial_derivative_operator(partial_derivative(velocity(x), x), x)
  + momentum_diffusivity * partial_derivative_operator(partial_derivative(velocity(x), y), y)
}},
```

```math
{{
  partial_derivative(velocity(y), time)
  =
  - velocity(x) * partial_derivative(velocity(y), x)
  - velocity(y) * partial_derivative(velocity(y), y)
  - partial_derivative(pressure, y)
  + momentum_diffusivity * partial_derivative_operator(partial_derivative(velocity(y), x), x)
  + momentum_diffusivity * partial_derivative_operator(partial_derivative(velocity(y), y), y)
  + original_temperature
}},
```

can be reformulated as an advection-diffusion equation with respect to ${{ laplacian(phys_streamfunction_symbol) }}$:

```math
{{
  partial_derivative_operator(laplacian(phys_streamfunction_symbol), time)
  =
  - partial_derivative(phys_streamfunction_symbol, y) * partial_derivative_operator(laplacian(phys_streamfunction_symbol), x)
  + partial_derivative(phys_streamfunction_symbol, x) * partial_derivative_operator(laplacian(phys_streamfunction_symbol), y)
  + momentum_diffusivity * laplacian(laplacian(phys_streamfunction_symbol))
  - partial_derivative(phys_temperature_symbol, x)
}}.
```

With the no-slip and no-penetration conditions on the walls:

```math
\begin{aligned}
  & {{ ux_function(time, x, - y_length / 2) = 0 }}, \\
  & {{ ux_function(time, x, y_length / 2) = 0 }}, \\
  & {{ uy_function(time, x, - y_length / 2) = 0 }}, \\
  & {{ uy_function(time, x, y_length / 2) = 0 }},
\end{aligned}
```

${{ phys_streamfunction_symbol }}$ and its $y$ derivative at the walls are all zero.

## Spectral space

The (shifted) temperature and the streamfunction are expanded as

```math
{{
  phys_temperature_function(time, x, y)
  =
  sum_over(
    k,
    sum_over(
      l,
      spec_temperature_function(k, l)
      *
      fourier_function(k)
      *
      temperature_y_basis_function(l)
    )
  )
}}
```

and

```math
{{
  streamfunction_function(time, x, y)
  =
  sum_over(
    k,
    sum_over(
      l,
      spec_streamfunction_function(k, l)
      *
      fourier_function(k)
      *
      streamfunction_y_basis_function(l)
    )
  )
}},
```

respectively, where the basis function in the ${{ x }}$ direction is Fourier series:

```math
{{
  fourier_function(k)
  =
  exponential(
    fraction(
      2 * pi * x * k,
      x_length
    )
    *
    imaginary_unit
  )
}}.
```

### Temperature

Integrating ${{ phys_temperature_symbol }}$ in the whole domain with weighting functions yields:

```math
\begin{aligned}
  {{
    indefinite_integral(
      indefinite_integral(
        phys_temperature_symbol
        *
        fourier(-m)
        *
        temperature_y_basis(n),
        x
      ),
      y
    )
  }}
  & =
  {{
    indefinite_integral(
      indefinite_integral(
        sum_over(
          k,
          sum_over(
            l,
            spec_temperature(k, l)
            *
            fourier(k)
            *
            temperature_y_basis(l)
            *
            fourier(-m)
            *
            temperature_y_basis(n)
          )
        ),
        x
      ),
      y
    )
  }} \\
  & =
  {{
    indefinite_integral(
      indefinite_integral(
        sum_over(
          k,
          sum_over(
            l,
            spec_temperature(k, l)
            *
            kronecker_delta(k, m)
            *
            temperature_y_basis(l)
            *
            temperature_y_basis(n)
          )
        ),
        x
      ),
      y
    )
  }} \\
  & =
  {{
    x_length
    *
    sum_over(
      l,
      spec_temperature(m, l)
      *
      inner_product(
        temperature_y_basis(l),
        temperature_y_basis(n)
      )
    )
  }}.
\end{aligned}
```

The advective terms are

```math
{{
  temperature_advective_terms(m, n)
}}
\equiv
{{
  -
  indefinite_integral(
    indefinite_integral(
      partial_derivative(phys_streamfunction_symbol, y)
      *
      partial_derivative(phys_temperature_symbol, x)
      *
      fourier(-m)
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
      fourier(-m)
      *
      temperature_y_basis(n),
      x
    ),
    y
  )
}},
```

whose derivatives are calculated as:

```math
{{
  partial_derivative(
    phys_streamfunction_symbol,
    x
  )
  =
  sum_over(
    k,
    sum_over(
      l,
      spec_streamfunction(k, l)
      *
      fraction(2 * pi * k, x_length)
      *
      imaginary_unit
      *
      fourier(k)
      *
      streamfunction_y_basis(l)
    )
  )
}},
```

```math
{{
  partial_derivative(phys_streamfunction_symbol, y)
  =
  sum_over(
    k,
    sum_over(
      l,
      spec_streamfunction(k, l)
      *
      fourier(k)
      *
      streamfunction_y_basis_differentiated(l, 1)
    )
  )
}},
```

```math
{{
  partial_derivative(phys_temperature_symbol, x)
  =
  sum_over(
    k,
    sum_over(
      l,
      spec_temperature(k, l)
      *
      fraction(
        2 * pi * k,
        x_length
      )
      *
      imaginary_unit
      *
      fourier(k)
      *
      temperature_y_basis(l)
    )
  )
}},
```

```math
{{
  partial_derivative(phys_temperature_symbol, y)
  =
  sum_over(
    k,
    sum_over(
      l,
      spec_temperature(k, l)
      *
      fourier(k)
      *
      temperature_y_basis_differentiated(l, 1)
    )
  )
}}.
```

The products are computed in the physical space, which are then transformed back to the spectral space.

The diffusive terms are:

```math
{{
  indefinite_integral(
    indefinite_integral(
      temperature_diffusivity
      *
      partial_derivative_operator(
        partial_derivative(
          phys_temperature_symbol,
          x
        ),
        x
      )
      *
      fourier(-m)
      *
      temperature_y_basis(n),
      x
    ),
    y
  )
  =
  -
  temperature_diffusivity
  *
  (
    fraction(
      2 * pi * m,
      x_length
    )
  )^2
  *
  x_length
  *
  sum_over(
    l,
    spec_temperature(m, l)
    *
    inner_product(
      temperature_y_basis(l),
      temperature_y_basis(n)
    )
  )
}},
```

```math
{{
  indefinite_integral(
    indefinite_integral(
      temperature_diffusivity
      *
      partial_derivative_operator(
        partial_derivative(
          phys_temperature_symbol,
          y
        ),
        y
      )
      *
      fourier(-m)
      *
      temperature_y_basis(n),
      x
    ),
    y
  )
  =
  temperature_diffusivity
  *
  x_length
  *
  sum_over(
    l,
    spec_temperature(m, l)
    *
    inner_product(
      temperature_y_basis_differentiated(l, 2),
      temperature_y_basis(n)
    )
  )
}}.
```

The additional term due to the temperature shift:

```math
{{
  indefinite_integral(
    indefinite_integral(
      fraction(
        original_temperature_difference,
        y_length
      )
      *
      partial_derivative(
        phys_streamfunction_symbol,
        x
      )
      *
      fourier(-m)
      *
      temperature_y_basis(n),
      x
    ),
    y
  )
}}
```

leads to

```math
{{
  fraction(original_temperature_difference, y_length)
  *
  fraction(2 * pi * m, x_length)
  *
  imaginary_unit
  *
  x_length
  *
  sum_over(
    l,
    spec_streamfunction(m, l)
    *
    inner_product(
      streamfunction_y_basis(l),
      temperature_y_basis(n)
    )
  )
}}.
```

To conclude, the equation evolving the temperature field leads to

```math
{{
  sum_over(
    l,
    total_derivative(
      spec_temperature(m, l),
      time
    )
    *
    inner_product(
      temperature_y_basis(l),
      temperature_y_basis(n) 
    )
  )
  =
  fraction(temperature_advective_terms(m, n), x_length)
  -
  temperature_diffusivity
  *
  (
    fraction(
      2 * pi * m,
      x_length
    )
  )^2
  *
  sum_over(
    l,
    spec_temperature(m, l)
    *
    inner_product(
      temperature_y_basis(l),
      temperature_y_basis(n) 
    )
  )
  +
  temperature_diffusivity
  *
  sum_over(
    l,
    spec_temperature(m, l)
    *
    inner_product(
      temperature_y_basis_differentiated(l, 2),
      temperature_y_basis(n)
    )
  )
  +
  fraction(original_temperature_difference, y_length)
  *
  fraction(2 * pi * m, x_length)
  *
  imaginary_unit
  *
  sum_over(
    l,
    spec_streamfunction(m, l)
    *
    inner_product(
      streamfunction_y_basis(l),
      temperature_y_basis(n)
    )
  )
}}.
```

### Streamfunction

Integrating ${{ phys_streamfunction_symbol }}$ in the whole domain with weighting functions yields:

```math
{{
  indefinite_integral(
    indefinite_integral(
      phys_streamfunction_symbol
      *
      fourier(-m)
      *
      streamfunction_y_basis(n),
      x
    ),
    y
  )
  =
  x_length
  *
  sum_over(
    l,
    spec_streamfunction(m, l)
    *
    inner_product(
      streamfunction_y_basis(l),
      streamfunction_y_basis(n) 
    )
  )
}}.
```

The time derivative term leads to

```math
{{
  indefinite_integral(
    indefinite_integral(
      partial_derivative_operator(
        laplacian(phys_streamfunction_symbol),
        time
      )
      *
      fourier(-m)
      *
      streamfunction_y_basis(n),
      x
    ),
    y
  )
  =
  x_length
  *
  (
    -
    (
      fraction(
        2 * pi * m,
        x_length
      )
    )^2
    *
    sum_over(
      l,
      total_derivative(
        spec_streamfunction(m, l),
        time
      )
      *
      inner_product(
        streamfunction_y_basis(l),
        streamfunction_y_basis(n) 
      )
    )
    +
    sum_over(
      l,
      total_derivative(
        spec_streamfunction(m, l),
        time
      )
      *
      inner_product(
        streamfunction_y_basis_differentiated(l, 2),
        streamfunction_y_basis(n) 
      )
    )
  )
}}.
```

The advective terms are

```math
{{
  streamfunction_advective_terms(m, n)
}}
\equiv
{{
  -
  indefinite_integral(
    indefinite_integral(
      partial_derivative(phys_streamfunction_symbol, y)
      *
      partial_derivative_operator(laplacian(phys_streamfunction_symbol), x)
      *
      fourier(-m)
      *
      streamfunction_y_basis(n),
      x
    ),
    y
  )
  +
  indefinite_integral(
    indefinite_integral(
      partial_derivative(phys_streamfunction_symbol, x)
      *
      partial_derivative_operator(laplacian(phys_streamfunction_symbol), y)
      *
      fourier(-m)
      *
      streamfunction_y_basis(n),
      x
    ),
    y
  )
}},
```

whose derivatives are calculated by differentiating the basis functions.

The diffusive terms are

```math
{{
  indefinite_integral(
    indefinite_integral(
      momentum_diffusivity
      *
      partial_derivative_operator(
        partial_derivative_operator(
          partial_derivative_operator(
            partial_derivative(
              phys_streamfunction_symbol,
              x
            ),
            x
          ),
          x
        ),
        x
      )
      *
      fourier(-m)
      *
      streamfunction_y_basis(n),
      x
    ),
    y
  )
  =
  momentum_diffusivity
  *
  x_length
  *
  (
    fraction(
      2 * pi * m,
      x_length
    )
  )^4
  *
  sum_over(
    l,
    spec_streamfunction(m, l)
    *
    inner_product(
      streamfunction_y_basis(l),
      streamfunction_y_basis(n)
    )
  )
}},
```

```math
{{
  indefinite_integral(
    indefinite_integral(
      2
      *
      momentum_diffusivity
      *
      partial_derivative_operator(
        partial_derivative_operator(
          partial_derivative_operator(
            partial_derivative(
              phys_streamfunction_symbol,
              y
            ),
            y
          ),
          x
        ),
        x
      )
      *
      fourier(-m)
      *
      streamfunction_y_basis(n),
      x
    ),
    y
  )
  =
  -
  2
  *
  momentum_diffusivity
  *
  x_length
  *
  (
    fraction(
      2 * pi * m,
      x_length
    )
  )^2
  *
  sum_over(
    l,
    spec_streamfunction(m, l)
    *
    inner_product(
      streamfunction_y_basis_differentiated(l, 2),
      streamfunction_y_basis(n)
    )
  )
}},
```

```math
{{
  indefinite_integral(
    indefinite_integral(
      momentum_diffusivity
      *
      partial_derivative_operator(
        partial_derivative_operator(
          partial_derivative_operator(
            partial_derivative(
              phys_streamfunction_symbol,
              y
            ),
            y
          ),
          y
        ),
        y
      )
      *
      fourier(-m)
      *
      streamfunction_y_basis(n),
      x
    ),
    y
  )
  =
  momentum_diffusivity
  *
  x_length
  *
  sum_over(
    l,
    spec_streamfunction(m, l)
    *
    inner_product(
      streamfunction_y_basis_differentiated(l, 4),
      streamfunction_y_basis(n)
    )
  )
}}.
```

The buoyancy contribution

```math
{{
  -
  indefinite_integral(
    indefinite_integral(
      partial_derivative(
        phys_temperature_symbol,
        x
      )
      *
      fourier(-m)
      *
      streamfunction_y_basis(n),
      x
    ),
    y
  )
}}
```

leads to

```math
{{
  -
  fraction(
    2 * pi * m,
    x_length
  )
  *
  imaginary_unit
  *
  x_length
  *
  sum_over(
    l,
    spec_temperature(m, l)
    *
    inner_product(
      temperature_y_basis(l),
      streamfunction_y_basis(n)
    )
  )
}}.
```

To conclude, the equation evolving the streamfunction leads to

```math
{{
  -
  (
    fraction(
      2 * pi * m,
      x_length
    )
  )^2
  *
  sum_over(
    l,
    total_derivative(
      spec_streamfunction(m, l),
      time
    )
    *
    inner_product(
      streamfunction_y_basis(l),
      streamfunction_y_basis(n) 
    )
  )
  +
  sum_over(
    l,
    total_derivative(
      spec_streamfunction(m, l),
      time
    )
    *
    inner_product(
      streamfunction_y_basis_differentiated(l, 2),
      streamfunction_y_basis(n) 
    )
  )
  =
  fraction(streamfunction_advective_terms(m, n), x_length)
  +
  momentum_diffusivity
  *
  (
    fraction(
      2 * pi * m,
      x_length
    )
  )^4
  *
  sum_over(
    l,
    spec_streamfunction(m, l)
    *
    inner_product(
      streamfunction_y_basis(l),
      streamfunction_y_basis(n)
    )
  )
  -
  2
  *
  momentum_diffusivity
  *
  (
    fraction(
      2 * pi * m,
      x_length
    )
  )^2
  *
  sum_over(
    l,
    spec_streamfunction(m, l)
    *
    inner_product(
      streamfunction_y_basis_differentiated(l, 2),
      streamfunction_y_basis(n)
    )
  )
  +
  momentum_diffusivity
  *
  sum_over(
    l,
    spec_streamfunction(m, l)
    *
    inner_product(
      streamfunction_y_basis_differentiated(l, 4),
      streamfunction_y_basis(n)
    )
  )
  -
  fraction(
    2 * pi * m,
    x_length
  )
  *
  imaginary_unit
  *
  sum_over(
    l,
    spec_temperature(m, l)
    *
    inner_product(
      temperature_y_basis(l),
      streamfunction_y_basis(n)
    )
  )
}}.
```

