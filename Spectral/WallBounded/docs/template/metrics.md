# Metrics

## Heat flux

Heat flux ${{ heat_flux }}$, which is a rate of heat transfer per unit cross-section, is computed as

```math
{{
  heat_flux
  =
  fraction(
    1,
    x_length
  )
  *
  indefinite_integral(
    -
    partial_derivative(phys_streamfunction_symbol, x)
    *
    original_temperature_symbol
    -
    temperature_diffusivity
    *
    partial_derivative(original_temperature_symbol, y),
    x
  )
}}.
```

Its ${{ y }}$-averaged quantity:

```math
\begin{aligned}
{{
  fraction(
    1,
    x_length * y_length
  )
  *
  indefinite_integral(
    heat_flux,
    y
  )
}}
& =
{{
  fraction(
    1,
    x_length * y_length
  )
  *
  indefinite_integral(
    indefinite_integral(
      -
      partial_derivative(phys_streamfunction_symbol, x)
      *
      original_temperature_symbol
      -
      temperature_diffusivity
      *
      partial_derivative(original_temperature_symbol, y),
      x
    ),
    y
  )
}} \\
& =
{{
  -
  fraction(
    1,
    x_length * y_length
  )
  *
  indefinite_integral(
    indefinite_integral(
      partial_derivative(phys_streamfunction_symbol, x)
      *
      original_temperature_symbol,
      x
    ),
    y
  )
  -
  fraction(
    1,
    x_length * y_length
  )
  *
  temperature_diffusivity
  *
  evaluated_between(
    indefinite_integral(
      original_temperature_symbol,
      x
    ),
    - 1,
    1
  )
}}
\end{aligned}
```

can be used to evaluate the heat flux enhancement of the system.

Since the temperature field is decomposed in this project:

```math
{{
  original_temperature_symbol
  =
  phys_temperature_symbol
  +
  fraction(
    original_temperature_difference,
    2
  )
  *
  y
}},
```

the advective contribution leads to

```math
{{
  fraction(
    1,
    x_length * y_length
  )
  *
  indefinite_integral(
    indefinite_integral(
      -
      partial_derivative(phys_streamfunction_symbol, x)
      *
      phys_temperature_symbol
      -
      partial_derivative(phys_streamfunction_symbol, x)
      *
      fraction(
        original_temperature_difference,
        2
      )
      *
      y,
      x
    ),
    y
  )
  =
  -
  fraction(
    1,
    x_length * y_length
  )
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
}},
```

where the second term disappears due to the periodic boundary condition in ${{ x }}$.

The diffusive contribution leads to

```math
{{
  -
  temperature_diffusivity
  *
  fraction(
    original_temperature_difference,
    y_length
  )
}},
```

which is equal to the conductive heat flux (in the absence of advective effect).

On the walls (${{ y = -1 }}$ or ${{ y = 1 }}$), we have

```math
{{
  -
  temperature_diffusivity
  *
  fraction(
    1,
    x_length
  )
  *
  indefinite_integral(
    partial_derivative(phys_temperature_symbol, y),
    x
  )
  =
  -
  temperature_diffusivity
  *
  fraction(
    1,
    x_length
  )
  *
  indefinite_integral(
    sum_over(
      k,
      sum_over(
        l,
        spec_temperature(k, l)
        *
        x_basis(k)
        *
        temperature_y_basis_differentiated(l, 1)
      )
    ),
    x
  )
}}
=
\begin{cases}
  {{
    -
    temperature_diffusivity
    *
    fraction(
      1,
      x_length
    )
    *
    indefinite_integral(
      sum_over(
        k,
        sum_over(
          l,
          spec_temperature(k, l)
          *
          x_basis(k)
          *
          (
            -1
          )^l
          *
          (
            2 * l + 3
          )
        )
      ),
      x
    )
  }}
  &
  y = - 1, \\
  {{
    -
    temperature_diffusivity
    *
    fraction(
      1,
      x_length
    )
    *
    indefinite_integral(
      sum_over(
        k,
        sum_over(
          l,
          -
          spec_temperature(k, l)
          *
          x_basis(k)
          *
          (
            2 * l + 3
          )
        )
      ),
      x
    )
  }}
  &
  y = 1.
\end{cases}
```

Due to the periodicity, Fourier series are zero except ${{ k = 0 }}$, giving:

```math
{{
  heat_flux
}}
=
\begin{cases}
  {{
    -
    temperature_diffusivity
    *
    (
      fraction(
        original_temperature_difference,
        2
      )
      +
      sum_over(
        l,
        (
          -1
        )^l
        *
        (
          2 * l + 3
        )
        *
        spec_temperature(0, l)
      )
    )
  }}
  &
  y = - 1, \\
  {{
    -
    temperature_diffusivity
    *
    (
      fraction(
        original_temperature_difference,
        2
      )
      -
      sum_over(
        l,
        (
          2 * l + 3
        )
        *
        spec_temperature(0, l)
      )
    )
  }}
  &
  y = 1.
\end{cases}
```

## Thermal dissipation

Thermal dissipation ${{ thermal_dissipation }}$ is

```math
{{
  indefinite_integral(
    indefinite_integral(
      temperature_diffusivity
      *
      (
        (
          partial_derivative(original_temperature_symbol, x)
        )^2
        +
        (
          partial_derivative(original_temperature_symbol, y)
        )^2
      ),
      x
    ),
    y
  )
  =
  indefinite_integral(
    indefinite_integral(
      temperature_diffusivity
      *
      (
        (
          partial_derivative(phys_temperature_symbol, x)
        )^2
        +
        (
          partial_derivative(phys_temperature_symbol, y)
        )^2
        +
        partial_derivative(phys_temperature_symbol, y)
        *
        original_temperature_difference
        +
        (
          fraction(original_temperature_difference, 2)
        )^2
      ),
      x
    ),
    y
  )
}}.
```

In the absence of advective effect, the thermal dissipation leads to

```math
{{
  indefinite_integral(
    indefinite_integral(
      temperature_diffusivity
      *
      (
        fraction(original_temperature_difference, 2)
      )^2,
      x
    ),
    y
  )
  =
  temperature_diffusivity
  *
  x_length
  *
  y_length
  *
  (
    fraction(original_temperature_difference, 2)
  )^2
}}.
```

## Kinetic dissipation

Kinetic dissipation ${{ kinetic_dissipation }}$ is

```math
{{
  indefinite_integral(
    indefinite_integral(
      momentum_diffusivity
      *
      (
        (
          partial_derivative_operator(
            partial_derivative(phys_streamfunction_symbol, y),
            x
          )
        )^2
        +
        (
          partial_derivative_operator(
            partial_derivative(phys_streamfunction_symbol, y),
            y
          )
        )^2
        +
        (
          partial_derivative_operator(
            - partial_derivative(phys_streamfunction_symbol, x),
            x
          )
        )^2
        +
        (
          partial_derivative_operator(
            - partial_derivative(phys_streamfunction_symbol, x),
            y
          )
        )^2
      ),
      x
    ),
    y
  )
}}.
```

