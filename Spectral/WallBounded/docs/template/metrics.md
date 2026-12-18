# Metrics

## Heat flux on the walls

Heat flux on the walls ${{ heat_flux_on_the_walls_symbol }}$ is

```math
{{
  -
  indefinite_integral(
    temperature_diffusivity
    *
    partial_derivative(original_temperature_symbol, y),
    x
  )
}}
```

evaluated at ${{ y = - 1 }}$ or ${{ y = 1 }}$.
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

the heat flux leads to

```math
{{
  -
  temperature_diffusivity
  *
  x_length
  *
  fraction(
    original_temperature_difference,
    2
  )
  -
  indefinite_integral(
    temperature_diffusivity
    *
    partial_derivative(phys_temperature_symbol, y),
    x
  )
}},
```

where the first and the second terms denote the conductive and the advective contributions, respectively.
By expanding the temperature field, the advective contribution yields

```math
{{
  -
  temperature_diffusivity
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
  heat_flux_on_the_walls_symbol
}}
=
\begin{cases}
  {{
    -
    temperature_diffusivity
    *
    x_length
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
    x_length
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

Note that the conductive heat flux (no advective effect) is given by

```math
{{
  -
  temperature_diffusivity
  *
  x_length
  *
  fraction(
    original_temperature_difference,
    y_length
  )
}}.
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

