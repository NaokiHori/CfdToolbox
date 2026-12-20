# Metrics

In this part we assume flow fields being statistically steady; namely, all quantities in this section are assumed to be time-averaged.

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
    y_length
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
    - y_length / 2,
    y_length / 2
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
    y_length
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
        y_length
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

which is equal to the conductive heat flux.

On the walls (${{ y = - y_length / 2 }}$ or ${{ y = y_length / 2 }}$), we have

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
  {{ 
    y = - y_length / 2
  }}, \\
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
  {{
    y = y_length / 2
  }}.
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
        y_length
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
  {{
    y = - y_length / 2
  }}, \\
  {{
    -
    temperature_diffusivity
    *
    (
      fraction(
        original_temperature_difference,
        y_length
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
  {{
    y = y_length / 2
  }}.
\end{cases}
```

We note that these quantities are evaluated in a point-wise manner, which is outside of the weak form formulation.
As a consequence, agreement with the rest of the ${{ nusselt_number }}$ definitions is not guaranteed.
The difference comes from the higher-degree contributions the wall values additionally contain, which decays exponentially with the number of ${{ y }}$ modes.

## Thermal dissipation

Thermal dissipation ${{ thermal_dissipation }}$ is

```math
{{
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
  )
  =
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
    2
    *
    partial_derivative(phys_temperature_symbol, y)
    *
    fraction(
      original_temperature_difference,
      y_length
    )
    +
    (
      fraction(
        original_temperature_difference,
        y_length
      )
    )^2
  )
}}.
```

In the conductive state, the domain-integrated thermal dissipation leads to

```math
{{
  indefinite_integral(
    indefinite_integral(
      temperature_diffusivity
      *
      (
        fraction(
          original_temperature_difference,
          y_length
        )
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
    fraction(
      original_temperature_difference,
      y_length
    )
  )^2
}}.
```

## Kinetic dissipation

Kinetic dissipation ${{ kinetic_dissipation }}$ is

```math
{{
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
  )
}}.
```

In the conductive state, the domain-integrated kinetic dissipation is 0.

## Nusselt number

Nusselt number ${{ nusselt_number }}$ is the ratio of the heat flux to the conductive one:

```math
\begin{aligned}
{{
  nusselt_number
}}
& =
{{
  fraction(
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
    -
    temperature_diffusivity
    *
    fraction(
      original_temperature_difference,
      y_length
    ),
    -
    temperature_diffusivity
    *
    fraction(
      original_temperature_difference,
      y_length
    )
  )
}} \\
& =
{{
  1
  +
  fraction(
    1,
    temperature_diffusivity * x_length * original_temperature_difference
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
}}.
\end{aligned}
```

Due to the kinetic energy balance:

```math
{{
  indefinite_integral(
    indefinite_integral(
      partial_derivative(phys_streamfunction_symbol, x)
      *
      phys_temperature_symbol,
      x
    ),
    y
  )
  =
  -
  indefinite_integral(
    indefinite_integral(
      kinetic_dissipation,
      x
    ),
    y
  )
}},
```

the Nusselt number can be computed differently:

```math
{{
  nusselt_number
  =
  1
  -
  fraction(
    1,
    temperature_diffusivity * x_length * original_temperature_difference
  )
  *
  indefinite_integral(
    indefinite_integral(
      kinetic_dissipation,
      x
    ),
    y
  )
}}.
```

The thermal energy balance:

```math
\begin{aligned}
{{
  indefinite_integral(
    indefinite_integral(
      thermal_dissipation,
      x
    ),
    y
  )
}}
& =
{{
  indefinite_integral(
    evaluated_between(
      original_temperature_symbol
      *
      temperature_diffusivity
      *
      partial_derivative(original_temperature_symbol, y),
      - y_length / 2,
      y_length / 2
    ),
    x
  )
}} \\
& =
{{
  -
  x_length
  *
  heat_flux
  *
  original_temperature_difference
}}
\end{aligned}
```

yields another relation:

```math
{{
  nusselt_number
  =
  fraction(
    1,
    temperature_diffusivity
    *
    x_length
    *
    y_length
    *
    (
      fraction(
        original_temperature_difference,
        y_length
      )
    )^2
  )
  *
  indefinite_integral(
    indefinite_integral(
      thermal_dissipation,
      x
    ),
    y
  )
}}.
```

