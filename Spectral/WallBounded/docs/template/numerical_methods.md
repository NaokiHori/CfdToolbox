# Numerical methods

Numerically, the equations are temporally integrated as follows:

```math
{{
  (
    1
    +
    step_at(runge_kutta_implicit, current_step)
    *
    implicit_parameter
    *
    time_step_size
    *
    temperature_diffusivity
    *
    (
      fraction(
        2 * pi * m,
        x_length
      )
    )^2
  )
  *
  sum_over(
    l,
    inner_product(
      temperature_y_basis(l),
      temperature_y_basis(n)
    )
    *
    difference(spec_temperature(m, l))
  )
  -
  step_at(runge_kutta_implicit, current_step)
  *
  implicit_parameter
  *
  time_step_size
  *
  temperature_diffusivity
  *
  sum_over(
    l,
    inner_product(
      temperature_y_basis_differentiated(l, 2),
      temperature_y_basis(n)
    )
    *
    difference(spec_temperature(m, l))
  )
  =
  step_at(runge_kutta_explicit_current, current_step)
  *
  time_step_size
  *
  step_at(temperature_explicit_terms(m, n), current_step)
  +
  step_at(runge_kutta_explicit_previous, current_step)
  *
  time_step_size
  *
  step_at(temperature_explicit_terms(m, n), previous_step)
  +
  step_at(runge_kutta_implicit, current_step)
  *
  time_step_size
  *
  step_at(temperature_implicit_terms(m, n), current_step)
}},
```

```math
{{
  (
    -
    (
      fraction(
        2 * pi * m,
        x_length
      )
    )^2
    -
    step_at(runge_kutta_implicit, current_step)
    *
    implicit_parameter
    *
    time_step_size
    *
    momentum_diffusivity
    *
    (
      fraction(
        2 * pi * m,
        x_length
      )
    )^4
  )
  *
  sum_over(
    l,
    inner_product(
      streamfunction_y_basis(l),
      streamfunction_y_basis(n)
    )
    *
    difference(spec_streamfunction(m, l))
  )
  +
  (
    1
    +
    2
    *
    step_at(runge_kutta_implicit, current_step)
    *
    implicit_parameter
    *
    time_step_size
    *
    momentum_diffusivity
    *
    (
      fraction(
        2 * pi * m,
        x_length
      )
    )^2
  )
  *
  sum_over(
    l,
    inner_product(
      streamfunction_y_basis_differentiated(l, 2),
      streamfunction_y_basis(n)
    )
    *
    difference(spec_streamfunction(m, l))
  )
  -
  step_at(runge_kutta_implicit, current_step)
  *
  implicit_parameter
  *
  time_step_size
  *
  momentum_diffusivity
  *
  sum_over(
    l,
    inner_product(
      streamfunction_y_basis_differentiated(l, 4),
      streamfunction_y_basis(n)
    )
    *
    difference(spec_streamfunction(m, l))
  )
  =
  step_at(runge_kutta_explicit_current, current_step)
  *
  time_step_size
  *
  step_at(streamfunction_explicit_terms(m, n), current_step)
  +
  step_at(runge_kutta_explicit_previous, current_step)
  *
  time_step_size
  *
  step_at(streamfunction_explicit_terms(m, n), previous_step)
  +
  step_at(runge_kutta_implicit, current_step)
  *
  time_step_size
  *
  step_at(streamfunction_implicit_terms(m, n), current_step)
}},
```

where

```math
{{
  difference(spec_temperature(m, n))
  =
  step_at(spec_temperature(m, n), next_step)
  -
  step_at(spec_temperature(m, n), current_step)
}},
```

```math
{{
  difference(spec_streamfunction(m, n))
  =
  step_at(spec_streamfunction(m, n), next_step)
  -
  step_at(spec_streamfunction(m, n), current_step)
}},
```

```math
{{
  step_at(temperature_explicit_terms(m, n), current_step)
  =
  fraction(
    step_at(temperature_advective_terms(m, n), current_step),
    x_length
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
    inner_product(
      streamfunction_y_basis(l),
      temperature_y_basis(n)
    )
    *
    step_at(spec_streamfunction(m, l), current_step)
  )
}},
```

```math
{{
  step_at(temperature_implicit_terms(m, n), current_step)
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
  sum_over(
    l,
    inner_product(
      temperature_y_basis(l),
      temperature_y_basis(n)
    )
    *
    step_at(spec_temperature(m, l), current_step)
  )
  +
  temperature_diffusivity
  *
  sum_over(
    l,
    inner_product(
      temperature_y_basis_differentiated(l, 2),
      temperature_y_basis(n)
    )
    *
    step_at(spec_temperature(m, l), current_step)
  )
}},
```

```math
{{
  step_at(streamfunction_explicit_terms(m, n), current_step)
  =
  fraction(
    step_at(streamfunction_advective_terms(m, n), current_step),
    x_length
  )
  -
  fraction(2 * pi * m, x_length)
  *
  imaginary_unit
  *
  sum_over(
    l,
    inner_product(
      temperature_y_basis(l),
      streamfunction_y_basis(n)
    )
    *
    step_at(spec_temperature(m, l), current_step)
  )
}},
```

```math
{{
  step_at(streamfunction_implicit_terms(m, n), current_step)
  =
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
    inner_product(
      streamfunction_y_basis(l),
      streamfunction_y_basis(n)
    )
    *
    step_at(spec_streamfunction(m, l), current_step)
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
    inner_product(
      streamfunction_y_basis_differentiated(l, 2),
      streamfunction_y_basis(n)
    )
    *
    step_at(spec_streamfunction(m, l), current_step)
  )
  +
  momentum_diffusivity
  *
  sum_over(
    l,
    inner_product(
      streamfunction_y_basis_differentiated(l, 4),
      streamfunction_y_basis(n)
    )
    *
    step_at(spec_streamfunction(m, l), current_step)
  )
}},
```

${{ implicit_parameter }}$ determines the treatment of diffusive terms: $1 / 2$ and $1$ denote semi-implicit (Crank-Nicolson) and fully-implicit (Euler backward), respectively.

