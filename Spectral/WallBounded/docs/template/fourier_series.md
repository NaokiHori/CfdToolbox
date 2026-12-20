# Fourier series

## Definition

We expand a periodic, one-dimensional, and real function ${{ physical_symbol }}$ as

```math
{{
  physical_function(x)
  =
  sum_over(
    k,
    spectral(k)
    *
    fourier(k)
  )
}},
```

where

```math
{{ 
  fourier(k)
  =
  exponential(
    fraction(
      2 * pi * k * x,
      x_length
    )
    *
    imaginary_unit
  )
}}.
```

Note that

```math
{{
  spectral(- k)
  =
  conjugate(spectral(k))
}}.
```

## Orthogonality

We integrate the relation in space:

```math
{{
  indefinite_integral(
    physical_symbol
    *
    fourier(- l),
    x
  )
  =
  indefinite_integral(
    sum_over(
      k,
      spectral(k)
      *
      fourier(k)
    )
    *
    fourier(- l),
    x
  )
}}.
```

Since the right-hand-side term can be reformulated as:

```math
{{
  indefinite_integral(
    sum_over(
      k,
      spectral(k)
      *
      fourier(k - l)
    ),
    x
  )
  =
  x_length
  *
  sum_over(
    k,
    spectral(k)
    *
    kronecker_delta(k, l)
  )
}},
```

we obtain

```math
{{
  spectral(k)
  =
  1
  /
  x_length
  *
  indefinite_integral(
    physical_symbol
    *
    fourier(- k),
    x
  )
}}.
```

Similarly, we see

```math
{{
  indefinite_integral(
    physical_symbol
    *
    fourier(l),
    x
  )
  =
  x_length
  *
  sum_over(
    k,
    spectral(k)
    *
    kronecker_delta(k, - l)
  )
}},
```

leading to

```math
{{
  conjugate(spectral(k))
  =
  1
  /
  x_length
  *
  indefinite_integral(
    physical_symbol
    *
    fourier(k),
    x
  )
}}.
```

Finally, we consider

```math
{{
  indefinite_integral(
    physical_symbol
    *
    physical_another_symbol,
    x
  )
}},
```

which appears when analyzing the discrete conservation properties.

Since the series expansion yields

```math
{{
  sum_over(
    k,
    sum_over(
      l,
      indefinite_integral(
        spectral(k)
        *
        spectral_another(l)
        *
        fourier(k)
        *
        fourier(l),
        x
      )
    )
  )
  =
  x_length
  *
  sum_over(
    k,
    sum_over(
      l,
      spectral(k)
      *
      spectral_another(l)
      *
      kronecker_delta(k, - l)
    )
  )
}},
```

we obtain

```math
{{
  x_length
  *
  sum_over(
    k,
    spectral(k)
    *
    conjugate(spectral_another(k))
  )
}}.
```

