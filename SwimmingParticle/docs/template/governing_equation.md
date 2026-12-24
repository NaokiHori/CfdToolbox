# Governing equation

## Setup

We consider a two-dimensional domain where a circular solid particle is positioned at the center.
The radius of the particle is ${{ dimensional(particle_radius) }}$.
Hereafter ${{ dimensional(quantity) }}$ denotes that the variable ${{ quantity }}$ is dimensional (i.e., not non-dimensionalized).

The motion of liquid is governed by the incompressibility constraint:

```math
{{
  partial_derivative(
    dimensional(velocity(i)),
    dimensional(position(i))
  )
  =
  0
}}
```

as well as the momentum balance for Newtonian liquids:

```math
\begin{aligned}
{{
  dimensional(density)
  *
  (
    partial_derivative(
      dimensional(velocity(i)),
      dimensional(time)
    )
    +
    dimensional(velocity(j))
    *
    partial_derivative(
      dimensional(velocity(i)),
      dimensional(position(j))
    )
  )
}}
& =
{{
  partial_derivative(
    dimensional(cauchy_stress_tensor(i, j)),
    dimensional(position(j))
  )
}} \\
& =
{{
  -
  partial_derivative(
    dimensional(pressure),
    dimensional(position(i))
  )
  +
  dimensional(dynamic_viscosity)
  *
  partial_derivative_operator(
    partial_derivative(
      dimensional(velocity(i)),
      dimensional(position(j))
    ),
    dimensional(position(j))
  )
}}.
\end{aligned}
```

The particle emits a solute, which is transported into the liquid.
In particular, the concentration of the solute (mass per unit area) ${{ dimensional(concentration) }}$follows the advection-diffusion equation:

```math
{{
  partial_derivative(
    dimensional(concentration),
    dimensional(time)
  )
  +
  dimensional(velocity(j))
  *
  partial_derivative(
    dimensional(concentration),
    dimensional(position(j))
  )
  =
  dimensional(diffusivity)
  *
  partial_derivative_operator(
    partial_derivative(
      dimensional(concentration),
      dimensional(position(j))
    ),
    dimensional(position(j))
  )
}},
```

where ${{ dimensional(diffusivity) }}$ is the diffusivity of the solute.

On the particle surface, we request the emission rate of the solute ${{ emission_rate }}$:

```math
{{
  dimensional(emission_rate)
  =
  -
  dimensional(diffusivity)
  *
  evaluated_at(
    partial_derivative(
      dimensional(concentration),
      dimensional(radial)
    ),
    dimensional(radial),
    dimensional(particle_radius)
  )
}}
```

to be a constant, which serves as a radial boundary condition with respect to the concentration field.
In the tangential direction, a slip velocity is prescribed:

```math
{{
  evaluated_at(
    dimensional(velocity(azimuthal)),
    dimensional(radial),
    dimensional(particle_radius)
  )
  =
  dimensional(mobility)
  *
  evaluated_at(
    fraction(
      1,
      dimensional(radial)
    )
    *
    partial_derivative(
      dimensional(concentration),
      azimuthal
    ),
    dimensional(radial),
    dimensional(particle_radius)
  )
}},
```

where ${{ mobility }}$ is called mobility.

The particle experiences hydrodynamic force exerted by the surround liquid, which is governed by the Newton-Euler equation:

```math
{{
  dimensional(density)
  *
  pi
  *
  dimensional(particle_radius)^2
  *
  total_derivative(
    dimensional(particle_velocity(i)),
    dimensional(time)
  )
  =
  closed_line_integral(
    dimensional(cauchy_stress_tensor(i, j))
    *
    particle_surface_normal(j),
    dimensional(particle_surface_line)
  )
}},
```

```math
{{
  fraction(
    1,
    2
  )
  *
  dimensional(density)
  *
  pi
  *
  dimensional(particle_radius)^4
  *
  total_derivative(
    dimensional(particle_rotational_velocity(i)),
    dimensional(time)
  )
  =
  closed_line_integral(
    levi_civita(i, j, k)
    *
    dimensional(radius_vector(j))
    *
    dimensional(cauchy_stress_tensor(k, l))
    *
    particle_surface_normal(l),
    dimensional(particle_surface_line)
  )
}},
```

where we assume the particle is neutrally-buoyant.
${{ particle_velocity(i) }}$ and ${{ particle_rotational_velocity(i) }}$ denote the translational and rotational velocity, and the right-hand-side integrals are applied to the interface along the particle.

Normalized equations are

```math
{{
  partial_derivative(
    velocity(i),
    position(i)
  )
  =
  0
}},
```

```math
{{
  density
  *
  (
    partial_derivative(
      velocity(i),
      time
    )
    +
    velocity(j)
    *
    partial_derivative(
      velocity(i),
      position(j)
    )
  )
  =
  fraction(
    dimensional(dynamic_viscosity) * dimensional(diffusivity),
    dimensional(density) * dimensional(emission_rate) * dimensional(mobility) * dimensional(particle_radius)
  )
  *
  (
    -
    partial_derivative(
      pressure,
      position(i)
    )
    +
    partial_derivative_operator(
      partial_derivative(
        velocity(i),
        position(j)
      ),
      position(j)
    )
  )
}},
```

```math
{{
  partial_derivative(
    concentration,
    time
  )
  +
  velocity(j)
  *
  partial_derivative(
    concentration,
    position(j)
  )
  =
  fraction(
    dimensional(density) * dimensional(diffusivity),
    dimensional(emission_rate) * dimensional(particle_radius)
  )
  *
  fraction(
    dimensional(diffusivity),
    dimensional(density) * dimensional(mobility)
  )
  *
  partial_derivative_operator(
    partial_derivative(
      concentration,
      position(j)
    ),
    position(j)
  )
}},
```

with the corresponding boundary conditions on the particle:

```math
{{
  evaluated_at(
    partial_derivative(
      concentration,
      radial
    ),
    radial,
    1
  )
  =
  -
  fraction(
    dimensional(emission_rate) * dimensional(particle_radius),
    dimensional(density) * dimensional(diffusivity)
  )
}},
```

```math
{{
  evaluated_at(
    velocity(azimuthal),
    radial,
    1
  )  
  =
  fraction(
    dimensional(density) * dimensional(diffusivity),
    dimensional(emission_rate) * dimensional(particle_radius)
  )
  *
  evaluated_at(
    fraction(
      1,
      radial
    )
    *
    partial_derivative(
      concentration,
      azimuthal
    ),
    radial,
    1
  )
}}.
```

The non-dimensional Newton-Euler equation leads to

```math
{{
  density
  *
  pi
  *
  particle_radius^2
  *
  total_derivative(
    particle_velocity(i),
    time
  )
  =
  fraction(
    dimensional(dynamic_viscosity) * dimensional(diffusivity),
    dimensional(density) * dimensional(emission_rate) * dimensional(mobility) * dimensional(particle_radius)
  )
  *
  closed_line_integral(
    cauchy_stress_tensor(i, j)
    *
    particle_surface_normal(j),
    particle_surface_line
  )
}},
```

```math
{{
  fraction(
    1,
    2
  )
  *
  density
  *
  pi
  *
  particle_radius^4
  *
  total_derivative(
    particle_rotational_velocity(i),
    time
  )
  =
  fraction(
    dimensional(dynamic_viscosity) * dimensional(diffusivity),
    dimensional(density) * dimensional(emission_rate) * dimensional(mobility) * dimensional(particle_radius)
  )
  *
  closed_line_integral(
    levi_civita(i, j, k)
    *
    radius_vector(j)
    *
    cauchy_stress_tensor(k, l)
    *
    particle_surface_normal(l),
    particle_surface_line
  )
}}.
```

Note that we adopt 

```math
{{
  dimensional(particle_radius)
}}
```

and

```math
{{
  dimensional(emission_rate) * dimensional(mobility) / dimensional(diffusivity)
}}
```

as reference length and velocity scales to obtain the non-dimensional relations (Hu et al., *Phys. Rev. Lett.* (**123**), 2019).

In this project, we assume that the Reynolds number ${{ reynolds_number }}$ is sufficiently small so that the inertial effects on the momentum transport can be neglected.
By fixing the non-dimensional flux to be unity (which does not loss the generality), we obtain a set of equations governing the whole system:

```math
{{
  partial_derivative(
    velocity(i),
    position(i)
  )
  =
  0
}},
```

```math
{{
  -
  partial_derivative(
    pressure,
    position(i)
  )
  +
  partial_derivative_operator(
    partial_derivative(
      velocity(i),
      position(j)
    ),
    position(j)
  )
  =
  0
}},
```

```math
{{
  partial_derivative(
    concentration,
    time
  )
  +
  velocity(j)
  *
  partial_derivative(
    concentration,
    position(j)
  )
  =
  fraction(
    1,
    peclet_number
  )
  *
  partial_derivative_operator(
    partial_derivative(
      concentration,
      position(j)
    ),
    position(j)
  )
}},
```

with the corresponding boundary conditions on the particle:

```math
{{
  evaluated_at(
    partial_derivative(
      concentration,
      radial
    ),
    radial,
    1
  )
  =
  -
  1
}},
```

```math
{{
  evaluated_at(
    velocity(azimuthal),
    radial,
    1
  )
  =
  evaluated_at(
    fraction(
      1,
      radial
    )
    *
    partial_derivative(
      concentration,
      azimuthal
    ),
    radial,
    1
  )
}}.
```

Note that the Newton-Euler equation in the limit of ${{ reynolds_number }} \rightarrow 0$ leads to

```math
{{
  closed_line_integral(
    cauchy_stress_tensor(i, j)
    *
    particle_surface_normal(j),
    particle_surface_line
  )
  =
  0
}},
```

```math
{{
  closed_line_integral(
    levi_civita(i, j, k)
    *
    radius_vector(j)
    *
    cauchy_stress_tensor(k, l)
    *
    particle_surface_normal(l),
    particle_surface_line
  )
  =
  0
}},
```

implying that the swimming particle (in the absence of external forces) is force-free and torque-free (|LAUGA2020|).

## Velocity Field

Here we elaborate the velocity field.

To begin, we set a wall at ${{ radial = domain_radius }}$.
The particle and the wall satisfy the impermeability condition:

```math
{{
  evaluated_at(
    velocity(radial),
    radial,
    1
  )
  =
  0
}},
```

```math
{{
  evaluated_at(
    velocity(radial),
    radial,
    particle_radius
  )
  =
  0
}}.
```

On the inner wall, again, a slip velocity is enforced:

```math
{{
  evaluated_at(
    velocity(azimuthal),
    radial,
    1
  )
  =
  evaluated_at(
    fraction(
      1,
      radial
    )
    *
    partial_derivative(
      concentration,
      azimuthal
    ),
    radial,
    1
  )
}},
```

whereas the outer wall follows the no-slip condition:

```math
{{
  evaluated_at(
    velocity(azimuthal),
    radial,
    domain_radius
  )
  =
  0
}}.
```

Since the Stokes equation is a pure boundary-value problem, the entire flow field is uniquely determined once the boundary conditions are given.
In particular, the solution can be conveniently expressed using the stream function ${{ phys_streamfunction_function(radial, azimuthal, time) }}$, given by:

```math
{{
  phys_streamfunction_function(radial, azimuthal, time)
  =
  sum_over(
    k,
    spec_streamfunction_function(k, radial, time)
    *
    exponential(imaginary_unit * k * azimuthal)
  )
}},
```

where ${{ imaginary_unit }}$ is the imaginary unit, and ${{ spec_streamfunction(k) }}$ is the stream function in the frequency space.
Because of ${{ phys_streamfunction_symbol }}$ being real, ${{ spec_streamfunction(k) }}$ satisfies the complex-conjugate property, and thus it is sufficient to consider ${{ k }} \ge 0$.

As derived in [the appendix](./appendix.md), this is given by

.. math::

    \Psi_k
    =
    \begin{cases}
        k = 0
        &
        \text{unused}, \\
        k = 1
        &
        A_1 \vr^{-1}
        +
        B_1 \vr
        +
        E_1 \vr \log \vr
        +
        D_1 \vr^3, \\
        \text{otherwise}
        &
        A_k \vr^{-k}
        +
        B_k \vr^k
        +
        C_k \vr^{2 - k}
        +
        D_k \vr^{2 + k},
    \end{cases}

where the coefficients :math:`A_k, B_k, C_k, D_k, E_1` are determined using the boundary conditions at ${{ radial = 1 }}$ and ${{ radial = domain_radius }}$.

Assuming ${{ domain_radius }}$ being infinity, we request :math:`B_k, E_1, D_k` to be zero so that the solution converges, leading to

.. math::

    \Psi_k
    =
    A_k \vr^{-k}
    +
    C_k \vr^{2 - k}.

By imposing the boundary conditions at ${{ radial = 1 }}$:

.. math::

    \begin{pmatrix}
        1 & 1 \\
        - k & 2 - k \\
    \end{pmatrix}
    \begin{pmatrix}
        A_k \\
        C_k
    \end{pmatrix}
    =
    \begin{pmatrix}
        0 \\
        - \left( U_{\vt}^s \right)_k,
    \end{pmatrix}

we obtain

.. math::

    \Psi_k \left( \vr, t \right)
    =
    \frac{1 - \vr^2}{2 \vr^{k}}
    \left( U_{\vt}^s \right)_k.

In the above equation, :math:`U_{\vt}^s` is the azimuthal velocity along the particle surface, expressed in the frequency domain:

.. math::

    \left( U_{\vt}^s \right)_k
    =
    I k C_k^s,

or in the physical space:

```math
{{
  evaluated_at(
    velocity(azimuthal),
    radial,
    1
  )
  =
  evaluated_at(
    fraction(
      1,
      radial
    )
    *
    partial_derivative(
      velocity(azimuthal),
      azimuthal
    ),
    radial,
    1
  )
}}.
```

:math:`C_k^s` represents the concentration field on the particle surface (at :math:`\vr = 1`) in the frequency domain:

.. math::

    c \left( \vr = 1, \vt, t \right)
    =
    \sum_k
    C_k^s \expp{I k \vt}.

## Concentration Field

In addition to the constant-flux condition on the particle:

```math
{{
  evaluated_at(
    partial_derivative(
      concentration,
      radial
    ),
    radial,
    1
  )
  =
  -1
}},
```

we impose the Dirichlet condition on the outer boundary:

```math
{{
  evaluated_at(
    concentration,
    radial,
    domain_radius
  )
  =
  0
}}.
```

In practice, we set ${{ domain_radius }}$ to a finite value, which mismatches with the obtained streamfunction derived under the assumption that it is infinity.
This contradiction is originated by the fact that no analytical solution is available due to the non-linear term in the advection-diffusion equation.
We assume, nevertheless, that the approximation remains sufficiently accurate for large values of ${{ domain_radius }}$.

