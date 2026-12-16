#pragma once
#include <concepts>
#include <cmath>

// The Born functions of water: Z = -1/epsilon, the negative reciprocal of its
// dielectric constant, and its partial derivatives Q = (dZ/dP)_T,
// Y = (dZ/dT)_P and X = (dY/dT)_P (Helgeson and Kirkham, 1974, eqs. 65-67;
// Johnson et al., 1992, eqs. 32-35). They take the dielectric constant and
// its derivatives at (P, T), or at (D, T) with those of the density at
// (P, T); the results are in the units of the arguments (e.g. Q in 1/Pa
// from derivatives in pascals).
//
// H. C. Helgeson and D. H. Kirkham (1974), American Journal of Science 274,
// 1089, https://doi.org/10.2475/ajs.274.10.1089
// J. W. Johnson, E. H. Oelkers and H. C. Helgeson (1992), Computers &
// Geosciences 18, 899, https://doi.org/10.1016/0098-3004(92)90029-Q

    namespace
calculisto::thermodynamics::hkf::born
{
// Z = -1/epsilon.
    constexpr auto
z (std::floating_point auto const& relative_permittivity) noexcept
{
    return - 1 / relative_permittivity;
}
// Q = (d epsilon/dP)_T / epsilon^2.
    constexpr auto
q (
      std::floating_point auto const& relative_permittivity
    , std::floating_point auto const&
          d_relative_permittivity_d_pressure_at_temperature
) noexcept {
    return
          d_relative_permittivity_d_pressure_at_temperature
        / relative_permittivity
        / relative_permittivity
    ;
}
// Q from the derivatives at (D, T): (d epsilon/dP)_T = (d epsilon/dD)_T
// (dD/dP)_T.
    constexpr auto
q (
      std::floating_point auto const& relative_permittivity
    , std::floating_point auto const& d_density_d_pressure_at_temperature
    , std::floating_point auto const&
          d_relative_permittivity_d_density_at_temperature
) noexcept {
    return
          d_relative_permittivity_d_density_at_temperature
        * d_density_d_pressure_at_temperature
        / relative_permittivity
        / relative_permittivity
    ;
}
// Y = (d epsilon/dT)_P / epsilon^2.
    constexpr auto
y (
      std::floating_point auto const& relative_permittivity
    , std::floating_point auto const&
          d_relative_permittivity_d_temperature_at_pressure
) noexcept {
    return
          d_relative_permittivity_d_temperature_at_pressure
        / relative_permittivity
        / relative_permittivity
    ;
}
// Y from the derivatives at (D, T): (d epsilon/dT)_P = (d epsilon/dT)_D
// + (dD/dT)_P (d epsilon/dD)_T.
    constexpr auto
y (
      std::floating_point auto const& relative_permittivity
    , std::floating_point auto const&
          d_relative_permittivity_d_temperature_at_density
    , std::floating_point auto const&
          d_relative_permittivity_d_density_at_temperature
    , std::floating_point auto const& d_density_d_temperature_at_pressure
) noexcept {
    return (
          d_relative_permittivity_d_temperature_at_density
        + d_density_d_temperature_at_pressure
        * d_relative_permittivity_d_density_at_temperature
    ) / relative_permittivity / relative_permittivity;
}
// X = (d2 epsilon/dT2)_P / epsilon^2 - 2 epsilon Y^2, with Y from y.
    constexpr auto
x (
      std::floating_point auto const& relative_permittivity
    , std::floating_point auto const&
          d2_relative_permittivity_d_temperature2_at_pressure
    , std::floating_point auto const& y
) noexcept {
    return
          d2_relative_permittivity_d_temperature2_at_pressure
        / relative_permittivity
        / relative_permittivity
        - 2
        * relative_permittivity
        * y
        * y
    ;
}
// X from the derivatives at (D, T): (d2 epsilon/dT2)_P, differentiating
// (d epsilon/dT)_P along the isobar, where D depends on T.
    constexpr auto
x (
      std::floating_point auto const& relative_permittivity
    , std::floating_point auto const&
          d2_relative_permittivity_d_temperature2_at_density
    , std::floating_point auto const&
          d_relative_permittivity_d_density_at_temperature_d_temperature_at_density
    , std::floating_point auto const&
          d_relative_permittivity_d_density_at_temperature
    , std::floating_point auto const&
          d2_relative_permittivity_d_density2_at_temperature
    , std::floating_point auto const& d_density_d_temperature_at_pressure
    , std::floating_point auto const&
          d_density_d_temperature_at_pressure_d_temperature_at_density
    , std::floating_point auto const&
          d_density_d_temperature_at_pressure_d_density_at_temperature
    , std::floating_point auto const& y
) noexcept {
        using std::pow;
    return (
          d2_relative_permittivity_d_temperature2_at_density
        + 2
        * d_density_d_temperature_at_pressure
        * d_relative_permittivity_d_density_at_temperature_d_temperature_at_density
        + d_relative_permittivity_d_density_at_temperature
        * d_density_d_temperature_at_pressure_d_temperature_at_density
        + pow (d_density_d_temperature_at_pressure, 2)
        * d2_relative_permittivity_d_density2_at_temperature
        + d_density_d_temperature_at_pressure
        * d_relative_permittivity_d_density_at_temperature
        * d_density_d_temperature_at_pressure_d_density_at_temperature
    )
        / relative_permittivity
        / relative_permittivity
        - 2
        * relative_permittivity
        * y
        * y
    ;
}
} // namespace calculisto::thermodynamics::hkf::born
