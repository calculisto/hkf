#pragma once
#include <concepts>
#include <cmath>

    namespace
calculisto::thermodynamics::hkf::born
{
    constexpr auto
z (std::floating_point auto const& dielectric_constant) noexcept
{
    return - 1 / dielectric_constant;
}
    constexpr auto
q (
      std::floating_point auto const& dielectric_constant
    , std::floating_point auto const&
          d_dielectric_constant_d_pressure_at_temperature
) noexcept
{
    return
          d_dielectric_constant_d_pressure_at_temperature
        / dielectric_constant
        / dielectric_constant
    ;
}
    constexpr auto
q (
      std::floating_point auto const& dielectric_constant
    , std::floating_point auto const& d_density_d_pressure_at_temperature
    , std::floating_point auto const&
          d_dielectric_constant_d_density_at_temperature
) noexcept
{
    return
          d_dielectric_constant_d_density_at_temperature
        * d_density_d_pressure_at_temperature
        / dielectric_constant
        / dielectric_constant
    ;
}
    constexpr auto
y (
      std::floating_point auto const& dielectric_constant
    , std::floating_point auto const&
          d_dielectric_constant_d_temperature_at_pressure
) noexcept
{
    return
          d_dielectric_constant_d_temperature_at_pressure
        / dielectric_constant
        / dielectric_constant
    ;
}
    constexpr auto
y (
      std::floating_point auto const& dielectric_constant
    , std::floating_point auto const&
          d_dielectric_constant_d_temperature_at_density
    , std::floating_point auto const&
          d_dielectric_constant_d_density_at_temperature
    , std::floating_point auto const& d_density_d_temperature_at_pressure
) noexcept
{
    return (
          d_dielectric_constant_d_temperature_at_density
        + d_density_d_temperature_at_pressure
        * d_dielectric_constant_d_density_at_temperature
    ) / dielectric_constant / dielectric_constant;
}
    constexpr auto
x (
      std::floating_point auto const& dielectric_constant
    , std::floating_point auto const&
          d2_dielectric_constant_d_temperature2_at_pressure
    , std::floating_point auto const& y
) noexcept
{
    return
          d2_dielectric_constant_d_temperature2_at_pressure
        / dielectric_constant
        / dielectric_constant
        - 2
        * dielectric_constant
        * y
        * y
    ;
}
    constexpr auto
x (
      std::floating_point auto const& dielectric_constant
    , std::floating_point auto const&
          d2_dielectric_constant_d_temperature2_at_density
    , std::floating_point auto const&
          d_dielectric_constant_d_density_at_temperature_d_temperature_at_density
    , std::floating_point auto const&
          d_dielectric_constant_d_density_at_temperature
    , std::floating_point auto const&
          d2_dielectric_constant_d_density2_at_temperature
    , std::floating_point auto const& d_density_d_temperature_at_pressure
    , std::floating_point auto const&
          d_density_d_temperature_at_pressure_d_temperature_at_density
    , std::floating_point auto const&
          d_density_d_temperature_at_pressure_d_density_at_temperature
    , std::floating_point auto const& y
) noexcept
{
        using std::pow;
    return (
          d2_dielectric_constant_d_temperature2_at_density
        + 2
        * d_density_d_temperature_at_pressure
        * d_dielectric_constant_d_density_at_temperature_d_temperature_at_density
        + d_dielectric_constant_d_density_at_temperature
        * d_density_d_temperature_at_pressure_d_temperature_at_density
        + pow (d_density_d_temperature_at_pressure, 2)
        * d2_dielectric_constant_d_density2_at_temperature
        + d_density_d_temperature_at_pressure
        * d_dielectric_constant_d_density_at_temperature
        * d_density_d_temperature_at_pressure_d_density_at_temperature
    )
        / dielectric_constant
        / dielectric_constant
        - 2
        * dielectric_constant
        * y
        * y
    ;
}
} // namespace calculisto::thermodynamics::hkf::born
