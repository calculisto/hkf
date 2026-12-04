#pragma once
#include <concepts>
#include <cmath>

// Dielectric constant of water of Johnson and Norton (1991), as used by
// SUPCRT92 (Johnson et al., 1992, eqs. 36-44, Table 1): the functional form of
// Uematsu and Franck (1980), refitted so that it joins Helgeson and Kirkham
// (1974) below 350 C and Pitzer (1983) above 550 C. Valid from 0 to 1000 C,
// 1 to 5000 bar, and water densities from 0.05 to 1.10 g/cm3.
//
// J. W. Johnson and D. Norton (1991), Am. J. Sci. 291, 541,
// https://doi.org/10.2475/ajs.291.6.541
// J. W. Johnson, E. H. Oelkers and H. C. Helgeson (1992), Computers &
// Geosciences 18, 899.

    namespace
calculisto::thermodynamics::hkf::dielectric_constant::johnson_norton_1991
{
    constexpr auto
reference_temperature = 273.15 + 25.; // K
    constexpr auto
reference_density = 1000.; // kg/m3

    namespace
detail
{
        constexpr auto
    k_0 (auto const& /*reduced_temperature*/) noexcept
    {
        return 1.;
    }
        constexpr auto
    k_1 (auto const& reduced_temperature) noexcept
    {
        return 0.1470333593e2 / reduced_temperature;
    }
        constexpr auto
    k_2 (auto const& reduced_temperature) noexcept
    {
        return
              0.2128462733e3 / reduced_temperature
            - 0.1154445173e3
            + 0.1955210915e2 * reduced_temperature
        ;
    }
        auto
    k_3 (auto const& reduced_temperature) noexcept
    {
            using std::pow;
        return
            - 0.8330347980e2 / reduced_temperature
            + 0.3213240048e2 * reduced_temperature
            - 0.6694098645e1 * pow (reduced_temperature, 2)
        ;
    }
        auto
    k_4 (auto const& reduced_temperature) noexcept
    {
            using std::pow;
        return
            - 0.3786202045e2 * pow (reduced_temperature, -2)
            + 0.6887359646e2 / reduced_temperature
            - 0.2729401652e2
        ;
    }
        auto
    d_k_1_d_reduced_temperature (auto const& reduced_temperature) noexcept
    {
            using std::pow;
        return - 0.1470333593e2 * pow (reduced_temperature, -2);
    }
        auto
    d_k_2_d_reduced_temperature (auto const& reduced_temperature) noexcept
    {
            using std::pow;
        return
            - 0.2128462733e3 * pow (reduced_temperature, -2)
            + 0.1955210915e2
        ;
    }
        auto
    d_k_3_d_reduced_temperature (auto const& reduced_temperature) noexcept
    {
            using std::pow;
        return
              0.8330347980e2 * pow (reduced_temperature, -2)
            + 0.3213240048e2
            - 2 * 0.6694098645e1 * reduced_temperature
        ;
    }
        auto
    d_k_4_d_reduced_temperature (auto const& reduced_temperature) noexcept
    {
            using std::pow;
        return
            + 2 * 0.3786202045e2 * pow (reduced_temperature, -3)
            - 0.6887359646e2 * pow (reduced_temperature, -2)
        ;
    }
        auto
    d2_k_1_d_reduced_temperature2 (auto const& reduced_temperature) noexcept
    {
            using std::pow;
        return 2 * 0.1470333593e2 * pow (reduced_temperature, -3);
    }
        auto
    d2_k_2_d_reduced_temperature2 (auto const& reduced_temperature) noexcept
    {
            using std::pow;
        return + 2 * 0.2128462733e3 * pow (reduced_temperature, -3);
    }
        auto
    d2_k_3_d_reduced_temperature2 (auto const& reduced_temperature) noexcept
    {
            using std::pow;
        return
            - 2 * 0.8330347980e2 * pow (reduced_temperature, -3)
            - 2 * 0.6694098645e1
        ;
    }
        auto
    d2_k_4_d_reduced_temperature2 (auto const& reduced_temperature) noexcept
    {
            using std::pow;
        return
            - 6 * 0.3786202045e2 * pow (reduced_temperature, -4)
            + 2 * 0.6887359646e2 * pow (reduced_temperature, -3)
        ;
    }
} // namespace detail

    auto
dielectric_constant_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept
{
        using std::pow;
        using namespace detail;
        auto const
    reduced_temperature = temperature / reference_temperature;
        auto const
    reduced_density = density / reference_density;
    return
          k_0 (reduced_temperature)
        + k_1 (reduced_temperature) * reduced_density
        + k_2 (reduced_temperature) * pow (reduced_density, 2)
        + k_3 (reduced_temperature) * pow (reduced_density, 3)
        + k_4 (reduced_temperature) * pow (reduced_density, 4)
    ;
}
    auto
d_dielectric_constant_d_density_at_temperature_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept
{
        using std::pow;
        using namespace detail;
        auto const
    reduced_temperature = temperature / reference_temperature;
        auto const
    reduced_density = density / reference_density;
    return (
        + k_1 (reduced_temperature)
        + 2 * k_2 (reduced_temperature) * reduced_density
        + 3 * k_3 (reduced_temperature) * pow (reduced_density, 2)
        + 4 * k_4 (reduced_temperature) * pow (reduced_density, 3)
    ) / reference_density;
}
    auto
d2_dielectric_constant_d_density2_at_temperature_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept
{
        using std::pow;
        using namespace detail;
        auto const
    reduced_temperature = temperature / reference_temperature;
        auto const
    reduced_density = density / reference_density;
    return (
          2  * k_2 (reduced_temperature)
        + 6  * k_3 (reduced_temperature) * reduced_density
        + 12 * k_4 (reduced_temperature) * pow (reduced_density, 2)
    ) / pow (reference_density, 2);
}
    auto
d_dielectric_constant_d_temperature_at_density_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept
{
        using std::pow;
        using namespace detail;
        auto const
    reduced_temperature = temperature / reference_temperature;
        auto const
    reduced_density = density / reference_density;
    return (
        + d_k_1_d_reduced_temperature (reduced_temperature)
        * reduced_density
        + d_k_2_d_reduced_temperature (reduced_temperature)
        * pow (reduced_density, 2)
        + d_k_3_d_reduced_temperature (reduced_temperature)
        * pow (reduced_density, 3)
        + d_k_4_d_reduced_temperature (reduced_temperature)
        * pow (reduced_density, 4)
    ) / reference_temperature;
}
    auto
d2_dielectric_constant_d_temperature2_at_density_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept
{
        using std::pow;
        using namespace detail;
        auto const
    reduced_temperature = temperature / reference_temperature;
        auto const
    reduced_density = density / reference_density;
    return (
        + d2_k_1_d_reduced_temperature2 (reduced_temperature)
        * reduced_density
        + d2_k_2_d_reduced_temperature2 (reduced_temperature)
        * pow (reduced_density, 2)
        + d2_k_3_d_reduced_temperature2 (reduced_temperature)
        * pow (reduced_density, 3)
        + d2_k_4_d_reduced_temperature2 (reduced_temperature)
        * pow (reduced_density, 4)
    ) / pow (reference_temperature, 2);
}
    auto
d_dielectric_constant_d_density_at_temperature_d_temperature_at_density_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept
{
        using std::pow;
        using namespace detail;
        auto const
    reduced_temperature = temperature / reference_temperature;
        auto const
    reduced_density = density / reference_density;
    return (
        + d_k_1_d_reduced_temperature (reduced_temperature)
        + 2
        * d_k_2_d_reduced_temperature (reduced_temperature)
        * reduced_density
        + 3
        * d_k_3_d_reduced_temperature (reduced_temperature)
        * pow (reduced_density, 2)
        + 4
        * d_k_4_d_reduced_temperature (reduced_temperature)
        * pow (reduced_density, 3)
    ) / reference_temperature / reference_density;
}
    auto
d_dielectric_constant_d_pressure_at_temperature_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
    , std::floating_point auto const& d_density_d_pressure_at_temperature
) noexcept
{
    return
          d_density_d_pressure_at_temperature
        * d_dielectric_constant_d_density_at_temperature_dt (
              density
            , temperature
          );
}

    auto
d_dielectric_constant_d_temperature_at_pressure_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
    , std::floating_point auto const& d_density_d_temperature_at_pressure
) noexcept
{
    return
          d_dielectric_constant_d_temperature_at_density_dt (
                density
              , temperature
          )
        + d_dielectric_constant_d_density_at_temperature_dt (
              density
            , temperature
          )
        * d_density_d_temperature_at_pressure
    ;
}
    auto
d2_dielectric_constant_d_temperature2_at_pressure_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
    , std::floating_point auto const& d_density_d_temperature_at_pressure
    , std::floating_point auto const&
          d_density_d_temperature_at_pressure_d_temperature_at_density
    , std::floating_point auto const&
          d_density_d_temperature_at_pressure_d_density_at_temperature
) noexcept
{
        using std::pow;
    return
          d2_dielectric_constant_d_temperature2_at_density_dt (
                density
              , temperature
          )
        + 2
        * d_density_d_temperature_at_pressure
        * d_dielectric_constant_d_density_at_temperature_d_temperature_at_density_dt (
              density
            , temperature
          )
        + d_dielectric_constant_d_density_at_temperature_dt (
              density
            , temperature
          )
        * d_density_d_temperature_at_pressure_d_temperature_at_density
        + pow (d_density_d_temperature_at_pressure, 2)
        * d2_dielectric_constant_d_density2_at_temperature_dt (
              density
            , temperature
          )
        + d_density_d_temperature_at_pressure
        * d_dielectric_constant_d_density_at_temperature_dt (
              density
            , temperature
          )
        * d_density_d_temperature_at_pressure_d_density_at_temperature
    ;
}
} // namespace
  // calculisto::thermodynamics::hkf::dielectric_constant::johnson_norton_1991
