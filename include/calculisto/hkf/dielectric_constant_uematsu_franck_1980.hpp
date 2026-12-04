#pragma once
#include <concepts>
#include <cmath>

// Dielectric constant of water and steam of Uematsu and Franck (1980), the
// IAPS release of 1977 (eq. 1 and Table 3 of the paper, Appendix B of the
// release): a polynomial in reduced density and inverse reduced temperature
// with ten coefficients. Valid from 273.15 to 823.15 K and densities from 0 to
// 1150 kg/m3 (about 0 to 500 MPa). Johnson and Norton (1991) refitted the same
// form for SUPCRT92 (dielectric_constant_johnson_norton_1991.hpp).
//
// M. Uematsu and E. U. Franck (1980), Static dielectric constant of water and
// steam, J. Phys. Chem. Ref. Data 9, 1291, https://doi.org/10.1063/1.555632

    namespace
calculisto::thermodynamics::hkf::dielectric_constant::uematsu_franck_1980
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
        return 7.62571 / reduced_temperature;
    }
        constexpr auto
    k_2 (auto const& reduced_temperature) noexcept
    {
        return
              244.003 / reduced_temperature
            - 140.569
            + 27.7841 * reduced_temperature
        ;
    }
        auto
    k_3 (auto const& reduced_temperature) noexcept
    {
            using std::pow;
        return
            - 96.2805 / reduced_temperature
            + 41.7909 * reduced_temperature
            - 10.2099 * pow (reduced_temperature, 2)
        ;
    }
        auto
    k_4 (auto const& reduced_temperature) noexcept
    {
            using std::pow;
        return
            - 45.2059 * pow (reduced_temperature, -2)
            + 84.6395 / reduced_temperature
            - 35.8644
        ;
    }
        auto
    d_k_1_d_reduced_temperature (auto const& reduced_temperature) noexcept
    {
            using std::pow;
        return - 7.62571 * pow (reduced_temperature, -2);
    }
        auto
    d_k_2_d_reduced_temperature (auto const& reduced_temperature) noexcept
    {
            using std::pow;
        return
            - 244.003 * pow (reduced_temperature, -2)
            + 27.7841
        ;
    }
        auto
    d_k_3_d_reduced_temperature (auto const& reduced_temperature) noexcept
    {
            using std::pow;
        return
              96.2805 * pow (reduced_temperature, -2)
            + 41.7909
            - 2 * 10.2099 * reduced_temperature
        ;
    }
        auto
    d_k_4_d_reduced_temperature (auto const& reduced_temperature) noexcept
    {
            using std::pow;
        return
            + 2 * 45.2059 * pow (reduced_temperature, -3)
            - 84.6395 * pow (reduced_temperature, -2)
        ;
    }
        auto
    d2_k_1_d_reduced_temperature2 (auto const& reduced_temperature) noexcept
    {
            using std::pow;
        return 2 * 7.62571 * pow (reduced_temperature, -3);
    }
        auto
    d2_k_2_d_reduced_temperature2 (auto const& reduced_temperature) noexcept
    {
            using std::pow;
        return + 2 * 244.003 * pow (reduced_temperature, -3);
    }
        auto
    d2_k_3_d_reduced_temperature2 (auto const& reduced_temperature) noexcept
    {
            using std::pow;
        return
            - 2 * 96.2805 * pow (reduced_temperature, -3)
            - 2 * 10.2099
        ;
    }
        auto
    d2_k_4_d_reduced_temperature2 (auto const& reduced_temperature) noexcept
    {
            using std::pow;
        return
            - 6 * 45.2059 * pow (reduced_temperature, -4)
            + 2 * 84.6395 * pow (reduced_temperature, -3)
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
  // calculisto::thermodynamics::hkf::dielectric_constant::uematsu_franck_1980
