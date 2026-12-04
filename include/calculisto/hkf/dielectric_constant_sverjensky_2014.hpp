#pragma once
#include <concepts>
#include <cmath>

    namespace
calculisto::thermodynamics::hkf::dielectric_constant::sverjensky_2014
{
    namespace
detail
{
        constexpr auto
    a_1 = -1.576377e-3;
        constexpr auto
    a_2 =  6.810288e-2;
        constexpr auto
    a_3 =  7.548755e-1;
        constexpr auto
    b_1 = -8.016651e-5;
        constexpr auto
    b_2 = -6.871618e-2;
        constexpr auto
    b_3 =  4.747973;
} // namespace detail

// 100°C < T < 1200°C, 1 kbar < P < 60 kbar
// From the paper:
// > We emphasize that Eq. (8) is completely empirical and should only be used
// > between 100 and 1200 °C when the pressure is at least 1.0 kb.
    auto
dielectric_constant_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept
{
        using std::exp, std::pow, std::sqrt;
        using namespace detail;
        auto const
    T = temperature - 273.15; // [K] -> [°C]
        auto const
    D = density / 1e3; // [kg/m3] -> [g/cm3]
        auto const
    A = a_1 * T + a_2 * sqrt (T) + a_3;
        auto const
    B = b_1 * T + b_2 * sqrt (T) + b_3;
    return exp (B) * pow (D, A);
}

    auto
d_dielectric_constant_d_density_at_temperature_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept
{
        using std::exp, std::pow, std::sqrt;
        using namespace detail;
        auto const
    T = temperature - 273.15; // [K] -> [°C]
        auto const
    D = density / 1e3; // [kg/m3] -> [g/cm3]
        auto const
    A = a_1 * T + a_2 * sqrt (T) + a_3;
        auto const
    B = b_1 * T + b_2 * sqrt (T) + b_3;
    return exp (B) * A * pow (D, A - 1) * 1e-3;
}
    auto
d2_dielectric_constant_d_density2_at_temperature_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept
{
        using std::exp, std::pow, std::sqrt;
        using namespace detail;
        auto const
    T = temperature - 273.15; // [K] -> [°C]
        auto const
    D = density / 1e3; // [kg/m3] -> [g/cm3]
        auto const
    A = a_1 * T + a_2 * sqrt (T) + a_3;
        auto const
    B = b_1 * T + b_2 * sqrt (T) + b_3;
    return A * (A - 1) * exp (B) * pow (D, A - 2) * 1e-6;
}
    auto
d_dielectric_constant_d_temperature_at_density_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept
{
        using std::exp, std::log, std::pow, std::sqrt;
        using namespace detail;
        auto const
    T = temperature - 273.15; // [K] -> [°C]
        auto const
    D = density / 1e3; // [kg/m3] -> [g/cm3]
        auto const
    A = a_1 * T + a_2 * sqrt (T) + a_3;
        auto const
    B = b_1 * T + b_2 * sqrt (T) + b_3;
        auto const
    dA = a_1 + a_2 / 2 / sqrt (T);
        auto const
    dB = b_1 + b_2 / 2 / sqrt (T);
    return exp (B) * pow (D, A) * (dA * log (D) + dB);
}
    auto
d2_dielectric_constant_d_temperature2_at_density_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept
{
        using std::exp, std::log, std::pow, std::sqrt;
        using namespace detail;
        auto const
    T = temperature - 273.15; // [K] -> [°C]
        auto const
    D = density / 1e3; // [kg/m3] -> [g/cm3]
        auto const
    A = a_1 * T + a_2 * sqrt (T) + a_3;
        auto const
    B = b_1 * T + b_2 * sqrt (T) + b_3;
        auto const
    dA = a_1 + a_2 / 2 / sqrt (T);
        auto const
    dB = b_1 + b_2 / 2 / sqrt (T);
        auto const
    d2A = - a_2 / 4 / pow (T, 1.5);
        auto const
    d2B = - b_2 / 4 / pow (T, 1.5);
    return
          exp (B)
        * pow (D, A)
        * (pow (dA * log (D) + dB, 2) + d2A * log (D) + d2B)
    ;
}
    auto
d_dielectric_constant_d_density_at_temperature_d_temperature_at_density_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept
{
        using std::exp, std::log, std::pow, std::sqrt;
        using namespace detail;
        auto const
    T = temperature - 273.15; // [K] -> [°C]
        auto const
    D = density / 1e3; // [kg/m3] -> [g/cm3]
        auto const
    A = a_1 * T + a_2 * sqrt (T) + a_3;
        auto const
    B = b_1 * T + b_2 * sqrt (T) + b_3;
        auto const
    dA = a_1 + a_2 / 2 / sqrt (T);
        auto const
    dB = b_1 + b_2 / 2 / sqrt (T);
    return exp (B) * pow (D, A) / D * (A * (dA * log (D) + dB) + dA) * 1e-3;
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
  // calculisto::thermodynamics::hkf::dielectric_constant::sverjensky_2014
