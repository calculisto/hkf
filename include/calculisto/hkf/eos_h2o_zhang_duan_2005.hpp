#pragma once
#include <concepts>
#include <calculisto/root_finding/root_finding.hpp>
#include "detail/value.hpp"
#include <cmath>

// https://doi.org/10.1016/j.pepi.2004.11.003
    namespace
calculisto::thermodynamics::eos::water::zhang_2005
{
// The functions that find roots take root_finding's info as an argument:
// its names are part of the interface, in this namespace (e.g.
// density_pt (p, t, zhang_2005::info::evaluations)), as in iapws.
        using
    calculisto::root_finding::info_t;
        using
    calculisto::root_finding::info_tag_t;
        namespace
    info = calculisto::root_finding::info;

    constexpr auto
critical_temperature = 647.25; // K
    constexpr auto
critical_molar_volume = 55.9480373; // cm3/mol
    constexpr auto
molar_gas_constant = 83.14467; // cm3.bar/K/mol
    constexpr auto
molar_mass = 18.01528; // g/mol
    constexpr auto
critical_density = molar_mass / critical_molar_volume; // g/cm3

    namespace
detail
{
        constexpr auto
    a_1 = 3.49824207e-01;
        constexpr auto
    a_2 = -2.91046273e+00;
        constexpr auto
    a_3 = 2.00914688e+00;
        constexpr auto
    a_4 = 1.12819964e-01;
        constexpr auto
    a_5 = 7.48997714e-01;
        constexpr auto
    a_6 = -8.73207040e-01;
        constexpr auto
    a_7 = 1.70609505e-02;
        constexpr auto
    a_8 = -1.46355822e-02;
        constexpr auto
    a_9 = 5.79768283e-02;
        constexpr auto
    a_10 = -8.41246372e-04;
        constexpr auto
    a_11 = 4.95186474e-03;
        constexpr auto
    a_12 = -9.16248538e-03;
        constexpr auto
    a_13 = -1.00358152e-01;
        constexpr auto
    a_14 = -1.82674744e-03;
        constexpr auto
    gamma = 1.05999998e-02;



    auto
z_dr_tr (
      auto const& Dr // reduced_density
    , auto const& Tr // reduced_temperature
) noexcept
{
        using std::exp, std::pow;
        using namespace detail;
        const auto
    B = a_1 + a_2 * pow (Tr, 2) + a_3 * pow (Tr, 3);
        const auto
    C = a_4 + a_5 * pow (Tr, 2) + a_6 * pow (Tr, 3);
        const auto
    D = a_7 + a_8 * pow (Tr, 2) + a_9 * pow (Tr, 3);
        const auto
    E = a_10 + a_11 * pow (Tr, 2) + a_12 * pow (Tr, 3);
        const auto
    F = a_13 * Tr;
        const auto
    G = a_14 / Tr;
    return
        1.
        + B * Dr
        + C * pow (Dr, 2)
        + D * pow (Dr, 4)
        + E * pow (Dr, 5)
        + (
              F * pow (Dr, 2)
            + G * pow (Dr, 4)
          )
        * exp (-gamma * pow (Dr, 2))
    ;
}
    auto
d_z_d_tr_at_dr_dr_tr (
      auto const& Dr // reduced_density
    , auto const& Tr // reduced_temperature
) noexcept
{
        using std::exp, std::pow;
        using namespace detail;
        const auto
    dB = 2 * a_2 * Tr + 3 * a_3 * pow (Tr, 2);
        const auto
    dC = 2 * a_5 * Tr + 3 * a_6 * pow (Tr, 2);
        const auto
    dD = 2 * a_8 * Tr + 3 * a_9 * pow (Tr, 2);
        const auto
    dE = 2 * a_11 * Tr + 3 * a_12 * pow (Tr, 2);
        const auto
    dF = a_13;
        const auto
    dG = - a_14 / pow (Tr, 2);
    return
          dB * Dr
        + dC * pow (Dr, 2)
        + dD * pow (Dr, 4)
        + dE * pow (Dr, 5)
        + pow (Dr, 2) * (
              dF
            + dG * pow (Dr, 2)
          )
        * exp (-gamma * pow (Dr, 2))
    ;
}
    auto
d_z_d_dr_at_tr_dr_tr (
      auto const& Dr // reduced_density
    , auto const& Tr // reduced_temperature
) noexcept
{
        using std::exp, std::pow;
        using namespace detail;
        const auto
    B = a_1 + a_2 * pow (Tr, 2) + a_3 * pow (Tr, 3);
        const auto
    C = a_4 + a_5 * pow (Tr, 2) + a_6 * pow (Tr, 3);
        const auto
    D = a_7 + a_8 * pow (Tr, 2) + a_9 * pow (Tr, 3);
        const auto
    E = a_10 + a_11 * pow (Tr, 2) + a_12 * pow (Tr, 3);
        const auto
    F = a_13 * Tr;
        const auto
    G = a_14 / Tr;
        const auto
    r =
          B
        + 2 * C * Dr
        + 4 * D * pow (Dr, 3)
        + 5 * E * pow (Dr, 4)
        + (
              2 * F * Dr * (1 - gamma * pow (Dr, 2))
            + 2 * G * pow (Dr, 3) * (2 - gamma * pow (Dr, 2))
          )
        * exp (-gamma * pow (Dr, 2))
    ;
    return r;
}
    auto
d2_z_d_tr2_at_dr_dr_tr (
      auto const& Dr // reduced_density
    , auto const& Tr // reduced_temperature
) noexcept
{
        using std::exp, std::pow;
        using namespace detail;
        const auto
    d2B = 2 * a_2 + 6 * a_3 * Tr;
        const auto
    d2C = 2 * a_5 + 6 * a_6 * Tr;
        const auto
    d2D = 2 * a_8 + 6 * a_9 * Tr;
        const auto
    d2E = 2 * a_11 + 6 * a_12 * Tr;
        const auto
    d2F = 0.;
        const auto
    d2G = 2 * a_14 / pow (Tr, 3);
    return
          d2B * Dr
        + d2C * pow (Dr, 2)
        + d2D * pow (Dr, 4)
        + d2E * pow (Dr, 5)
        + pow (Dr, 2) * (
              d2F
            + d2G * pow (Dr, 2)
          )
        * exp (-gamma * pow (Dr, 2))
    ;
}
    auto
d_z_d_dr_at_tr_d_tr_at_dr_dr_tr (
      auto const& Dr // reduced_density
    , auto const& Tr // reduced_temperature
) noexcept
{
        using std::exp, std::pow;
        using namespace detail;
        const auto
    dB = 2 * a_2 * Tr + 3 * a_3 * pow (Tr, 2);
        const auto
    dC = 2 * a_5 * Tr + 3 * a_6 * pow (Tr, 2);
        const auto
    dD = 2 * a_8 * Tr + 3 * a_9 * pow (Tr, 2);
        const auto
    dE = 2 * a_11 * Tr + 3 * a_12 * pow (Tr, 2);
        const auto
    dF = a_13;
        const auto
    dG = - a_14 / pow (Tr, 2);
        const auto
    r =
          dB
        + 2 * dC * Dr
        + 4 * dD * pow (Dr, 3)
        + 5 * dE * pow (Dr, 4)
        + (
              2 * dF * Dr * (1 - gamma * pow (Dr, 2))
            + 2 * dG * pow (Dr, 3) * (2 - gamma * pow (Dr, 2))
          )
        * exp (-gamma * pow (Dr, 2))
    ;
    return r;
}
    auto
d2_z_d_dr2_at_tr_dr_tr (
      auto const& Dr // reduced_density
    , auto const& Tr // reduced_temperature
) noexcept
{
        using std::exp, std::pow;
        using namespace detail;
        const auto
    C = a_4 + a_5 * pow (Tr, 2) + a_6 * pow (Tr, 3);
        const auto
    D = a_7 + a_8 * pow (Tr, 2) + a_9 * pow (Tr, 3);
        const auto
    E = a_10 + a_11 * pow (Tr, 2) + a_12 * pow (Tr, 3);
        const auto
    F = a_13 * Tr;
        const auto
    G = a_14 / Tr;
        const auto
    r =
          2 * C
        + 12 * D * pow (Dr, 2)
        + 20 * E * pow (Dr, 3)
        + (
              2 * F
            + (12 * G - 10 * gamma * F) * pow (Dr, 2)
            + (4 * pow (gamma, 2) * F - 18 * gamma * G) * pow (Dr, 4)
            + 4 * pow (gamma, 2) * G * pow (Dr, 6)
          )
        * exp (-gamma * pow (Dr, 2))
    ;
    return r;
}
} // namespace detail

// The pressure (Pa) and its derivatives at density D (kg/m3) and temperature T
// (K): P = z R T D / M, with z a function of the reduced density
// Dr = D / Dc and the reduced temperature Tr = Tc / T.
    auto
pressure_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept
{
        auto const
    reduced_density = density * 1e-3 / critical_density;
        const auto
    reduced_temperature = critical_temperature / temperature;
    return
          detail::z_dr_tr (reduced_density, reduced_temperature)
        * molar_gas_constant
        * temperature
        * density * 1e-3
        / molar_mass
        * 1e5
    ;
}
    auto
d_pressure_d_density_at_temperature_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept
{
        auto const
    reduced_density = density * 1e-3 / critical_density;
        auto const
    reduced_temperature = critical_temperature / temperature;
    return
          (
              detail::z_dr_tr (reduced_density, reduced_temperature)
            + reduced_density
            * detail::d_z_d_dr_at_tr_dr_tr (
                  reduced_density
                , reduced_temperature
              )
          )
        * molar_gas_constant
        * temperature
        * 1e-3
        / molar_mass
        * 1e5
    ;
}
    auto
d_pressure_d_temperature_at_density_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept
{
        auto const
    reduced_density = density * 1e-3 / critical_density;
        auto const
    reduced_temperature = critical_temperature / temperature;
    return
          (
              detail::z_dr_tr (reduced_density, reduced_temperature)
            - reduced_temperature
            * detail::d_z_d_tr_at_dr_dr_tr (
                  reduced_density
                , reduced_temperature
              )
          )
        * molar_gas_constant
        * density * 1e-3
        / molar_mass
        * 1e5
    ;
}
    auto
d2_pressure_d_density2_at_temperature_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept
{
        auto const
    reduced_density = density * 1e-3 / critical_density;
        auto const
    reduced_temperature = critical_temperature / temperature;
    return
          (
              2
            * detail::d_z_d_dr_at_tr_dr_tr (
                  reduced_density
                , reduced_temperature
              )
            + reduced_density
            * detail::d2_z_d_dr2_at_tr_dr_tr (
                  reduced_density
                , reduced_temperature
              )
          )
        * molar_gas_constant
        * temperature
        * 1e-3
        / molar_mass
        * 1e5
        * 1e-3
        / critical_density
    ;
}
    auto
d2_pressure_d_temperature2_at_density_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept
{
        auto const
    reduced_density = density * 1e-3 / critical_density;
        auto const
    reduced_temperature = critical_temperature / temperature;
    return
          reduced_temperature
        * reduced_temperature
        * detail::d2_z_d_tr2_at_dr_dr_tr (reduced_density, reduced_temperature)
        * molar_gas_constant
        * density * 1e-3
        / molar_mass
        * 1e5
        / temperature
    ;
}
    auto
d_pressure_d_density_at_temperature_d_temperature_at_density_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept
{
        auto const
    reduced_density = density * 1e-3 / critical_density;
        auto const
    reduced_temperature = critical_temperature / temperature;
        auto const
    z = detail::z_dr_tr (reduced_density, reduced_temperature);
        auto const
    d_z_d_dr = detail::d_z_d_dr_at_tr_dr_tr (
          reduced_density
        , reduced_temperature
    );
        auto const
    d_z_d_tr = detail::d_z_d_tr_at_dr_dr_tr (
          reduced_density
        , reduced_temperature
    );
        auto const
    d2_z_d_dr_d_tr = detail::d_z_d_dr_at_tr_d_tr_at_dr_dr_tr (
          reduced_density
        , reduced_temperature
    );
    return
          (
              z
            + reduced_density * d_z_d_dr
            - reduced_temperature * d_z_d_tr
            - reduced_temperature * reduced_density * d2_z_d_dr_d_tr
          )
        * molar_gas_constant
        * 1e-3
        / molar_mass
        * 1e5
    ;
}

// The derivatives of the density, from those of the pressure.
    auto
d_density_d_pressure_at_temperature_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept
{
    return 1 / d_pressure_d_density_at_temperature_dt (density, temperature);
}
    auto
d_density_d_temperature_at_pressure_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept
{
    return
        - d_pressure_d_temperature_at_density_dt (density, temperature)
        / d_pressure_d_density_at_temperature_dt (density, temperature)
    ;
}
    auto
d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept
{
        auto const
    d_p_d_t = d_pressure_d_temperature_at_density_dt (density, temperature);
        auto const
    d_p_d_d = d_pressure_d_density_at_temperature_dt (density, temperature);
        auto const
    d2_p_d_t2 = d2_pressure_d_temperature2_at_density_dt (density, temperature);
        auto const
    d2_p_d_d_d_t =
        d_pressure_d_density_at_temperature_d_temperature_at_density_dt (
              density
            , temperature
        );
    return - (d2_p_d_t2 * d_p_d_d - d_p_d_t * d2_p_d_d_d_t) / d_p_d_d / d_p_d_d;
}
    auto
d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
      std::floating_point auto const& density
    , std::floating_point auto const& temperature
) noexcept
{
        auto const
    d_p_d_t = d_pressure_d_temperature_at_density_dt (density, temperature);
        auto const
    d_p_d_d = d_pressure_d_density_at_temperature_dt (density, temperature);
        auto const
    d2_p_d_d2 = d2_pressure_d_density2_at_temperature_dt (density, temperature);
        auto const
    d2_p_d_d_d_t =
        d_pressure_d_density_at_temperature_d_temperature_at_density_dt (
              density
            , temperature
        );
    return - (d2_p_d_d_d_t * d_p_d_d - d_p_d_t * d2_p_d_d2) / d_p_d_d / d_p_d_d;
}

// The density (kg/m3) and the molar volume (m3/mol) at pressure P (Pa) and
// temperature T (K), on the liquid branch of the isotherm, where the pressure
// rises with the density: from the minimum of the loop below about 700 K (or
// from zero density above) to a maximum at high density (1567 kg/m3 at
// 273.15 K, more at higher temperatures), beyond which the pressure decreases,
// with no physical meaning. The root is bracketed on that branch, starting
// from 1200 kg/m3 (on it from 186 to 6000 K), then found by Brent's method,
// with the given options and info: the info counts every evaluation of the
// pressure, including those of the bracketing. Throws no_liquid_root_e where
// the branch doesn't reach P: above its maximum at low temperatures (e.g.
// above 2.5 GPa at 273.15 K), and below the minimum of the loop, where only
// a vapour exists (between about 600 and 700 K, up to a few MPa). The model
// is meant for 273.15 K and 100 MPa to 2000 K and 20 GPa.
    struct
no_liquid_root_e
{};

    namespace
detail
{
    // A bracket of the root on the liquid branch, and the number of
    // evaluations of the pressure it took.
        template <class Value>
        struct
    liquid_bracket_t
    {
            Value
          low
        , high
        ;
            int
        evaluation_count;
    };

        auto
    liquid_bracket_pt (auto const& pressure, auto const& temperature)
    {
            using
        value_t = hkf::detail::value_t <
              decltype (pressure)
            , decltype (temperature)
        >;
            int
        count = 0;
            auto
        f = [&] (value_t const& density)
        {
            ++count;
            return pressure_dt (density, temperature) - pressure;
        };
            auto
        slope = [&] (value_t const& density)
        {
            ++count;
            return d_pressure_d_density_at_temperature_dt (
                  density
                , temperature
            );
        };
        // An end of the branch, between a and b where the slope changes sign.
            auto const
        branch_end = [&] (value_t const& a, value_t const& b)
        {
            return root_finding::brent (slope, a, b);
        };
            constexpr auto
        step = 1.5;
        // From 1200 kg/m3, 100 steps reach 4.8e20 and 3e-15 kg/m3.
            constexpr auto
        max_steps = 100;
            auto
        near = value_t { 1200 };
        if (not (slope (near) > 0))
        {
            throw no_liquid_root_e {};
        }
        if (f (near) < 0)
        {
            for (auto i = 0; i < max_steps; ++i)
            {
                    auto const
                far = near * step;
                if (not (slope (far) > 0))
                {
                        auto const
                    maximum = branch_end (near, far);
                    if (not (f (maximum) > 0))
                    {
                        throw no_liquid_root_e {};
                    }
                    return liquid_bracket_t <value_t> { near, maximum, count };
                }
                if (not (f (far) < 0))
                {
                    return liquid_bracket_t <value_t> { near, far, count };
                }
                near = far;
            }
        }
        else
        {
            for (auto i = 0; i < max_steps; ++i)
            {
                    auto const
                far = near / step;
                if (not (slope (far) > 0))
                {
                        auto const
                    minimum = branch_end (far, near);
                    if (not (f (minimum) < 0))
                    {
                        throw no_liquid_root_e {};
                    }
                    return liquid_bracket_t <value_t> { minimum, near, count };
                }
                if (not (f (far) > 0))
                {
                    return liquid_bracket_t <value_t> { far, near, count };
                }
                near = far;
            }
        }
        throw no_liquid_root_e {};
    }
} // namespace detail

    template <
          info_tag_t InfoTag = info::tag::none
        , std::floating_point Pressure
        , std::floating_point Temperature
        , class Value = hkf::detail::value_t <Pressure, Temperature>
    >
        // Value is deduced from options of another type: reject them.
        requires std::same_as <
              Value
            , hkf::detail::value_t <Pressure, Temperature>
        >
    auto
density_pt (
      Pressure const& pressure
    , Temperature const& temperature
    , root_finding::brent_options_t <Value, Value> const& options = {}
    , info_t <InfoTag> info = info::none
){
        auto const
    bracket = detail::liquid_bracket_pt (pressure, temperature);
        auto
    r = root_finding::brent (
          [&] (Value const& density)
          {
            return pressure_dt (density, temperature) - pressure;
          }
        , bracket.low
        , bracket.high
        , options
        , info
    );
    if constexpr (InfoTag == info::tag::evaluations)
    {
        r.second.evaluation_count += bracket.evaluation_count;
    }
    return r;
}
    template <info_tag_t InfoTag>
    auto
density_pt (
      std::floating_point auto const& pressure
    , std::floating_point auto const& temperature
    , info_t <InfoTag> info
){
    return density_pt (pressure, temperature, {}, info);
}

// The options and the info are those of the density.
    template <
          info_tag_t InfoTag = info::tag::none
        , std::floating_point Pressure
        , std::floating_point Temperature
        , class Value = hkf::detail::value_t <Pressure, Temperature>
    >
        // Value is deduced from options of another type: reject them.
        requires std::same_as <
              Value
            , hkf::detail::value_t <Pressure, Temperature>
        >
    auto
molar_volume_pt (
      Pressure const& pressure
    , Temperature const& temperature
    , root_finding::brent_options_t <Value, Value> const& options = {}
    , info_t <InfoTag> info = info::none
){
        auto
    r = density_pt (pressure, temperature, options, info);
    if constexpr (InfoTag == info::tag::none)
    {
        return molar_mass * 1e-3 / r;
    }
    else
    {
        r.first = molar_mass * 1e-3 / r.first;
        return r;
    }
}
    template <info_tag_t InfoTag>
    auto
molar_volume_pt (
      std::floating_point auto const& pressure
    , std::floating_point auto const& temperature
    , info_t <InfoTag> info
){
    return molar_volume_pt (pressure, temperature, {}, info);
}
} // namespace calculisto::thermodynamics::eos::water::zhang_2005
