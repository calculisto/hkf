#include <doctest/doctest.h>
#include "test_tools.hpp"
#include <calculisto/hkf/dielectric_constant_johnson_norton_1991.hpp>
#include <calculisto/iapws/r6.hpp>
#include <calculisto/iapws/r6_inverse.hpp>
#include "supcrt_results.hpp"
#include <cmath>

    namespace
dielectric_constant = calculisto::thermodynamics::hkf::dielectric_constant;
// The functions have no precondition: they don't throw.
    namespace
johnson_norton_1991_noexcept_test
{
        namespace
    m = dielectric_constant::johnson_norton_1991;
    static_assert (noexcept (m::dielectric_constant_dt (1000., 300.)));
    static_assert (noexcept (
        m::d_dielectric_constant_d_density_at_temperature_dt (1000., 300.)
    ));
    static_assert (noexcept (
        m::d_dielectric_constant_d_temperature_at_density_dt (1000., 300.)
    ));
    static_assert (noexcept (
        m::d2_dielectric_constant_d_density2_at_temperature_dt (1000., 300.)
    ));
    static_assert (noexcept (
        m::d2_dielectric_constant_d_temperature2_at_density_dt (1000., 300.)
    ));
    static_assert (noexcept (
        m::d_dielectric_constant_d_density_at_temperature_d_temperature_at_density_dt (
              1000.
            , 300.
        )
    ));
    static_assert (noexcept (
        m::d_dielectric_constant_d_pressure_at_temperature_dt (
              1000.
            , 300.
            , 5e-7
        )
    ));
    static_assert (noexcept (
        m::d_dielectric_constant_d_temperature_at_pressure_dt (
              1000.
            , 300.
            , -0.3
        )
    ));
    static_assert (noexcept (
        m::d2_dielectric_constant_d_temperature2_at_pressure_dt (
              1000.
            , 300.
            , -0.3
            , -1e-2
            , -1e-3
        )
    ));
} // namespace johnson_norton_1991_noexcept_test

// The functions take floating-point arguments only.
    namespace
johnson_norton_1991_argument_types_test
{
        namespace
    m = dielectric_constant::johnson_norton_1991;
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::dielectric_constant_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::dielectric_constant_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::dielectric_constant_dt (x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::dielectric_constant_dt (x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::dielectric_constant_dt (1., x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d_dielectric_constant_d_density_at_temperature_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d_dielectric_constant_d_density_at_temperature_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d_dielectric_constant_d_density_at_temperature_dt (x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_density_at_temperature_dt (x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_density_at_temperature_dt (1., x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d_dielectric_constant_d_temperature_at_density_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d_dielectric_constant_d_temperature_at_density_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d_dielectric_constant_d_temperature_at_density_dt (x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_temperature_at_density_dt (x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_temperature_at_density_dt (1., x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d2_dielectric_constant_d_density2_at_temperature_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d2_dielectric_constant_d_density2_at_temperature_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d2_dielectric_constant_d_density2_at_temperature_dt (x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d2_dielectric_constant_d_density2_at_temperature_dt (x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d2_dielectric_constant_d_density2_at_temperature_dt (1., x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d2_dielectric_constant_d_temperature2_at_density_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d2_dielectric_constant_d_temperature2_at_density_dt (x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d2_dielectric_constant_d_temperature2_at_density_dt (x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d2_dielectric_constant_d_temperature2_at_density_dt (x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d2_dielectric_constant_d_temperature2_at_density_dt (1., x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d_dielectric_constant_d_density_at_temperature_d_temperature_at_density_dt (
              x
            , x
          )
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d_dielectric_constant_d_density_at_temperature_d_temperature_at_density_dt (
              x
            , x
          )
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d_dielectric_constant_d_density_at_temperature_d_temperature_at_density_dt (
              x
            , x
          )
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_density_at_temperature_d_temperature_at_density_dt (
              x
            , 1.
          )
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_density_at_temperature_d_temperature_at_density_dt (
              1.
            , x
          )
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d_dielectric_constant_d_pressure_at_temperature_dt (x, x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d_dielectric_constant_d_pressure_at_temperature_dt (x, x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d_dielectric_constant_d_pressure_at_temperature_dt (x, x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_pressure_at_temperature_dt (x, 1., 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_pressure_at_temperature_dt (1., x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_pressure_at_temperature_dt (1., 1., x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d_dielectric_constant_d_temperature_at_pressure_dt (x, x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d_dielectric_constant_d_temperature_at_pressure_dt (x, x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d_dielectric_constant_d_temperature_at_pressure_dt (x, x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_temperature_at_pressure_dt (x, 1., 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_temperature_at_pressure_dt (1., x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d_dielectric_constant_d_temperature_at_pressure_dt (1., 1., x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , m::d2_dielectric_constant_d_temperature2_at_pressure_dt (
              x
            , x
            , x
            , x
            , x
          )
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , m::d2_dielectric_constant_d_temperature2_at_pressure_dt (
              x
            , x
            , x
            , x
            , x
          )
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , m::d2_dielectric_constant_d_temperature2_at_pressure_dt (
              x
            , x
            , x
            , x
            , x
          )
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d2_dielectric_constant_d_temperature2_at_pressure_dt (
              x
            , 1.
            , 1.
            , 1.
            , 1.
          )
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d2_dielectric_constant_d_temperature2_at_pressure_dt (
              1.
            , x
            , 1.
            , 1.
            , 1.
          )
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d2_dielectric_constant_d_temperature2_at_pressure_dt (
              1.
            , 1.
            , x
            , 1.
            , 1.
          )
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d2_dielectric_constant_d_temperature2_at_pressure_dt (
              1.
            , 1.
            , 1.
            , x
            , 1.
          )
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , m::d2_dielectric_constant_d_temperature2_at_pressure_dt (
              1.
            , 1.
            , 1.
            , 1.
            , x
          )
    ));
} // namespace johnson_norton_1991_argument_types_test

    namespace
johnson_norton_1991_test
{
        namespace
    m = dielectric_constant::johnson_norton_1991;
        namespace
    r6 = calculisto::thermodynamics::iapws::r6;
        using
    calculisto::thermodynamics::hkf::tests::check_derivative;

    // The model as functions of density and temperature, of doubles.
        auto const
    epsilon = [] (double D, double T)
    {
        return m::dielectric_constant_dt (D, T);
    };
        auto const
    d_epsilon_d_density = [] (double D, double T)
    {
        return m::d_dielectric_constant_d_density_at_temperature_dt (D, T);
    };
        auto const
    d_epsilon_d_temperature = [] (double D, double T)
    {
        return m::d_dielectric_constant_d_temperature_at_density_dt (D, T);
    };
        auto const
    d2_epsilon_d_density2 = [] (double D, double T)
    {
        return m::d2_dielectric_constant_d_density2_at_temperature_dt (D, T);
    };
        auto const
    d2_epsilon_d_temperature2 = [] (double D, double T)
    {
        return m::d2_dielectric_constant_d_temperature2_at_density_dt (D, T);
    };
        auto const
    d2_epsilon_d_density_d_temperature = [] (double D, double T)
    {
        return
            m::d_dielectric_constant_d_density_at_temperature_d_temperature_at_density_dt (
                  D
                , T
            );
    };

    // The model with IAPWS-95's densities, as functions of pressure and
    // temperature.
        auto const
    density_pt = [] (double P, double T)
    {
        return calculisto::thermodynamics::iapws::r6_inverse::density_pt (P, T);
    };
        auto const
    epsilon_pt = [] (double P, double T)
    {
        return m::dielectric_constant_dt (density_pt (P, T), T);
    };
        auto const
    d_epsilon_d_pressure_pt = [] (double P, double T)
    {
            auto const
        D = density_pt (P, T);
        return m::d_dielectric_constant_d_pressure_at_temperature_dt (
              D
            , T
            , 1 / r6::d_pressure_d_density_at_temperature_dt (D, T)
        );
    };
        auto const
    d_epsilon_d_temperature_pt = [] (double P, double T)
    {
            auto const
        D = density_pt (P, T);
        return m::d_dielectric_constant_d_temperature_at_pressure_dt (
              D
            , T
            , r6::d_density_d_temperature_at_pressure_dt (D, T)
        );
    };
        auto const
    d2_epsilon_d_temperature2_pt = [] (double P, double T)
    {
            auto const
        D = density_pt (P, T);
        return m::d2_dielectric_constant_d_temperature2_at_pressure_dt (
              D
            , T
            , r6::d_density_d_temperature_at_pressure_dt (D, T)
            , r6::d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
                    D
                  , T
              )
            , r6::d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
                    D
                  , T
              )
        );
    };

    // The range of the model: 273.15 to 1273.15 K, 50 to 1100 kg/m3.
        constexpr double
    temperatures[] { 273.15, 298.15, 573.15, 873.15, 1273.15 };
        constexpr double
    densities[] { 50., 300., 700., 1000., 1100. };
} // namespace johnson_norton_1991_test

TEST_CASE("dielectric_constant_johnson_norton_1991: coefficients")
{
        using namespace johnson_norton_1991_test;
        using namespace m::detail;
    for (auto const temperature: temperatures)
    {
            auto const
        t = temperature / m::reference_temperature;
        CAPTURE(t);
        CHECK(check_derivative (
              k_1 <double>
            , d_k_1_d_reduced_temperature <double>
            , t
        ));
        CHECK(check_derivative (
              k_2 <double>
            , d_k_2_d_reduced_temperature <double>
            , t
        ));
        CHECK(check_derivative (
              k_3 <double>
            , d_k_3_d_reduced_temperature <double>
            , t
        ));
        CHECK(check_derivative (
              k_4 <double>
            , d_k_4_d_reduced_temperature <double>
            , t
        ));
        CHECK(check_derivative (
              d_k_1_d_reduced_temperature <double>
            , d2_k_1_d_reduced_temperature2 <double>
            , t
        ));
        CHECK(check_derivative (
              d_k_2_d_reduced_temperature <double>
            , d2_k_2_d_reduced_temperature2 <double>
            , t
        ));
        CHECK(check_derivative (
              d_k_3_d_reduced_temperature <double>
            , d2_k_3_d_reduced_temperature2 <double>
            , t
        ));
        CHECK(check_derivative (
              d_k_4_d_reduced_temperature <double>
            , d2_k_4_d_reduced_temperature2 <double>
            , t
        ));
    }
}

TEST_CASE("dielectric_constant_johnson_norton_1991: derivatives at D and T")
{
        using namespace johnson_norton_1991_test;
    for (auto const temperature: temperatures)
    for (auto const density: densities)
    {
        CAPTURE(temperature);
        CAPTURE(density);
        CHECK(check_derivative <0> (
              epsilon
            , d_epsilon_d_density
            , density
            , temperature
        ));
        CHECK(check_derivative <1> (
              epsilon
            , d_epsilon_d_temperature
            , density
            , temperature
        ));
        CHECK(check_derivative <0> (
              d_epsilon_d_density
            , d2_epsilon_d_density2
            , density
            , temperature
        ));
        CHECK(check_derivative <1> (
              d_epsilon_d_temperature
            , d2_epsilon_d_temperature2
            , density
            , temperature
        ));
        CHECK(check_derivative <1> (
              d_epsilon_d_density
            , d2_epsilon_d_density_d_temperature
            , density
            , temperature
        ));
        CHECK(check_derivative <0> (
              d_epsilon_d_temperature
            , d2_epsilon_d_density_d_temperature
            , density
            , temperature
        ));
    }
}

// With IAPWS-95's densities, at pressures above the critical one (no phase
// boundary within the steps), up to 500 MPa (the range of the model).
TEST_CASE("dielectric_constant_johnson_norton_1991: derivatives at P and T")
{
        using namespace johnson_norton_1991_test;
    for (auto const temperature: temperatures)
    for (auto const pressure: { 25e6, 100e6, 500e6 })
    {
        CAPTURE(temperature);
        CAPTURE(pressure);
        CHECK(check_derivative <0> (
              epsilon_pt
            , d_epsilon_d_pressure_pt
            , pressure
            , temperature
        ));
        CHECK(check_derivative <1> (
              epsilon_pt
            , d_epsilon_d_temperature_pt
            , pressure
            , temperature
        ));
        CHECK(check_derivative <1> (
              d_epsilon_d_temperature_pt
            , d2_epsilon_d_temperature2_pt
            , pressure
            , temperature
        ));
    }
}

// SUPCRT92 (which uses this model) at its densities, both printed to 6
// significant digits: the tolerance is half a unit of the last digit of
// epsilon, plus the change of epsilon over half a unit of the last digit of
// the density.
TEST_CASE("dielectric_constant_johnson_norton_1991: SUPCRT92")
{
        using namespace johnson_norton_1991_test;
        auto const
    half_unit = [] (double v)
    {
        return 0.5 * std::pow (10., std::floor (std::log10 (std::abs (v))) - 5);
    };
    for (auto const* table: { &supcrt_data_isotherms, &supcrt_data_isobars })
    for (auto const& [key, states]: *table)
    for (auto const& [key_2, state]: states)
    {
            auto const
        density = state.D * 1e3; // g/cm3 -> kg/m3
        CAPTURE(state.T);
        CAPTURE(state.P);
            auto const
        tolerance =
              half_unit (state.e)
            + std::abs (d_epsilon_d_density (density, state.T))
            * half_unit (state.D) * 1e3
        ;
        CHECK(std::abs (epsilon (density, state.T) - state.e) <= tolerance);
    }
}
// vim: foldmethod=marker
