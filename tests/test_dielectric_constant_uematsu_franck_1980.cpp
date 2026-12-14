#include <doctest/doctest.h>
#include "test_tools.hpp"
#include <calculisto/hkf/dielectric_constant_uematsu_franck_1980.hpp>
#include <calculisto/iapws/r6.hpp>
#include <calculisto/iapws/r6_inverse.hpp>

    namespace
dielectric_constant = calculisto::thermodynamics::hkf::dielectric_constant;
// The functions have no precondition: they don't throw.
    namespace
uematsu_franck_1980_noexcept_test
{
        namespace
    m = dielectric_constant::uematsu_franck_1980;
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
} // namespace uematsu_franck_1980_noexcept_test

// The functions take floating-point arguments only.
    namespace
uematsu_franck_1980_argument_types_test
{
        namespace
    m = dielectric_constant::uematsu_franck_1980;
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
} // namespace uematsu_franck_1980_argument_types_test

    namespace
uematsu_franck_1980_test
{
        namespace
    m = dielectric_constant::uematsu_franck_1980;
        namespace
    r6 = calculisto::thermodynamics::h2o::iapws::r6;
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
        return calculisto::thermodynamics::h2o::iapws::r6_inverse::density_pt (
              P
            , T
        );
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

    // The range of the model: 273.15 to 823.15 K, 0 to 1150 kg/m3.
        constexpr double
    temperatures[] { 273.15, 298.15, 373.15, 573.15, 823.15 };
        constexpr double
    densities[] { 1., 100., 500., 1000., 1150. };
} // namespace uematsu_franck_1980_test

TEST_CASE("dielectric_constant_uematsu_franck_1980: coefficients")
{
        using namespace uematsu_franck_1980_test;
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

TEST_CASE("dielectric_constant_uematsu_franck_1980: derivatives at D and T")
{
        using namespace uematsu_franck_1980_test;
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
// boundary within the steps), up to 100 MPa (see the table of the release).
TEST_CASE("dielectric_constant_uematsu_franck_1980: derivatives at P and T")
{
        using namespace uematsu_franck_1980_test;
    for (auto const temperature: temperatures)
    for (auto const pressure: { 25e6, 50e6, 100e6 })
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

// The table of the release (Uematsu and Franck, 1980, Appendix C), computed
// with the densities of IFC-68; here with those of IAPWS-95, hence a
// tolerance of 0.3 %. Points up to 100 MPa only: above, the table used Juza's
// equation of state, whose densities differ more from IAPWS-95's (1.1 % on
// epsilon at 773.15 K, 500 MPa).
TEST_CASE("dielectric_constant_uematsu_franck_1980: table of the release")
{
        using namespace uematsu_franck_1980_test;
    struct point { double T, P, epsilon; }; // K, MPa
    for (auto const [T, P, expected]: {
          point { 273.15,  10., 88.28 }
        , point { 298.15,  10., 78.85 }
        , point { 298.15, 100., 82.08 }
        , point { 373.15,  50., 57.08 }
        , point { 473.15, 100., 38.17 }
        , point { 573.15, 100., 25.17 }
        , point { 673.15, 100., 16.05 }
        , point { 773.15, 100.,  9.29 }
        , point { 823.15, 100.,  6.88 }
        , point { 823.15,  10.,  1.10 }
    })
    {
        CAPTURE(T);
        CAPTURE(P);
        CHECK(
               epsilon_pt (P * 1e6, T)
            == doctest::Approx { expected }.epsilon (3e-3)
        );
    }
}
// vim: foldmethod=marker
