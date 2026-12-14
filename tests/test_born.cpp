#include <doctest/doctest.h>
#include "accepts.hpp"
#include "remembered.hpp"
#include "test_tools.hpp"
#include <calculisto/finite_difference/finite_difference.hpp>
#include <calculisto/hkf/born.hpp>
#include <calculisto/h2o/sverjensky_2014.hpp>
#include <calculisto/h2o/zhang_duan_2005.hpp>
#include <calculisto/h2o/zhang_duan_2005_inverse.hpp>
#include <calculisto/iapws/r6.hpp>
#include <calculisto/iapws/r6_inverse.hpp>
#include <calculisto/iapws/r8.hpp>
#include "supcrt_results.hpp"
#include <cmath>

// The functions have no precondition: they don't throw.
    namespace
born_noexcept_test
{
        namespace
    born = calculisto::thermodynamics::hkf::born;
    static_assert (noexcept (born::z (80.)));
    static_assert (noexcept (born::q (80., 1e-9)));
    static_assert (noexcept (born::q (80., 5e-7, 0.3)));
    static_assert (noexcept (born::y (80., -0.3)));
    static_assert (noexcept (born::y (80., -0.3, 0.3, -0.4)));
    static_assert (noexcept (born::x (80., 1e-3, -1e-4)));
    static_assert (noexcept (
        born::x (80., 1e-3, 1e-3, 0.3, 1e-4, -0.4, 1e-3, 1e-3, -1e-4)
    ));
} // namespace born_noexcept_test

// The functions take floating-point arguments only.
    namespace
born_argument_types_test
{
        namespace
    born = calculisto::thermodynamics::hkf::born;
    static_assert (CALCULISTO_HKF_ACCEPTS (double, born::z (x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (float, born::z (x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (long double, born::z (x)));
    static_assert (not CALCULISTO_HKF_ACCEPTS (int, born::z (x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (double, born::q (x, x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (float, born::q (x, x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (long double, born::q (x, x)));
    static_assert (not CALCULISTO_HKF_ACCEPTS (int, born::q (x, 1.)));
    static_assert (not CALCULISTO_HKF_ACCEPTS (int, born::q (1., x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (double, born::q (x, x, x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (float, born::q (x, x, x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (long double, born::q (x, x, x)));
    static_assert (not CALCULISTO_HKF_ACCEPTS (int, born::q (x, 1., 1.)));
    static_assert (not CALCULISTO_HKF_ACCEPTS (int, born::q (1., x, 1.)));
    static_assert (not CALCULISTO_HKF_ACCEPTS (int, born::q (1., 1., x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (double, born::y (x, x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (float, born::y (x, x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (long double, born::y (x, x)));
    static_assert (not CALCULISTO_HKF_ACCEPTS (int, born::y (x, 1.)));
    static_assert (not CALCULISTO_HKF_ACCEPTS (int, born::y (1., x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (double, born::y (x, x, x, x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (float, born::y (x, x, x, x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (long double, born::y (x, x, x, x)));
    static_assert (not CALCULISTO_HKF_ACCEPTS (int, born::y (x, 1., 1., 1.)));
    static_assert (not CALCULISTO_HKF_ACCEPTS (int, born::y (1., x, 1., 1.)));
    static_assert (not CALCULISTO_HKF_ACCEPTS (int, born::y (1., 1., x, 1.)));
    static_assert (not CALCULISTO_HKF_ACCEPTS (int, born::y (1., 1., 1., x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (double, born::x (x, x, x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (float, born::x (x, x, x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (long double, born::x (x, x, x)));
    static_assert (not CALCULISTO_HKF_ACCEPTS (int, born::x (x, 1., 1.)));
    static_assert (not CALCULISTO_HKF_ACCEPTS (int, born::x (1., x, 1.)));
    static_assert (not CALCULISTO_HKF_ACCEPTS (int, born::x (1., 1., x)));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , born::x (x, x, x, x, x, x, x, x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , born::x (x, x, x, x, x, x, x, x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , born::x (x, x, x, x, x, x, x, x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , born::x (x, 1., 1., 1., 1., 1., 1., 1., 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , born::x (1., x, 1., 1., 1., 1., 1., 1., 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , born::x (1., 1., x, 1., 1., 1., 1., 1., 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , born::x (1., 1., 1., x, 1., 1., 1., 1., 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , born::x (1., 1., 1., 1., x, 1., 1., 1., 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , born::x (1., 1., 1., 1., 1., x, 1., 1., 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , born::x (1., 1., 1., 1., 1., 1., x, 1., 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , born::x (1., 1., 1., 1., 1., 1., 1., x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , born::x (1., 1., 1., 1., 1., 1., 1., 1., x)
    ));
} // namespace born_argument_types_test

    namespace
born_test
{
        namespace
    born = calculisto::thermodynamics::hkf::born;
        namespace
    r6 = calculisto::thermodynamics::h2o::iapws::r6;
        namespace
    r8 = calculisto::thermodynamics::h2o::iapws::r8;
        namespace
    sverjensky_2014 = calculisto::thermodynamics::h2o::sverjensky_2014;
        namespace
    zhang_duan_2005 = calculisto::thermodynamics::h2o::zhang_duan_2005;
        namespace
    zhang_duan_2005_inverse =
        calculisto::thermodynamics::h2o::zhang_duan_2005_inverse;
        using
    calculisto::finite_difference::check_derivative;

        struct
    born_functions_t
    {
            double
          z
        , q // Pa-1
        , y // K-1
        , x // K-2
        ;
    };

    // The Born functions at density D and temperature T, from the derivatives
    // of the dielectric constant at (D, T) and of the density at (P, T).
        born_functions_t
    born_functions (
          double e
        , double d_e_d_d
        , double d_e_d_t
        , double d2_e_d_d2
        , double d2_e_d_t2
        , double d2_e_d_d_d_t
        , double d_d_d_p
        , double d_d_d_t
        , double d2_d_d_t_d_t
        , double d2_d_d_t_d_d
    ){
            auto const
        y = born::y (e, d_e_d_t, d_e_d_d, d_d_d_t);
        return {
              born::z (e)
            , born::q (e, d_d_d_p, d_e_d_d)
            , y
            , born::x (
                  e
                , d2_e_d_t2
                , d2_e_d_d_d_t
                , d_e_d_d
                , d2_e_d_d2
                , d_d_d_t
                , d2_d_d_t_d_t
                , d2_d_d_t_d_d
                , y
              )
        };
    }

    // With IAPWS R8 (dielectric constant) and R6 (density).
        born_functions_t
    born_functions_iapws (double D, double T)
    {
        return born_functions (
              r8::relative_permittivity_dt (D, T)
            , r8::d_relative_permittivity_d_density_at_temperature_dt (D, T)
            , r8::d_relative_permittivity_d_temperature_at_density_dt (D, T)
            , r8::d2_relative_permittivity_d_density2_at_temperature_dt (D, T)
            , r8::d2_relative_permittivity_d_temperature2_at_density_dt (D, T)
            , r8::
                d_relative_permittivity_d_density_at_temperature_d_temperature_at_density_dt (
                      D
                    , T
                )
            , 1 / r6::d_pressure_d_density_at_temperature_dt (D, T)
            , r6::d_density_d_temperature_at_pressure_dt (D, T)
            , r6::
                d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
                      D
                    , T
                )
            , r6::
                d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
                      D
                    , T
                )
        );
    }

    // With Sverjensky et al. (2014) (dielectric constant) and Zhang and Duan
    // (2005) (density).
        born_functions_t
    born_functions_sverjensky (double D, double T)
    {
            namespace
        m = sverjensky_2014;
        return born_functions (
              m::relative_permittivity_dt (D, T)
            , m::d_relative_permittivity_d_density_at_temperature_dt (D, T)
            , m::d_relative_permittivity_d_temperature_at_density_dt (D, T)
            , m::d2_relative_permittivity_d_density2_at_temperature_dt (D, T)
            , m::d2_relative_permittivity_d_temperature2_at_density_dt (D, T)
            , m::
                d_relative_permittivity_d_density_at_temperature_d_temperature_at_density_dt (
                      D
                    , T
                )
            , zhang_duan_2005::d_density_d_pressure_at_temperature_dt (D, T)
            , zhang_duan_2005::d_density_d_temperature_at_pressure_dt (D, T)
            , zhang_duan_2005::
                d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
                      D
                    , T
                )
            , zhang_duan_2005::
                d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
                      D
                    , T
                )
        );
    }

    // Checks Q = dZ/dP, Y = dZ/dT and X = dY/dT, at (P, T), with density_pt
    // the equation of state that goes with the Born functions.
        void
    check_derivatives (
          auto const& born_functions_dt
        , auto const& density_pt
        , double P
        , double T
    ){
        // The four functions are evaluated at the same points.
            auto const
        at = calculisto::thermodynamics::hkf::tests::remembered_t {
            [&] (double P_, double T_)
            {
                return born_functions_dt (density_pt (P_, T_), T_);
            }
        };
            auto const
        z = [&] (double P_, double T_) { return at (P_, T_).z; };
            auto const
        q = [&] (double P_, double T_) { return at (P_, T_).q; };
            auto const
        y = [&] (double P_, double T_) { return at (P_, T_).y; };
            auto const
        x = [&] (double P_, double T_) { return at (P_, T_).x; };
        CHECK(check_derivative <0> (z, q, P, T));
        CHECK(check_derivative <1> (z, y, P, T));
        CHECK(check_derivative <1> (y, x, P, T));
    }
} // namespace born_test

// The states of SUPCRT92's isotherms, above the saturation pressure (the
// finite differences would straddle the liquid-vapour boundary).
TEST_CASE("Born functions: derivatives")
{
        using namespace born_test;
    for (auto const& [temperature, states]: supcrt_data_isotherms)
    for (auto const& [pressure_in_bar, state]: states)
    {
        if (pressure_in_bar < 500)
        {
            continue;
        }
            auto const
        pressure = pressure_in_bar * 1e5;
        CAPTURE(temperature);
        CAPTURE(pressure);
        {
            INFO("IAPWS");
            check_derivatives (
                  born_functions_iapws
                , [] (double P, double T)
                  {
                    return calculisto::thermodynamics::h2o::iapws::r6_inverse::
                        density_pt (P, T);
                  }
                , pressure
                , temperature
            );
        }
        // The range of Sverjensky et al. (2014): 100 to 1200 C, 1 kbar and
        // above.
        if (
                temperature >= 100 + 273.15
            and temperature <= 1200 + 273.15
            and pressure >= 1e8
        ){
            INFO("Sverjensky");
            check_derivatives (
                  born_functions_sverjensky
                , [] (double P, double T)
                  {
                    return zhang_duan_2005_inverse::density_pt (P, T);
                  }
                , pressure
                , temperature
            );
        }
    }
}

// SUPCRT92's Born functions from its dielectric constant and derivatives,
// all printed to 6 significant digits: within half a unit of the last digit
// of the result, plus the change of the result over half a unit of the last
// digit of each argument.
TEST_CASE("Born functions: SUPCRT92")
{
        using namespace born_test;
        using std::abs;
    for (auto const* table: { &supcrt_data_isotherms, &supcrt_data_isobars })
    for (auto const& [key, states]: *table)
    for (auto const& [key_2, state]: states)
    {
        CAPTURE(state.T);
        CAPTURE(state.P);
            auto const
        e = state.e;
            auto const
        e2 = e * e;
            auto const
        e3 = e2 * e;
        CHECK(within_relative (
              born::z (e)
            , state.Z
            , 0.
            , half_unit (e, 6) / e2 + half_unit (state.Z, 6)
        ));
        CHECK(within_relative (
              born::q (e, state.dedP)
            , state.Q
            , 0.
            ,   half_unit (state.dedP, 6) / e2
              + 2 * abs (state.dedP) * half_unit (e, 6) / e3
              + half_unit (state.Q, 6)
        ));
            auto const
        y = born::y (e, state.dedT);
        CHECK(within_relative (
              y
            , state.Y
            , 0.
            ,   half_unit (state.dedT, 6) / e2
              + 2 * abs (state.dedT) * half_unit (e, 6) / e3
              + half_unit (state.Y, 6)
        ));
        // X = d2e/dT2 / e^2 - 2 (de/dT)^2 / e^3.
        CHECK(within_relative (
              born::x (e, state.d2edT2, y)
            , state.X
            , 0.
            ,   half_unit (state.d2edT2, 6) / e2
              + abs (
                  - 2 * state.d2edT2 / e3
                  + 6 * state.dedT * state.dedT / (e2 * e2)
                )
              * half_unit (e, 6)
              + 4 * abs (state.dedT) / e3 * half_unit (state.dedT, 6)
              + half_unit (state.X, 6)
        ));
    }
}
// vim: foldmethod=marker
