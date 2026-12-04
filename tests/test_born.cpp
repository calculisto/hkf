#include <doctest/doctest.h>
    using doctest::Approx;
#include "test_tools.hpp"
#include <calculisto/hkf/born.hpp>
#include <calculisto/hkf/dielectric_constant_sverjensky_2014.hpp>
#include <calculisto/hkf/dielectric_constant_johnson_norton_1991.hpp>
#include <calculisto/hkf/eos_h2o_zhang_duan_2005.hpp>
#include <calculisto/iapws/r6_inverse.hpp>
#include <calculisto/iapws/r8.hpp>
#include <calculisto/finite_difference/finite_difference.hpp>
    using calculisto::finite_difference::central_finite_difference;
#include <fstream>
#include "supcrt_results.hpp"

    using namespace calculisto::thermodynamics;
    using namespace calculisto::thermodynamics::hkf;
    using namespace calculisto::thermodynamics::hkf::dielectric_constant;
    using namespace calculisto::thermodynamics::eos::water;

    namespace
{
    // |a - reference| / |reference|
        double
    relative_difference_to (double a, double reference)
    {
        return fabs (a - reference) / fabs (reference);
    }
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
    // Born functions from IAPWS R8 (dielectric constant) and IAPWS R6 (density)
        born_functions_t
    born_functions_iapws (double density, double temperature)
    {
            const auto
        e = iapws::r8::relative_permittivity_dt (density, temperature);
            const auto
        dedd = iapws::r8::d_relative_permittivity_d_density_at_temperature_dt (density, temperature);
            const auto
        dddt = iapws::r6::d_density_d_temperature_at_pressure_dt (density, temperature);
            const auto
        y = born::y (
              e
            , iapws::r8::d_relative_permittivity_d_temperature_at_density_dt (density, temperature)
            , dedd
            , dddt
        );
        return {
              born::z (e)
            , born::q (e, 1 / iapws::r6::d_pressure_d_density_at_temperature_dt (density, temperature), dedd)
            , y
            , born::x (
                  e
                , iapws::r8::d2_relative_permittivity_d_temperature2_at_density_dt (density, temperature)
                , iapws::r8::d_relative_permittivity_d_density_at_temperature_d_temperature_at_density_dt (density, temperature)
                , dedd
                , iapws::r8::d2_relative_permittivity_d_density2_at_temperature_dt (density, temperature)
                , dddt
                , iapws::r6::d_density_d_temperature_at_pressure_d_temperature_at_density_dt (density, temperature)
                , iapws::r6::d_density_d_temperature_at_pressure_d_density_at_temperature_dt (density, temperature)
                , y
            )
        };
    }
    // Born functions from Sverjensky et al., 2014 (dielectric constant) and
    // Zhang and Duan, 2005 (density)
        born_functions_t
    born_functions_sverjensky (double density, double temperature)
    {
            const auto
        e = sverjensky_2014::dielectric_constant_dt (density, temperature);
            const auto
        dedd = sverjensky_2014::d_dielectric_constant_d_density_at_temperature_dt (density, temperature);
            const auto
        dddt = zhang_2005::d_density_d_temperature_at_pressure_dt (density, temperature);
            const auto
        y = born::y (
              e
            , sverjensky_2014::d_dielectric_constant_d_temperature_at_density_dt (density, temperature)
            , dedd
            , dddt
        );
        return {
              born::z (e)
            , born::q (e, zhang_2005::d_density_d_pressure_at_temperature_dt (density, temperature), dedd)
            , y
            , born::x (
                  e
                , sverjensky_2014::d2_dielectric_constant_d_temperature2_at_density_dt (density, temperature)
                , sverjensky_2014::d_dielectric_constant_d_density_at_temperature_d_temperature_at_density_dt (density, temperature)
                , dedd
                , sverjensky_2014::d2_dielectric_constant_d_density2_at_temperature_dt (density, temperature)
                , dddt
                , zhang_2005::d_density_d_temperature_at_pressure_d_temperature_at_density_dt (density, temperature)
                , zhang_2005::d_density_d_temperature_at_pressure_d_density_at_temperature_dt (density, temperature)
                , y
            )
        };
    }
    // Check Q = dZ/dP, Y = dZ/dT and X = dY/dT against finite differences
    // along (T, P), with density (pressure, temperature) the matching equation
    // of state.
        void
    check_against_finite_differences (
          auto const& born_functions
        , auto const& density_pt
        , double pressure
        , double temperature
    ){
            const auto
        at = [&](double P, double T) { return born_functions (density_pt (P, T), T); };
            const auto
        r = at (pressure, temperature);
            const auto
        q_fd = central_finite_difference (
              [&](double P) { return at (P, temperature).z; }
            , pressure * 1e-6
            , pressure
        );
            const auto
        y_fd = central_finite_difference (
              [&](double T) { return at (pressure, T).z; }
            , 1e-3
            , temperature
        );
            const auto
        x_fd = central_finite_difference (
              [&](double T) { return at (pressure, T).y; }
            , 1e-3
            , temperature
        );
        CHECK(r.q == Approx { q_fd }.scale (fabs (q_fd)));
        CHECK(r.y == Approx { y_fd }.scale (fabs (y_fd)));
        CHECK(r.x == Approx { x_fd }.scale (fabs (x_fd)));
    }
} // namespace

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

TEST_CASE("Born function")
{
    SUBCASE ("Consistency with finite differences")
    {
        for (auto const& [temperature, map]: supcrt_data_isotherms)
        {
            for (auto const& [pressure_in_bar, data]: map)
            {
                // Skip the saturation points: the finite differences would
                // straddle the liquid-vapour boundary
                if (pressure_in_bar < 500) continue;
                    const auto
                pressure = pressure_in_bar * 1e5;
                INFO("P= ", pressure, " Pa, T= ", temperature, " K");
                {
                    INFO("IAPWS");
                    check_against_finite_differences (
                          born_functions_iapws
                        , [](double P, double T) { return iapws::r6_inverse::density_pt (P, T); }
                        , pressure
                        , temperature
                    );
                }
                // Range of validity of Sverjensky et al., 2014
                if (
                        temperature >= 100 + 273.15
                    and temperature <= 1200 + 273.15
                    and pressure >= 1e3 * 1e5
                ){
                    INFO("Sverjensky");
                    check_against_finite_differences (
                          born_functions_sverjensky
                        , [](double P, double T) { return zhang_2005::density_pt (P, T); }
                        , pressure
                        , temperature
                    );
                }
            }
        }
    } // SUBCASE ("Consistency with finite differences")

        auto
    o = std::ofstream { "born.csv" };
    o << "#         |         supcrt          |          IAPWS          |  Sverjensky_2014\n";
    o << "# P (bar) | epsilon | Z | Q | Y | X | epsilon | Z | Q | Y | X | epsilon | Z | Q | Y | X\n";
    o << "#   1     |    2    | 3 | 4 | 5 | 6 |    7    | 8 | 9 | 10| 11|    12   | 13| 14| 15| 16\n";
    o << "# Q in bar-1, Y in K-1, X in K-2\n#\n";

    // SUPCRT92 uses the dielectric constant of Johnson and Norton (1991), IAPWS
    // R8 is Fernández et al. (1997): they differ by up to ~20% on epsilon at
    // 1000 °C, and much more on its derivatives (X even changes sign).
    // Sverjensky et al. (2014) differs even more at high temperature.
    // The Born functions are checked against finite differences above; here
    // we only check that they are of the same magnitude as SUPCRT92's, with
    // tolerances of ~1.25 times the largest observed differences. X is
    // compared in absolute terms, since it crosses zero.
    SUBCASE ("Comparison with SUPCRT92")
    {
            auto
        index = 0;
        for (auto const& [temperature, map]: supcrt_data_isotherms)
        {
            o << "# T = " << temperature << " K (index " << ++index << ")\n";
            for (auto const& [pressure_in_bar, data]: map)
            {
                    const auto
                density = data.D * 1e3;
                    const auto
                pressure = pressure_in_bar * 1e5;
                INFO(
                    "P= ", pressure
                    , " Pa, T= ", temperature
                    , " K, D= ", density, " kg/m3"
                );
                    const auto
                pressure_zhang = zhang_2005::pressure_dt (density, temperature);
                    const auto
                dielectric_constant_iapws = iapws::r8::relative_permittivity_dt (density, temperature);
                    const auto
                z_iapws = born::z (dielectric_constant_iapws);
                    const auto
                dielectric_constant_sverj = sverjensky_2014::dielectric_constant_dt (density, temperature);
                    const auto
                z_sverj = born::z (dielectric_constant_sverj);
                    const auto
                dielectric_constant_uemat = johnson_norton_1991::dielectric_constant_dt (density, temperature);
                    const auto
                z_uemat = born::z (dielectric_constant_uemat);
                    const auto
                d_density_d_pressure_at_temperature_iapws = 1 / iapws::r6::d_pressure_d_density_at_temperature_dt (density, temperature);
                    const auto
                d_dielectric_constant_d_density_at_temperature_iapws = iapws::r8::d_relative_permittivity_d_density_at_temperature_dt (density, temperature);
                    const auto
                q_iapws = born::q (
                      dielectric_constant_iapws
                    , d_density_d_pressure_at_temperature_iapws
                    , d_dielectric_constant_d_density_at_temperature_iapws
                );
                    const auto
                d_density_d_pressure_at_temperature_zhang = zhang_2005::d_density_d_pressure_at_temperature_dt (density, temperature);
                    const auto
                d_dielectric_constant_d_density_at_temperature_sverj = sverjensky_2014::d_dielectric_constant_d_density_at_temperature_dt (density, temperature);
                    const auto
                q_sverj = born::q (
                    dielectric_constant_sverj
                    , d_density_d_pressure_at_temperature_zhang
                    , d_dielectric_constant_d_density_at_temperature_sverj
                );
                    const auto
                d_dielectric_constant_d_temperature_at_density_iapws = iapws::r8::d_relative_permittivity_d_temperature_at_density_dt (density, temperature);
                    const auto
                d_density_d_temperature_at_pressure_iapws = iapws::r6::d_density_d_temperature_at_pressure_dt (density, temperature);
                    const auto
                y_iapws = born::y (
                    dielectric_constant_iapws
                    , d_dielectric_constant_d_temperature_at_density_iapws
                    , d_dielectric_constant_d_density_at_temperature_iapws
                    , d_density_d_temperature_at_pressure_iapws
                );
                    const auto
                d_dielectric_constant_d_temperature_at_density_sverj = sverjensky_2014::d_dielectric_constant_d_temperature_at_density_dt (density, temperature);
                    const auto
                y_sverj = born::y (
                    dielectric_constant_sverj
                    , d_dielectric_constant_d_temperature_at_density_sverj
                    , d_dielectric_constant_d_density_at_temperature_sverj
                    , zhang_2005::d_density_d_temperature_at_pressure_dt (density, temperature)
                );
                    const auto
                d2_dielectric_constant_d_temperature2_at_density_iapws = iapws::r8::d2_relative_permittivity_d_temperature2_at_density_dt (density, temperature);
                    const auto
                d_dielectric_constant_d_density_at_temperature_d_temperature_at_density_iapws = iapws::r8::d_relative_permittivity_d_density_at_temperature_d_temperature_at_density_dt (density, temperature);
                    const auto
                d2_dielectric_constant_d_density2_at_temperature_iapws = iapws::r8::d2_relative_permittivity_d_density2_at_temperature_dt (density, temperature);
                    const auto
                d_density_d_temperature_at_pressure_d_temperature_at_density_iapws = iapws::r6::d_density_d_temperature_at_pressure_d_temperature_at_density_dt (density, temperature);
                    const auto
                d_density_d_temperature_at_pressure_d_density_at_temperature_iapws = iapws::r6::d_density_d_temperature_at_pressure_d_density_at_temperature_dt (density, temperature);
                    const auto
                x_iapws = born::x (
                    dielectric_constant_iapws
                    , d2_dielectric_constant_d_temperature2_at_density_iapws
                    , d_dielectric_constant_d_density_at_temperature_d_temperature_at_density_iapws
                    , d_dielectric_constant_d_density_at_temperature_iapws
                    , d2_dielectric_constant_d_density2_at_temperature_iapws
                    , d_density_d_temperature_at_pressure_iapws
                    , d_density_d_temperature_at_pressure_d_temperature_at_density_iapws
                    , d_density_d_temperature_at_pressure_d_density_at_temperature_iapws
                    , y_iapws
                );
                    const auto
                d2_dielectric_constant_d_temperature2_at_density_sverj = sverjensky_2014::d2_dielectric_constant_d_temperature2_at_density_dt (density, temperature);
                    const auto
                d_dielectric_constant_d_density_at_temperature_d_temperature_at_density_sverj = sverjensky_2014::d_dielectric_constant_d_density_at_temperature_d_temperature_at_density_dt (density, temperature);
                    const auto
                d2_dielectric_constant_d_density2_at_temperature_sverj = sverjensky_2014::d2_dielectric_constant_d_density2_at_temperature_dt (density, temperature);
                    const auto
                d_density_d_temperature_at_pressure_zhang = zhang_2005::d_density_d_temperature_at_pressure_dt (density, temperature);
                    const auto
                d_density_d_temperature_at_pressure_d_temperature_at_density_zhang = zhang_2005::d_density_d_temperature_at_pressure_d_temperature_at_density_dt (density, temperature);
                    const auto
                d_density_d_temperature_at_pressure_d_density_at_temperature_zhang = zhang_2005::d_density_d_temperature_at_pressure_d_density_at_temperature_dt (density, temperature);
                    const auto
                x_sverj = born::x (
                    dielectric_constant_sverj
                    , d2_dielectric_constant_d_temperature2_at_density_sverj
                    , d_dielectric_constant_d_density_at_temperature_d_temperature_at_density_sverj
                    , d_dielectric_constant_d_density_at_temperature_sverj
                    , d2_dielectric_constant_d_density2_at_temperature_sverj
                    , d_density_d_temperature_at_pressure_zhang
                    , d_density_d_temperature_at_pressure_d_temperature_at_density_zhang
                    , d_density_d_temperature_at_pressure_d_density_at_temperature_zhang
                    , y_sverj
                );
                    const auto
                is_zhang_valid = pressure_zhang >= 100e6;
                    const auto
                is_sverjensky_valid = 
                        is_zhang_valid
                    and temperature >= 100 + 273.15 
                    and temperature <= 1200 + 273.15 
                    and pressure >= 1e3 * 1e5
                ;
                    const auto
                q_iapws_in_per_bar = q_iapws * 1e5;
                CHECK(relative_difference_to (z_iapws,            data.Z) < 0.25);
                CHECK(relative_difference_to (q_iapws_in_per_bar, data.Q) < 1.0);
                CHECK(relative_difference_to (y_iapws,            data.Y) < 0.75);
                CHECK(fabs (x_iapws - data.X) < 2.5e-6);
                CHECK(z_uemat == Approx { data.Z });
                o
                    << pressure_in_bar
                    << ' ' << data.e
                    << ' ' << data.Z
                    << ' ' << data.Q
                    << ' ' << data.Y
                    << ' ' << data.X
                    << ' ' << dielectric_constant_iapws
                    << ' ' << z_iapws
                    << ' ' << q_iapws_in_per_bar
                    << ' ' << y_iapws
                    << ' ' << x_iapws
                ;
                if (is_sverjensky_valid)
                {
                        const auto
                    q_sverj_in_per_bar = q_sverj * 1e5;
                    CHECK(relative_difference_to (z_sverj,            data.Z) < 0.75);
                    CHECK(relative_difference_to (q_sverj_in_per_bar, data.Q) < 2.0);
                    CHECK(relative_difference_to (y_sverj,            data.Y) < 2.5);
                    CHECK(fabs (x_sverj - data.X) < 3.5e-6);
                    o
                        << ' ' << dielectric_constant_sverj
                        << ' ' << z_sverj
                        << ' ' << q_sverj_in_per_bar
                        << ' ' << y_sverj
                        << ' ' << x_sverj
                    ;
                }
                o << '\n';
            }
            o << "\n\n";
        }
    } // SUBCASE ("Comparison with SUPCRT92")
}

// vim: foldmethod=marker
