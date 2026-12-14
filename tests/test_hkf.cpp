#include <doctest/doctest.h>
#include "remembered.hpp"
#include "test_tools.hpp"
#include <calculisto/finite_difference/finite_difference.hpp>
#include <calculisto/hkf/hkf.hpp>
#include <calculisto/hkf/detail/value.hpp>
#include <calculisto/iapws/r6.hpp>
#include <calculisto/iapws/r6_inverse.hpp>
#include "skarn_result_aqueous_species.hpp"
#include "supcrt92_skarn.hpp"
#include <array>
#include <cmath>
#include <ranges>
#include <tuple>
#include <type_traits>
    using namespace calculisto::thermodynamics::hkf;
    namespace
iapws = calculisto::thermodynamics::h2o::iapws;

// The type of the computations: that of the arguments, at least double.
    namespace
value_test
{
        using
    calculisto::thermodynamics::hkf::detail::value_t;
        template <class... T>
        concept
    has_value_t = requires { typename value_t <T...>; };
    static_assert (std::is_same_v <value_t <float>, double>);
    static_assert (std::is_same_v <value_t <float, float const&>, double>);
    static_assert (std::is_same_v <value_t <double const&, float>, double>);
    static_assert (std::is_same_v <value_t <float, long double>, long double>);
    static_assert (std::is_same_v <value_t <long double const&>, long double>);
    static_assert (not has_value_t <int>);
    static_assert (not has_value_t <double, int>);
} // namespace value_test

    namespace
hkf_test
{
        using
    calculisto::finite_difference::check_derivative;
        using
    calculisto::thermodynamics::hkf::tests::remembered_t;

        auto const
    iapws_95 = eos_h2o::iapws_95_t <double> {};

    // The density of water (g/cm3), and its derivatives (per K, per bar), at
    // T (C) and P (bar), from IAPWS-95.
        auto const
    density_tp = remembered_t { [] (double T_in_C, double P_in_bar)
    {
        return iapws::r6_inverse::density_pt (P_in_bar * 1e5, T_in_C + 273.15)
            * 1e-3;
    } };
        auto const
    d_density_d_temperature_tp = [] (double T_in_C, double P_in_bar)
    {
        return iapws::r6::d_density_d_temperature_at_pressure_dt (
              density_tp (T_in_C, P_in_bar) * 1e3
            , T_in_C + 273.15
        ) * 1e-3;
    };
        auto const
    d2_density_d_temperature2_tp = [] (double T_in_C, double P_in_bar)
    {
        return iapws::r6::d2_density_d_temperature2_at_pressure_dt (
              density_tp (T_in_C, P_in_bar) * 1e3
            , T_in_C + 273.15
        ) * 1e-3;
    };
        auto const
    d_density_d_pressure_tp = [] (double T_in_C, double P_in_bar)
    {
        return 1 / iapws::r6::d_pressure_d_density_at_temperature_dt (
              density_tp (T_in_C, P_in_bar) * 1e3
            , T_in_C + 273.15
        ) * 1e-3 / 1e-5;
    };

    // The properties of water at T (C) and P (bar).
        auto const
    h2o_tp = remembered_t { [] (double T_in_C, double P_in_bar)
    {
        return iapws_95.compute_properties_tp (
              T_in_C + 273.15
            , P_in_bar * 1e5
        );
    } };
} // namespace hkf_test

// SUPCRT92's g function from its densities, both printed to 6 significant
// digits: within half a unit of the last digit of g, plus the change of g
// over half a unit of the last digit of the density. Above 1 g/cm3, g is 0.
TEST_CASE("g function: SUPCRT92")
{
        using namespace hkf_test;
        using std::abs;
    for (auto const& state: aq_sp_data)
    {
            auto const
        [P_in_bar, T_in_C, D, g_supcrt, dgdP, dgdT, d2gdT2, w_and_co] = state;
        CAPTURE(T_in_C);
        CAPTURE(P_in_bar);
        if (D >= 1)
        {
                auto const
            [g, dgdp, dgdt, dgdtt] = g_and_derivatives (
                  T_in_C + 273.15
                , D * 1e3
                , P_in_bar * 1e5
                , 1e-6
                , -0.5
                , -1e-3
            );
            CHECK(g == 0);
            CHECK(dgdp == 0);
            CHECK(dgdt == 0);
            CHECK(dgdtt == 0);
            CHECK(g_supcrt == 0);
            continue;
        }
            auto const
        g = detail::g (T_in_C, D, P_in_bar);
            auto const
        tolerance =
              abs (detail::g (T_in_C, D + half_unit (D, 6), P_in_bar) - g)
            + half_unit (g_supcrt, 6)
        ;
        CHECK(within_relative (g, g_supcrt, 0., tolerance));
    }
}

// SUPCRT92's Born coefficients and derivatives from its g function and
// derivatives, all printed to 6 significant digits: within half a unit of
// the last digit of each result, plus the changes of the result over half a
// unit of the last digit of each argument.
TEST_CASE("Born coefficient: SUPCRT92")
{
        using namespace hkf_test;
        using std::abs;
    for (auto const& state: aq_sp_data)
    {
        CAPTURE(state.T_in_C);
        CAPTURE(state.P_in_bar);
            auto const
        arguments = std::array {
            state.g, state.dgdP, state.dgdT, state.d2gdT2
        };
            auto const
        h2o = [&] (std::size_t shifted)
        {
                auto
            a = arguments;
            if (shifted < a.size ())
            {
                a[shifted] += half_unit (a[shifted], 6);
            }
                auto
            r = properties_h2o_t <double> {};
            r.hkf_g = a[0];
            r.d_hkf_g_d_pressure_at_temperature = a[1];
            r.d_hkf_g_d_temperature_at_pressure = a[2];
            r.d2_hkf_g_d_temperature2_at_pressure = a[3];
            return r;
        };
            auto const
        as_array = [] (auto const& t)
        {
            return std::apply (
                  [] (auto... x) { return std::array { double (x)... }; }
                , t
            );
        };
        for (auto const& [species, expected]: std::views::zip (
              skarn_data.aqueous_species
            , state.w_and_co
        )){
            CAPTURE(species.name);
                auto const
            omega = as_array (
                born_coefficient_and_derivatives (species, h2o (4))
            );
                auto const
            reference = std::array {
                expected.w, expected.dwdP, expected.dwdT, expected.d2wdT2
            };
                auto
            tolerance = std::array <double, 4> {};
            for (auto i = 0uz; i < 4; ++i)
            {
                tolerance[i] = half_unit (reference[i], 6);
            }
            for (auto k = 0uz; k < 4; ++k)
            {
                    auto const
                shifted = as_array (
                    born_coefficient_and_derivatives (species, h2o (k))
                );
                for (auto i = 0uz; i < 4; ++i)
                {
                    tolerance[i] += abs (shifted[i] - omega[i]);
                }
            }
            for (auto i = 0uz; i < 4; ++i)
            {
                CAPTURE(i);
                CHECK(within_relative (
                      omega[i]
                    , reference[i]
                    , 0.
                    , tolerance[i]
                ));
            }
        }
    }
}

// The terms of g: f (Shock et al., 1992), for 155 to 355 C and up to 1000
// bar, and the coefficients a_g, b_g.
TEST_CASE("g function: derivatives of its terms")
{
        using namespace hkf_test;
        using namespace detail;
    for (auto const T_in_C: { 160., 200., 250., 300., 350. })
    for (auto const P_in_bar: { 100., 500., 900. })
    {
        CAPTURE(T_in_C);
        CAPTURE(P_in_bar);
        CHECK(check_derivative <0> (
              f <double, double>
            , d_f_d_t <double, double>
            , T_in_C
            , P_in_bar
        ));
        CHECK(check_derivative <1> (
              f <double, double>
            , d_f_d_p <double, double>
            , T_in_C
            , P_in_bar
        ));
        CHECK(check_derivative <0> (
              d_f_d_t <double, double>
            , d2_f_d_t2 <double, double>
            , T_in_C
            , P_in_bar
        ));
    }
    for (auto const T_in_C: { 0.5, 100., 300., 600., 1000. })
    {
        CAPTURE(T_in_C);
        CHECK(check_derivative (a_g <double>, d_a_g_d_t <double>, T_in_C));
        CHECK(check_derivative (b_g <double>, d_b_g_d_t <double>, T_in_C));
        CHECK(check_derivative (
              d_a_g_d_t <double>
            , d2_a_g_d_t2 <double>
            , T_in_C
        ));
        CHECK(check_derivative (
              d_b_g_d_t <double>
            , d2_b_g_d_t2 <double>
            , T_in_C
        ));
    }
}

// The derivatives of g at the states of the skarn run where the water is
// less dense than 1 g/cm3 (g is 0 above), with IAPWS-95's densities: those of
// detail (in C, g/cm3 and bar), of g_and_derivatives (from the properties of
// water in SI units), and those that eos_h2o::iapws_95_t gives.
TEST_CASE("g function: derivatives")
{
        using namespace hkf_test;
    for (auto const& state: skarn_result)
    {
            auto const
        T_in_C = state.T_in_C;
            auto const
        P_in_bar = state.P_in_bar;
        if (density_tp (T_in_C, P_in_bar) >= 1)
        {
            continue;
        }
        CAPTURE(T_in_C);
        CAPTURE(P_in_bar);
            auto const
        g = [] (double T_in_C_, double P_in_bar_)
        {
            return detail::g (
                  T_in_C_
                , density_tp (T_in_C_, P_in_bar_)
                , P_in_bar_
            );
        };
            auto const
        d_g_d_t = [] (double T_in_C_, double P_in_bar_)
        {
            return detail::d_g_d_t (
                  T_in_C_
                , density_tp (T_in_C_, P_in_bar_)
                , P_in_bar_
                , d_density_d_temperature_tp (T_in_C_, P_in_bar_)
            );
        };
            auto const
        d2_g_d_t2 = [] (double T_in_C_, double P_in_bar_)
        {
            return detail::d2_g_d_t2 (
                  T_in_C_
                , density_tp (T_in_C_, P_in_bar_)
                , P_in_bar_
                , d_density_d_temperature_tp (T_in_C_, P_in_bar_)
                , d2_density_d_temperature2_tp (T_in_C_, P_in_bar_)
            );
        };
            auto const
        d_g_d_p = [] (double T_in_C_, double P_in_bar_)
        {
            return detail::d_g_d_p (
                  T_in_C_
                , density_tp (T_in_C_, P_in_bar_)
                , P_in_bar_
                , d_density_d_pressure_tp (T_in_C_, P_in_bar_)
            );
        };
        CHECK(check_derivative <0> (g, d_g_d_t, T_in_C, P_in_bar));
        CHECK(check_derivative <0> (d_g_d_t, d2_g_d_t2, T_in_C, P_in_bar));
        CHECK(check_derivative <1> (g, d_g_d_p, T_in_C, P_in_bar));
        CHECK(check_derivative <1> (
              detail::g <double, double, double>
            , detail::d_g_d_d <double, double, double>
            , T_in_C
            , density_tp (T_in_C, P_in_bar)
            , P_in_bar
        ));

            auto const
        g_and_derivatives_tp = remembered_t {
            [] (double T_in_C_, double P_in_bar_)
            {
                    auto const
                T = T_in_C_ + 273.15;
                    auto const
                D = density_tp (T_in_C_, P_in_bar_) * 1e3;
                return g_and_derivatives (
                      T
                    , D
                    , P_in_bar_ * 1e5
                    , 1 / iapws::r6::d_pressure_d_density_at_temperature_dt (
                          D
                        , T
                      )
                    , iapws::r6::d_density_d_temperature_at_pressure_dt (D, T)
                    , iapws::r6::d2_density_d_temperature2_at_pressure_dt (
                          D
                        , T
                      )
                );
            }
        };
            auto const
        term = [&] <std::size_t I> ()
        {
            return [&] (double T_in_C_, double P_in_bar_)
            {
                return std::get <I> (g_and_derivatives_tp (T_in_C_, P_in_bar_));
            };
        };
        {
            INFO("g_and_derivatives");
            CHECK(check_derivative <1> (
                  term.template operator () <0> ()
                , term.template operator () <1> ()
                , T_in_C
                , P_in_bar
            ));
            CHECK(check_derivative <0> (
                  term.template operator () <0> ()
                , term.template operator () <2> ()
                , T_in_C
                , P_in_bar
            ));
            CHECK(check_derivative <0> (
                  term.template operator () <2> ()
                , term.template operator () <3> ()
                , T_in_C
                , P_in_bar
            ));
        }
        {
            INFO("eos_h2o::iapws_95_t");
                auto const
            h2o_g = [] (double T_in_C_, double P_in_bar_)
            {
                return h2o_tp (T_in_C_, P_in_bar_).hkf_g;
            };
                auto const
            h2o_dgdp = [] (double T_in_C_, double P_in_bar_)
            {
                return h2o_tp (T_in_C_, P_in_bar_)
                    .d_hkf_g_d_pressure_at_temperature;
            };
                auto const
            h2o_dgdt = [] (double T_in_C_, double P_in_bar_)
            {
                return h2o_tp (T_in_C_, P_in_bar_)
                    .d_hkf_g_d_temperature_at_pressure;
            };
                auto const
            h2o_d2gdt2 = [] (double T_in_C_, double P_in_bar_)
            {
                return h2o_tp (T_in_C_, P_in_bar_)
                    .d2_hkf_g_d_temperature2_at_pressure;
            };
            CHECK(check_derivative <1> (h2o_g, h2o_dgdp, T_in_C, P_in_bar));
            CHECK(check_derivative <0> (h2o_g, h2o_dgdt, T_in_C, P_in_bar));
            CHECK(check_derivative <0> (
                  h2o_dgdt
                , h2o_d2gdt2
                , T_in_C
                , P_in_bar
            ));
        }
    }
}

// The derivatives of the Born coefficients of the skarn run's aqueous
// species, with the properties of water of eos_h2o::iapws_95_t.
TEST_CASE("Born coefficient: derivatives")
{
        using namespace hkf_test;
    for (auto const& state: skarn_result)
    for (auto const& species: skarn_data.aqueous_species)
    {
            auto const
        T_in_C = state.T_in_C;
            auto const
        P_in_bar = state.P_in_bar;
        if (density_tp (T_in_C, P_in_bar) >= 1)
        {
            continue;
        }
        CAPTURE(T_in_C);
        CAPTURE(P_in_bar);
        CAPTURE(species.name);
            auto const
        term = [&] <std::size_t I> ()
        {
            return [&] (double T_in_C_, double P_in_bar_)
            {
                return std::get <I> (born_coefficient_and_derivatives (
                      species
                    , h2o_tp (T_in_C_, P_in_bar_)
                ));
            };
        };
        CHECK(check_derivative <1> (
              term.template operator () <0> ()
            , term.template operator () <1> ()
            , T_in_C
            , P_in_bar
        ));
        CHECK(check_derivative <0> (
              term.template operator () <0> ()
            , term.template operator () <2> ()
            , T_in_C
            , P_in_bar
        ));
        CHECK(check_derivative <0> (
              term.template operator () <2> ()
            , term.template operator () <3> ()
            , T_in_C
            , P_in_bar
        ));
    }
}
