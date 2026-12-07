#include <doctest/doctest.h>
#include "test_tools.hpp"
#include <calculisto/hkf/hkf.hpp>
#include <calculisto/hkf/detail/value.hpp>
#include <calculisto/iapws/r6.hpp>
#include <calculisto/iapws/r6_inverse.hpp>
#include "skarn_result_aqueous_species.hpp"
#include <array>
#include <cmath>
#include <ranges>
#include <tuple>
#include <type_traits>
    using namespace calculisto::thermodynamics::hkf;
    namespace
iapws = calculisto::thermodynamics::iapws;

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
    calculisto::thermodynamics::hkf::tests::check_derivative;
        using
    calculisto::thermodynamics::hkf::tests::half_unit;

        auto const
    iapws_eos = iapws_eos_t <double> {};

    // SUPCRT92's results of the skarn run (the states, here).
        struct
    supcrt92_result_entry_t
    {
            double
          P_in_bar
        , T_in_C
        , D_H2O_in_g_per_cm3
        , LOG_K_in_cal
        , DELTA_G_in_cal
        , DELTA_H_in_cal
        , DELTA_S_in_cal_per_K
        , DELTA_V_in_cm3
        , DELTA_Cp_in_cal_per_K
        ;
    };
        constexpr auto
    skarn_result = std::array <supcrt92_result_entry_t, 89>
    {{ // {{{
          { 500, 0, 1.024, 83.189, -103974, -142570, -137.0, 64.4, -234.9 }
        , { 500, 100, 0.980, 51.487, -87909, -154949, -176.5, 57.4, -91.8 }
        , { 500, 200, 0.897, 31.958, -69188, -163355, -196.6, 62.5, -78.3 }
        , { 500, 300, 0.777, 18.597, -48772, -171046, -211.3, 75.5, -79.3 }
        , { 1000, 0, 1.045, 82.602, -103240, -141088, -134.3, 58.8, -271.6 }
        , { 1000, 100, 1, 51.087, -87227, -154373, -176.8, 56.8, -94.6 }
        , { 1000, 200, 0.924, 31.615, -68445, -163037, -197.5, 61.8, -80.9 }
        , { 1000, 300, 0.823, 18.269, -47912, -170999, -212.7, 69.6, -81.5 }
        , { 1000, 400, 0.693, 8.415, -25919, -180218, -227.5, 67.0, -110.3 }
        , { 1000, 500, 0.528, 0.625, -2213, -195250, -248.2, -19.1, -191.5 }
        , { 1500, 0, 1.064, 82.061, -102564, -140135, -133.3, 54.5, -287.6 }
        , { 1500, 100, 1.017, 50.692, -86553, -153846, -177.2, 56.1, -96.3 }
        , { 1500, 200, 0.946, 31.275, -67711, -162683, -198.3, 61.2, -82.7 }
        , { 1500, 300, 0.858, 17.954, -47086, -170689, -213.6, 68.6, -79.2 }
        , { 1500, 400, 0.751, 8.136, -25060, -178818, -226.7, 74.3, -84.5 }
        , { 1500, 500, 0.630, 0.499, -1766, -187907, -239.3, 65.3, -99.1 }
        , { 1500, 700, 0.410, -10.665, 47489, -200263, -253.4, -68.6, -73.7 }
        , { 2000, 0, 1.081, 81.558, -101935, -139584, -133.6, 51.0, -287.9 }
        , { 2000, 100, 1.033, 50.301, -85886, -153358, -177.7, 55.5, -97.2 }
        , { 2000, 200, 0.966, 30.939, -66983, -162307, -199.0, 60.6, -84.0 }
        , { 2000, 300, 0.886, 17.644, -46273, -170401, -214.5, 67.5, -79.0 }
        , { 2000, 400, 0.793, 7.847, -24168, -178273, -227.2, 74.5, -78.7 }
        , { 2000, 500, 0.691, 0.252, -891, -186145, -238.1, 77.7, -79.0 }
        , { 2000, 600, 0.590, -5.801, 23177, -189654, -242.4, 70.2, -63.3 }
        , { 2000, 700, 0.500, -10.668, 47504, -193208, -246.2, 47.8, -56.5 }
        , { 2000, 800, 0.429, -14.738, 72371, -197946, -250.8, 13.4, -37.8 }
        , { 2000, 900, 0.374, -18.182, 97598, -200935, -253.5, -19.7, -23.8 }
        , { 2500, 0, 1.096, 81.084, -101343, -139346, -134.9, 48.1, -276.1 }
        , { 2500, 100, 1.048, 49.915, -85226, -152904, -178.2, 54.9, -97.3 }
        , { 2500, 200, 0.984, 30.606, -66262, -161916, -199.7, 60.0, -85.1 }
        , { 2500, 300, 0.910, 17.339, -45473, -170098, -215.4, 66.5, -79.4 }
        , { 2500, 400, 0.826, 7.559, -23283, -177913, -228.0, 73.6, -77.0 }
        , { 2500, 500, 0.736, -0.015, 53, -185443, -238.4, 79.6, -73.4 }
        , { 2500, 600, 0.648, -6.034, 24107, -188126, -241.7, 82.5, -52.8 }
        , { 2500, 700, 0.566, -10.851, 48317, -190606, -244.3, 81.5, -48.4 }
        , { 2500, 800, 0.497, -14.861, 72976, -195032, -248.7, 76.1, -40.5 }
        , { 2500, 900, 0.442, -18.260, 98017, -198889, -252.1, 73.1, -38.1 }
        , { 2500, 1000, 0.397, -21.181, 123390, -202940, -255.4, 77.6, -44.3 }
        , { 3000, 0, 1.109, 80.636, -100783, -139358, -137.0, 45.7, -254.8 }
        , { 3000, 100, 1.062, 49.533, -84573, -152477, -178.9, 54.4, -97.0 }
        , { 3000, 200, 1.001, 30.276, -65548, -161514, -200.4, 59.5, -85.8 }
        , { 3000, 300, 0.931, 17.038, -44684, -169775, -216.2, 65.5, -80.0 }
        , { 3000, 400, 0.854, 7.276, -22411, -177598, -228.8, 72.3, -76.6 }
        , { 3000, 500, 0.773, -0.283, 1002, -185033, -239.1, 79.0, -71.7 }
        , { 3000, 600, 0.693, -6.286, 25112, -187481, -242.1, 85.0, -49.9 }
        , { 3000, 700, 0.618, -11.085, 49359, -189646, -244.4, 90.9, -46.7 }
        , { 3000, 800, 0.553, -15.075, 74025, -194127, -248.8, 95.5, -43.6 }
        , { 3000, 900, 0.497, -18.462, 99102, -198564, -252.7, 102.6, -46.2 }
        , { 3000, 1000, 0.452, -21.385, 124578, -203567, -256.8, 113.6, -54.5 }
        , { 3500, 0, 1.121, 80.208, -100248, -139573, -139.7, 43.7, -225.6 }
        , { 3500, 100, 1.076, 49.154, -83926, -152073, -179.5, 53.8, -96.2 }
        , { 3500, 200, 1.016, 29.949, -64840, -161106, -201.0, 59.0, -86.2 }
        , { 3500, 300, 0.950, 16.742, -43906, -169430, -217.0, 64.7, -80.6 }
        , { 3500, 400, 0.878, 6.998, -21555, -177285, -229.6, 71.1, -76.6 }
        , { 3500, 500, 0.804, -0.548, 1939, -184710, -239.9, 77.8, -71.5 }
        , { 3500, 600, 0.730, -6.539, 26127, -187121, -242.9, 84.5, -49.5 }
        , { 3500, 700, 0.660, -11.332, 50459, -189235, -245.1, 92.5, -47.4 }
        , { 3500, 800, 0.598, -15.315, 75203, -193890, -249.7, 100.2, -46.4 }
        , { 3500, 900, 0.544, -18.700, 100383, -198691, -253.9, 109.7, -50.5 }
        , { 3500, 1000, 0.499, -21.628, 125996, -204114, -258.4, 121.1, -58.4 }
        , { 4000, 0, 1.132, 79.799, -99737, -139957, -143.0, 41.9, -189.9 }
        , { 4000, 100, 1.088, 48.779, -83286, -151690, -180.2, 53.3, -95.1 }
        , { 4000, 200, 1.030, 29.625, -64137, -160693, -201.6, 58.6, -86.4 }
        , { 4000, 300, 0.967, 16.449, -43138, -169067, -217.7, 63.9, -81.1 }
        , { 4000, 400, 0.900, 6.724, -20712, -176961, -230.4, 69.9, -76.9 }
        , { 4000, 500, 0.830, -0.809, 2860, -184407, -240.7, 76.3, -71.7 }
        , { 4000, 600, 0.761, -6.790, 27129, -186848, -243.7, 83.1, -50.0 }
        , { 4000, 800, 0.637, -15.559, 76400, -193812, -250.7, 99.7, -48.5 }
        , { 4000, 900, 0.585, -18.945, 101694, -198820, -255.2, 109.0, -52.3 }
        , { 4000, 1000, 0.540, -21.875, 127436, -204360, -259.7, 119.0, -58.7 }
        , { 4500, 0, 1.143, 79.406, -99245, -140482, -146.7, 40.4, -148.8 }
        , { 4500, 100, 1.100, 48.408, -82652, -151325, -180.9, 52.8, -93.7 }
        , { 4500, 200, 1.044, 29.303, -63440, -160277, -202.2, 58.1, -86.5 }
        , { 4500, 300, 0.984, 16.159, -42379, -168686, -218.3, 63.2, -81.6 }
        , { 4500, 400, 0.920, 6.455, -19883, -176622, -231.1, 68.8, -77.2 }
        , { 4500, 500, 0.854, -1.064, 3764, -184099, -241.5, 74.9, -72.1 }
        , { 4500, 600, 0.789, -7.037, 28113, -186591, -244.6, 81.5, -50.7 }
        , { 4500, 800, 0.671, -15.799, 77579, -193719, -251.7, 97.4, -49.7 }
        , { 4500, 900, 0.621, -19.184, 102979, -198815, -256.3, 105.8, -52.6 }
        , { 4500, 1000, 0.576, -22.114, 128829, -204296, -260.7, 113.9, -57.1 }
        , { 5000, 100, 1.111, 48.039, -82023, -150975, -181.7, 52.4, -92.0 }
        , { 5000, 200, 1.056, 28.983, -62748, -159861, -202.8, 57.7, -86.4 }
        , { 5000, 300, 0.999, 15.873, -41628, -168290, -219.0, 62.5, -82.1 }
        , { 5000, 400, 0.938, 6.190, -19067, -176266, -231.8, 67.8, -77.5 }
        , { 5000, 500, 0.876, -1.315, 4651, -183777, -242.2, 73.6, -72.5 }
        , { 5000, 600, 0.815, -7.278, 29076, -186320, -245.4, 79.8, -51.4 }
        , { 5000, 800, 0.702, -16.033, 78727, -193557, -252.6, 94.7, -50.4 }
        , { 5000, 900, 0.653, -19.415, 104220, -198657, -257.2, 101.9, -51.9 }
        , { 5000, 1000, 0.609, -22.342, 130157, -203967, -261.5, 108.4, -54.3 }
    }}; // }}}

        auto const
    skarn_reaction = reaction_t
    {
          .title = "skarn reaction"
        , .minerals = {
              { "ANDRADITE",    -1. }
            , { "QUARTZ",        3. }
            , { "CALCITE",       3. }
            , { "CHALCOPYRITE",  2. }
        }
        , .gases = {
              { "CARBON-DIOXIDE", -3. }
        }
        , .aqueous_species = {
              { "H2S,aq", -4. }
            , { "Cu+",    -2. }
            , { "H+",      2. }
        }
        , .h2o = 3.
    };
        auto const
    skarn_data = get_reaction_data (skarn_reaction, database::supcrt92_prons);

    // The density of water (g/cm3), and its derivatives (per K, per bar), at
    // T (C) and P (bar), from IAPWS-95.
        auto const
    density_tp = [] (double T_in_C, double P_in_bar)
    {
        return iapws::r6_inverse::density_pt (P_in_bar * 1e5, T_in_C + 273.15)
            * 1e-3;
    };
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
    h2o_tp = [] (double T_in_C, double P_in_bar)
    {
        return iapws_eos.compute_properties_tp (
              T_in_C + 273.15
            , P_in_bar * 1e5
        );
    };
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
              abs (detail::g (T_in_C, D + half_unit (D), P_in_bar) - g)
            + half_unit (g_supcrt)
        ;
        CHECK(abs (g - g_supcrt) <= tolerance);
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
                a[shifted] += half_unit (a[shifted]);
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
                tolerance[i] = half_unit (reference[i]);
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
                CHECK(abs (omega[i] - reference[i]) <= tolerance[i]);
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
// water in SI units), and those that iapws_eos_t gives.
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
        g_and_derivatives_tp = [] (double T_in_C_, double P_in_bar_)
        {
                auto const
            T = T_in_C_ + 273.15;
                auto const
            D = density_tp (T_in_C_, P_in_bar_) * 1e3;
            return g_and_derivatives (
                  T
                , D
                , P_in_bar_ * 1e5
                , 1 / iapws::r6::d_pressure_d_density_at_temperature_dt (D, T)
                , iapws::r6::d_density_d_temperature_at_pressure_dt (D, T)
                , iapws::r6::d2_density_d_temperature2_at_pressure_dt (D, T)
            );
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
            INFO("iapws_eos_t");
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
// species, with the properties of water of iapws_eos_t.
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
