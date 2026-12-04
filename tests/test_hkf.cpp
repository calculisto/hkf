#include <doctest/doctest.h>
    using doctest::Approx;
#include <calculisto/hkf/hkf.hpp>
#include <calculisto/hkf/database_supcrt92_prons.hpp>
#include <calculisto/hkf/eos_h2o_iapws.hpp>
    using namespace calculisto::thermodynamics::hkf;
#include <calculisto/iapws/r6_inverse.hpp>
#include <calculisto/iapws/r8.hpp>
    using namespace calculisto::thermodynamics;
#include <calculisto/finite_difference/finite_difference.hpp>
    using calculisto::finite_difference::central_finite_difference;

#include "skarn_result_aqueous_species.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <type_traits>
#include <calculisto/hkf/detail/value.hpp>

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

    const auto
iapws_eos = iapws_eos_t <double> {};

    // Boost.Math's relative_difference, which these tests used: the larger
    // of |a - b| / |a| and |a - b| / |b|; the largest double for a NaN, an
    // infinity against another value, or values of opposite signs; a value
    // below the smallest normal double is raised to it.
    auto
relative_difference (double a, double b)
{
        constexpr auto
    largest = std::numeric_limits <double>::max ();
        constexpr auto
    smallest = std::numeric_limits <double>::min ();
    if (std::isnan (a) or std::isnan (b)) return largest;
    if (std::isinf (a) or std::isinf (b)) return a == b ? 0. : largest;
    if ((a < 0) != (b < 0) and a != 0 and b != 0) return largest;
    a = std::max (std::fabs (a), smallest);
    b = std::max (std::fabs (b), smallest);
    return std::max (std::fabs ((a - b) / a), std::fabs ((a - b) / b));
}

    auto
relative_error (double a, double b, double zero = 1e-8)
{
    if (fabs (a) < zero && fabs (b) < zero) return 0.;
    return relative_difference (a, b);
}

TEST_CASE("hkf")
{
    // SUPCRT92 results of the skarn run, when inside the range of validity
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

        const auto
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

        const auto
    data = get_reaction_data (
          skarn_reaction
        , database::supcrt92_prons
    );

    // Aqueous species
    for ( auto const& [
              P_in_bar
            , T_in_C
            , D_in_g_per_cm3_supcrt
            , g_supcrt
            , dgdP
            , dgdT
            , d2gdT2
            , w_and_co
        ] : aq_sp_data
    ){
        INFO("T= ", T_in_C, "°C, P= ", P_in_bar, " bar, D= ", D_in_g_per_cm3_supcrt);
        // SUPCRT92 computes the properties of water with the Haar-Gallagher-Kell
        // (1984) equation of state, we use IAPWS-95: the densities differ by up
        // to ~1.5%. Since g = a (1 - D)^b, a relative error on D is amplified
        // by |b D / (1 - D)| in g (up to ~200 when D -> 1). Hence:
        // - the formulas are checked tightly, using SUPCRT's own inputs;
        // - the end-to-end values (IAPWS inputs) are only sanity-checked, with
        //   a tolerance tied to the density difference.
        // The derivatives of g are checked against finite differences below.
        if (D_in_g_per_cm3_supcrt >= 1) continue;
            using namespace hkf::detail;
        // g from SUPCRT's density. The density is tabulated with 6 significant
        // digits, hence the 1e-3 tolerance.
        CHECK_MESSAGE(
              relative_error (g (T_in_C, D_in_g_per_cm3_supcrt, P_in_bar), g_supcrt) < 1e-3
            , "Got ", g (T_in_C, D_in_g_per_cm3_supcrt, P_in_bar), " expected ", g_supcrt
        );
        // omega and its derivatives from SUPCRT's g and derivatives
            const auto
        h2o_supcrt = hkf::properties_h2o_t <double> {
              .molal_properties = {}
            , .density = D_in_g_per_cm3_supcrt * 1e3
            , .born_q = 0.
            , .born_z = 0.
            , .born_y = 0.
            , .born_x = 0.
            , .d_density_d_pressure_at_temperature = 0.
            , .hkf_g = g_supcrt
            , .d_hkf_g_d_pressure_at_temperature = dgdP
            , .d_hkf_g_d_temperature_at_pressure = dgdT
            , .d2_hkf_g_d_temperature2_at_pressure = d2gdT2
        };
        for (auto const& [aq_data, results]: std::views::zip (data.aqueous_species, w_and_co))
        {
            INFO("species: ", aq_data.name);
                const auto
            [ 
                  omega
                , domegadp 
                , domegadt 
                , domegadtt 
            ] = born_coefficient_and_derivatives (aq_data, h2o_supcrt);
            CHECK_MESSAGE(relative_error (omega    , results.w     ) < 1e-4, "Got ", omega    , " expected ", results.w     );
            CHECK_MESSAGE(relative_error (domegadp , results.dwdP  ) < 1e-4, "Got ", domegadp , " expected ", results.dwdP  );
            CHECK_MESSAGE(relative_error (domegadt , results.dwdT  ) < 1e-4, "Got ", domegadt , " expected ", results.dwdT  );
            CHECK_MESSAGE(relative_error (domegadtt, results.d2wdT2) < 1e-4, "Got ", domegadtt, " expected ", results.d2wdT2);
        }
        // End-to-end sanity checks, with IAPWS-95 inputs
            const auto
        T = T_in_C + 273.15;
            const auto
        P = P_in_bar * 1e5;
            const auto
        D_in_g_per_cm3 = iapws::r6_inverse::density_pt (P, T) * 1e-3;
            const auto
        D_error = relative_error (D_in_g_per_cm3, D_in_g_per_cm3_supcrt);
        CHECK(D_error < 2e-2);
        if (D_in_g_per_cm3 >= 1) continue;
            const auto
        g_ = g (T_in_C, D_in_g_per_cm3, P_in_bar);
            const auto
        g_sensitivity = fabs (b_g (T_in_C) * D_in_g_per_cm3_supcrt / (1 - D_in_g_per_cm3_supcrt));
        CHECK_MESSAGE(
              relative_error (g_, g_supcrt) < 2 * g_sensitivity * D_error + 1e-3
            , "Got ", g_
            , " expected ", g_supcrt
            , " D error is ", D_error
            , " g sensitivity to D is ", g_sensitivity
        );
    }

    for (auto const& [
          P_in_bar
        , T_in_C
        , D_H2O_in_g_per_cm3
        , LOG_K_in_cal
        , DELTA_G_in_cal
        , DELTA_H_in_cal
        , DELTA_S_in_cal_per_K
        , DELTA_V_in_cm3
        , DELTA_Cp_in_cal_per_K
    ]: skarn_result)
    {
        INFO("T= ", T_in_C, "°C, P= ", P_in_bar, " bar");
            const auto
        T = T_in_C + 273.15;
            const auto
        P = P_in_bar * 1e5;
        // Use the IAPWS density, not the tabulated one: the finite differences
        // below follow the IAPWS density along T and P, so the analytical
        // derivatives must be evaluated on the same curve.
            const auto
        D = iapws::r6_inverse::density_pt (P, T);
            const auto
        D_in_g_per_cm3 = D * 1e-3;
            using namespace hkf::detail;
        if (T_in_C >= 155 && T_in_C <= 355)
        {
            CHECK(
                d_f_d_t  (T_in_C, P_in_bar) 
                == 
                Approx { central_finite_difference <0> (
                    f <double, double>
                    , 1e-6
                    , T_in_C
                    , P_in_bar
                ) 
            });
            CHECK(
                d_f_d_p  (T_in_C, P_in_bar) 
                == 
                Approx { central_finite_difference <1> (
                    f <double, double>
                    , 1e-6
                    , T_in_C
                    , P_in_bar
                ) 
            });
            CHECK(
                d2_f_d_t2 (T_in_C, P_in_bar) 
                == 
                Approx { central_finite_difference <0> (
                    d_f_d_t <double, double>
                    , 1e-6
                    , T_in_C
                    , P_in_bar
                ) 
            });
        }
        // The density, found by iapws::r6_inverse, makes g noisy along an
        // isobar (about 3e-15 relative): with a step h, the finite
        // differences below have an error of about 3e-15 |g| / (h |dg/dT|),
        // above the tolerance for h = 1e-6 where dg/dT is small (it changes
        // sign near 1000 °C, 3000 bar). A larger step has a larger
        // truncation error, which reaches 1.6e-5 for h = 1e-3 at 100 °C,
        // 1000 bar, where g is nearly 0. With h = 1e-4 (°C, bar), the
        // errors are at most 1.6e-7 relative on the states below.
            const auto
        dgdt_fd = central_finite_difference (
            [P_in_bar](auto T_in_C_)
            {
                    const auto
                D_in_g_per_cm3_ = iapws::r6_inverse::density_pt (
                      P_in_bar * 1e5
                    , T_in_C_ + 273.15
                ) * 1e-3;
                return g (T_in_C_, D_in_g_per_cm3_, P_in_bar);
            }
            , 1e-4
            , T_in_C
        );
            const auto
        dDdT = iapws::r6::d_density_d_temperature_at_pressure_dt (D, T);
            const auto
        dDdTT = iapws::r6::d2_density_d_temperature2_at_pressure_dt (D, T);
            const auto
        dgdtt_fd = central_finite_difference (
            [P_in_bar](auto T_in_C_)
            {
                    const auto
                D_in_g_per_cm3_ = iapws::r6_inverse::density_pt (
                      P_in_bar * 1e5
                    , T_in_C_ + 273.15
                ) * 1e-3;
                    const auto
                d_D_in_g_per_cm3_d_T_in_C =
                    iapws::r6::d_density_d_temperature_at_pressure_dt (
                          D_in_g_per_cm3_ * 1e3
                    , T_in_C_ + 273.15
                    ) * 1e-3;
                ;
                return d_g_d_t (
                      T_in_C_
                    , D_in_g_per_cm3_
                    , P_in_bar
                    , d_D_in_g_per_cm3_d_T_in_C
                );
            }
            , 1e-4
            , T_in_C
        );   
            const auto
        dDdP = 1 / iapws::r6::d_pressure_d_density_at_temperature_dt (D, T);
            const auto
        dgdp_fd = central_finite_difference <> (
            [T_in_C](auto P_in_bar_) 
            {
                    const auto
                D_ = iapws::r6_inverse::density_pt (P_in_bar_ * 1e5, T_in_C + 273.15);
                return g (T_in_C, D_ * 1e-3, P_in_bar_);
            }
            , 1e-4
            , P_in_bar
        );
        if (D_in_g_per_cm3 < 1)
        {
            CHECK(
                d_a_g_d_t  (T_in_C)
                == 
                Approx { central_finite_difference <0> (
                    a_g <double>
                    , 1e-6
                    , T_in_C
                ) 
            });
            CHECK(
                d_b_g_d_t  (T_in_C) 
                == 
                Approx { central_finite_difference <0> (
                    b_g <double>
                    , 1e-6
                    , T_in_C
                ) 
            });
            CHECK(
                d2_a_g_d_t2 (T_in_C) 
                == 
                Approx { central_finite_difference <0> (
                    d_a_g_d_t <double>
                    , 1e-6
                    , T_in_C
                ) 
            });
            CHECK(
                d2_b_g_d_t2 (T_in_C) 
                == 
                Approx { central_finite_difference <0> (
                    d_b_g_d_t <double>
                    , 1e-6
                    , T_in_C
                ) 
            });

            CHECK(
                d_g_d_t  (T_in_C, D_in_g_per_cm3, P_in_bar, dDdT * 1e-3)
                ==
                Approx { dgdt_fd }.scale (dgdt_fd == 0 ? 1. : fabs (dgdt_fd))
            );

            CHECK(
                d2_g_d_t2 (
                      T_in_C
                    , D_in_g_per_cm3
                    , P_in_bar
                    , dDdT * 1e-3
                    , dDdTT * 1e-3
                ) 
                == 
                Approx { dgdtt_fd }.scale (dgdtt_fd == 0 ? 1. : fabs (dgdtt_fd))
            );
            CHECK(
                d_g_d_d  (T_in_C, D_in_g_per_cm3, P_in_bar)
                ==
                Approx { central_finite_difference <1> (
                    g <double, double, double>
                    , 1e-6
                    , T_in_C
                    , D_in_g_per_cm3
                    , P_in_bar
                ) 
            });
            CHECK(
                d_g_d_p  (T_in_C, D_in_g_per_cm3, P_in_bar, dDdP * 1e-3 / 1e-5)
                ==
                Approx { dgdp_fd }.scale (dgdp_fd == 0 ? 1. : fabs (dgdp_fd))
            );
        }
        {
                const auto
            [
                  g
                , dgdp
                , dgdt
                , dgdtt
            ] = g_and_derivatives (T, D, P, dDdP, dDdT, dDdTT);
            if (D_in_g_per_cm3 < 1)
            {
                CHECK(dgdp == Approx { dgdp_fd }.scale (dgdp_fd == 0 ? 1. : fabs (dgdp_fd)));
                CHECK(dgdt == Approx { dgdt_fd }.scale (dgdt_fd == 0 ? 1. : fabs (dgdt_fd)));
                CHECK(dgdtt == Approx { dgdtt_fd }.scale (dgdtt_fd == 0 ? 1. : fabs (dgdtt_fd)));
            }
        }
        /*
        if (not (T_in_C == Approx { 200. } &&  P_in_bar == Approx { 500. }))
        {
            continue;
        }
        */
        {
                const auto
            h2o = iapws_eos.compute_properties_tp (T, P);
            if (h2o.density < 1000)
            {
                CHECK(h2o.d_hkf_g_d_pressure_at_temperature == Approx { dgdp_fd }.scale (dgdp_fd == 0 ? 1. : fabs (dgdp_fd)));
                CHECK(h2o.d_hkf_g_d_temperature_at_pressure == Approx { dgdt_fd }.scale (dgdt_fd == 0 ? 1. : fabs (dgdt_fd)));
                CHECK(h2o.d2_hkf_g_d_temperature2_at_pressure == Approx { dgdtt_fd }.scale (dgdtt_fd == 0 ? 1. : fabs (dgdtt_fd)));
            }
            for (auto const& aq_data:data.aqueous_species)
            {
                // When D -> 1000 kg/m3, g ~ (1 - D)^b -> 0: the omega derivatives
                // vanish and their finite differences are dominated by noise
                if (h2o.density > 960) continue;
                    const auto
                [ 
                      omega
                    , domegadp 
                    , domegadt 
                    , domegadtt 
                ] = born_coefficient_and_derivatives (aq_data, h2o);
                CHECK(domegadp == Approx { central_finite_difference (
                      // domegadp is in cal/mol/bar: differentiate w.r.t. P in bar
                      [T, &aq_data](auto P_in_bar_)
                      {
                            const auto
                        h2o_ = iapws_eos.compute_properties_tp (T, P_in_bar_ * 1e5);
                            const auto
                        r = born_coefficient_and_derivatives (aq_data, h2o_);
                        return std::get <0> (r);
                      }
                    , 1e-5 // bar (= 1 Pa)
                    , P_in_bar
                ) });
                CHECK(domegadt == Approx { central_finite_difference (
                      [P, &aq_data](auto T_)
                      {
                            const auto
                        h2o_ = iapws_eos.compute_properties_tp (T_, P);
                            const auto
                        r = born_coefficient_and_derivatives (aq_data, h2o_);
                        return std::get <0> (r);
                      }
                    , 1e-6
                    , T
                ) }.scale (domegadt == 0 ? 1. : fabs (domegadt)).epsilon (5e-4));
                CHECK(domegadtt == Approx { central_finite_difference (
                      [P, &aq_data](auto T_)
                      {
                            const auto
                        h2o_ = iapws_eos.compute_properties_tp (T_, P);
                            const auto
                        r = born_coefficient_and_derivatives (aq_data, h2o_);
                        return std::get <2> (r);
                      }
                    , 1e-6
                    , T
                ) });
            }
        }
    }
}
