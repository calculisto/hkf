#include <doctest/doctest.h>
#include "test_tools.hpp"
#include "skarn_result_aqueous_species.hpp"
#include "supcrt92_skarn.hpp"
#include "supcrt_results.hpp"
#include <calculisto/hkf/hkf.hpp>
#include <calculisto/hkf/database_supcrt92_prons.hpp>
#include <calculisto/hkf/eos_h2o_iapws.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <ranges>
#include <stdexcept>
#include <type_traits>
#include <utility>
    using namespace calculisto::thermodynamics::hkf;

// The properties of a species have no precondition: they don't throw. Those
// of a reaction look up the database and allocate.
    namespace
standard_properties_noexcept_test
{
        namespace
    hkf = calculisto::thermodynamics::hkf;
        using
    h2o_t = hkf::properties_h2o_t <double>;
        using
    molal_t = hkf::molal_properties_t <double>;
    static_assert (noexcept (
        hkf::g_and_derivatives (300., 1000., 1e5, 5e-7, -0.3, -1e-2)
    ));
    static_assert (noexcept (
        hkf::born_coefficient_and_derivatives (
              std::declval <hkf::data_aqueous_species_t const&> ()
            , std::declval <h2o_t const&> ()
        )
    ));
    static_assert (noexcept (
        hkf::compute_properties (
              std::declval <hkf::data_mineral_t const&> ()
            , 300.
            , 1e5
        )
    ));
    static_assert (noexcept (
        hkf::compute_properties (
              std::declval <hkf::data_gas_t const&> ()
            , 300.
            , 1e5
        )
    ));
    static_assert (noexcept (
        hkf::compute_properties (
              std::declval <hkf::data_aqueous_species_t const&> ()
            , 300.
            , 1e5
            , std::declval <h2o_t const&> ()
        )
    ));
    static_assert (noexcept (
        std::declval <molal_t&> () += std::declval <molal_t const&> ()
    ));
    static_assert (noexcept (std::declval <molal_t const&> () * 2.));
    static_assert (not noexcept (
        hkf::get_reaction_data (
              std::declval <hkf::reaction_t const&> ()
            , std::declval <hkf::database_t const&> ()
        )
    ));
    static_assert (not noexcept (
        hkf::compute_properties (
              std::declval <hkf::reaction_t const&> ()
            , std::declval <hkf::reaction_data_t const&> ()
            , 300.
            , 1e5
            , std::declval <hkf::equation_of_state_h2o_t <double> const&> ()
        )
    ));
} // namespace standard_properties_noexcept_test

// The functions take floating-point arguments only, and the water
// properties of properties_h2o_t.
    namespace
standard_properties_argument_types_test
{
        namespace
    hkf = calculisto::thermodynamics::hkf;
        using
    h2o_t = hkf::properties_h2o_t <double>;
        using
    aqueous_species_t = hkf::data_aqueous_species_t;
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , hkf::g_and_derivatives (x, x, x, x, x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , hkf::g_and_derivatives (x, x, x, x, x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , hkf::g_and_derivatives (x, x, x, x, x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , hkf::g_and_derivatives (x, 1., 1., 1., 1., 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , hkf::g_and_derivatives (1., x, 1., 1., 1., 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , hkf::g_and_derivatives (1., 1., x, 1., 1., 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , hkf::g_and_derivatives (1., 1., 1., x, 1., 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , hkf::g_and_derivatives (1., 1., 1., 1., x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , hkf::g_and_derivatives (1., 1., 1., 1., 1., x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , hkf::compute_properties (hkf::data_mineral_t {}, x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , hkf::compute_properties (hkf::data_mineral_t {}, x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , hkf::compute_properties (hkf::data_mineral_t {}, x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , hkf::compute_properties (hkf::data_mineral_t {}, x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , hkf::compute_properties (hkf::data_mineral_t {}, 1., x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , hkf::compute_properties (hkf::data_gas_t {}, x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , hkf::compute_properties (hkf::data_gas_t {}, x, x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , hkf::compute_properties (hkf::data_gas_t {}, x, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , hkf::compute_properties (hkf::data_gas_t {}, x, 1.)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , hkf::compute_properties (hkf::data_gas_t {}, 1., x)
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          double
        , hkf::compute_properties (aqueous_species_t {}, x, x, h2o_t {})
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , hkf::compute_properties (aqueous_species_t {}, x, x, h2o_t {})
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , hkf::compute_properties (aqueous_species_t {}, x, x, h2o_t {})
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , hkf::compute_properties (aqueous_species_t {}, x, 1., h2o_t {})
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , hkf::compute_properties (aqueous_species_t {}, 1., x, h2o_t {})
    ));
    // Water properties of another type, even with the same members.
        struct
    other_h2o_t
        : h2o_t
    {};
    static_assert (CALCULISTO_HKF_ACCEPTS (
          h2o_t
        , hkf::born_coefficient_and_derivatives (aqueous_species_t {}, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          double
        , hkf::born_coefficient_and_derivatives (aqueous_species_t {}, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          double
        , hkf::compute_properties (aqueous_species_t {}, 1., 1., x)
    ));
    // A result that can be moved from: not const.
    static_assert (not std::is_const_v <decltype (
        hkf::born_coefficient_and_derivatives (
              hkf::data_aqueous_species_t {}
            , h2o_t {}
        )
    )>);
        template <class T>
        concept
    accepts_number = requires
    {
        typename hkf::molal_properties_t <T>;
        typename hkf::properties_h2o_t <T>;
        typename hkf::equation_of_state_h2o_t <T>;
        typename hkf::reaction_properties_t <T>;
    };
    static_assert (accepts_number <double>);
    static_assert (accepts_number <float>);
    static_assert (accepts_number <long double>);
    static_assert (not accepts_number <int>);
} // namespace standard_properties_argument_types_test

    namespace
standard_properties_test
{
        using
    calculisto::thermodynamics::hkf::tests::check_derivative;
        using
    calculisto::thermodynamics::hkf::tests::half_unit;

        auto const
    iapws_eos = iapws_eos_t <double> {};

    // Properties in SUPCRT92's units and order: G, H (cal/mol), S (cal/mol/K),
    // V (cm3/mol), Cp (cal/mol/K).
        auto
    in_supcrt92_units (molal_properties_t <double> const& p)
    {
        return std::array {
              p.gibbs_energy * calorie_per_joule
            , p.enthalpy * calorie_per_joule
            , p.entropy * calorie_per_joule
            , p.volume * 1e6
            , p.isobaric_heat_capacity * calorie_per_joule
        };
    }
    // Half a unit of the last digit SUPCRT92 prints: G and H to the calorie;
    // S, V and Cp to the tenth; T to the thousandth of a degree.
        constexpr auto
    printed_half_unit = std::array { 0.5, 0.5, 0.05, 0.05, 0.05 };
        constexpr auto
    T_half_unit = 5e-4; // K

    // SUPCRT92 converts the volume integrals of the minerals from cm3 bar to
    // cal with 0.23901488e-1 (reac92d.f: Vterms, GVterm, SVterm) rather than
    // the exact 1 / 41.84 (4.184 J/cal, and 0.1 J per cm3 bar): 3.8e-5 more.
    // Its G, H and S of a mineral differ from ours by that fraction of their
    // change from P_ref to P (e.g. 1 cal for andradite at 5000 bar).
        constexpr auto
    supcrt92_volume_integral_excess = 0.23901488e-1 * bar_cm3_per_calorie - 1;

    // Whether quartz is between its alpha-beta transition at P_ref and that
    // at P (574.85 C at 1 bar, 705 C at 5000 bar): beta at P_ref, alpha at P.
    // There, the heat capacity of quartz has a term SUPCRT92 omits,
    // T dSVterm/dT (0.99 cal/mol/K at 600 C; see compute_properties), and
    // that of a reaction with quartz differs from SUPCRT92's by its multiple.
        bool
    quartz_between_its_transitions (double T, double P_in_bar)
    {
            auto const&
        quartz = database::supcrt92_prons.get_mineral ("QUARTZ");
        return
                T > quartz.T[0]
            and P_in_bar >= P_ref_in_bar + quartz.dP_dT[0] * (T - quartz.T[0])
        ;
    }

    // SUPCRT92's water at the states of its skarn test, as printed: its Born
    // functions (supcrt_results.hpp), its g function and derivatives
    // (skarn_result_aqueous_species.hpp), and its standard molal properties
    // (supcrt92_skarn.hpp). One of these inputs, shifted, can be increased by
    // half a unit of its last digit. NaN at the other states.
        struct
    supcrt92_water_t
        : equation_of_state_h2o_t <double>
    {
            static constexpr auto
        input_count = 13uz;
            explicit
        supcrt92_water_t (std::size_t shifted = input_count)
            : shifted_ { shifted }
        {}
            properties_h2o_t <double>
        compute_properties_tp (double const& T, double const& P) const override
        {
                using std::abs;
                auto const
            T_in_C = T - 273.15;
                auto const
            P_in_bar = P * 1e-5;
                auto const
            at_state = [&] (double T_in_C_, double P_in_bar_)
            {
                return abs (T_in_C_ - T_in_C) < 1e-2
                    and abs (P_in_bar_ - P_in_bar) < 1e-2;
            };
                auto
            x = std::array <double, input_count> {};
            x.fill (std::numeric_limits <double>::quiet_NaN ());
                auto
            density = std::numeric_limits <double>::quiet_NaN ();
            for (auto const& [T_in_K, isotherm]: supcrt_data_isotherms)
            for (auto const& [P_in_bar_, born]: isotherm)
            {
                if (at_state (born.T - 273.15, born.P))
                {
                    x[0] = born.Z;
                    x[1] = born.Q;
                    x[2] = born.Y;
                    x[3] = born.X;
                }
            }
            for (auto const& state: aq_sp_data)
            {
                if (at_state (state.T_in_C, state.P_in_bar))
                {
                    x[4] = state.g;
                    x[5] = state.dgdP;
                    x[6] = state.dgdT;
                    x[7] = state.d2gdT2;
                    density = state.D_in_g_per_cm3 * 1e3;
                }
            }
            for (auto const& entry: supcrt92_h2o)
            {
                if (at_state (entry.T_in_C, entry.P_in_bar))
                {
                    x[8] = entry.G_in_cal;
                    x[9] = entry.H_in_cal;
                    x[10] = entry.S_in_cal_per_K;
                    x[11] = entry.V_in_cm3;
                    x[12] = entry.Cp_in_cal_per_K;
                }
            }
            if (shifted_ < input_count)
            {
                x[shifted_] += shifted_ < 8
                    ? half_unit (x[shifted_])
                    : printed_half_unit[shifted_ - 8];
            }
            return properties_h2o_t <double> {
                  .molal_properties = {
                        .volume = x[11] * 1e-6
                      , .isobaric_heat_capacity = x[12] * joule_per_calorie
                      , .entropy = x[10] * joule_per_calorie
                      , .enthalpy = x[9] * joule_per_calorie
                      , .gibbs_energy = x[8] * joule_per_calorie
                  }
                , .density = density
                , .born_q = x[1] * 1e-5 // 1/bar -> 1/Pa
                , .born_z = x[0]
                , .born_y = x[2]
                , .born_x = x[3]
                , .d_density_d_pressure_at_temperature =
                      std::numeric_limits <double>::quiet_NaN ()
                , .hkf_g = x[4]
                , .d_hkf_g_d_pressure_at_temperature = x[5]
                , .d_hkf_g_d_temperature_at_pressure = x[6]
                , .d2_hkf_g_d_temperature2_at_pressure = x[7]
            };
        }
    private:
            std::size_t
        shifted_;
    };

    // The value of properties (shifted, dT), in SUPCRT92's units, with none
    // of the water's inputs shifted and dT = 0; and the tolerance of its
    // comparison with SUPCRT92's: half a unit of the last digit SUPCRT92
    // prints, plus the changes of the value over half a unit of the last
    // digit of T (dT) and of each of the water's inputs (shifted).
        auto
    value_and_printed_tolerance (auto const& properties)
    {
            using std::abs;
            auto const
        value = properties (supcrt92_water_t::input_count, 0.);
            auto
        tolerance = printed_half_unit;
            auto const
        add = [&] (auto const& changed)
        {
            for (auto i = 0uz; i < tolerance.size (); ++i)
            {
                tolerance[i] += abs (changed[i] - value[i]);
            }
        };
        add (properties (supcrt92_water_t::input_count, T_half_unit));
        for (auto k = 0uz; k < supcrt92_water_t::input_count; ++k)
        {
            add (properties (k, 0.));
        }
        return std::pair { value, tolerance };
    }

    // The volume, entropy and heat capacity are derivatives of G and H:
    // V = dG/dP, S = -dG/dT and Cp = dH/dT.
        void
    check_derivatives (auto const& properties, double T, double P)
    {
            using
        properties_t = molal_properties_t <double>;
            auto const
        property = [&] (auto member, double sign = 1)
        {
            return [&properties, member, sign] (double T_, double P_)
            {
                return sign * properties (T_, P_).*member;
            };
        };
        CHECK(check_derivative <1> (
              property (&properties_t::gibbs_energy)
            , property (&properties_t::volume)
            , T
            , P
        ));
        CHECK(check_derivative <0> (
              property (&properties_t::gibbs_energy)
            , property (&properties_t::entropy, -1)
            , T
            , P
        ));
        CHECK(check_derivative <0> (
              property (&properties_t::enthalpy)
            , property (&properties_t::isobaric_heat_capacity)
            , T
            , P
        ));
    }

    // States away from the phase transitions of the minerals of the skarn
    // reaction: quartz from 575 to 705 C (with P), chalcopyrite at 557 and
    // 657 C.
        constexpr auto
    temperatures_in_C = std::array { 25., 200., 400., 600., 800., 1000. };
        constexpr auto
    pressures_in_bar = std::array { 500., 2000., 5000. };
} // namespace standard_properties_test

// SUPCRT92's properties of the skarn reaction, to its digits, with its
// water: within the printed tolerance, plus the excess of its volume
// integrals of the minerals; but the heat capacity where quartz is between
// its transitions. (log K is -G / (R T ln 10).)
TEST_CASE("skarn reaction: SUPCRT92")
{
        using namespace standard_properties_test;
        using std::abs;
    for (auto const& state: skarn_result)
    {
        CAPTURE(state.P_in_bar);
        CAPTURE(state.T_in_C);
            auto const
        T = state.T_in_C + 273.15;
            auto const
        P = state.P_in_bar * 1e5;
            auto const
        [value, tolerance] = value_and_printed_tolerance (
            [&] (std::size_t shifted, double dT)
            {
                return in_supcrt92_units (compute_properties (
                      skarn_reaction
                    , skarn_data
                    , T + dT
                    , P
                    , supcrt92_water_t { shifted }
                ).reaction);
            }
        );
            auto
        excess = std::array <double, 5> {};
        for (auto const& [component, data]: std::views::zip (
              skarn_reaction.minerals
            , skarn_data.minerals
        )){
                auto const
            at_P = in_supcrt92_units (compute_properties (data, T, P));
                auto const
            at_P_ref = in_supcrt92_units (compute_properties (data, T, P_ref));
            for (auto i = 0uz; i < 3; ++i)
            {
                excess[i] += supcrt92_volume_integral_excess
                    * abs (component.coefficient * (at_P[i] - at_P_ref[i]));
            }
        }
            auto const
        reference = std::array {
              state.DELTA_G_in_cal
            , state.DELTA_H_in_cal
            , state.DELTA_S_in_cal_per_K
            , state.DELTA_V_in_cm3
            , state.DELTA_Cp_in_cal_per_K
        };
            auto const
        compared = quartz_between_its_transitions (T, state.P_in_bar)
            ? reference.size () - 1 // not the heat capacity
            : reference.size ();
        for (auto i = 0uz; i < compared; ++i)
        {
            CAPTURE(i);
            CHECK(abs (value[i] - reference[i]) <= tolerance[i] + excess[i]);
        }
    }
}

// The derivatives of the properties of the skarn reaction, with the water of
// iapws_eos_t: those of its minerals, gas, aqueous species and water.
TEST_CASE("skarn reaction: derivatives")
{
        using namespace standard_properties_test;
    for (auto const T_in_C: temperatures_in_C)
    for (auto const P_in_bar: pressures_in_bar)
    {
        CAPTURE(T_in_C);
        CAPTURE(P_in_bar);
        check_derivatives (
              [] (double T, double P)
              {
                  return compute_properties (
                        skarn_reaction
                      , skarn_data
                      , T
                      , P
                      , iapws_eos
                  ).reaction;
              }
            , T_in_C + 273.15
            , P_in_bar * 1e5
        );
    }
}

TEST_CASE("database lookup")
{
        auto const&
    db = database::supcrt92_prons;
    CHECK(db.has_aqueous_species ("Na+"));
    CHECK(db.has_mineral ("QUARTZ"));
    CHECK_FALSE(db.has_aqueous_species ("Unobtainium+"));
    CHECK_FALSE(db.has_mineral ("Quartz")); // names are case sensitive
    CHECK_FALSE(db.has_gas ("Na+"));
    CHECK_THROWS_WITH_AS(
          db.get_aqueous_species ("Unobtainium+")
        , "supcrt92_prons: unknown aqueous species \"Unobtainium+\""
        , std::out_of_range
    );
    CHECK_THROWS_AS(db.get_mineral ("Unobtainium"), std::out_of_range);
    CHECK_THROWS_AS(db.get_gas ("Unobtainium"), std::out_of_range);
}

// At T_ref, P_ref, the standard molal properties of every aqueous species are
// its reference values, whatever the dielectric model: the reference Born
// terms omega_ref (Z_ref + 1) and omega_ref Y_ref are those of the model that
// gives Z and Y (iapws_eos_t sets born_z_ref and born_y_ref from its own
// dielectric model). Up to the g function, which isn't zero there (-3e-15 A,
// as in SUPCRT92), and changes H and S by up to 1e-9 of them: set to zero.
// The rest cancels to rounding: within 4 epsilon of the largest of the
// terms, the value and omega_ref for G and H, the value and omega_ref Y_ref
// for S (measured: 2.1 epsilon).
TEST_CASE("aqueous species at T_ref, P_ref, for each dielectric model")
{
        using std::abs, std::max;
        auto const&
    db = database::supcrt92_prons;
        auto const&
    names = database::supcrt92_prons_data::aqueous_species_name_to_index;
        constexpr auto
    epsilon = std::numeric_limits <double>::epsilon ();
    for (auto const model: {
          dielectric_model_t::iapws_r8_97
        , dielectric_model_t::sverjensky_2014
        , dielectric_model_t::johnson_norton_1991
        , dielectric_model_t::uematsu_franck_1980
    })
    {
        CAPTURE(static_cast <int> (model));
            auto const
        eos = iapws_eos_t <double> { model };
            auto
        h2o = eos.compute_properties_tp (T_ref, P_ref);
        CHECK(h2o.born_z_ref == h2o.born_z);
        CHECK(h2o.born_y_ref == h2o.born_y);
        // The reference values are carried at any other state.
            auto const
        h2o_hot = eos.compute_properties_tp (573.15, 1e8);
        CHECK(h2o_hot.born_z_ref == h2o.born_z);
        CHECK(h2o_hot.born_y_ref == h2o.born_y);
        h2o.hkf_g = 0;
        h2o.d_hkf_g_d_pressure_at_temperature = 0;
        h2o.d_hkf_g_d_temperature_at_pressure = 0;
        h2o.d2_hkf_g_d_temperature2_at_pressure = 0;
        for (auto const& [name, index]: names)
        {
            CAPTURE(name);
                auto const
            data = db.get_aqueous_species (name);
                auto const
            p = compute_properties (data, T_ref, P_ref, h2o);
                auto const
            check = [&] (double value, double reference, double term)
            {
                CHECK(
                       abs (value / joule_per_calorie - reference)
                    <= 4 * epsilon * max (abs (reference), abs (term))
                );
            };
            check (p.gibbs_energy, data.DG, data.omega);
            check (p.enthalpy, data.DH, data.omega);
            check (p.entropy, data.S, data.omega * h2o.born_y_ref);
        }
    }
}
