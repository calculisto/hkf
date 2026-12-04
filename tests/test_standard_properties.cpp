#include <doctest/doctest.h>
    using doctest::Approx;
#include "test_tools.hpp"
#include <calculisto/hkf/hkf.hpp>
#include <calculisto/hkf/database_supcrt92_prons.hpp>
#include <calculisto/hkf/eos_h2o_iapws.hpp>
#include <calculisto/finite_difference/finite_difference.hpp>
    using calculisto::finite_difference::central_finite_difference;
#include <type_traits>
#include <utility>
    using namespace calculisto::thermodynamics::hkf;

    const auto
iapws_eos = iapws_eos_t <double> {};

// Standard molal volume of single aqueous species.
//
// The volume is checked against the thermodynamic identity
//
//     V = (dG/dP)_T
//
// evaluated by finite difference on the apparent Gibbs energy. This needs no
// external reference data, and it catches unit inconsistencies between the
// terms of the volume (e.g. the Born term with Q in Pa-1 instead of bar-1).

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
        , hkf::compute_properties (hkf::data_aqueous_species_t {}, x, x, h2o_t {})
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          float
        , hkf::compute_properties (hkf::data_aqueous_species_t {}, x, x, h2o_t {})
    ));
    static_assert (CALCULISTO_HKF_ACCEPTS (
          long double
        , hkf::compute_properties (hkf::data_aqueous_species_t {}, x, x, h2o_t {})
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , hkf::compute_properties (hkf::data_aqueous_species_t {}, x, 1., h2o_t {})
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          int
        , hkf::compute_properties (hkf::data_aqueous_species_t {}, 1., x, h2o_t {})
    ));
    // Water properties of another type, even with the same members.
        struct
    other_h2o_t
        : h2o_t
    {};
    static_assert (CALCULISTO_HKF_ACCEPTS (
          h2o_t
        , hkf::born_coefficient_and_derivatives (hkf::data_aqueous_species_t {}, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          double
        , hkf::born_coefficient_and_derivatives (hkf::data_aqueous_species_t {}, x)
    ));
    static_assert (not CALCULISTO_HKF_ACCEPTS (
          double
        , hkf::compute_properties (hkf::data_aqueous_species_t {}, 1., 1., x)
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

TEST_CASE("standard volume of aqueous species is dG/dP")
{
        const auto&
    db = database::supcrt92_prons;
    for (const std::string_view name: { "Na+", "Cl-", "Ca+2", "HCO3-", "SiO2,aq" })
    for (const auto T: { 298.15, 373.15, 473.15 }) // K
    for (const auto P: { 5e6, 5e7, 1e8 })          // Pa
    {
        CAPTURE(name);
        CAPTURE(T);
        CAPTURE(P);
            const auto
        data = db.get_aqueous_species (name);
            const auto
        V = compute_properties (
              data
            , T
            , P
            , iapws_eos.compute_properties_tp (T, P)
        ).volume;
            const auto
        dGdP = central_finite_difference (
              [&](auto P_)
              {
                  return compute_properties (
                        data
                      , T
                      , P_
                      , iapws_eos.compute_properties_tp (T, P_)
                  ).gibbs_energy;
              }
            , 1e5 // Pa
            , P
        );
        CHECK(V == Approx { dGdP }.scale (fabs (dGdP)).epsilon (1e-4));
    }
}

// Anchor value at 25 °C, 1 bar: V°(Na+) = -1.11 cm3/mol (Shock & Helgeson,
// 1988, consistent with SUPCRT92). The tolerance allows for the difference
// between the IAPWS-based dielectric constant and the one used by SUPCRT92.
TEST_CASE("standard volume of Na+ at 25 °C, 1 bar")
{
        const auto
    V = compute_properties (
          database::supcrt92_prons.get_aqueous_species ("Na+")
        , 298.15
        , 1e5
        , iapws_eos.compute_properties_tp (298.15, 1e5)
    ).volume * 1e6; // cm3/mol
    CHECK(V == Approx { -1.11 }.epsilon (0.05));
}

TEST_CASE("database lookup")
{
        const auto&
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
// dielectric model).
TEST_CASE("aqueous species at T_ref, P_ref, for each dielectric model")
{
        const auto&
    db = database::supcrt92_prons;
    for (const auto model: {
          dielectric_model_t::iapws_r8_97
        , dielectric_model_t::sverjensky_2014
        , dielectric_model_t::johnson_norton_1991
        , dielectric_model_t::uematsu_franck_1980
    })
    {
        CAPTURE(static_cast <int> (model));
            const auto
        eos = iapws_eos_t <double> { model };
            const auto
        h2o = eos.compute_properties_tp (T_ref, P_ref);
        CHECK(h2o.born_z_ref == h2o.born_z);
        CHECK(h2o.born_y_ref == h2o.born_y);
        // The reference values are carried at any other state.
            const auto
        h2o_hot = eos.compute_properties_tp (573.15, 1e8);
        CHECK(h2o_hot.born_z_ref == h2o.born_z);
        CHECK(h2o_hot.born_y_ref == h2o.born_y);
        for (auto const& [name, index]: database::supcrt92_prons_data::aqueous_species_name_to_index)
        {
            CAPTURE(name);
                const auto
            data = db.get_aqueous_species (name);
                const auto
            p = compute_properties (data, T_ref, P_ref, h2o);
            CHECK(p.gibbs_energy / joule_per_calorie == Approx { data.DG }.scale (std::max (1., std::fabs (data.DG))).epsilon (1e-9));
            CHECK(p.enthalpy / joule_per_calorie == Approx { data.DH }.scale (std::max (1., std::fabs (data.DH))).epsilon (1e-9));
            CHECK(p.entropy / joule_per_calorie == Approx { data.S }.scale (std::max (1., std::fabs (data.S))).epsilon (1e-9));
        }
    }
}
