#include <doctest/doctest.h>
    using doctest::Approx;
#include "../include/calculisto/hkf/hkf.hpp"
#include "../include/calculisto/hkf/database_supcrt92_prons.hpp"
#include "../include/calculisto/hkf/eos_h2o_iapws.hpp"
#include <calculisto/finite_difference/finite_difference.hpp>
    using calculisto::finite_difference::central_finite_difference;
    using namespace calculisto::thermodynamics::hkf;

// Standard molal volume of single aqueous species.
//
// The volume is checked against the thermodynamic identity
//
//     V = (dG/dP)_T
//
// evaluated by finite difference on the apparent Gibbs energy. This needs no
// external reference data, and it catches unit inconsistencies between the
// terms of the volume (e.g. the Born term with Q in Pa-1 instead of bar-1).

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
