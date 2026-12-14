#pragma once
#include <calculisto/hkf/database_supcrt92_prons.hpp>
#include <calculisto/hkf/standard_properties.hpp>
#include <array>

    namespace
calculisto::thermodynamics::hkf::tests
{
// Properties in SUPCRT92's units and order: G, H (cal/mol), S (cal/mol/K),
// V (cm3/mol), Cp (cal/mol/K).
    inline auto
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
// S, V and Cp to the tenth.
    constexpr auto
printed_half_unit = std::array { 0.5, 0.5, 0.05, 0.05, 0.05 };

// SUPCRT92 converts the volume integrals of the minerals from cm3 bar to
// cal with 0.23901488e-1 (reac92d.f: Vterms, GVterm, SVterm) rather than
// the exact 1 / 41.84 (4.184 J/cal, and 0.1 J per cm3 bar): 3.8e-5 more.
// Its G, H and S of a mineral differ from ours by that fraction of their
// change from P_r to P (e.g. 1 cal for andradite at 5000 bar).
    constexpr auto
supcrt92_volume_integral_excess = 0.23901488e-1 * bar_cm3_per_calorie - 1;

// Whether quartz is between its alpha-beta transition at P_r and that at
// P (574.85 C at 1 bar, 705 C at 5000 bar): beta at P_r, alpha at P; also
// for coesite, which SUPCRT92 computes with quartz's subroutine and
// transition. There, hkf differs from SUPCRT92 on purpose (see
// compute_properties): its heat capacity has a term SUPCRT92 omits,
// T dSVterm/dT (0.99 cal/mol/K at 600 C), and its entropy of transition is
// that of the Clapeyron relation, 0.342304 cal/mol/K, rather than 0.342.
    inline bool
quartz_between_its_transitions (double T, double P_in_bar)
{
        auto const
    quartz = database::supcrt92_prons.get_mineral ("QUARTZ");
        auto const
    P_r = standard_pressure * bar_per_pascal; // bar
    return
            T > quartz.T[0]
        and P_in_bar >= P_r + quartz.dP_dT[0] * (T - quartz.T[0])
    ;
}
} // namespace calculisto::thermodynamics::hkf::tests
