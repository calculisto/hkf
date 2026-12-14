#include <calculisto/hkf/database_supcrt92_prons.hpp>
#include <calculisto/hkf/eos_h2o_iapws_95.hpp>
#include <calculisto/hkf/standard_properties.hpp>
#include <cmath>
    namespace
hkf = calculisto::thermodynamics::hkf;

    int
main ()
{
    // The water of IAPWS-95 at the standard temperature and pressure, found
    // with iapws (a dependency, as is h2o, whose dielectric constants
    // eos_h2o::iapws_95_t can use): its density within half a unit of the
    // last digit of Wolery (2020, test case VC298); and the Gibbs energy of
    // Na+ there, its reference value.
        auto const
    water = hkf::eos_h2o::iapws_95_t <double> {}.compute_properties_tp (
          hkf::standard_temperature
        , hkf::standard_pressure
    );
        auto const
    sodium = hkf::database::supcrt92_prons.get_aqueous_species ("Na+");
        auto const
    gibbs_energy = hkf::compute_properties (
          sodium
        , hkf::standard_temperature
        , hkf::standard_pressure
        , water
    ).gibbs_energy;
        auto const
    reference = sodium.DG * hkf::joule_per_calorie;
        auto const
    passed =
            std::fabs (water.density - 997.047039) <= 5e-7
        and std::fabs (gibbs_energy - reference)
            <= 1e-9 * std::fabs (reference);
    return passed ? 0 : 1;
}
