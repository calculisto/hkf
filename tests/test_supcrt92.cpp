#include <doctest/doctest.h>
    using doctest::Approx;
#include "../include/calculisto/hkf/supcrt92.hpp"
#include "../include/calculisto/hkf/database_supcrt92_prons.hpp"
    using namespace calculisto::thermodynamics::hkf::supcrt92;
#include <calculisto/iapws/r6_inverse.hpp>
#include <calculisto/iapws/r8.hpp>
#include "../include/calculisto/hkf/born.hpp"
    using namespace calculisto::thermodynamics;


TEST_CASE("supcrt92")
{
        const auto
    skarn = run_t
    {
          .filename_con = "skarn.con"
        , .filename_rxn = "skarn.rxn"
        , .filename_databse = "dprons92.dat"
        , .filename_tab = "skarn.tab"
        , .filename_plt = "skdef1.kxy"
        , .isat   = 0
        , .iopt   = 2
        , .iplot  = 1
        , .univar = 0
        , .noinc  = 0
        , .isovar = "BARS(bars)"
        , .isomin = 500
        , .isomax = 5000
        , .isoinc = 500
        , .incv   = "TEMP(degC)"
        , .v2min  = 0
        , .v2max  = 1000
        , .v2inc  = 100
        , .reactions = {{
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
        }}
    };
    /*
        const auto
    skarn_result = run (skarn, hkf::database::supcrt92_prons, iapws_eos);
        const auto
    s = to_string (skarn, skarn_result);
    */
    //MESSAGE(s);
}
