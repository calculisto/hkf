#include <doctest/doctest.h>
    using doctest::Approx;
#include "../include/calculisto/hkf/eos_h2o_iapws.hpp"
#include <calculisto/iapws/r6_inverse.hpp>
#include <cmath>
    using namespace calculisto::thermodynamics::hkf;
    using namespace calculisto::thermodynamics;

namespace
{
    // Compares two sets of water properties, relative to the larger magnitude
    // (absolute below 1e-30, for the terms that vanish, e.g. the g-function at
    // high density).
        void
    check_same (
          properties_h2o_t <double> const& a
        , properties_h2o_t <double> const& b
        , double epsilon
    ){
            const auto
        same = [epsilon](double x, double y)
        {
                const auto
            scale = std::max (std::fabs (x), std::fabs (y));
            return scale < 1e-30 || std::fabs (x - y) <= epsilon * scale;
        };
        CHECK(same (a.molal_properties.volume, b.molal_properties.volume));
        CHECK(same (a.molal_properties.isobaric_heat_capacity, b.molal_properties.isobaric_heat_capacity));
        CHECK(same (a.molal_properties.entropy, b.molal_properties.entropy));
        CHECK(same (a.molal_properties.enthalpy, b.molal_properties.enthalpy));
        CHECK(same (a.molal_properties.gibbs_energy, b.molal_properties.gibbs_energy));
        CHECK(same (a.density, b.density));
        CHECK(same (a.born_q, b.born_q));
        CHECK(same (a.born_z, b.born_z));
        CHECK(same (a.born_y, b.born_y));
        CHECK(same (a.born_x, b.born_x));
        CHECK(same (a.d_density_d_pressure_at_temperature, b.d_density_d_pressure_at_temperature));
        CHECK(same (a.hkf_g, b.hkf_g));
        CHECK(same (a.hkf_d_g_d_pressure, b.hkf_d_g_d_pressure));
        CHECK(same (a.hkf_d_g_d_temperature, b.hkf_d_g_d_temperature));
        CHECK(same (a.hkf_d_g_d2_temperature, b.hkf_d_g_d2_temperature));
    }
} // namespace

// In the stable domain, the density-based entry point reproduces the
// pressure-based one: the density at (T, P) gives back the same properties.
TEST_CASE("compute_properties_dt agrees with compute_properties_tp in the stable domain")
{
    for (const auto T: { 273.16, 298.15, 373.15, 473.15, 573.15, 673.15, 873.15 }) // K
    for (const auto P: { 1e5, 1e7, 5e7, 1e8, 5e8 })                                 // Pa
    {
        // Below the saturation pressure, compute_properties_tp returns the vapor:
        // only the liquid and supercritical states are compared here.
        if (T < iapws::critical_temperature
            && P < std::get <0> (iapws::r6_inverse::saturation_pressure_t (T)))
        {
            continue;
        }
        CAPTURE(T);
        CAPTURE(P);
            const auto
        D = iapws::r6_inverse::density_pt (P, T);
        check_same (
              iapws_eos.compute_properties_tp (T, P)
            , iapws_eos.compute_properties_dt (D, T)
            , 1e-12
        );
        // The pressure computed from the density is the one given.
        CHECK(iapws::r6::pressure_dt (D, T) == Approx { P }.epsilon (1e-8));
    }
}

// Metastable liquid below the saturation pressure, which compute_properties_tp
// cannot reach (it returns the vapor). The properties must continue those of
// the saturated liquid: the density changes little, and the Gibbs energy
// follows (dG/dP)_T = V.
TEST_CASE("compute_properties_dt gives metastable liquid below the saturation pressure")
{
    for (const auto T: { 323.15, 373.15, 423.15, 473.15, 523.15 }) // K
    for (const auto f: { 0.9, 0.5 })                               // P / p_sat
    {
        CAPTURE(T);
        CAPTURE(f);
            const auto
        [p_sat, D_l, D_v] = iapws::r6_inverse::saturation_pressure_t (T);
            const auto
        P = f * p_sat;
            const auto
        D = iapws::r6_inverse::density_pt (P, T, D_l);
        REQUIRE(D < D_l);
        REQUIRE(D > 0.95 * D_l);
        REQUIRE(iapws::r6::d_pressure_d_density_at_temperature_dt (D, T) > 0);

            const auto
        metastable = iapws_eos.compute_properties_dt (D, T);
            const auto
        saturated = iapws_eos.compute_properties_dt (D_l, T);

        // compute_properties_tp gives the vapor there.
        CHECK(iapws_eos.compute_properties_tp (T, P).density < D_v * 1.0001);

        CHECK(metastable.density == Approx { D });
        CHECK(std::isfinite (metastable.born_q));
        CHECK(std::isfinite (metastable.born_x));
        CHECK(std::isfinite (metastable.hkf_g));

        // G(P) - G(p_sat) = ∫ V dP, with V nearly constant (trapezoidal rule).
            const auto
        dG = metastable.molal_properties.gibbs_energy
            - saturated.molal_properties.gibbs_energy;
            const auto
        V_mean = (metastable.molal_properties.volume
            + saturated.molal_properties.volume) / 2;
        CHECK(dG == Approx { V_mean * (P - p_sat) }.epsilon (1e-4));
    }
}
