#pragma once
#include "hkf.hpp"
#include "born.hpp"
#include <calculisto/iapws/r6_inverse.hpp>
#include <calculisto/iapws/r8.hpp>

// Equation of state of water for the HKF model based on the IAPWS
// formulations: R6-95 (IAPWS-95) for the thermodynamic properties and R8-97 for
// the dielectric constant.

    namespace
calculisto::thermodynamics::hkf
{
    template <class Number>
    class
iapws_eos_t
    : public equation_of_state_h2o_t <Number>
{
public:
    // Properties at temperature T (K) and pressure P (Pa). The density is
    // obtained with iapws::r6_inverse::density_pt, which selects the phase
    // with IF-97's region boundaries: below the saturation pressure, it
    // returns the vapor. For metastable liquid water (or any state that needs
    // a specific starting point), compute the density and use
    // compute_properties_dt.
        properties_h2o_t <Number>
    compute_properties_tp (Number const& T, Number const& P) const override
    {
        return compute_properties_dt (iapws::r6_inverse::density_pt (P, T), T);
    }

    // Properties at density D (kg/m3) and temperature T (K). The pressure is
    // computed from IAPWS-95. The state is the one given: no phase selection
    // is made, so metastable states are accepted.
        properties_h2o_t <Number>
    compute_properties_dt (Number const& D, Number const& T) const
    {
            const auto
        P = iapws::r6::pressure_dt (D, T);
            const auto
        dDdP = 1 / iapws::r6::d_pressure_d_density_at_temperature_dt (D, T);
            const auto
        dDdT = iapws::r6::d_density_d_temperature_at_pressure_dt (D, T);
            const auto
        dDdTT = iapws::r6::d_density_d2_temperature_at_pressure_dt (D, T);
            const auto
        dEdD = iapws::r8::d_relative_permittivity_d_density_at_temperature_dt (D, T);
            const auto
        dDdTaP = iapws::r6::d_density_d_temperature_at_pressure_dt (D, T);
            const auto
        dDd2TaP = iapws::r6::d_density_d2_temperature_at_pressure_density_dt (D, T);
            const auto
        dDdTDaPT = iapws::r6::d_density_d_temperature_density_at_pressure_temperature_dt (D, T);
            const auto
        dEdT = iapws::r8::d_relative_permittivity_d_temperature_at_density_dt (D, T);
            const auto
        d2EdT = iapws::r8::d_relative_permittivity_d2_temperature_at_pressure_dt (
              D
            , T
            , dDdTaP
            , dDd2TaP
            , dDdTDaPT
        );
            const auto
        E = iapws::r8::relative_permittivity_dt (D, T);
            const auto
        Q = born::q (E, dDdP, dEdD);
            const auto
        Z = born::z (E);
            const auto
        Y = born::y (E, dEdT, dEdD, dDdTaP);
            const auto
        X = born::x (E, d2EdT, Y);

        // /!\ The followings are molal
            const auto
        V = 1 / D * iapws::molar_mass;
            const auto
        Cp = iapws::r6::massic_isobaric_heat_capacity_dt (D, T) * iapws::molar_mass;;

        //
        // If you want to understand what is going on below, you need to read
        // the appendix A of the technical report of the software
        //
        //   H2OI95: A Stand-Alone Fortran Code for Evaluating the IAPWS-95
        //   Equation-of-State Model for Water
        //
        // by Wolery, Thomas J. (2020), https://doi.org/10.11578/dc.20190408.2
        //
        // available here:
        //   https://github.com/llnl/H2OI95
        //
            const auto
        S_iapws = iapws::r6::massic_entropy_dt (D, T);
            const auto
        H_iapws = iapws::r6::massic_enthalpy_dt (D, T);
            const auto
        S = (S_iapws + 3.5156150e3) * iapws::molar_mass;
            const auto
        H = (H_iapws - 0.000611782e3 - 15970.89538e3) * iapws::molar_mass;
            const auto
        G = (H_iapws - T * (S_iapws + 3.51562e3) - 12110.528e3) * iapws::molar_mass;

            const auto
        [ g, dgdp, dgdt, dgdtt] = g_and_derivatives (
              T
            , D
            , P
            , dDdP
            , dDdT
            , dDdTT
        );

        return properties_h2o_t <Number> {
            .molal_properties = {
                  .volume = V
                , .isobaric_heat_capacity = Cp
                , .entropy = S
                , .enthalpy = H
                , .gibbs_energy = G
             }
            , .density = D
            , .born_q = Q
            , .born_z = Z
            , .born_y = Y
            , .born_x = X
            , .d_density_d_pressure_at_temperature = dDdP
            , .hkf_g = g
            , .hkf_d_g_d_pressure = dgdp
            , .hkf_d_g_d_temperature = dgdt
            , .hkf_d_g_d2_temperature = dgdtt
        };
    }
};

    inline const auto
iapws_eos = iapws_eos_t <double> {};

} // namespace calculisto::thermodynamics::hkf
