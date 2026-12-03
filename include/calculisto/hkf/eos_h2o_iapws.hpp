#pragma once
#include "hkf.hpp"
#include "born.hpp"
#include "dielectric_constant_sverjensky_2014.hpp"
#include "dielectric_constant_johnson_norton_1991.hpp"
#include "dielectric_constant_uematsu_franck_1980.hpp"
#include <calculisto/iapws/r6_inverse.hpp>
#include <calculisto/iapws/r8.hpp>

// Equation of state of water for the HKF model based on the IAPWS
// formulations: R6-95 (IAPWS-95) for the thermodynamic properties and, by
// default, R8-97 for the dielectric constant. The dielectric constant of the
// Born functions can be taken from Sverjensky et al. (2014), Johnson and Norton
// (1991, SUPCRT92's) or Uematsu and Franck (1980) instead, all evaluated with
// the IAPWS-95 density.

    namespace
calculisto::thermodynamics::hkf
{
    // Dielectric constant of water used for the Born functions.
    enum class
dielectric_model_t
{
      iapws_r8_97       // IAPWS R8-97 (Fernández et al., 1997)
    , sverjensky_2014   // Sverjensky et al., 2014
    , johnson_norton_1991 // Johnson and Norton, 1991 (SUPCRT92's)
    , uematsu_franck_1980 // Uematsu and Franck, 1980
};

    template <class Number>
    class
iapws_eos_t
    : public equation_of_state_h2o_t <Number>
{
public:
        explicit
    iapws_eos_t (dielectric_model_t model = dielectric_model_t::iapws_r8_97)
        : dielectric_model_ { model }
    {
        // Born functions at T_ref, P_ref with this dielectric model, for the
        // reference terms of the aqueous species (see properties_h2o_t).
            const auto
        ref = compute_properties_tp (Number { T_ref }, Number { P_ref });
        born_z_ref_ = ref.born_z;
        born_y_ref_ = ref.born_y;
    }

        dielectric_model_t
    dielectric_model () const
    {
        return dielectric_model_;
    }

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
        dDdTT = iapws::r6::d2_density_d_temperature2_at_pressure_dt (D, T);
            const auto
        dDdTaP = iapws::r6::d_density_d_temperature_at_pressure_dt (D, T);
            const auto
        dDd2TaP = iapws::r6::d_density_d_temperature_at_pressure_d_temperature_at_density_dt (D, T);
            const auto
        dDdTDaPT = iapws::r6::d_density_d_temperature_at_pressure_d_density_at_temperature_dt (D, T);
            const auto
        [E, dEdD, dEdT, d2EdT] = dielectric (D, T, dDdTaP, dDd2TaP, dDdTDaPT);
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
            , .born_z_ref = born_z_ref_
            , .born_y_ref = born_y_ref_
        };
    }

private:
        dielectric_model_t
    dielectric_model_;
    // Z and Y at T_ref, P_ref. Until the constructor sets them (they are
    // computed with compute_properties_tp), SUPCRT92's constants.
        Number
    born_z_ref_ = properties_h2o_t <Number> {}.born_z_ref;
        Number
    born_y_ref_ = properties_h2o_t <Number> {}.born_y_ref;

    // The dielectric constant and the derivatives the Born functions need:
    // (dE/dD)_T, (dE/dT)_D and (d2E/dT2)_P.
        struct
    dielectric_t
    {
            Number
          E
        , dEdD
        , dEdT
        , d2EdT
        ;
    };

        dielectric_t
    dielectric (
          Number const& D
        , Number const& T
        , Number const& dDdTaP
        , Number const& dDd2TaP
        , Number const& dDdTDaPT
    ) const
    {
        switch (dielectric_model_)
        {
            case dielectric_model_t::sverjensky_2014:
            {
                    namespace
                m = calculisto::thermodynamics::dielectric_constant::sverjensky_2014;
                return {
                      m::dielectric_constant_dt (D, T)
                    , m::d_dielectric_constant_d_density_at_temperature_dt (D, T)
                    , m::d_dielectric_constant_d_temperature_at_density_dt (D, T)
                    , m::d_dielectric_constant_d2_temperature_at_pressure_dt (
                          D, T, dDdTaP, dDd2TaP, dDdTDaPT)
                };
            }
            case dielectric_model_t::johnson_norton_1991:
            {
                    namespace
                m = calculisto::thermodynamics::dielectric_constant::johnson_norton_1991;
                return {
                      m::dielectric_constant_dt (D, T)
                    , m::d_dielectric_constant_d_density_at_temperature_dt (D, T)
                    , m::d_dielectric_constant_d_temperature_at_density_dt (D, T)
                    , m::d_dielectric_constant_d2_temperature_at_pressure_dt (
                          D, T, dDdTaP, dDd2TaP, dDdTDaPT)
                };
            }
            case dielectric_model_t::uematsu_franck_1980:
            {
                    namespace
                m = calculisto::thermodynamics::dielectric_constant::uematsu_franck_1980;
                return {
                      m::dielectric_constant_dt (D, T)
                    , m::d_dielectric_constant_d_density_at_temperature_dt (D, T)
                    , m::d_dielectric_constant_d_temperature_at_density_dt (D, T)
                    , m::d_dielectric_constant_d2_temperature_at_pressure_dt (
                          D, T, dDdTaP, dDd2TaP, dDdTDaPT)
                };
            }
            case dielectric_model_t::iapws_r8_97:
            default:
                return {
                      iapws::r8::relative_permittivity_dt (D, T)
                    , iapws::r8::d_relative_permittivity_d_density_at_temperature_dt (D, T)
                    , iapws::r8::d_relative_permittivity_d_temperature_at_density_dt (D, T)
                    , iapws::r8::d2_relative_permittivity_d_temperature2_at_pressure_dt (
                          D, T, dDdTaP, dDd2TaP, dDdTDaPT)
                };
        }
    }
};

    inline const auto
iapws_eos = iapws_eos_t <double> {};

} // namespace calculisto::thermodynamics::hkf
