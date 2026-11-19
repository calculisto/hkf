#pragma once
#include "database.hpp"
#include <string>
#include <vector>
#include <cmath>
#include <ranges>
#include <utility>

// Debug output. Define CALCULISTO_HKF_DEBUG to print the intermediate values
// (this requires the fmt library). Otherwise, the calls compile to nothing and
// this header does not depend on fmt.
#ifdef CALCULISTO_HKF_DEBUG
#include <fmt/format.h>
#endif
    namespace
calculisto::thermodynamics::hkf::detail
{
#ifdef CALCULISTO_HKF_DEBUG
    template <class... Args>
    void
debug_println (fmt::format_string <Args...> format, Args&&... args)
{
    fmt::println (format, std::forward <Args> (args)...);
}
#else
    template <class... Args>
    constexpr void
debug_println (Args const&...)
{}
#endif
} // namespace calculisto::thermodynamics::hkf::detail

// Equations and tables numbers refer to the paper:

// Helgeson, H. C., Kirkham, D. H., & Flowers, G. C. (1981). Theoretical
// prediction of the thermodynamic behavior of aqueous electrolytes by high
// pressures and temperatures; IV, Calculation of activity coefficients, osmotic
// coefficients, and apparent molal and standard and relative partial molal
// properties to 600 degrees C and 5kb. American journal of science, 281(10),
// 1249-1516.
// https://doi.org/10.2475/ajs.281.10.1249

// All the thermodynamic properties computed here are molal (i.e. per mole)

// WARNING: The database units are expected to be those of SUPCRT's prons92 (for
// now). In particular energies are in calorie. 
// We provided the results in SI units.

    namespace 
calculisto::thermodynamics::hkf 
{
    constexpr auto 
T_ref = 273.15 + 25.; // K
    constexpr auto 
P_ref = 1e5; // Pa

    constexpr auto 
joule_per_calorie = 4.184;
    constexpr auto 
calorie_per_joule = 1 / joule_per_calorie;
    constexpr auto 
bar_cm3_per_calorie = 10 * joule_per_calorie;
    constexpr auto 
calorie_per_bar_cm3 = 1 / bar_cm3_per_calorie;


// CODATA
// Cox, J.D.,Wagman, D.D., Medvedev, V.A. (Eds.), 1989. 
// CODATA Key Values for Thermodynamics. 
// CODATA Series on Thermodynamic Properties. Hemisphere, New York, p. 271. 
    constexpr auto
h2o_standard_state_gibbs                  = -237140.; // J/mol
    constexpr auto
h2o_standard_state_enthalpy               = -285830.; // J/mol
    constexpr auto
h2o_standard_state_entropy                = 69.95;    // J/mol/K

// Don't have a source for these...
// But we don't use them, so...
/*
    constexpr auto
h2o_standard_state_molar_volume           = 18.1e-3;  // m3/mol
    constexpr auto
h2o_standard_state_isobaric_heat_capacity = 75.28;    // J/mol/K
*/
    constexpr auto
gas_constant_in_cal_per_mol_per_K = 1.9872; // cal/mol/K


    namespace
detail // {{{
{
        namespace
    legacy // {{{
    {
        // Born functions from the supcrt92 paper are considered lagacy here because
        // we use the IAPWS formulation.
            constexpr auto
        a_e_1 = 0.1470333593e2;
            constexpr auto
        a_e_2 = 0.2128462733e3;
            constexpr auto
        a_e_3 = -0.1154445173e3;
            constexpr auto
        a_e_4 = 0.1955210915e2;
            constexpr auto
        a_e_5 = -0.8330347980e2;
            constexpr auto
        a_e_6 = 0.3213240048e2;
            constexpr auto
        a_e_7 = -0.6694098645e1;
            constexpr auto
        a_e_8 = -0.3786202045e2;
            constexpr auto
        a_e_9 = 0.6887359646;
            constexpr auto
        a_e_10 = -0.2729401652e2;
            constexpr auto
        k_1 (auto const& T_hat)
        {
            return a_e_1 / T_hat;;
        }
            constexpr auto
        k_2 (auto const& T_hat)
        {
            return a_e_2 / T_hat + a_e_3 + a_e_4 * T_hat;
        }
            constexpr auto
        k_3 (auto const& T_hat)
        {
            return a_e_5 / T_hat + a_e_6 + a_e_7 * T_hat * T_hat;
        }
            constexpr auto
        k_4 (auto const& T_hat)
        {
            return a_e_8 / T_hat / T_hat + a_e_9 / T_hat + a_e_10;
        }
            constexpr auto
        epsilon (auto const& T, auto const& D)
        {
                const auto
            T_hat = T / 298.15;
                const auto
            rho_hat = D / 1e3;
                using std::pow;
            return
                1.
                + k_1 (T_hat) * rho_hat
                + k_2 (T_hat) * pow (rho_hat, 2)
                + k_3 (T_hat) * pow (rho_hat, 3)
                + k_4 (T_hat) * pow (rho_hat, 4)
            ;
        }
            constexpr auto
        Z (auto const& T, auto const& D)
        {
            return 1 / epsilon (T, D);
        }
    } // }}} namespace legacy

    // Table 3
        constexpr auto
    a_f_1 = 0.3666666e2;
        constexpr auto
    a_f_2 = -0.1504956e-9;
        constexpr auto
    a_f_3 = 0.5017997e-13;

    // Eq. 52
        constexpr auto
    f (const auto& T_in_C, auto const& P_in_bar)
    {
            const auto
        t = (T_in_C - 155) / 300;
            const auto
        p = 1000 - P_in_bar;
            const auto
        r =
              (pow (t, 4.8) + a_f_1 * pow (t, 16))
            * (a_f_2 * pow (p, 3) + a_f_3 * pow (p, 4))
        ;
        return r;
    }
        constexpr auto
    df_dp (const auto& T_in_C, auto const& P_in_bar)
    {
            const auto
        t = (T_in_C - 155) / 300;
            const auto
        p = 1000 - P_in_bar;
            const auto
        r = 
            - (pow (t, 4.8) + a_f_1 * pow (t, 16))
            * (3 * a_f_2 * pow (p, 2) + 4 * a_f_3 * pow (p, 3))
        ;
        return r;
    }
        constexpr auto
    df_dt (const auto& T_in_C, auto const& P_in_bar)
    {
            const auto
        t = (T_in_C - 155.) / 300;
            const auto
        p = 1000. - P_in_bar;
        return
              (4.8 * pow (t, 3.8) + 16 * a_f_1 * pow (t, 15))
            * (a_f_2 * pow (p, 3) + a_f_3 * pow (p, 4)) / 300
        ;
    }
        constexpr auto
    df_dtt (const auto& T_in_C, auto const& P_in_bar)
    {
            const auto
        t = (T_in_C - 155.) / 300;
            const auto
        p = 1000. - P_in_bar;
            using std::pow;
        return
              (4.8 * 3.8 * pow (t, 2.8) + 16 * 15 * a_f_1 * pow (t, 14))
            * (a_f_2 * pow (p, 3) + a_f_3 * pow (p, 4)) / 300 / 300
        ;
    }

    // Table 2
        constexpr auto
    a_g_1 = -0.2037662e1;
        constexpr auto
    a_g_2 = 0.5747000e-2;
        constexpr auto
    a_g_3 = -0.6557892e-5;
        constexpr auto
    b_g_1 = 0.6107361e1;
        constexpr auto
    b_g_2 = -0.1074377e-1;
        constexpr auto
    b_g_3 = 0.1268348e-4;

    // Eq. 50
        constexpr auto
    a_g (const auto& T_in_C)
    {
        return a_g_1 + a_g_2 * T_in_C + a_g_3 * T_in_C * T_in_C;
    }
        constexpr auto
    da_g_dt (const auto& T_in_C)
    {
        return a_g_2 + 2 * a_g_3 * T_in_C;
    }
        constexpr auto
    da_g_dtt ([[maybe_unused]]const auto& T_in_C)
    {
        return 2 * a_g_3;
    }
    // Eq. 51
        constexpr auto
    b_g (const auto& T_in_C)
    {
        return b_g_1 + b_g_2 * T_in_C + b_g_3 * T_in_C * T_in_C;
    }
        constexpr auto
    db_g_dt (const auto& T_in_C)
    {
        return b_g_2 + 2 * b_g_3 * T_in_C;
    }
        constexpr auto
    db_g_dtt ([[maybe_unused]]const auto& T_in_C)
    {
        return 2 * b_g_3;
    }
    // Eq. 49
        constexpr auto
    g (const auto& T_in_C, auto const& D_in_g_per_cm3, auto const& P_in_bar)
    {
            const auto
        a = a_g (T_in_C);
            const auto
        b = b_g (T_in_C);
            const auto
        r = a * pow (1 - D_in_g_per_cm3, b);

detail::debug_println ("        a= {}", a);
detail::debug_println ("        b= {}", b);
detail::debug_println ("        D= {}", D_in_g_per_cm3);
        // f is only defined for 155 <= T <= 355 °C and P <= 1000 bar
        // (Shock et al., 1992)
        if (T_in_C < 155 || T_in_C > 355 || P_in_bar > 1000)
        {
detail::debug_println ("        g= {}", r);
            return r;
        }
            const auto
        f_ = f (T_in_C, P_in_bar);
detail::debug_println ("        g= {}", r - f_);
        return r - f_;
    }
        constexpr auto
    dg_dt (
          const auto& T_in_C
        , auto const& D_in_g_per_cm3
        , auto const& P_in_bar
        , auto const& d_D_in_g_per_cm3_d_T_in_C
    ){
            const auto
        a = a_g (T_in_C);
            const auto
        b = b_g (T_in_C);
            const auto
        r = pow (1 - D_in_g_per_cm3, b - 1) * (
              (1 - D_in_g_per_cm3) * da_g_dt (T_in_C)
            + a * (1 - D_in_g_per_cm3) * db_g_dt (T_in_C) * log (1 - D_in_g_per_cm3)
            - a * b * d_D_in_g_per_cm3_d_T_in_C
        );
        if (T_in_C < 155 || T_in_C > 355 || P_in_bar > 1000) return r;
        return r - df_dt (T_in_C, P_in_bar);
    }
        constexpr auto
    dg_dtt (
          const auto& T_in_C
        , auto const& D_in_g_per_cm3
        , auto const& P_in_bar
        , auto const& d_D_in_g_per_cm3_d_T_in_C
        , auto const& d2_D_in_g_per_cm3_d2_T_in_C
    ){
            const auto
        a = a_g (T_in_C);
            const auto
        b = b_g (T_in_C);
            const auto
        da = da_g_dt (T_in_C);
            const auto
        db = db_g_dt (T_in_C);
            const auto
        d2a = da_g_dtt (T_in_C);
            const auto
        d2b = db_g_dtt (T_in_C);
            const auto
        log1d = log (1 - D_in_g_per_cm3);
            auto
        r = pow (1. - D_in_g_per_cm3, b - 2) * (
              pow (1. - D_in_g_per_cm3, 2) * (
                d2a 
                + 2 * da * db * log1d
                + a * pow (db, 2) * pow (log1d, 2)
                + a * d2b * log1d
              )
            - (1 - D_in_g_per_cm3) * (
                  2 * da * b * d_D_in_g_per_cm3_d_T_in_C
                + 2 * a * db * d_D_in_g_per_cm3_d_T_in_C * (b * log1d + 1)
                + a * b * d2_D_in_g_per_cm3_d2_T_in_C
              )
            + a * b * (b - 1) * pow (d_D_in_g_per_cm3_d_T_in_C, 2)
        );
        if (T_in_C < 155 || T_in_C > 355 || P_in_bar > 1000) return r;
        return r - df_dtt (T_in_C, P_in_bar);
    }
        constexpr auto
    dg_dd (const auto& T_in_C, auto const& D_in_g_per_cm3, auto const& /*P_in_bar*/)
    {
            const auto
        a = a_g (T_in_C);
            const auto
        b = b_g (T_in_C);
            const auto
        r = -a * b * pow (1. - D_in_g_per_cm3, b - 1);
        return r;
    }
        constexpr auto
    dg_dp (
          const auto& T_in_C
        , auto const& D_in_g_per_cm3
        , auto const& P_in_bar
        , auto const& dDdP
 
    ){
            const auto
        r = dg_dd (T_in_C, D_in_g_per_cm3, P_in_bar) * dDdP;
        if (T_in_C < 155 || T_in_C > 355 || P_in_bar > 1000) return r;
        return r - df_dp (T_in_C, P_in_bar);
    }
    // Eq. 81
        constexpr auto
    Cp (auto T, auto a, auto b, auto c)
    {
            const auto
        r = a + b * T + c / T / T;
        return r;
    }
        constexpr auto
    int_Cp_dT (auto T1, auto T2, auto a, auto b, auto c)
    {
        return a * (T2 - T1) + b / 2 * (T2 * T2 - T1 * T1) - c * (1 / T2 - 1 / T1);
    }
        constexpr auto
    int_Cp_dlnT (auto T1, auto T2, auto a, auto b, auto c)
    {
        return a * log (T2 / T1) + b * (T2 - T1) - c / 2 * (1 / T2 / T2 - 1 / T1 / T1);
    }
        
        
        const auto
    omega_and_derivatives (
          data_aqueous_species_t const& data
        , auto const& h2o_properties
    ){
        if (data.charge == 0 or data.name == "H+")
        {
            return std::tuple {
                data.omega
                , 0.
                , 0.
                , 0.
            };
        }
            constexpr auto
        eta = 0.166027e6; // Å.cal.mol-1
            const auto
        re_ref = pow (data.charge, 2) 
            / (data.omega / eta + data.charge / 3.082)
        ;
            const auto
        g = h2o_properties.hkf_g;
            const auto
        r = re_ref + fabs (data.charge) * g;
            const auto
        omega = eta * 
            (pow (data.charge, 2) / r - data.charge / (3.082 + g))
        ;
            const auto
        domegadp = eta * (
              -fabs (pow (data.charge, 3)) / pow (r, 2) 
            + data.charge / pow (3.082 + g, 2)
        ) * h2o_properties.hkf_d_g_d_pressure;
            const auto
        dgdt = h2o_properties.hkf_d_g_d_temperature;
            const auto
        domegadt = -eta * (
              fabs (pow (data.charge, 3)) / pow (r, 2)
            - data.charge / pow (3.082 + g, 2)
        ) * dgdt;
            const auto
        domegadtt =
              2 * eta * (
                    pow (data.charge, 4) / pow (r, 3)
                  - data.charge / pow (3.082 + g, 3)
              ) * dgdt * dgdt
            - eta * (
                  fabs (pow (data.charge, 3)) / pow (r, 2) 
                - data.charge / pow (3.082 + g, 2)
            ) * h2o_properties.hkf_d_g_d2_temperature
        ;
detail::debug_println ("            {}", data.name);
detail::debug_println ("         D= {}", h2o_properties.density * 1e-3);
detail::debug_println ("     reref= {}", re_ref);
detail::debug_println ("        re= {}", r);
detail::debug_println ("         w= {}", omega);
detail::debug_println ("         Z= {}", data.charge);
detail::debug_println ("        Z3= {}", fabs (pow (data.charge, 3)) / pow (r, 2) - data.charge / pow (3.082 + g, 2));
detail::debug_println ("        Z4= {}", fabs ((pow (data.charge, 4)) / pow (r, 3) - data.charge / pow (3.082 + g, 3)));
detail::debug_println ("      dwdP= {}", domegadp);
detail::debug_println ("      dwdT= {}", domegadt);
detail::debug_println ("    d2wdT2= {}", domegadtt);
detail::debug_println ("         g= {}", g);
detail::debug_println ("      dgdp= {}", h2o_properties.hkf_d_g_d_pressure);
detail::debug_println ("      dgdt= {}", dgdt);
detail::debug_println ("     dgdt2= {}", h2o_properties.hkf_d_g_d2_temperature);
detail::debug_println ("omega     = {}", omega     );
detail::debug_println ("domegadp  = {}", domegadp  );
detail::debug_println ("domegadt  = {}", domegadt  );
detail::debug_println ("domegadtt = {}", domegadtt );
detail::debug_println ("domegadtt1= {}", 2 * eta * (fabs ( (pow (data.charge, 4)) / pow (r, 3) - data.charge / pow (3.082 + g, 3))) * dgdt * dgdt);
detail::debug_println ("domegadtt2= {}", eta * ( fabs (pow (data.charge, 3)) / r / r - data.charge / pow (3.082 + g, 2)) * h2o_properties.hkf_d_g_d2_temperature);
              
        return std::tuple {
              omega
            , domegadp
            , domegadt
            , domegadtt
        };
    }
} // }}} namespace detail


// WARNING: Input: in S.I. units, output in HKF units (bar, cal, etc.)
    auto
g_and_derivatives (
      const auto& temperature
    , auto const& density
    , auto const& pressure
    , auto const& d_density_d_pressure_at_temperature
    , auto const& d_density_d_temperature_at_pressure
    , auto const& d2_density_d2_temperature_at_pressure
){
    if (density >= 1000) return std::tuple {
          0.
        , 0.
        , 0.
        , 0.
    };
        const auto 
    T_in_C = temperature - 273.15;
        auto const 
    D_in_g_per_cm3 = density * 1e-3;
        auto const 
    P_in_bar = pressure * 1e-5;
        auto const 
    dDdP = d_density_d_pressure_at_temperature * 1e-3 / 1e-5;
        auto const
    dDdT = d_density_d_temperature_at_pressure * 1e-3;
        auto const
    dDdTT = d2_density_d2_temperature_at_pressure * 1e-3;

    return std::tuple {
          detail::g      (T_in_C, D_in_g_per_cm3, P_in_bar)
        , detail::dg_dp  (T_in_C, D_in_g_per_cm3, P_in_bar, dDdP)
        , detail::dg_dt  (T_in_C, D_in_g_per_cm3, P_in_bar, dDdT)
        , detail::dg_dtt (T_in_C, D_in_g_per_cm3, P_in_bar, dDdT, dDdTT)
    };
}

    template <class Number>
    struct
molal_properties_t
{
        Number
      volume
    , isobaric_heat_capacity
    , entropy
    , enthalpy
    , gibbs_energy
    ;
        auto&
    operator += (molal_properties_t const& other)
{
        volume                 += other.volume;
        isobaric_heat_capacity += other.isobaric_heat_capacity;
        entropy                += other.entropy;
        enthalpy               += other.enthalpy;
        gibbs_energy           += other.gibbs_energy;
        return *this;
    }
        auto
    operator * (Number a) const
    {
        return molal_properties_t {
              volume                 * a
            , isobaric_heat_capacity * a
            , entropy                * a
            , enthalpy               * a
            , gibbs_energy           * a
        };
    }
};


    template <class Number>
    struct
properties_h2o_t 
{
        
        molal_properties_t <Number>
    molal_properties;
        Number
      density
    , born_q
    , born_z
    , born_y
    , born_x
    , d_density_d_pressure_at_temperature
    , hkf_g
    , hkf_d_g_d_pressure
    , hkf_d_g_d_temperature
    , hkf_d_g_d2_temperature
    ;
    // Born functions Z and Y (1/K) of the same water model at T_ref, P_ref:
    // the reference terms omega_ref (Z_ref + 1) and omega_ref Y_ref of the
    // aqueous species cancel at T_ref, P_ref only if they are those of the
    // model that gives born_z and born_y. iapws_eos_t sets them from its own
    // dielectric model. The defaults are SUPCRT92's constants (sup92d.f,
    // Johnson-Norton dielectric constant), for water properties built by hand
    // from SUPCRT92's.
        Number
    born_z_ref = -0.1278034682e-1;
        Number
    born_y_ref = -0.5798650444e-4;
};

    template <class Number>
    class
equation_of_state_h2o_t
{
public:
        virtual
        properties_h2o_t <Number>
    compute_properties_tp (Number const& T, Number const& P) const = 0;
};

    constexpr auto
P_ref_in_bar = 1.; // bar

// Standard molal properties of a single mineral, gas or aqueous species.
// These are public so that a client can evaluate the properties of the water
// once, at a given temperature and pressure, and reuse them for every species.

// Thermodynamic properties of minerals
// Eqs. 77-81
    auto
compute_properties (data_mineral_t const& data, auto const& T, auto const& P)
{
    // As SUPCRT92's minspc and its subroutines (reac92d.f): getphr, getCpr,
    // Cptrms, Vterms, pttrms and quartz. Tmax (stored after the transition
    // temperatures, in T[ntran]) only limits the validity of the heat
    // capacity coefficients: like SUPCRT92, the heat capacity is integrated
    // up to T beyond it.
        const auto
    P_in_bar = P * 1e-5;
        const auto
    ntran = data.max_phase_transition_count;

    // getphr: phase region at P and T (1 to ntran + 1), the transition
    // temperatures depending on pressure through dP/dT.
        int
    phase_region = 1;
    for (int i = 0; i < ntran; ++i)
    {
            const auto
        T_transition_at_P = data.dP_dT[i] == 0
            ? data.T[i]
            : data.T[i] + (P_in_bar - P_ref_in_bar) / data.dP_dT[i];
        if (T <= T_transition_at_P) break;
        phase_region = i + 2;
    }

    // getCpr and Cptrms: heat capacity region at 1 bar, and the integrals of
    // the heat capacity from T_ref to T, segment by segment.
        int
    Cp_region = 1;
    for (int i = 0; i < ntran; ++i)
    {
        if (T > data.T[i]) ++Cp_region;
    }
        auto
    int_Cp_dT = 0. * T;
        auto
    int_Cp_dlnT = 0. * T;
    for (int i = 0; i < Cp_region; ++i)
    {
            const auto
        Ta = i == 0 ? T_ref : data.T[i - 1];
            const auto
        Tb = i == Cp_region - 1 ? T : data.T[i];
        int_Cp_dT += detail::int_Cp_dT (Ta, Tb, data.a[i], data.b[i], data.c[i]);
        int_Cp_dlnT += detail::int_Cp_dlnT (Ta, Tb, data.a[i], data.b[i], data.c[i]);
    }
        const auto
    Cp = detail::Cp (
          T
        , data.a[Cp_region - 1]
        , data.b[Cp_region - 1]
        , data.c[Cp_region - 1]
    );

    // Vterms: volume of the phase region, and its pressure integral, across
    // the phase boundaries when they depend on pressure.
        auto
    V = data.V;
    for (int i = 0; i < phase_region - 1; ++i)
    {
        V += data.DVt[i];
    }
        auto
    int_V_dP = V * (P_in_bar - P_ref_in_bar) * calorie_per_bar_cm3;
    if (
            ntran > 0
        and data.dP_dT[0] != 0
        and T > data.T[0]
        and not (ntran == 1 and phase_region == 2)
        and not (ntran == 2 and phase_region == 3)
        and not (ntran == 2 and phase_region == 2 and T < data.T[1])
    ){
        if (ntran == 1 or (phase_region == 1 and T < data.T[1]))
        {
                const auto
            P_transition_1 = P_ref_in_bar + (T - data.T[0]) * data.dP_dT[0];
            int_V_dP = calorie_per_bar_cm3 * (
                  data.V * (P_in_bar - P_ref_in_bar)
                + data.DVt[0] * (P_transition_1 - P_ref_in_bar)
            );
        }
        else
        {
                const auto
            P_transition_2 = P_ref_in_bar + (T - data.T[1]) * data.dP_dT[1];
            if (phase_region == 2)
            {
                int_V_dP = calorie_per_bar_cm3 * (
                      (data.V + data.DVt[0]) * (P_in_bar - P_ref_in_bar)
                    + data.DVt[1] * (P_transition_2 - P_ref_in_bar)
                );
            }
            else
            {
                    const auto
                P_transition_1 = P_ref_in_bar + (T - data.T[0]) * data.dP_dT[0];
                int_V_dP = calorie_per_bar_cm3 * (
                      data.V * (P_in_bar - P_ref_in_bar)
                    + data.DVt[0] * (P_transition_1 - P_ref_in_bar)
                    + data.DVt[1] * (P_transition_2 - P_ref_in_bar)
                );
            }
        }
    }

    // pttrms: enthalpies of the transitions crossed.
    //
    // WARNING: paper-code inconsistency. In Johnson et al. (1992, eqs. 78-80),
    // the enthalpy terms sum over the transitions crossed when heating at
    // P_r (phi_T, i.e. Cp_region - 1); SUPCRT92's pttrms sums over those of
    // the phase region at P and T (phase_region - 1). They differ when a
    // transition crossed at P_r is crossed back by compression at T (dP/dT
    // > 0): then the code omits DH_t (1 - T/T_t). Only ferrosilite, quartz and
    // enstatite have dP/dT != 0 in SUPCRT92's database; within 0-1000 C and
    // 1-5000 bar, the difference reaches 43 cal/mol (quartz, 700 C, 4850 bar),
    // 0.01 in log K. We follow the code (the reference results are
    // SUPCRT92's).
    //
    // The volume terms (Vterms) are consistent with the paper: its
    // int_{P_r}^{P} V dP - sum int_{P_t,T}^{P} DV_t dP, with V the volume of
    // the phase stable at P_r and T, is the code's V_{P_r,T_r} (P - P_r) +
    // sum DV_t (P_t,T - P_r).
        auto
    S_transitions = 0. * T;
        auto
    H_transitions = 0. * T;
        auto
    G_transitions = 0. * T;
    for (int i = 0; i < phase_region - 1; ++i)
    {
        S_transitions += data.DHt[i] / data.T[i];
        H_transitions += data.DHt[i];
        G_transitions += data.DHt[i] * (1 - T / data.T[i]);
    }

        auto
    S = data.S + int_Cp_dlnT + S_transitions;
        auto
    H = data.DH + int_Cp_dT + int_V_dP + H_transitions;
        auto
    G = data.DG - data.S * (T - T_ref) + int_Cp_dT - T * int_Cp_dlnT
        + int_V_dP + G_transitions;
    // Adjust for quartz compressibility
    if (data.name == "QUARTZ" || data.name == "COESITE")
    {
        H -= int_V_dP;
        G -= int_V_dP;
            constexpr auto
        VPrTra = 22.688e0;
            constexpr auto
        Vdiff = 2.047e0;
            constexpr auto
        k = 38.5;
            constexpr auto
        VPtTta = 0.23348e2;
            constexpr auto
        VPrTtb = 0.2372e2;
            constexpr auto
        Stran = 0.342;
            constexpr auto
        aa = 0.549824e3;
            constexpr auto
        ba = 0.65995;
            constexpr auto
        ca = -0.4973e-4;
            const auto
        Ttran = data.T[0];

            const auto
        phase = (T <= Ttran || P_in_bar >= P_ref_in_bar + k * (T - data.T[0])) ? 1 : 2;
            const auto
        [ P_star, S_star ] = [&]()
        {
            if (T <= data.T[0])
            {
                return std::tuple { P_ref_in_bar, 0. };
            }
            if (phase == 2)
            {
                return std::tuple { P_in_bar, 0. };
            }
            return std::tuple { P_ref_in_bar + k * (T - Ttran), Stran };
        }();
        V = (phase == 2) ? VPrTtb : (
            VPrTra
            + ca * (P_in_bar - P_ref_in_bar)
            + (VPtTta - VPrTra - ca * (P_in_bar - P_ref_in_bar)) * (T - T_ref)
                /
            (Ttran + (P_in_bar - P_ref_in_bar) / k - T_ref)
        );
            const auto
        GVterm = [&]()
        {
            if (data.name == "COESITE")
            {
                V -= Vdiff;
                return calorie_per_bar_cm3 * (
                    (VPrTra - Vdiff) * (P_in_bar - P_star)
                    + (VPrTtb - Vdiff) * (P_star - P_ref_in_bar)
                    - 0.5 * ca * (2 * P_ref_in_bar * (P_in_bar - P_star)
                    - (P_in_bar * P_in_bar - P_star * P_star))
                    - ca * k * (T - T_ref) * (P_in_bar - P_star)
                    + k * (ba + aa * ca * k) * (T - T_ref)
                        * log ((aa + P_in_bar / k) / (aa + P_star / k))
                );
            }
            return calorie_per_bar_cm3 * (
                VPrTra * (P_in_bar - P_star)
                + VPrTtb * (P_star - P_ref_in_bar)
                - 0.5 * ca * (2 * P_ref_in_bar * (P_in_bar - P_star) - (P_in_bar * P_in_bar - P_star * P_star))
                - ca * k * (T - T_ref) * (P_in_bar - P_star)
                + k * (ba + aa * ca * k) * (T - T_ref)
                    * log ((aa + P_in_bar / k)/(aa + P_star / k))
            );
        }();
            const auto
        SVterm = calorie_per_bar_cm3 * (
            - k * (ba + aa * ca * k) * log ((aa + P_in_bar / k)/(aa + P_star / k))
            + ca * k * (P_in_bar - P_star)) - S_star
        ;
        G = G + GVterm;
        S = S + SVterm;
        H = H + GVterm + T * SVterm;
    }
detail::debug_println ("    {} DV= {}", data.name, V);
    // Back to SI
    return molal_properties_t { 
          V * 1e-6
        , Cp * joule_per_calorie
        , S * joule_per_calorie
        , H * joule_per_calorie
        , G  * joule_per_calorie
    };
}

// Thermodynamic properties of gases
// Same as for minerals except no phase transition
    auto
compute_properties (data_gas_t const& data, auto const& T, auto const& P)
{
        const auto
    P_in_bar = P * 1e-5;
        const auto
    V = data.V;
        const auto
    S =
          data.S
        + detail::int_Cp_dlnT (T_ref, T, data.a, data.b, data.c)
    ;
        const auto
    int_V_dP = data.V * (P_in_bar - P_ref_in_bar) * calorie_per_bar_cm3;
        const auto
    H =
          data.DH
        + detail::int_Cp_dT (T_ref, T, data.a, data.b, data.c)
        + int_V_dP
    ;
        const auto
    G =
          data.DG
        - data.S * (T - T_ref)
        + detail::int_Cp_dT (T_ref, T, data.a, data.b, data.c)
        - detail::int_Cp_dlnT (T_ref, T, data.a, data.b, data.c) * T
        + int_V_dP
    ;
        const auto
    Cp = detail::Cp (
          T
        , data.a
        , data.b
        , data.c
    );
detail::debug_println ("    {} DV= {}", data.name, V);
    // Back to SI
    return molal_properties_t { 
          V  * 1e-6
        , Cp * joule_per_calorie
        , S  * joule_per_calorie
        , H  * joule_per_calorie
        , G  * joule_per_calorie
    };
}

// Thermodynamic properties of aqueous species
    auto
compute_properties (
      data_aqueous_species_t const& data
    , auto const& T
    , auto const& P
    , auto const& h2o_properties
){
detail::debug_println ("{} --- ", data.name);
        const auto
    P_in_bar = P * 1e-5;
    // V, eq. 45
        constexpr auto
    Psi = 2600.;
        constexpr auto
    Omega = 228.;
        const auto
    P_plus_Psi = P_in_bar + Psi; // bar
        const auto
    P_ref_plus_Psi = P_ref_in_bar + Psi; // bar
        const auto
    T_minus_Omega = T - Omega; // K
        const auto
    T_ref_minus_Omega = T_ref - Omega; // K
        const auto
    [ 
          omega
        , domegadp 
        , domegadt 
        , domegadtt 
    ] = detail::omega_and_derivatives (data, h2o_properties);
        auto const 
    Q = h2o_properties.born_q;
        auto const 
    Z = h2o_properties.born_z;
        auto const 
    Y = h2o_properties.born_y;
        auto const 
    X = h2o_properties.born_x;
        const auto
    V = bar_cm3_per_calorie * (
          data.a_1
        + data.a_2 / P_plus_Psi
        + data.a_3 / T_minus_Omega
        + data.a_4 / P_plus_Psi / T_minus_Omega
        - omega * Q * 1e5 // Pa -> bar
        - (Z + 1) * domegadp
    );
    // Cp, eq. 62
        const auto
    Cp =
          data.c_1 + data.c_2 / pow (T_minus_Omega, 2)
        - 2 * T / pow (T_minus_Omega, 3) * (
            data.a_3 * (P_in_bar - 1) + data.a_4 * log ((P_in_bar + Psi) / (Psi + 1))
        )
        + omega * T * X
        + 2 * T * Y * domegadt
        + T * (Z + 1) * domegadtt
    ;
    // Born functions at T_ref, P_ref, from the same water model as Z and Y
    // (see properties_h2o_t).
        auto const
    Y_at_Pr_Tr = h2o_properties.born_y_ref;
        auto const
    Z_at_Pr_Tr = h2o_properties.born_z_ref;
    // S, eq. 61
        const auto
    S =
          data.S
        + data.c_1 * log (T / T_ref)
        - data.c_2 / Omega * (
              1 / T_minus_Omega
            - 1 / T_ref_minus_Omega
            + 1 / Omega * log (T_ref * T_minus_Omega / T / T_ref_minus_Omega)
          )
        + pow (1 / T_minus_Omega, 2) * (
              data.a_3 * (P_in_bar - P_ref_in_bar)
            + data.a_4 * log (P_plus_Psi / P_ref_plus_Psi)
          )
        + omega * Y
        + (Z + 1) * domegadt
        - data.omega * Y_at_Pr_Tr
    ;
    // H, eq. 60
        const auto
    H =
          data.DH
            // WARNING: Paper-code inconsistency here
            // Paper: -c_1(T - T_r)
            // Code:  +c_1(T - T_r)
            // Paper: eq. 60
            // Code: reac92d.f:783
        + data.c_1 * (T - T_ref)
        - data.c_2 * (1 / T_minus_Omega - 1 / T_ref_minus_Omega)
        + data.a_1 * (P_in_bar - P_ref_in_bar)
        + data.a_2 * log (P_plus_Psi / P_ref_plus_Psi)
        + (2 * T - Omega) / pow (T_minus_Omega, 2) * (
              data.a_3 * (P_in_bar - P_ref_in_bar)
            + data.a_4 * log (P_plus_Psi / P_ref_plus_Psi)
          )
        - omega * (Z + 1)
        + omega * T * Y
        + T * (Z + 1) * domegadt
        + data.omega * (Z_at_Pr_Tr + 1)
        - data.omega * T_ref * Y_at_Pr_Tr
    ;
    // G, eq. 59
        const auto
    G =
          data.DG
        - data.S * (T - T_ref)
            // WARNING: Paper-code inconsistency here
            // Paper: (T * log (T / T_ref) - T - T_ref)
            // Code:  (T * log (T / T_ref) - T + T_ref)
            // Paper: eq. 59
            // Code: reac92d.f:794
        - data.c_1 * (T * log (T / T_ref) - T + T_ref)
        + data.a_1 * (P_in_bar - P_ref_in_bar)
        + data.a_2 * log (P_plus_Psi / P_ref_plus_Psi)
        - data.c_2 * (
              (1 / T_minus_Omega - 1 / T_ref_minus_Omega) * -T_minus_Omega / Omega
            - T / Omega / Omega * log (T_ref * T_minus_Omega / T / T_ref_minus_Omega)
          )
        + 1 / T_minus_Omega * (
              data.a_3 * (P_in_bar - P_ref_in_bar)
            + data.a_4 * log (P_plus_Psi / P_ref_plus_Psi)
          )
        - omega * (Z + 1)
        + data.omega * (Z_at_Pr_Tr + 1)
        + data.omega * Y_at_Pr_Tr * (T - T_ref)
    ;
detail::debug_println ("  DV= {}", V);
    // Back to SI
    return molal_properties_t { 
          V * 1e-6
        , Cp * joule_per_calorie
        , S * joule_per_calorie
        , H * joule_per_calorie
        , G  * joule_per_calorie
    };
}

    struct
component_t
{
        std::string
    name;
        double
    coefficient;
};

    struct
reaction_t
{
        std::string
    title;
        std::vector <component_t>
    minerals;
        std::vector <component_t>
    gases;
        std::vector <component_t>
    aqueous_species;
        double
    h2o;
};

    struct
reaction_data_t 
{
    // NOTE: we copy the data from the DB
        std::vector <data_mineral_t>
    minerals;
        std::vector <data_gas_t>
    gases;
        std::vector <data_aqueous_species_t>
    aqueous_species;
};

    template <class Number>
    struct
reaction_properties_t
{
        std::vector <molal_properties_t <Number>>
    minerals;
        std::vector <molal_properties_t <Number>>
    gases;
        std::vector <molal_properties_t <Number>>
    aqueous_species;
        properties_h2o_t <Number>
    h2o;
        molal_properties_t <Number>
    reaction;
};

    inline auto
get_reaction_data (
      reaction_t const& reaction
    , database_t const& database
){
        auto
    r = reaction_data_t {};
    for (const auto& mineral: reaction.minerals)
    {
            const auto
        data = database.get_mineral (mineral.name);
        r.minerals.emplace_back (data);
    }
    for (const auto& gas: reaction.gases)
    {
            const auto
        data = database.get_gas (gas.name);
        r.gases.emplace_back (data);
    }
    for (const auto& aqueous_species: reaction.aqueous_species)
    {
            const auto
        data = database.get_aqueous_species (aqueous_species.name);
        r.aqueous_species.emplace_back (data);
    }
    return r;
}

    template <class Number>
    auto
compute_properties (
      reaction_t const& reaction
    , reaction_data_t const& reaction_data
    , auto const& T
    , auto const& P
    , equation_of_state_h2o_t <Number> const& eos_h2o
){
        using std::views::zip;
        auto
    r = reaction_properties_t <Number> {};
    r.h2o = eos_h2o.compute_properties_tp (T, P);
    r.reaction = { 0, 0, 0, 0, 0 };
auto vm = 0.;
    for (const auto& [mineral, data]: zip (reaction.minerals, reaction_data.minerals))
    {
            const auto
        properties = compute_properties (data, T, P);
        r.minerals.emplace_back (properties);
        r.reaction += properties * mineral.coefficient;
vm += properties.volume * mineral.coefficient;
    }
detail::debug_println ("  DV= {}  ({}) m", r.reaction.volume * 1e6, vm * 1e6);
auto vg = 0.;
    for (const auto& [gas, data]: zip (reaction.gases, reaction_data.gases))
    {
            const auto
        properties = compute_properties (data, T, P);
        r.gases.emplace_back (properties);
        r.reaction += properties * gas.coefficient;
vg += properties.volume * gas.coefficient;
    }
detail::debug_println ("  DV= {}  ({}) g", r.reaction.volume * 1e6, vg * 1e6);
auto va = 0.;
    for (const auto& [aqueous_species, data]: zip (reaction.aqueous_species, reaction_data.aqueous_species))
    {
            const auto
        properties = compute_properties (
              data
            , T
            , P
            , r.h2o
        );
        r.aqueous_species.emplace_back (properties);
        r.reaction += properties * aqueous_species.coefficient;
va += properties.volume * aqueous_species.coefficient;
    }
detail::debug_println ("  DV= {}  ({}) a", r.reaction.volume * 1e6, va * 1e6);
    r.reaction += r.h2o.molal_properties * reaction.h2o;
detail::debug_println ("  DV= {}  ({}) w", r.reaction.volume * 1e6, r.h2o.molal_properties.volume * reaction.h2o* 1e6);
    return r;
}
} // namespace calculisto::thermodynamics::hkf
