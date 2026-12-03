# Models

This document describes the models that hkf implements, how they relate to
SUPCRT92 (Johnson et al., 1992) and to the papers it is built on, and how far
hkf's results are from SUPCRT92's. Where the paper and SUPCRT92's code
disagree, hkf follows the code unless stated otherwise. Each difference is
listed with its size and cause.

Units. The database (`database_supcrt92_prons.hpp`, SUPCRT92's sprons92.dat)
is in SUPCRT92's units (cal, bar, cm3, K) without the printed scale factors:
for aqueous species, a1 = printed value × 0.1, a2 × 10², a4 × 10⁴, c2 × 10⁴,
ω × 10⁵, as SUPCRT92's `getaqs` does. Inputs (T, P) and results of
`compute_properties` are in SI (K, Pa, J/mol, J/mol/K, m3/mol); 1 cal =
4.184 J.

References

- Johnson, J. W., Oelkers, E. H. and Helgeson, H. C. (1992). SUPCRT92: a
  software package for calculating the standard molal thermodynamic
  properties of minerals, gases, aqueous species, and reactions from 1 to
  5000 bar and 0 to 1000 °C. Computers & Geosciences, 18(7), 899–947.
- Helgeson, H. C., Delany, J. M., Nesbitt, H. W. and Bird, D. K. (1978).
  Summary and critique of the thermodynamic properties of rock-forming
  minerals. American Journal of Science, 278-A.
- Shock, E. L., Oelkers, E. H., Johnson, J. W., Sverjensky, D. A. and
  Helgeson, H. C. (1992). Calculation of the thermodynamic properties of
  aqueous species at high pressures and temperatures. J. Chem. Soc., Faraday
  Trans., 88, 803–826.
- Tanger, J. C. and Helgeson, H. C. (1988). American Journal of Science, 288,
  19–98.

## How hkf was checked

SUPCRT92 1.1 was built from its original Fortran sources, with one WRITE
statement added at the end of the species loop of `aqsps` (reac92d.f). It
prints, at full precision, the water properties `aqsps` receives (density,
β, α, ∂α/∂T, Born functions Z, Q, Y, X), g and its derivatives (`gfun92`),
ω and its derivatives (`omeg92`), and V, S, Cp, H, G of each species.
SUPCRT92 was run on its 294 aqueous species, on isobars 500–5000 bar (step
500 bar) × 0–1000 °C (step 25 °C), and on its saturation curve 0–350 °C (step
10 °C; SUPCRT92 uses 1 bar below 100 °C): 131 418 species × state points.

hkf was then evaluated in two ways:

- with SUPCRT92's water properties as inputs (a `properties_h2o_t` filled
  from the dump), which compares the HKF equations alone;
- end to end, with its own water (IAPWS-95, R8-97), which adds the
  difference between the water models.

Minerals and gases were compared with SUPCRT92's printed output (one-species
"reactions") over 0–1000 °C at 500 and 5000 bar. The tests
`tests/test_aqueous_species.cpp` and `tests/test_minerals.cpp` hold a
selection of these reference values.

## Aqueous species

### Equations

Revised HKF equation of state (Tanger and Helgeson, 1988; Shock et al.,
1992), as in Johnson et al. (1992, eqs. 45 and 59–62) and SUPCRT92's
`aqsps`, with Θ = 228 K, Ψ = 2600 bar, T_r = 298.15 K, P_r = 1 bar.

With SUPCRT92's water as input, hkf and SUPCRT92 agree to machine precision
(G, H within 1e-9 cal/mol; S, Cp within 1e-12 cal/mol/K), except V (below).

Differences between the paper and SUPCRT92's code (hkf follows the code,
which is the correct one in both cases; see the comments in
`standard_properties.hpp`):

- eq. 60 prints −c1 (T − T_r); the code has +c1 (T − T_r), the integral of
  Cp = c1 + …;
- eq. 59 prints the c1 term as −c1 [T ln(T/T_r) − T − T_r]; the code has
  −c1 [T ln(T/T_r) − T + T_r].

Volume. SUPCRT92 converts cal/bar to cm3 with 41.84004 cm3 bar/cal, hkf with
41.84 (1 cal = 4.184 J): the volumes differ by 1e-6 in relative terms
(at most 0.004 cm3/mol). The same holds for minerals.

Fixed in hkf (commit "Aqueous species: fix the a3/a4 term of the
enthalpy"): the a3/a4 term of H had the factor 2/((T − Θ)(T_r − Θ)²)
instead of (2T − Θ)/(T − Θ)² (eq. 60 and the code agree). H was off by up to
17 kcal/mol (n-octane, 0 °C, 5000 bar), 2 kcal/mol for Na+, 11 kcal/mol for
SiO2,aq. G, and so log K, was not affected.

### Born coefficient ω

As in SUPCRT92's `omeg92` (Johnson et al., 1992, eqs. 55, 56, 63–65):

- charged species other than H+: r_e,ref = Z² / (ω_ref/η + Z/(3.082 + g_ref))
  with g_ref = 0 and η = 0.166027 × 10⁶ Å cal/mol; r_e = r_e,ref + |Z| g;
  ω = η (Z²/r_e − Z/(3.082 + g));
- neutral species: ω = ω_ref, constant;
- H+: ω = 0 (all its properties are zero by convention).

Identical to SUPCRT92 to machine precision.

### Reference-state Born terms

The equations contain the terms ω_ref (Z_{P_r,T_r} + 1) and ω_ref
Y_{P_r,T_r}, which cancel the solvation terms at T_r, P_r: G = ΔG°f,
H = ΔH°f and S = S° there only if Z_{P_r,T_r} and Y_{P_r,T_r} come from the
same water model as Z and Y. SUPCRT92 (distribution version) hard-codes the
values of its own model (Johnson-Norton dielectric constant): Z_{P_r,T_r} =
−0.1278034682 × 10⁻¹, Y_{P_r,T_r} = −0.5798650444 × 10⁻⁴ K⁻¹; its
development version computes them from the selected dielectric equation
(`seteps`).

hkf takes them from `properties_h2o_t::born_z_ref` and `born_y_ref`:

- `iapws_eos_t` computes them once, in its constructor, with its own
  dielectric model, and puts them in every result: the reference state is
  exact for every model;
- a `properties_h2o_t` filled by hand gets SUPCRT92's constants by default
  (this is how the tests reproduce SUPCRT92 exactly).

With SUPCRT92's constants and IAPWS water, the error at T_r, P_r, per 10⁵
cal/mol of ω_ref (PO4-3 has 5.6 × 10⁵), would be:

| Dielectric model | ε at 25 °C, 1 bar | G (cal/mol) | H (cal/mol) | S (cal/mol/K) |
|---|---|---|---|---|
| R8-97 (default) | 78.41 | −2.7 | −14 | −0.04 |
| Johnson and Norton (1991) | 78.24 | 0.02 | 0.9 | 0.003 |
| Sverjensky et al. (2014) | 81.39 | −49 | −972 | −3.1 |

These errors carry over to all temperatures and pressures.
(SUPCRT92, Johnson-Norton with its own water density, gives 78.25 at 25 °C,
1 bar.) Note that Sverjensky et al. (2014) is fitted for 100–1200 °C and
1–60 kbar: at 25 °C, 1 bar it is
outside its range.

### g function

Shock et al. (1992), as in SUPCRT92's `gShok2` (Johnson et al., 1992,
eqs. 49–52 and 66–76): g = a_g (1 − ρ)^b_g − f(P, T), with ρ in g/cm3 and
the coefficients of tables 2 and 3. f is applied for 155 ≤ T ≤ 355 °C and
P ≤ 1000 bar only. g and its derivatives are 0 for ρ ≥ 1 g/cm3.

With SUPCRT92's densities, hkf's g, ∂g/∂P, ∂g/∂T and ∂²g/∂T² agree with
SUPCRT92 within 3e-8 in relative terms. The difference is inside the region
of f only: `gShok2` writes the exponents 4.8, 3.8 and 2.8 of f as single
precision constants (4.8 is 4.800000190734863…).

Behaviour at the edges of the model:

- f is discontinuous at 355 °C for P < 1000 bar (in the paper and in
  SUPCRT92 too), so g, and the properties of charged species, jump there.
- SUPCRT92 sets g to 0 above 1000 °C or 5000 bar. hkf doesn't.
- hkf computes everywhere and flags nothing. SUPCRT92 doesn't report
  results outside the range of the equations (`blanks`, rep92d.f):
  - charged species: none where ρ < 0.35 g/cm3, nor where P < 500 bar
    and 350 < T < 400 °C; only G where P < 1000 bar and T > 350 °C;
  - neutral species: none where ρ < 0.05 g/cm3.
  A client should apply these limits itself.

### Water: IAPWS against SUPCRT92

SUPCRT92 computes water with the Haar-Gallagher-Kell (1984) equation of
state and the Johnson-Norton (1991) dielectric constant. hkf uses IAPWS-95
(R6-95) and, by default, R8-97 (or Sverjensky et al., 2014, Johnson and
Norton, 1991, SUPCRT92's own dielectric constant, or Uematsu and Franck, 1980,
all evaluated here with the IAPWS-95 density). This difference is expected: it is quantified here, not
corrected.

At the same T and P (IAPWS liquid density):

| T (°C) | P (bar) | ρ IAPWS / SUPCRT92 (g/cm3) | ε R8-97 / J-N | g IAPWS / SUPCRT92 (Å) |
|---|---|---|---|---|
| 25 | 1 | 0.99705 / 0.99706 | 78.41 / 78.25 | ≈ 0 / ≈ 0 |
| 300 | 85.8 (sat.) | 0.7121 / 0.7124 | 20.13 / 20.41 | −3.547e-3 / −3.523e-3 |
| 350 | 165.2 (sat.) | 0.5746 / 0.5747 | 13.04 / 13.35 | −1.922e-2 / −1.921e-2 |
| 300 | 500 | 0.7765 / 0.7766 | 22.95 / 23.19 | −1.687e-3 / −1.681e-3 |
| 500 | 1000 | 0.5283 / 0.5282 | 8.96 / 9.25 | −4.270e-2 / −4.272e-2 |
| 1000 | 500 | 0.0874 / 0.0871 | 1.35 / 1.43 | −1.365 / −1.368 |
| 1000 | 5000 | 0.6005 / 0.6092 | 6.66 / 6.93 | −1.771e-3 / −1.482e-3 |

The Born functions Q, Y, X differ by a few % to ~15 % in the liquid (more for
X near 0 °C and near the critical point). The densities differ by up to
~1.5 % at 5000 bar.

End-to-end difference in log K of single species (hkf with IAPWS-95 and
R8-97 minus SUPCRT92), inside SUPCRT92's range of validity, worst species
(PO4-3 for charged species, octene/octyne for neutral species):

| T (°C) | Charged | Neutral |
|---|---|---|
| 0–100 | 0.12 | 0.02 |
| 100–200 | 0.09 | 0.02 |
| 200–300 | 0.12 | 0.02 |
| 300–400 | 0.33 | 0.06 |
| 400–600 | 1.7 | 0.7 |
| 600–1000 | 4.7 | 1.3 |

The largest differences are at low density (ρ ≈ 0.35 g/cm3 for charged
species, ≈ 0.16 g/cm3 for neutral ones), where ε differs most. Common ions
(small ω) differ much less than PO4-3.

## Minerals

As SUPCRT92's `minspc` and its subroutines (reac92d.f): `getphr` (phase
region at P, T, with transition temperatures depending on pressure through
dP/dT), `getCpr` and `Cptrms` (heat capacity integrated segment by segment
at 1 bar), `Vterms` (volume terms across pressure-dependent phase
boundaries), `pttrms` (transition terms) and `quartz` (Helgeson et al.,
1978, eqs. 109–115, for quartz and coesite).

- T_max only limits the validity of the Maier-Kelley coefficients: like
  SUPCRT92, hkf integrates Cp beyond it and doesn't warn.
- All 133 minerals with data agree with SUPCRT92 within 1 cal/mol over
  0–1000 °C at 500 and 5000 bar (antigorite: 8 cal/mol at 5000 bar, from
  41.84004 against 41.84).
- Missing values (999999) of ΔG°f, ΔH°f and the transition data are set to
  0, as SUPCRT92 does.

### Transitions crossed back by compression (open point)

Ferrosilite, enstatite and quartz have dP/dT ≠ 0 (Clapeyron slopes
consistent with their ΔH_t, ΔV_t). Above T_t at P_r, a high enough pressure
brings back the low-temperature phase. In that region:

- Johnson et al. (1992, eqs. 78–80) sum the transition terms over φ_T, the
  transitions crossed when heating at P_r;
- SUPCRT92's `pttrms` sums over the transitions of the phase region at P, T.

hkf follows the code. The difference reaches 43 cal/mol in G (quartz,
700 °C, 4850 bar), 0.01 in log K.

Analysis (checked numerically, with the data's Clapeyron slopes):

- With the code's terms, G jumps across the equilibrium phase boundary by
  ΔH_t (1 − T/T_t): 42.8 cal/mol for quartz at 700 °C, 3.3 for ferrosilite
  at 450 K, 0.37 for enstatite at 905 K. For ferrosilite and enstatite,
  S ≠ −∂G/∂T by ΔH_t/T_t.
- G of the paper (eq. 78) is continuous: it is the right one.
- S of the code is −∂G/∂T of the paper's G: it is the right one. Eq. 80
  adds ΔH_t/T_t, but misses the term ΔV_t dP_t/dT = ΔS_t that comes from the
  temperature dependence of P_t,T in the φ_P volume integral of eq. 78.
- H: neither is right; the consistent value is the code's
  + ΔH_t (1 − T/T_t), i.e. the paper's − T ΔH_t/T_t.

With G from eq. 78, S from the code (plus `Sstar` for quartz, below) and H
corrected as above, G is continuous at the boundary, S and H jump by −ΔS_t
and −T ΔS_t as at a first-order transition, and S = −∂G/∂T, H = G + TS
everywhere. hkf keeps SUPCRT92's behaviour until this is decided; the
change would be up to 43 cal/mol in G and, for quartz, 290 cal/mol in H.

Quartz. Helgeson et al. (1978) eq. 111 gives G(P, T) − G(P_r, T) starting
from β-quartz at P_r, T, i.e. including the transition crossed at P_r (the
paper's φ_T). Differentiating eq. 111 with respect to T gives eq. 114 plus
−k ΔV_t = −ΔS_t, from P* = P_r + k (T − T_t). SUPCRT92's `quartz` adds this
term (`Sstar` = −0.342 cal/mol/K) when α-quartz is stable above T_t. `Sstar`
is therefore needed in either convention and does not compensate the
difference above. With `pttrms`, the S of α-quartz above 848 K lacks
ΔS_t, and its jump at the boundary is −2 ΔS_t.

## Gases

As SUPCRT92's `gases`: Maier-Kelley heat capacity integrated from T_r to T,
beyond T_max too. In the standard state convention, the properties of gases
don't depend on pressure. hkf adds V° (P − P_r) to G and H, but V° = 0 for
every gas of sprons92.dat, so the results are the same.

Exception: SUPCRT92 computes STEAM (H2O,g) from its water equation of state
above 99.63 °C; hkf uses the Maier-Kelley coefficients.
