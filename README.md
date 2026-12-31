# Generalized Cubic EOS Database

This repository contains optimized equation of state (EOS) constants and alpha function parameters associated with the study *A unified coefficient-based six-parameter cubic equation of state framework for pure fluids and mixtures*, by Allan Paolo L. Almajose, De La Salle University. The initial study considers 19 distinct EOS configurations and 100 representative compounds, with evaluation of five binary mixtures.

The database is maintained as an evolving research resource. Cite the Zenodo DOI corresponding to the specific archived version used in a study.

## 1. Files and compound identification

| File | Description |
|---|---|
| `eos_constants.mat` | Optimized EOS constants and the associated fitted Soave alpha function parameters. |
| `alpha_constants.mat` | EOS constants and optimized Mathias–Copeman (MC) and three-parameter Twu (TWU3P) alpha function parameters. The EOS constants are held fixed during this regression. |
| `compound_index.csv` | Mapping between MATLAB row numbers, compound names, and CAS Registry Numbers (CASN) for the 100 compounds in the study. |
| `binary_constants.mat` (if included) | Fitted binary interaction parameters for the van der Waals one-fluid and extended Mathias–Klotz–Prausnitz mixing rules. |

Each pure component result matrix contains a row at the original compound index (MATLAB uses one-based indexing). The matrix position is the compound ID; there is no compound ID column within the pure component matrices. For example, row 7 is methanol (CASN 67-56-1), row 8 is ethanol (64-17-5), and row 64 is water (7732-18-5).

The working database allocates 1,133 rows. Rows 1–100 correspond to the compounds examined in the manuscript and are identified in `compound_index.csv`. Rows beyond 100 are outside the scope of the reported study; some may contain results from other calculations. Do not interpret these rows without a corresponding compound index. Unprocessed rows generally contain zeros. Failed or unavailable results may contain NaN values. A zero in an inactive EOS parameter column is legitimate and does not on its own indicate a failed fit.

## 2. Pure component matrix names

The MAT files contain separate numeric matrices. The two scalar variables `CPL_schema_version` and `F_schema_version` are format markers, not result matrices. The layout documented here corresponds to `CPL_schema_version = 1` and `F_schema_version = 2`.

File `eos_constants.mat` uses keys of the form:

```text
SOAVE_k_<15 coefficients>
```

File `alpha_constants.mat` uses keys of the form:

```text
MC_TABLE_FMINCON_k_<15 coefficients>
TWU3P_TABLE_FMINCON_k_<15 coefficients>
```

- `SOAVE`, `MC` and `TWU3P` identify the alpha function.
- `TABLE` denotes constants retrieved from the optimized pure component EOS database.
- `FMINCON` denotes constrained parameter regression.
- `k_` is followed by the 15 EOS structure coefficients, separated by underscores. A negative sign is encoded as `m` and a decimal point as `p` (e.g., `m2` means −2, `2p5` means 2.5).

For example, `TWU3P_TABLE_FMINCON_k_0_4_0_0_0_m2_0_0_0_0_0_0_0_0_0` identifies the conventional Almajose–Dalida EOS with its three-parameter Twu alpha function.

The 15 entries of the coefficient vector correspond to the following terms of the EOS:

| Coefficient | Term |
|---|---|
| k1 | bV |
| k2 | cV |
| k3 | dV |
| k4 | eV |
| k5 | b² |
| k6 | c² |
| k7 | d² |
| k8 | e² |
| k9 | bc |
| k10 | bd |
| k11 | be |
| k12 | cd |
| k13 | ce |
| k14 | de |
| k15 | σ (repulsion switch: 0 = conventional; 1 = Ghoderao type) |

All entries are dimensionless. The first 14 coefficients define the attractive denominator, π(V) = V² + k1·bV + k2·cV + k3·dV + k4·eV + k5·b² + k6·c² + k7·d² + k8·e² + k9·bc + k10·bd + k11·be + k12·cd + k13·ce + k14·de. The fifteenth coefficient is the repulsion switch and is not part of the attractive denominator.

The EOS configurations retained in the study are specified below. Append the value of σ (0 or 1, as listed) to the 14 entries to form the full key.

| EOS | First 14 coefficients (k1 to k14) | σ evaluated |
|---|---|---|
| SRK | `1_0_0_0_0_0_0_0_0_0_0_0_0_0` | 0, 1 |
| PR | `2_0_0_0_m1_0_0_0_0_0_0_0_0_0` | 0, 1 |
| TST | `2p5_0_0_0_m1p5_0_0_0_0_0_0_0_0_0` | 0, 1 |
| PT | `1_1_0_0_0_0_0_0_m1_0_0_0_0_0` | 0, 1 |
| CEH | `1_1_0_0_m1_0_0_0_m1_0_0_0_0_0` | 0, 1 |
| ER | `0_2_0_0_0_m1_0_0_0_0_0_0_0_0` | 0, 1 |
| TCC | `4_1_0_0_0_0_0_0_1_0_0_0_0_0` | 0, 1 |
| AD | `0_4_0_0_0_m2_0_0_0_0_0_0_0_0` | 0, 1 |
| GDN4 | `0_1_1_0_0_0_0_0_0_0_0_m1_0_0` | 0 |
| ALS | `0_m1_1_0_0_0_0_0_0_0_0_m1_0_0` | 0 |
| GDN5 | `0_1_1_0_0_0_0_0_0_0_0_1_0_0` | 1 |

The stored matrices can additionally contain GDN5 with σ = 0 and ALS with σ = 1. As discussed in the manuscript, these are equivalent structural parameterizations of ALS with σ = 0 and GDN5 with σ = 1, respectively, and are excluded from the count of 19 distinct configurations. Separate nonlinear fits need not give identical numerical estimates.

## 3. Pure component matrix columns

The number of alpha function parameters determines the column count. Soave uses one parameter (17 columns); MC and TWU3P use three parameters (19 columns).

| Soave column | MC/TWU3P column | Symbol | Definition | Unit |
|---:|---:|---|---|---|
| 1 | 1 | ΩA | Dimensionless critical attraction constant | — |
| 2 | 2 | ΩB | Dimensionless covolume constant | — |
| 3 | 3 | ΩC | Dimensionless volume parameter c | — |
| 4 | 4 | ΩD | Dimensionless volume parameter d | — |
| 5 | 5 | ΩE | Dimensionless volume parameter e | — |
| 6 | 6 | ΩF | Dimensionless repulsive volume parameter f; zero for σ = 0 | — |
| 7 | 7 | τ1 | First alpha function parameter | — |
| — | 8 | τ2 | Second alpha function parameter | — |
| — | 9 | τ3 | Third alpha function parameter | — |
| 8 | 10 | ZM | EOS critical compressibility factor from the model's critical conditions | — |
| 9 | 11 | TC | Reference critical temperature | K |
| 10 | 12 | PC | Reference critical pressure | bar |
| 11 | 13 | ZC | Reference critical compressibility factor | — |
| 12 | 14 | ω | Reference acentric factor | — |
| 13 | 15 | OF | Combined property objective for the compound | % |
| 14 | 16 | %ΔPAVE | Percent absolute average deviation of vapor pressure | % |
| 15 | 17 | %ΔVAVE | Percent absolute average deviation of saturated liquid molar volume | % |
| 16 | 18 | %ΔHV,AVE | Percent absolute average deviation of vaporization enthalpy | % |
| 17 | 19 | %ΔCPL,AVE | Percent absolute average deviation of saturated liquid isobaric heat capacity | % |

A dash in the unit column denotes a dimensionless quantity; a dash in a column number indicates that the parameter is absent from the specified model.

For the reported Soave regression, OF is the square root of the sum of the squared vapor pressure and saturated liquid volume deviations. For the MC and TWU3P regression, OF is the square root of the sum of the squared vapor pressure and vaporization enthalpy deviations. Other property deviations are reported separately; they are not necessarily included in the fitted objective.

The dimensional EOS parameters are obtained from the stored constants as follows (use a consistent system of units):

- a(T) = ΩA R² TC² α(T) / PC
- b = ΩB R TC / PC
- c = ΩC R TC / PC
- d = ΩD R TC / PC
- e = ΩE R TC / PC
- f = ΩF R TC / PC

For PC in bar and molar volume in cm³/mol, use R = 83.14459848 cm³·bar/(mol·K). The stored constants and alpha function coefficients are dimensionless.

The alpha functions use TR = T/TC:

- SOAVE: α(TR) = [1 + τ1(1 − √TR)]².
- MC: α(TR) = [1 + τ1(1 − √TR) + τ2(1 − √TR)² + τ3(1 − √TR)³]². The full polynomial is used for the reported MC function.
- TWU3P: α(TR) = TR^(τ3(τ2 − 1)) exp[τ1(1 − TR^(τ2τ3))].

For any later matrix containing n alpha parameters, the general column count is 16+n. The six EOS constants occupy columns 1–6; alpha parameters occupy columns 7 through 6+n; ZM, TC, PC, ZC, ω, and the five error values follow in the order specified above.

## 4. Binary interaction parameter matrices (if provided)

The binary database format uses one matrix per EOS, alpha function, and fitted mixing rule. Example variable name:

```text
TWU3P_TABLE_FMINCON_MKP3P_k_0_4_0_0_0_m2_0_0_0_0_0_0_0_0_0
```

`VDW1F` identifies the van der Waals one-fluid rule and `MKP3P` the three-parameter extension of the Mathias–Klotz–Prausnitz rule. The HVOS approach with modified UNIFAC does not require fitted EOS binary interaction parameters and therefore has no corresponding fitted BIP matrix.

| Column | Field | Description | Unit |
|---:|---|---|---|
| 1 | id1 | First component ID (from compound index) | — |
| 2 | id2 | Second component ID (from compound index) | — |
| 3 | k12 | Symmetric binary interaction parameter | — |
| 4 | L12 | Antisymmetric cubic correction parameter | — |
| 5 | Q12 | Antisymmetric quintic correction parameter | — |
| 6 | OF | Regression objective based on relative pressure or temperature and absolute vapor composition deviations | — |
| 7 | %ΔPAVE | Percent absolute average deviation of bubble pressure | % |
| 8 | %ΔTAVE | Percent absolute average deviation of bubble temperature | % |
| 9 | ΔyAVE | Absolute average deviation of vapor composition | percentage points |
| 10 | N | Number of interior experimental composition points in the regression | — |
| 11 | N_ok | Number of these points with converged numerical solutions | — |
| 12 | exitflag | Optimization exit flag | — |
| 13 | %ΔVᴸAVE | Percent absolute average deviation of saturated liquid molar volume, if available | % |
| 14 | %ΔVⱽAVE | Percent absolute average deviation of saturated vapor molar volume, if available | % |

The component IDs are ordered as id1 < id2. The stored k12 is equal to k21; L21 = −L12 and Q21 = −Q12. All diagonal interaction parameters are zero. For VDW1F, L12 = Q12 = 0. The stored L12 and Q12 are the coefficients used directly in the respective correction expressions, not their third or fifth powers. Their sign must be reversed if the component order is reversed.

The structural coefficient denoted k12 within the 15-element EOS key is separate from the binary interaction parameter in column 3.

The stored fit statistics describe regression at the interior compositions, not necessarily the independently audited deviations reported in the final manuscript. N_ok records numerical convergence, not phase stability. A NaN in an optional property deviation column denotes an unavailable or inapplicable value.

## Academic website

https://www.alalmajose-che.com/equation-of-state-modelling-laboratory
