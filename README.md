# meta-vlm

Tapered wings aerodynamic load analysis automation with VLM and metamodelling.

`meta-vlm` automates the preparation of datasets for building
**metamodels** of spanwise aerodynamic load distributions of tapered/swept
wings. It computes the spanwise distributions with the Vortex Lattice Method
(VLM) over a sweep of angles of attack, and normalizes them so that the
angle of attack is excluded from the input variables: each normalized
coefficient depends only on the spanwise station and the wing geometry,
while its dependence on the angle of attack is restored analytically.

The metamodels themselves are not fitted here. The normalized datasets are
uploaded to the SplineCloud repository
[nomad-vagabond/meta-vlm](https://splinecloud.com/repository/nomad-vagabond/meta-vlm/),
where they are fitted with spline surfaces and lofted into spline volumes.
The methodology is described in the wiki section of that repository.

The pipeline has three stages:

1. **VLM analysis** — build a tapered/swept wing from a NACA airfoil and a
   few geometric parameters, solve it with
   [AeroSandbox](https://github.com/peterdsharpe/AeroSandbox)'s Vortex
   Lattice Method, and extract spanwise `Cl`, `Cd`, `Cs` and circulation
   (`Γ`) distributions.
2. **Normalization** — take an angle-of-attack sweep of those spanwise
   distributions for one wing and normalize it into alpha-independent
   coefficients (`clg*`, `cdi*`) that collapse the sweep onto a single
   curve. For cambered airfoils this also involves finding the per-station
   parameters (`alpha_zero_lift`, `alpha_min_drag`, `cd_min`) from
   polynomial fits of each station's `clg(α)` and `cdi(α)`. Together they
   are what is needed to restore the original coefficients at any angle of
   attack. These shifts "de-camber" the results, so the symmetric-airfoil
   `clg*` and `cdi*` can also be used to predict cambered-airfoil
   coefficients. The aerodynamic lift coefficient needs no normalization
   of its own: it follows analytically from the other two,
   `cla = clg - cdi·tan(α)` (see [Background](#background) for both).
3. **Export** — write the results out as CSVs and, optionally, bundle the
   normalized tables into Excel workbooks for inspection or downstream use.

The metamodels fitted on SplineCloud from these datasets can be loaded
and evaluated directly, without re-running any of the pipeline stages — see
[Reusing meta-models from SplineCloud](#5-reuse-published-meta-models-from-splinecloud).

## Contents

| File | Purpose |
|---|---|
| [`wing_vlm_analysis.py`](wing_vlm_analysis.py) | Core `WingAnalysis` class: builds a tapered/swept wing, runs the VLM, computes spanwise `Cl`/`Cd`/`Cs`/`Γ` distributions, exports them to CSV, and plots results (distributions, panel mesh, induced velocity fields). |
| [`run_vlm_analysis.py`](run_vlm_analysis.py) | `WingAnalysisManager`: runs single-variable parameter sweeps (aspect ratio, taper ratio, sweep angle, or angle of attack) over `WingAnalysis`, then exports and plots the grouped sweep results. |
| [`normalize_coefficients.py`](normalize_coefficients.py) | Applies the normalization models that collapse a wing's circulation-based `Cl(α)` and induced `Cd(α)` spanwise sweep data into dimensionless, angle-of-attack-independent coefficients, for both symmetric and cambered airfoils, and restores `clg`, `cdi` and `cla` from them. |
| [`export_coeff_spreadsheets.py`](export_coeff_spreadsheets.py) | Bundles the normalized coefficient CSVs into Excel workbooks — one workbook per (airfoil, aspect ratio), one sheet per taper ratio. |
| [`Normalize Coefficients.ipynb`](Normalize%20Coefficients.ipynb) | Notebook containing the derivation, exploration, and validation plots behind the normalization models implemented in `normalize_coefficients.py`, including the restoration of `cla` from `clg` and `cdi`. |
| [`Test Meta Models.ipynb`](Test%20Meta%20Models.ipynb) | Loads the published SplineCloud metamodels, reconstructs `cla`/`cdi` spanwise distributions from them, and validates the predictions against both the training data and held-out (AR, TR) combinations. |
| [`Viscous Correction.ipynb`](Viscous%20Correction.ipynb) | Combines the published metamodels with XFOIL polars of the airfoil to account for viscosity at a given root chord and flight speed, and compares the viscous spanwise lift and total drag of several wings with the inviscid VLM `cla`/`cdi`. The methodology is described in [`docs/viscous_coupling.md`](docs/viscous_coupling.md). |

## How it fits together

```
WingAnalysis / WingAnalysisManager      normalize_coefficients.py        export_coeff_spreadsheets.py
      (wing_vlm_analysis.py,                    │                                  │
       run_vlm_analysis.py)                     │                                  │
            │                                    │                                  │
   solve VLM, sweep α (or AR/taper/sweep)        │                                  │
            │                                    │                                  │
            ▼                                    ▼                                  ▼
 output/vlm/{airfoil}/AR=.../TR=...   output/meta/{airfoil}/AR=.../TR=...   output/meta/{airfoil}/AR=.../*.xlsx
   cl/cd/gamma/clg(eta, alpha).csv              {..}_norm.csv                  one workbook per airfoil+AR
```

Each stage reads the previous stage's CSV output from disk (grouped by
airfoil name → aspect ratio → taper ratio), so the three scripts can be run
independently as long as the expected files exist under `output/`.

## Requirements

```
pip install aerosandbox matplotlib pandas numpy scipy openpyxl
```

- [AeroSandbox](https://github.com/peterdsharpe/AeroSandbox) — VLM solver and airfoil/geometry definitions
- `numpy`, `scipy` — numerics, curve fitting, root finding
- `pandas` — tabular data handling and CSV/Excel I/O
- `matplotlib` — spanwise distribution, panel-mesh, and velocity-field plots
- `openpyxl` — Excel workbook export
- `plotly` (optional) — interactive 3D panel-mesh viewer via `WingAnalysis.show_panels_plotly()`
- [`splinecloud`](https://pypi.org/project/splinecloud/) (optional) — SplineCloud client, only needed to reuse the
  published metamodels, see [Reusing meta-models from SplineCloud](#5-reuse-published-meta-models-from-splinecloud)

## Usage

### 1. Analyze a single wing

```python
from wing_vlm_analysis import WingAnalysis

wing = WingAnalysis(
    airfoil_name="naca2412",
    aspect_ratio=8.0,
    taper_ratio=0.4,
    sweep_c4_deg=0.0,
    alpha_deg=5.0,
)
wing.run(velocity=50.0, rho=1.225)

wing.plot_cl_distribution()
wing.plot_cd_distribution()
wing.export_cl_distribution()
wing.export_cd_distribution()
```

### 2. Sweep a parameter and export results

```python
from run_vlm_analysis import WingAnalysisManager
import numpy as np

mgr = WingAnalysisManager(
    "naca2412",
    aspect_ratio=8.0, taper_ratio=0.4, sweep_c4_deg=0.0, alpha_deg=3.0,
    velocity=50.0, rho=1.225, n_span=80, n_chord=24,
)
mgr.sweep("alpha_deg", np.arange(-20, 22, 2))
cl_path, cd_path, gamma_path, clg_path = mgr.export()
mgr.plot()
```

Running `run_vlm_analysis.py` directly (`python run_vlm_analysis.py`) performs
exactly this: an angle-of-attack sweep for a NACA 2412 wing (AR=8, taper=0.4,
no sweep), exporting spanwise `Cl`, `Cd`, `Γ` and `clg` tables to
`output/vlm/` and plotting the overlaid results.

### 3. Normalize the coefficients

```python
from normalize_coefficients import normalize_wing_coefficients, export_normalized_coefficients, restore_coefficients

norm_df = normalize_wing_coefficients("naca2412", aspect_ratio=8, taper_ratio=0.2, sweep_c4_deg=0, alpha_deg=6)
export_normalized_coefficients(norm_df, "naca2412", 8, 0.2, 0, 6)

# restore spanwise clg, cdi and cla at any angle of attack
restored = restore_coefficients(norm_df, alpha_deg=10)  # columns "clg", "cdi", "cla", indexed by eta
```

`norm_df` is indexed by `eta` and holds the columns `clg*`, `cdi*`,
`alpha_zero_lift`, `alpha_min_drag` and `cd_min` (the last three are zero for
a symmetric airfoil). This requires that step 2 has already produced an `alpha_deg` sweep for the
requested (airfoil, aspect ratio, taper ratio, sweep) combination under
`output/vlm/`. Running `normalize_coefficients.py` directly repeats this for
both a cambered (`naca2412`) and a symmetric (`naca0009`) airfoil.

### 4. Bundle normalized results into spreadsheets

```python
from export_coeff_spreadsheets import export_normalized_spreadsheets

export_normalized_spreadsheets("naca2412")
```

Running `export_coeff_spreadsheets.py` directly does this for both
`naca2412` and `naca0009`, producing one `.xlsx` workbook per aspect ratio
(one sheet per taper ratio found on disk).

### 5. Reuse published meta-models from SplineCloud

The normalized tables are uploaded to
[SplineCloud](https://splinecloud.com/repository/nomad-vagabond/meta-vlm/),
where they are fitted with 2D spline surfaces — one per aspect ratio, each
parameterized over `(eta, TR)` — which are lofted into a single 3D spline
volume over `(eta, TR, AR)`. The result is a small, versioned metamodel that
anyone can load and evaluate directly, without re-running the VLM pipeline.

![Normalized coefficient spline volumes published to SplineCloud](img/3Dmodels.png)

*The five spline volumes over `(eta, TR, AR)` behind the cambered-airfoil
(NACA 2412) metamodel, as published on SplineCloud, shown as `(eta, TR)`
slices at AR=9: `cdi*` and `clg*` are built from the symmetric airfoil
(NACA 0009) and reused through de-cambering, while `alpha_zero_lift`,
`alpha_min_drag` and `cd_min` come from NACA 2412. `cla` is restored from
them analytically.*

```bash
pip install splinecloud
```

```python
import numpy as np
from splinecloud import load_model

# spline volumes (eta, TR, AR) -> value, published on SplineCloud
clg_norm = load_model("hsf_BDlTr8QPDkB4", extrapolate="polynomial")         # clg*
cdi_norm = load_model("hsf_HqJ7e1yED0T5", extrapolate="polynomial")         # cdi*
alpha_zero_lift = load_model("hsf_fUU3h28Ri0c8", extrapolate="polynomial")  # [deg]
alpha_min_drag = load_model("hsf_ImFDxUGZ8oPL", extrapolate="polynomial")   # [deg]
cd_min = load_model("hsf_0PnX3wxTM5YE", extrapolate="polynomial")

def predict(alpha_deg, eta, TR, AR):
    """Reconstruct the spanwise clg, cdi and cla of a NACA 2412 wing from the published metamodel."""
    alpha = np.radians(alpha_deg)
    alpha_0 = np.radians(alpha_zero_lift(eta, TR, AR))
    alpha_md = np.radians(alpha_min_drag(eta, TR, AR))

    clg = 2 * np.pi * clg_norm(eta, TR, AR) * np.sin(alpha - alpha_0)
    cdi = cd_min(eta, TR, AR) + cdi_norm(eta, TR, AR) * np.cos(alpha - alpha_md) * (np.sin(alpha) - np.sin(alpha_md))**2
    cla = clg - cdi * np.tan(alpha)
    return clg, cdi, cla

# spanwise distributions for an AR=9, TR=0.3 wing at alpha=6deg — AR and TR fall
# between the training datasets used to build the meta-model, so this is an
# interpolated prediction
etas = np.linspace(0.05, 0.95, 10)
clg_pred, cdi_pred, cla_pred = predict(6.0, etas, 0.3, 9)
```

See [`Test Meta Models.ipynb`](Test%20Meta%20Models.ipynb) for the full lift
and drag reconstruction, plus validation against both the training data and
held-out (AR, TR) test cases. To add viscous effects (profile drag, Reynolds
number, nonlinear lift) for a wing of a given size and speed, see
[`Viscous Correction.ipynb`](Viscous%20Correction.ipynb).

## Output layout

All scripts write into an `output/` directory (created automatically),
organized by airfoil → aspect ratio → taper ratio:

```
output/
├── vlm/
│   └── {airfoil}/AR={AR}/TR={TR}/
│       ├── {airfoil}_AR{AR}_taper{TR}_sweep{SW}_alpha{α}_cl.csv
│       ├── {airfoil}_AR{AR}_taper{TR}_sweep{SW}_alpha{α}_cd.csv
│       ├── {airfoil}_AR{AR}_taper{TR}_sweep{SW}_alpha{α}_gamma.csv
│       ├── {airfoil}_AR{AR}_taper{TR}_sweep{SW}_alpha{α}_clg.csv
│       └── {airfoil}_{fixed params}_{cl|cd|gamma|clg}(eta, {swept var}).csv   # sweep tables
└── meta/
    └── {airfoil}/AR={AR}/
        ├── {airfoil}_AR{AR}_norm.xlsx             # one sheet per taper ratio
        └── TR={TR}/
            └── {airfoil}_AR{AR}_taper{TR}_sweep{SW}_alpha{α}_norm.csv   # clg*, cdi*, alpha_zero_lift, alpha_min_drag, cd_min
```

## Background

The wing is modeled as a single-section tapered/swept half-wing (mirrored to
a symmetric full wing) using AeroSandbox's `VortexLatticeMethod`. Spanwise
strip forces are aggregated from the chordwise panels at each spanwise
station, and local circulation `Γ(y)` is recovered via the Kutta–Joukowski
relation. The normalization stage applies, per wing, a lifting-line-inspired
model that divides out the `sin(α)`/`cos(α)` dependence (and, for cambered
airfoils, the spanwise-varying zero-lift angle and minimum-drag angle) so
that the spanwise circulation-derived lift `clg` and induced drag `cdi`
distributions collapse onto dimensionless curves (`clg*`, `cdi*`) that are
largely independent of angle of attack:

```
clg* = clg / (2π·sin(α − α0))
cdi* = (cdi − cd_min) / (cos(α − α_md)·(sin α − sin α_md)²)
```

The shifts by `α0`, `α_md` and `cd_min` act as a **de-cambering** of the
cambered-airfoil results: once they are removed, the normalized curves of a
cambered wing nearly coincide with those of the same wing with a symmetric
airfoil. So `clg*` and `cdi*` obtained from symmetric-airfoil results can be
used, together with the cambered wing's own `α0(η)`, `α_md(η)` and
`cd_min(η)`, to predict its `clg` and `cdi`. For the studied NACA 0009 /
NACA 2412 wings the symmetric and cambered `clg*` agree within ~1% (`cdi*`
within ~2%) for `η < 0.9`; the difference grows only at the outermost
stations near the tip. Restored over `α ∈ [−8°, 8°]`, this gives a relative
RMS error of 0.2–1% for `clg` and `cla`, and 1–2.6% for `cdi`. See sections
3.3, 3.4 and 3.7 of `Normalize Coefficients.ipynb`.

The aerodynamic lift coefficient `cla` (lift from the panel forces, in wind
axes) is not normalized separately, because it is related to the other two
analytically:

```
cla = clg − cdi·tan(α)
```

In the VLM the force on each panel is `F = ρ·γ·(V × l)`. The freestream part
of `V` gives a force `ρ·V∞·Γ` normal to the flow, i.e. `clg`, with no drag. The
induced velocity (downwash) is normal to the wing plane, so its part of the
force points along the chord; projected onto the wind axes it gives the
induced drag `Di` and a lift reduction `ΔL = −Di·tan(α)`. For a symmetric
airfoil the vortex lattice and its wake lie in one plane and the relation is
exact (`cla = 2π·clg*·sin α − cdi*·sin³α`). For a cambered airfoil the
in-plane components of the induced velocity add a small term, which keeps
the error below ~0.2% of max `cla` for the studied wings. This replaces the
empirical `k_alpha` correction used by the first version of the metamodel,
and is considerably more accurate. See `Normalize Coefficients.ipynb` for
the full derivation and validation against the raw VLM sweep data.

## License

[MIT](LICENSE)
