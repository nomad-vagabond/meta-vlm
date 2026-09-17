# meta-vlm

Tapered wings aerodynamic load analysis automation with VLM and metamodelling.

`meta-vlm` automates the process of computing spanwise aerodynamic load
distributions for tapered/swept wings using the Vortex Lattice Method (VLM),
then fits compact, dimensionless **metamodels** (normalized coefficient
correlations) that reconstruct those spanwise distributions for arbitrary
angles of attack without re-running the solver.

The pipeline has three stages:

1. **VLM analysis** — build a tapered/swept wing from a NACA airfoil and a
   few geometric parameters, solve it with
   [AeroSandbox](https://github.com/peterdsharpe/AeroSandbox)'s Vortex
   Lattice Method, and extract spanwise `Cl`, `Cd`, `Cs` and circulation
   (`Γ`) distributions.
2. **Normalization** — take an angle-of-attack sweep of those spanwise
   distributions for one wing and fit a normalized, alpha-independent
   representation (`cla*`, `clg*`, `cdi*`) that collapses the sweep onto a
   single curve, along with the few scalar/per-station parameters
   (`k_alpha`, `alpha_zero_lift`, `alpha_min_drag`, `cd_min`) needed to
   reconstruct the original coefficients at any angle of attack.
3. **Export** — write the results out as CSVs and, optionally, bundle the
   normalized tables into Excel workbooks for inspection or downstream use.

The normalized tables are also published as reusable spline surfaces on
[SplineCloud](https://splinecloud.com/repository/nomad-vagabond/meta-vlm/),
so the fitted metamodels can be loaded and evaluated directly, without
re-running any of the pipeline stages — see
[Reusing meta-models from SplineCloud](#reusing-meta-models-from-splinecloud).

## Contents

| File | Purpose |
|---|---|
| [`wing_vlm_analysis.py`](wing_vlm_analysis.py) | Core `WingAnalysis` class: builds a tapered/swept wing, runs the VLM, computes spanwise `Cl`/`Cd`/`Cs`/`Γ` distributions, exports them to CSV, and plots results (distributions, panel mesh, induced velocity fields). |
| [`run_vlm_analysis.py`](run_vlm_analysis.py) | `WingAnalysisManager`: runs single-variable parameter sweeps (aspect ratio, taper ratio, sweep angle, or angle of attack) over `WingAnalysis`, then exports and plots the grouped sweep results. |
| [`normalize_coefficients.py`](normalize_coefficients.py) | Fits the normalization models that collapse a wing's `Cl(α)`/`Cd(α)`/`Γ(α)` spanwise sweep data into dimensionless, angle-of-attack-independent coefficients, for both symmetric and cambered airfoils. |
| [`export_coeff_spreadsheets.py`](export_coeff_spreadsheets.py) | Bundles the normalized coefficient CSVs into Excel workbooks — one workbook per (airfoil, aspect ratio), one sheet per taper ratio. |
| [`Normalize Coefficients.ipynb`](Normalize%20Coefficients.ipynb) | Notebook containing the derivation, exploration, and validation plots behind the normalization models implemented in `normalize_coefficients.py`. |
| [`Test Meta Models.ipynb`](Test%20Meta%20Models.ipynb) | Loads the published SplineCloud metamodels, reconstructs `Cl`/`Cd` spanwise distributions from them, and validates the predictions against both the training data and held-out (AR, TR) combinations. |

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
   cl/cd/gamma/clg(eta, alpha).csv         {..}_norm.csv, k_alpha.csv         one workbook per airfoil+AR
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
- [`splinecloud-scipy`](https://pypi.org/project/splinecloud-scipy/) (optional) — only needed to reuse the
  published metamodels, see [Reusing meta-models from SplineCloud](#reusing-meta-models-from-splinecloud)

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
from normalize_coefficients import normalize_wing_coefficients, export_normalized_coefficients, export_k_alpha

norm_df, k_alpha = normalize_wing_coefficients("naca2412", aspect_ratio=8, taper_ratio=0.2, sweep_c4_deg=0, alpha_deg=6)
export_normalized_coefficients(norm_df, "naca2412", 8, 0.2, 0, 6)
export_k_alpha(k_alpha, "naca2412", 8, 0.2)
```

This requires that step 2 has already produced an `alpha_deg` sweep for the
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

Once a metamodel has been fit, its normalized tables can be published to
[SplineCloud](https://splinecloud.com/repository/nomad-vagabond/meta-vlm/)
as 2D spline surfaces — one per aspect ratio, each parameterized over
`(eta, TR)` — and lofted into a single 3D spline volume over
`(eta, TR, AR)`. That turns a one-off fit into a small, versioned model that
anyone can load and evaluate directly, without re-running the VLM pipeline.

![Normalized coefficient surfaces published to SplineCloud](img/2Dmodels.png)

*The six 2D spline surfaces (`cla*`, `cdi*`, `k_alpha`, `alpha_zero_lift`,
`alpha_min_drag`, `cd_min`) behind the cambered-airfoil (NACA 2412)
metamodel, as published on SplineCloud.*

```bash
pip install splinecloud-scipy
```

```python
import numpy as np
from splinecloud_scipy import load_spline_surface, LoftedSplineVolume

AR_values = [6, 8, 10, 12]

# one normalized-cla surface per aspect ratio, published on SplineCloud
cla_norm_surfaces = {
    "AR=6":  "srf_8E0ui4ABe5st",
    "AR=8":  "srf_IA936WqOzbyy",
    "AR=10": "srf_8ee5vCk1WlMM",
    "AR=12": "srf_cPn2USXrFGJ8",
}
cla_norm = LoftedSplineVolume(list(cla_norm_surfaces.values()), AR_values)  # (eta, TR, AR) -> cla*

# scalar correction models used to undo the sin(alpha)/cos(alpha) normalization
k_alpha = load_spline_surface("srf_HlJGtB8WtDpM")  # (TR, AR) -> k_alpha
alpha_zero_lift = LoftedSplineVolume([
    "srf_NBNdYKZn8GtU", "srf_QA10Lzf50Ui8", "srf_xLIvj9wdyue1", "srf_drsjDl6Fej7p",
], AR_values)  # (eta, TR, AR) -> alpha_zero_lift [deg]

def predict_cla(alpha_deg, eta, TR, AR):
    """Reconstruct the spanwise Cl(eta) of a NACA 2412 wing from the published metamodel."""
    alpha_0 = alpha_zero_lift.eval(eta, TR, AR, extrapolate=True)
    ka = k_alpha.eval(TR, AR, extrapolate=True)
    cla_n = cla_norm.eval(eta, TR, AR, extrapolate=True)

    sin_alpha_cam = np.sin(np.radians(alpha_deg - alpha_0))
    cos_alpha = np.cos(np.radians(alpha_deg))
    return cla_n * 2 * np.pi * sin_alpha_cam / np.sqrt(2 / (1 + ka * cos_alpha))

# spanwise Cl for an AR=9, TR=0.3 wing at alpha=6deg — AR and TR fall between
# the surfaces used to build the meta-model, so this is an interpolated prediction
etas = np.linspace(0.05, 0.95, 10)
cl_pred = [predict_cla(6.0, eta, 0.3, 9) for eta in etas]
```

`Cd` is reconstructed the same way, from `cdi_norm`, `alpha_min_drag`, and
`cdi_min` surfaces instead. See [`Test Meta Models.ipynb`](Test%20Meta%20Models.ipynb)
for the full lift and drag reconstruction, plus validation against both the
training data and held-out (AR, TR) test cases.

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
        ├── {airfoil}_AR={AR}_k_alpha.csv          # k_alpha vs. taper ratio
        ├── {airfoil}_AR{AR}_norm.xlsx             # one sheet per taper ratio
        └── TR={TR}/
            └── {airfoil}_AR{AR}_taper{TR}_sweep{SW}_alpha{α}_norm.csv
```

## Background

The wing is modeled as a single-section tapered/swept half-wing (mirrored to
a symmetric full wing) using AeroSandbox's `VortexLatticeMethod`. Spanwise
strip forces are aggregated from the chordwise panels at each spanwise
station, and local circulation `Γ(y)` is recovered via the Kutta–Joukowski
relation. The normalization stage fits, per wing, a lifting-line-inspired
model that divides out the `sin(α)`/`cos(α)` dependence (and, for cambered
airfoils, the spanwise-varying zero-lift angle and minimum-drag angle) so
that the spanwise `Cl`, `Cd`, and circulation-derived `Cl` distributions
collapse onto dimensionless curves (`cla*`, `cdi*`, `clg*`) that are largely
independent of angle of attack. See `Normalize Coefficients.ipynb` for the
full derivation and validation against the raw VLM sweep data.

## License

[MIT](LICENSE)
