# Viscous correction of the VLM meta-models with 2D airfoil polars

The VLM meta-models of this repository describe an **inviscid** wing: a thin
lifting surface with no boundary layer. They give the spanwise distribution
of lift and induced drag of a tapered wing as functions of the spanwise
position, taper ratio, aspect ratio and angle of attack. They do not know the
size of the wing or its speed, so they miss everything that depends on the
Reynolds number:

- profile (friction and pressure) drag;
- the real lift slope and zero-lift angle of a thick airfoil, which differ
  from those of a thin surface;
- the nonlinear lift curve and stall;
- the spanwise variation of all of the above on a tapered wing, where the tip
  sections run at a lower Reynolds number than the root.

2D airfoil polars from XFOIL contain exactly this information, but only for an
airfoil in 2D flow, that is, for an infinitely long wing. This document shows
how to combine the two. The meta-models supply the **downwash** that the
finite wing induces at each spanwise station. The polars supply the
**viscous response of the airfoil** at the angle of attack that the station
actually sees and at its local Reynolds number. The idea is the same as in the
classic nonlinear lifting-line method (Sivells & Neely, NACA Report 865,
1947). Here the influence of the wake comes from the VLM meta-models instead
of a lifting-line solution, so no new VLM run is needed.

## Symbols

Three versions of the same section coefficients appear in this document. They
are kept apart by superscripts:

- **inv**: the inviscid wing, as computed by the VLM and given by the
  meta-models;
- **2D**: an airfoil in 2D flow, as given by the XFOIL polars;
- **visc**: the viscous wing, which is the result of this method.

**Geometry and flow**

| Symbol | Meaning |
|---|---|
| $b$, $S$ | wing span and wing area |
| $c_r$, $c(\eta)$ | root chord and local chord |
| $TR$, $AR$ | taper ratio $c_{tip}/c_r$ and aspect ratio $b^2/S$ |
| $\eta$ | spanwise position $2y/b$: 0 at the root, 1 at the tip |
| $V$, $\nu$ | flight speed and kinematic viscosity of the air |
| $Re(\eta)$ | local Reynolds number $V\,c(\eta)/\nu$ |
| $\alpha$ | geometric angle of attack of the wing: the angle between the freestream and the chord. The wing is untwisted, so it is the same at every station |

**Section coefficients** (forces per unit span, divided by the dynamic
pressure and the local chord)

| Symbol | Meaning |
|---|---|
| $c_{l,\Gamma}$ | **circulation lift** $2\Gamma/(V c)$, where $\Gamma$ is the circulation of the section. By the Kutta–Joukowski theorem $\rho V \Gamma$ is the lift per unit span, so this is the lift that the section's circulation produces in the freestream |
| $c_{d,i}$ | **induced drag**: the drag caused by the downwash of the wake |
| $c_{l,a}$ | **aerodynamic lift**: the lift from the VLM panel forces in wind axes, $c_{l,a} = c_{l,\Gamma} - c_{d,i}\tan\alpha$ |
| $c_{d,p}$ | **profile drag**: friction and pressure drag of the airfoil (viscous wing only) |
| $c_d$ | total section drag $c_{d,i} + c_{d,p}$ |

**Meta-model parameters** (functions of $\eta$, TR and AR only; they do not
depend on $\alpha$)

| Symbol | Meaning |
|---|---|
| $c^*_{l,\Gamma}$ | normalized circulation lift: the section's lift as a fraction of the lift of a 2D thin airfoil at the same angle. 1 means no downwash |
| $c^*_{d,i}$ | normalized induced drag |
| $\alpha_0$ | zero-lift angle: the wing angle $\alpha$ at which the station's circulation lift is zero. 0 for a symmetric airfoil; −2.0…−2.2° over most of the span for NACA 2412 |
| $\alpha_{md}$ | the wing angle $\alpha$ at which the station's induced drag is smallest. 0 for a symmetric airfoil |
| $c_{d,i,min}$ | that smallest induced drag. 0 for a symmetric airfoil, nearly 0 for NACA 2412 |

**2D polars** (functions of the angle of attack $\alpha_{2D}$ that the airfoil
sees, and of Re)

| Symbol | Meaning |
|---|---|
| $c_l^{2D}(\alpha_{2D}, Re)$ | viscous lift of the airfoil (XFOIL) |
| $c_{d0}^{2D}(\alpha_{2D}, Re)$ | profile drag of the airfoil (XFOIL). Called Cd0 on SplineCloud; the 0 does not mean zero lift, it is a function of the angle |
| $c_l^{thin}(\alpha_{2D}) = 2\pi\sin(\alpha_{2D} - \alpha_0)$ | lift of a 2D **thin** airfoil without viscosity: the 2D limit of the VLM |

**Angles of a station**

| Symbol | Meaning |
|---|---|
| $\alpha_i$ | **induced angle**: how much the downwash turns the flow at the station (section 2) |
| $\alpha_i^L$, $\alpha_i^D$ | the two ways to measure it: lift-based and drag-based (sections 2.3 and 2.4) |
| $\alpha_{eff}$ | **effective angle** $\alpha - \alpha_i$: the angle of attack the station actually sees |
| $\alpha^*$ | **equivalent inviscid angle**: the wing angle at which the inviscid wing would carry the same circulation lift at this station (section 4) |

**Wing coefficients**: $C_L$, $C_{D,i}$, $C_{D,p}$ and $C_D$ are the lift,
induced drag, profile drag and total drag of the whole wing (section 6).

## Models

| Quantity | SplineCloud ID | Inputs | Source |
|---|---|---|---|
| $c^*_{l,\Gamma}$ | `hsf_BDlTr8QPDkB4` | $\eta$, TR, AR | VLM, NACA 0009 |
| $c^*_{d,i}$ | `hsf_HqJ7e1yED0T5` | $\eta$, TR, AR | VLM, NACA 0009 |
| $\alpha_0$ [deg] | `hsf_fUU3h28Ri0c8` | $\eta$, TR, AR | VLM, NACA 2412 |
| $\alpha_{md}$ [deg] | `hsf_ImFDxUGZ8oPL` | $\eta$, TR, AR | VLM, NACA 2412 |
| $c_{d,i,min}$ | `hsf_0PnX3wxTM5YE` | $\eta$, TR, AR | VLM, NACA 2412 |
| $c_l^{2D}$ | `srf_1Q0brY53jaDW` | $\alpha_{2D}$ [deg], Re | XFOIL, NACA 2412 |
| $c_{d0}^{2D}$ | `srf_ZzgZANGFNngl` | $\alpha_{2D}$ [deg], Re | XFOIL, NACA 2412 |

Valid ranges: $\eta$ = 0.005–0.995, TR = 0.2–1, AR = 6–12 for the meta-models;
$\alpha_{2D}$ = −16.5°…17° and Re = $10^5$…$2\cdot10^6$ for the polars. The
polar surfaces return `NaN` outside their range.

The two polars and the cambered meta-models describe the same airfoil (NACA
2412). The normalized $c^*_{l,\Gamma}$ and $c^*_{d,i}$ come from the
symmetric NACA 0009 wings and are reused for the cambered wing through
de-cambering, as in the meta-model itself.

The inviscid wing is fully described by the meta-models:

$$
c_{l,\Gamma}^{inv}(\alpha) = 2\pi\,c^*_{l,\Gamma}\,\sin(\alpha - \alpha_0),
$$

$$
c_{d,i}^{inv}(\alpha) = c_{d,i,min} + c^*_{d,i}\cos(\alpha - \alpha_{md})\left(\sin\alpha - \sin\alpha_{md}\right)^2,
$$

$$
c_{l,a}^{inv}(\alpha) = c_{l,\Gamma}^{inv}(\alpha) - c_{d,i}^{inv}(\alpha)\tan\alpha .
$$

All parameters on the right-hand sides are evaluated at the station
$(\eta, TR, AR)$.

## 1. Chord and Reynolds number

For a wing with root chord $c_r$, taper ratio TR and aspect ratio AR (as
defined in `wing_vlm_analysis.py`), the local chord and the span are

$$
c(\eta) = c_r\left[1 - (1 - TR)\,\eta\right], \qquad
b = \frac{AR\,c_r\,(1 + TR)}{2},
$$

and at flight speed $V$ the local Reynolds number is

$$
Re(\eta) = \frac{V\,c(\eta)}{\nu},
$$

with $\nu \approx 1.46\cdot10^{-5}$ m²/s for sea-level ISA air. If the span
is given instead of the root chord, $c_r = 2b / \left(AR\,(1 + TR)\right)$; if
the wing area is given, $b = \sqrt{AR\,S}$ and $c_r = 2S / \left(b\,(1 + TR)\right)$.

## 2. Induced angle

### 2.1 What the induced angle is

A finite wing leaves **trailing vortices** behind its trailing edge wherever
its circulation changes along the span, most strongly near the tips. These
vortices induce a downward velocity $w$, the **downwash**, at the wing. Each
station therefore meets the oncoming flow turned downward by the **induced
angle** $\alpha_i = \arctan(w/V)$, and its **effective angle of attack**
$\alpha_{eff} = \alpha - \alpha_i$ is smaller than the geometric one. This has
two consequences:

1. **Lift.** The station produces the lift that a 2D airfoil would produce at
   $\alpha_{eff}$, not at $\alpha$. That is why a finite wing lifts less than
   its airfoil.
2. **Drag.** The station's lift force is perpendicular to the local, turned
   flow, so it is tilted back by $\alpha_i$. Its component along the
   freestream is the induced drag: $c_{d,i} = c_{l,\Gamma}\tan\alpha_i$.

Prandtl's lifting-line theory shrinks the chord into a single line, so each
station has one downwash and the same $\alpha_i$ serves both consequences. In
the VLM the chord has a finite length and the downwash changes along it. The
two consequences are then tied to different points of the chord, and each
defines its own induced angle.

### 2.2 Where the VLM computes lift and drag

The VLM divides each strip of the wing into chordwise panels. Each panel
carries a horseshoe vortex: a **bound vortex** across the panel at ¼ of its
chord, and two trailing vortices from its ends to infinity downstream. At a
**control point** at ¾ of the panel chord, the flow is required to be
tangent to the surface. This condition fixes the circulations, and with them
the lift. (In 2D, this ¼–¾ arrangement reproduces the thin-airfoil lift of a
flat plate exactly.) The force on each panel is then computed at its bound
vortex with the Kutta–Joukowski theorem, $\vec F = \rho\,\Gamma\,\vec V \times \vec l$,
where $\vec V$ includes the downwash there and $\vec l$ is the bound vortex
segment.

So the **lift** of a station responds to the downwash at the **control
points** (¾ of each panel), while its **induced drag** comes from the downwash
at the **bound vortices** (¼ of each panel). These two downwash values differ.

### 2.3 Lift-based induced angle $\alpha_i^L$

The lift-based induced angle keeps consequence 1 exact. It is the angle by
which the angle of attack must be reduced so that a 2D thin airfoil gives the
station's lift. It is found in three steps.

**Step 1.** The meta-model gives the circulation lift of the station in the
inviscid wing at the wing angle $\alpha$:

$$
c_{l,\Gamma}^{inv} = 2\pi\,c^*_{l,\Gamma}\,\sin(\alpha - \alpha_0).
$$

**Step 2.** A 2D thin airfoil gives the same lift at the effective angle
$\alpha_{eff}$:

$$
c_{l,\Gamma}^{inv} = c_l^{thin}(\alpha_{eff}) = 2\pi\,\sin(\alpha_{eff} - \alpha_0).
$$

The reference is the 2D *thin* airfoil, because that is the 2D limit of the
VLM: for an infinitely long VLM wing, $c^*_{l,\Gamma} \to 1$ and the two
relations coincide. An inviscid polar of the real, thick airfoil (for example
from XFOIL) is **not** the right reference. Its lift slope is about 10%
higher, and the induced angle would then absorb that thickness effect, which
is not caused by downwash.

**Step 3.** Solving both relations for the angles,
$\alpha - \alpha_0 = \arcsin\left(c_{l,\Gamma}^{inv}/(2\pi c^*_{l,\Gamma})\right)$
and
$\alpha_{eff} - \alpha_0 = \arcsin\left(c_{l,\Gamma}^{inv}/(2\pi)\right)$,
and subtracting gives the induced angle:

$$
\alpha_i^L\!\left(c_{l,\Gamma}\right) = \arcsin\frac{c_{l,\Gamma}}{2\pi\,c^*_{l,\Gamma}} - \arcsin\frac{c_{l,\Gamma}}{2\pi}
\;\approx\; \frac{1 - c^*_{l,\Gamma}}{2\pi\,c^*_{l,\Gamma}}\;c_{l,\Gamma} ,
$$

where:

- $c_{l,\Gamma}$ is the **circulation lift of the station whose induced angle
  is wanted**. In the inviscid wing it is $c_{l,\Gamma}^{inv}$. In the viscous
  wing it is $c_{l,\Gamma}^{visc}$, the solution of section 3. It is never
  the 2D polar value at the geometric angle, $c_l^{2D}(\alpha)$, and never the
  aerodynamic lift $c_{l,a}$. The circulation lift is the right argument
  because the circulation sheds the trailing vortices that cause the
  downwash.
- $c^*_{l,\Gamma}$ is the meta-model value at the station $(\eta, TR, AR)$.
- The approximation on the right holds for small angles. It shows the meaning
  of $c^*_{l,\Gamma}$: a station with $c^*_{l,\Gamma} = 0.8$ gets 80% of the
  2D lift, and the other 20% of the angle $\alpha - \alpha_0$ is lost to
  downwash.

The zero-lift angle cancels out. The induced angle depends only on how much
circulation the station carries and, through $c^*_{l,\Gamma}$, on the
planform. For the inviscid wing,
$\alpha_i^L\!\left(c_{l,\Gamma}^{inv}(\alpha)\right) = \alpha - \alpha_{eff}$
holds exactly by construction.

### 2.4 Drag-based induced angle $\alpha_i^D$

The drag-based induced angle keeps consequence 2 exact. It is the angle by
which the station's force is tilted back, read directly from the inviscid
solution:

$$
\alpha_i^D = \arctan\frac{c_{d,i}^{inv}}{c_{l,\Gamma}^{inv}} ,
$$

where $c_{d,i}^{inv}$ and $c_{l,\Gamma}^{inv}$ are the induced drag and the
circulation lift of the station in the inviscid wing at the same $\alpha$.
It is essentially the downwash at the bound vortices of the station, averaged
with the panel circulations as weights.

For a symmetric airfoil ($\alpha_0 = \alpha_{md} = c_{d,i,min} = 0$) the
meta-models give

$$
\tan\alpha_i^D = \frac{c^*_{d,i}\,\sin\alpha\cos\alpha}{2\pi\,c^*_{l,\Gamma}} .
$$

For a cambered airfoil the ratio has a problem: it divides by
$c_{l,\Gamma}^{inv}$, which is zero at $\alpha = \alpha_0$, while
$c_{d,i}^{inv}$ is not zero there, because the induced drag is smallest at
$\alpha_{md} \ne \alpha_0$. Near the zero-lift angle $\alpha_i^D$ therefore
jumps between large positive and negative values. At the tip of an AR = 8,
TR = 0.4 NACA 2412 wing ($\alpha_0$ = −2.56°, $\alpha_{md}$ = −1.73°) it is
−7.5° at $\alpha$ = −3° and +7.4° at $\alpha$ = −2.2°. The lift-based angle
at the same points is −0.34° and +0.29°, passing smoothly through zero.

### 2.5 How different the two angles are

For small angles the ratio of the two angles depends only on the
meta-model parameters:

$$
\frac{\alpha_i^D}{\alpha_i^L} \approx \frac{c^*_{d,i}}{2\pi\,c^*_{l,\Gamma}\,\left(1 - c^*_{l,\Gamma}\right)} .
$$

In lifting-line theory the two angles are equal, which would require
$c^*_{d,i} = 2\pi\,c^*_{l,\Gamma}(1 - c^*_{l,\Gamma})$. In the VLM data they are
not. The ratio $\alpha_i^D/\alpha_i^L$ for NACA 0009 wings:

| $\eta$ | AR 6, TR 0.2 | AR 8, TR 0.4 | AR 12, TR 1 |
|---|---|---|---|
| 0.05  | 0.86 | 0.87 | 0.93 |
| 0.5   | 0.77 | 0.83 | 0.89 |
| 0.85  | 0.63 | 0.71 | 0.74 |
| 0.95  | 0.49 | 0.58 | 0.64 |
| 0.995 | 0.42 | 0.53 | 0.61 |

Over all 20 wings of the meta-model the ratio is 0.72–0.94 for
$\eta$ = 0.05–0.7, 0.49–0.84 for $\eta$ = 0.7–0.95, and 0.42–0.63 near the
tip. It approaches 1 at the root.

The reason is how the downwash of a trailing vortex builds up. Next to the
point where the vortex leaves the wing, it induces only half the downwash it
induces far downstream. It reaches most of the full value within a
downstream distance about equal to the sideways distance from the vortex.
Near the tip the tip vortex is close, so the control points at ¾ of each panel
already see nearly the full downwash, while the bound vortices at ¼ see about
half: the ratio is close to 0.5. Inboard, the strong vortices are far away
compared with the chord, so the two points see similar downwash and the ratio
is closer to 1. The higher the aspect ratio, the smaller the chord compared
with the span, and the closer the VLM comes to lifting-line theory.

### 2.6 Which angle is used where

| | Lift-based $\alpha_i^L$ | Drag-based $\alpha_i^D$ |
|---|---|---|
| Keeps exact | the station's lift (consequence 1) | the station's induced drag (consequence 2) |
| Downwash measured at | control points, ¾ of each panel | bound vortices, ¼ of each panel |
| Used in this method for | entering the 2D lift and drag polars | the induced drag, through $\alpha^*$ (section 4) |
| Near zero lift (cambered airfoil) | smooth, passes through 0 | singular |

**The polars are entered with $\alpha_i^L$.** Its job is to turn the geometric
angle into the angle at which the 2D polar is read. A fair test is to give the
method the VLM's own 2D polar, $c_l^{thin}$. It must then return the VLM lift,
and with $\alpha_i^L$ it does, to machine precision. With $\alpha_i^D$ the
stations come out with more lift than the VLM gives them (NACA 0009,
$\alpha$ = 4°):

| | AR 6, TR 0.2 | AR 8, TR 0.4 | AR 12, TR 1 |
|---|---|---|---|
| Section lift, $\eta \le 0.7$ | +8–10% | +4–5% | +1–4% |
| Section lift, $\eta$ = 0.995 | ×2.5 | ×2.7 | ×2.8 |
| Wing $C_L$ | +10% | +7% | +5% |

With the XFOIL polars on the example wing below, $\alpha_i^D$ raises $C_L$ by
about 5% at every angle from 0° to 12° and the tip lift by 60%. This error
would be added before any viscous effect is accounted for.

**The induced drag follows $\alpha_i^D$.** The shortcut
$c_{d,i} = c_{l,\Gamma}\tan\alpha_i^L$ would overpredict the induced drag by
the inverse of the ratio above: by 6–40% for $\eta$ = 0.05–0.7 and by up to
about 2.4 times near the tip. Section 4 takes the induced drag from the VLM
instead, which amounts to using $\alpha_i^D$ without forming the ratio that is
singular near zero lift.

## 3. Coupled section lift

The viscous wing has to satisfy two conditions at each station at once:

- its circulation lift is what the 2D viscous polar gives at the effective
  angle and the local Reynolds number;
- its effective angle is reduced by the downwash that this same circulation
  produces.

Together:

$$
c_{l,\Gamma}^{visc} = c_l^{2D}\!\left(\alpha - \alpha_i^L\!\left(c_{l,\Gamma}^{visc}\right),\; Re(\eta)\right),
$$

where:

- $c_{l,\Gamma}^{visc}$ is the **unknown**: the circulation lift of the station
  in the viscous wing. By the Kutta–Joukowski theorem the lift of the 2D
  airfoil at its effective angle is its circulation lift, so the polar value
  on the right is directly the circulation lift;
- $\alpha$ is the geometric angle of attack of the wing;
- $\alpha_i^L(\cdot)$ is the lift-based induced angle of section 2.3, evaluated
  at the unknown $c_{l,\Gamma}^{visc}$ (not at $c_{l,\Gamma}^{inv}$);
- $c_l^{2D}$ is the XFOIL viscous lift polar, read at the effective angle
  $\alpha_{eff} = \alpha - \alpha_i^L(c_{l,\Gamma}^{visc})$ and at the local
  $Re(\eta)$.

The polar carries the zero-lift angle of the real airfoil. The meta-model
$\alpha_0$ does not enter this equation, because it cancels out of
$\alpha_i^L$.

This step relies on one assumption, called **local downwash** below. In
reality the downwash at a station is produced by the circulation of the whole
wing. The method assumes that it follows the station's own circulation
through the same relation $\alpha_i^L(c_{l,\Gamma})$ as in the inviscid wing.
This is exact when viscous effects change the circulation of all stations by
the same factor, for example a uniformly different lift slope. It is
approximate when they change the shape of the spanwise loading, for example
through the spanwise Reynolds-number variation or partial stall. Its accuracy
is checked below.

The equation is solved at each station by a relaxed fixed-point iteration,
starting from the inviscid lift $c_{l,\Gamma}^{visc} = c_{l,\Gamma}^{inv}$:

$$
c_{l,\Gamma}^{visc} \leftarrow c_{l,\Gamma}^{visc} + c^*_{l,\Gamma}\left[c_l^{2D}\!\left(\alpha - \alpha_i^L\!\left(c_{l,\Gamma}^{visc}\right), Re\right) - c_{l,\Gamma}^{visc}\right].
$$

The bracket is the mismatch between the polar and the current estimate. The
relaxation factor $c^*_{l,\Gamma}$ is the Newton step for an airfoil with the
thin-airfoil lift slope $2\pi$. The iteration converges in 7–11 steps up to
$\alpha$ = 16° for the example below.

A simpler, non-iterative variant, **frozen downwash**, keeps the induced angle
of the inviscid wing and reads the polar once:
$c_{l,\Gamma}^{visc} = c_l^{2D}\left(\alpha - \alpha_i^L(c_{l,\Gamma}^{inv}), Re\right)$.
It ignores that a station with more (or less) lift than in the inviscid wing
also produces more (or less) downwash. The viscous lift slope of NACA 2412 is
1.00–1.07 × $2\pi$ in the polar's Reynolds range, so frozen downwash
overpredicts the wing lift by about 1.5% at low angles (see the checks below).
The iteration removes this error at almost no cost.

## 4. Induced drag

The induced drag of the viscous wing is taken from the VLM, at the angle where
the inviscid wing carries the same circulation as the viscous one. This
**equivalent inviscid angle** $\alpha^*$ is defined by
$c_{l,\Gamma}^{inv}(\alpha^*) = c_{l,\Gamma}^{visc}$:

$$
\alpha^* = \alpha_0 + \arcsin\frac{c_{l,\Gamma}^{visc}}{2\pi\,c^*_{l,\Gamma}},
$$

$$
c_{d,i}^{visc} = c_{d,i}^{inv}(\alpha^*) = c_{d,i,min} + c^*_{d,i}\cos(\alpha^* - \alpha_{md})\left(\sin\alpha^* - \sin\alpha_{md}\right)^2 ,
$$

where:

- $c_{l,\Gamma}^{visc}$ is the solution of section 3;
- $\alpha_0$, $\alpha_{md}$, $c_{d,i,min}$, $c^*_{l,\Gamma}$ and $c^*_{d,i}$ are
  the meta-model values at the station;
- $\alpha^*$ is not the angle the wing flies at. It only locates the point of
  the inviscid solution that has the same circulation at this station.

By the local-downwash assumption, the same circulation means the same
downwash and therefore the same induced drag. This is the drag-based induced
angle at work: since $c_{l,\Gamma}^{inv}(\alpha^*) = c_{l,\Gamma}^{visc}$,

$$
c_{d,i}^{visc} = c_{l,\Gamma}^{visc}\,\tan\alpha_i^D(\alpha^*),
$$

with $\alpha_i^D(\alpha^*)$ the drag-based angle of section 2.4, evaluated at
$\alpha^*$ instead of $\alpha$. Taking $c_{d,i}^{inv}(\alpha^*)$ directly gives
the same value without forming the ratio $c_{d,i}^{inv}/c_{l,\Gamma}^{inv}$,
which is singular near zero lift for a cambered airfoil.

For a symmetric airfoil,
$\alpha^* = \arcsin\left(c_{l,\Gamma}^{visc}/(2\pi c^*_{l,\Gamma})\right)$ and
$c_{d,i}^{visc} = c^*_{d,i}\sin^2\alpha^*\cos\alpha^*$.

## 5. Profile drag and wind-axis coefficients

The profile drag is read from the XFOIL drag polar at the same effective
angle and Reynolds number as the lift:

$$
c_{d,p} = c_{d0}^{2D}\!\left(\alpha_{eff}, Re(\eta)\right), \qquad
\alpha_{eff} = \alpha - \alpha_i^L\!\left(c_{l,\Gamma}^{visc}\right).
$$

The section coefficients of the viscous wing in wind axes, that is, along and
perpendicular to the freestream, are then

$$
c_{l,a}^{visc} = c_{l,\Gamma}^{visc} - c_{d,i}^{visc}\tan\alpha, \qquad
c_d^{visc} = c_{d,i}^{visc} + c_{d,p}.
$$

The lift relation is the same as for the inviscid wing, so $c_{l,a}^{visc}$
reduces to the VLM value $c_{l,a}^{inv}$ in the inviscid limit. Its last term
comes from the VLM's wake, which lies in the plane of the wing (see the
limits below).

The profile drag acts along the local, turned flow, so strictly it also has a
component $-c_{d,p}\sin\alpha_i^L$ in the lift direction. This is neglected: it
changes the wing $C_L$ by less than 0.1% and the section lift by at most 0.6%
at the tip. The corresponding change of drag, $c_{d,p}(\cos\alpha_i^L - 1)$,
is below $10^{-4}$.

## 6. Wing coefficients

A strip of width $d\eta$ has the area $c\,d\eta$ (times the half-span), so
the wing coefficients are chord-weighted averages over the half-span:

$$
C_L = \frac{\int_0^1 c_{l,a}^{visc}\,c\,d\eta}{\int_0^1 c\,d\eta}, \qquad
C_{D,i} = \frac{\int_0^1 c_{d,i}^{visc}\,c\,d\eta}{\int_0^1 c\,d\eta}, \qquad
C_{D,p} = \frac{\int_0^1 c_{d,p}\,c\,d\eta}{\int_0^1 c\,d\eta},
$$

and $C_D = C_{D,i} + C_{D,p}$. With $N$ equal strips centred at
$\eta_k = (k + 0.5)/N$, $k = 0 \ldots N-1$, the midpoint rule is accurate,
and for $N = 100$ the centres span 0.005–0.995, inside the meta-model range.

## Algorithm

For given $\alpha$, $V$, $c_r$, TR, AR and $\nu$:

1. Place strip centres $\eta_k$ and evaluate $c^*_{l,\Gamma}$, $c^*_{d,i}$,
   $\alpha_0$, $\alpha_{md}$ and $c_{d,i,min}$ at $(\eta_k, TR, AR)$. This step
   depends only on the planform, not on $\alpha$, $V$ or $c_r$.
2. Compute $c(\eta_k)$ and $Re(\eta_k)$, and check that $Re$ is inside the
   polar range.
3. Solve for $c_{l,\Gamma}^{visc}$ (section 3), starting from
   $c_{l,\Gamma}^{inv}$.
4. Compute $\alpha_i^L(c_{l,\Gamma}^{visc})$ and
   $\alpha_{eff} = \alpha - \alpha_i^L$.
5. Compute $\alpha^*$ and $c_{d,i}^{visc}$ (section 4).
6. Read $c_{d,p}$ from the drag polar at $(\alpha_{eff}, Re)$.
7. Assemble $c_{l,a}^{visc}$ and $c_d^{visc}$, and integrate $C_L$, $C_{D,i}$,
   $C_{D,p}$ and $C_D$ if needed.

## Python implementation

```python
import warnings
import numpy as np
from splinecloud import load_model

# VLM meta-models: functions of (eta, TR, AR)
clg_norm_model = load_model("hsf_BDlTr8QPDkB4", extrapolate="polynomial")         # c*_l,Gamma
cdi_norm_model = load_model("hsf_HqJ7e1yED0T5", extrapolate="polynomial")         # c*_d,i
alpha_zero_lift_model = load_model("hsf_fUU3h28Ri0c8", extrapolate="polynomial")  # alpha_0 [deg]
alpha_min_drag_model = load_model("hsf_ImFDxUGZ8oPL", extrapolate="polynomial")   # alpha_md [deg]
cdi_min_model = load_model("hsf_0PnX3wxTM5YE", extrapolate="polynomial")          # c_d,i,min

# XFOIL polars of NACA 2412: functions of (alpha_2D [deg], Re)
cl_2d_model = load_model("srf_1Q0brY53jaDW")     # c_l^2D
cd0_2d_model = load_model("srf_ZzgZANGFNngl")    # c_d0^2D (profile drag)


def meta_model_parameters(TR, AR, n_strips=100):
    """Alpha-independent meta-model parameters at the centres of n_strips equal spanwise strips."""
    eta = (np.arange(n_strips) + 0.5) / n_strips
    return {"TR": TR, "AR": AR, "eta": eta,
            "clg_norm": clg_norm_model(eta, TR, AR),                   # c*_l,Gamma
            "cdi_norm": cdi_norm_model(eta, TR, AR),                   # c*_d,i
            "alpha_0": np.radians(alpha_zero_lift_model(eta, TR, AR)),  # [rad]
            "alpha_md": np.radians(alpha_min_drag_model(eta, TR, AR)),  # [rad]
            "cdi_min": cdi_min_model(eta, TR, AR)}


def viscous_wing(alpha_deg, V, c_root, TR, AR, nu=1.46e-5, n_strips=100, params=None,
                 polar_cl=cl_2d_model, polar_cd0=cd0_2d_model, tol=1e-8, max_iter=100):
    """Spanwise and wing coefficients of a tapered NACA 2412 wing with viscous polars."""
    alpha = np.radians(alpha_deg)

    # 1. meta-model parameters at the strip centres (independent of alpha, V and c_root)
    if params is None:
        params = meta_model_parameters(TR, AR, n_strips)
    elif (params["TR"], params["AR"]) != (TR, AR):
        raise ValueError("params were evaluated for another planform")
    eta = params["eta"]
    clg_norm, cdi_norm = params["clg_norm"], params["cdi_norm"]
    alpha_0, alpha_md, cdi_min = params["alpha_0"], params["alpha_md"], params["cdi_min"]

    # 2. chord and Reynolds number
    chord = c_root * (1 - (1 - TR) * eta)
    Re = V * chord / nu
    if Re.min() < 1e5 or Re.max() > 2e6:
        raise ValueError(f"Re = {Re.min():.3g} ... {Re.max():.3g} is outside the polar range 1e5 ... 2e6")

    def alpha_i_lift(clg):
        """Lift-based induced angle of a station that carries the circulation lift clg."""
        return np.arcsin(clg / (2 * np.pi * clg_norm)) - np.arcsin(clg / (2 * np.pi))

    # 3. viscous circulation lift: clg_visc = c_l^2D(alpha - alpha_i_lift(clg_visc), Re)
    clg_inv = 2 * np.pi * clg_norm * np.sin(alpha - alpha_0)
    clg_visc = clg_inv.copy()
    for _ in range(max_iter):
        step = clg_norm * (polar_cl(np.degrees(alpha - alpha_i_lift(clg_visc)), Re) - clg_visc)
        clg_visc = clg_visc + step
        if np.max(np.abs(step)) < tol:
            break
    else:
        warnings.warn("section lift did not converge (post-stall?)")

    # 4. induced and effective angle
    alpha_i = alpha_i_lift(clg_visc)
    alpha_eff = alpha - alpha_i

    # 5. induced drag at the equivalent inviscid angle alpha*
    alpha_star = alpha_0 + np.arcsin(clg_visc / (2 * np.pi * clg_norm))
    cdi_visc = cdi_min + cdi_norm * np.cos(alpha_star - alpha_md) * (np.sin(alpha_star) - np.sin(alpha_md))**2

    # 6. profile drag at the effective angle
    cdp = polar_cd0(np.degrees(alpha_eff), Re)

    # 7. wind-axis section coefficients and wing coefficients
    cla_visc = clg_visc - cdi_visc * np.tan(alpha)
    cd_visc = cdi_visc + cdp
    area = chord.sum()
    wing = {"CL": (cla_visc * chord).sum() / area,
            "CDi": (cdi_visc * chord).sum() / area,
            "CDp": (cdp * chord).sum() / area}
    wing["CD"] = wing["CDi"] + wing["CDp"]

    sections = {"eta": eta, "chord": chord, "Re": Re,
                "alpha_i": np.degrees(alpha_i), "alpha_eff": np.degrees(alpha_eff),
                "alpha_star": np.degrees(alpha_star),
                "clg_inv": clg_inv, "clg_visc": clg_visc, "cla_visc": cla_visc,
                "cdi_visc": cdi_visc, "cdp": cdp, "cd_visc": cd_visc}
    return sections, wing
```

Evaluating the five meta-model volumes takes almost all of the time of a call
(about 0.1 s for 100 strips); the rest of the method takes about 0.5 ms. For a
sweep over the angle of attack, the speed or the root chord, evaluate the
parameters once per planform and pass them on:

```python
params = meta_model_parameters(TR=0.4, AR=8)
polar = [viscous_wing(a, 25.0, 0.30, 0.4, 8, params=params)[1] for a in range(-4, 15)]
```

The benchmark in [`Viscous Correction.ipynb`](../Viscous%20Correction.ipynb)
compares these timings with VLM runs of the same wing.

Names in the code and symbols in the text:

| Code | Symbol |
|---|---|
| `meta_model_parameters(TR, AR)`, `params` | all five meta-model parameters at the strip centres |
| `clg_norm`, `cdi_norm` | $c^*_{l,\Gamma}$, $c^*_{d,i}$ |
| `alpha_0`, `alpha_md`, `cdi_min` | $\alpha_0$, $\alpha_{md}$, $c_{d,i,min}$ |
| `alpha_i_lift(clg)` | $\alpha_i^L(c_{l,\Gamma})$ |
| `clg_inv`, `clg_visc` | $c_{l,\Gamma}^{inv}$, $c_{l,\Gamma}^{visc}$ |
| `alpha_i`, `alpha_eff`, `alpha_star` | $\alpha_i^L(c_{l,\Gamma}^{visc})$, $\alpha_{eff}$, $\alpha^*$ (in degrees) |
| `cdi_visc`, `cdp`, `cla_visc`, `cd_visc` | $c_{d,i}^{visc}$, $c_{d,p}$, $c_{l,a}^{visc}$, $c_d^{visc}$ |
| `polar_cl`, `polar_cd0` | $c_l^{2D}$, $c_{d0}^{2D}$ |

Example: a wing with $c_r$ = 0.30 m, TR = 0.4, AR = 8 (span 1.68 m) at
25 m/s, so Re = $2.1\cdot10^5$ at the tip to $5.1\cdot10^5$ at the root:

```python
sections, wing = viscous_wing(alpha_deg=4.0, V=25.0, c_root=0.30, TR=0.4, AR=8)
print({k: round(float(v), 4) for k, v in wing.items()})
# {'CL': 0.5399, 'CDi': 0.0116, 'CDp': 0.0081, 'CD': 0.0197}
```

| $\alpha$ [deg] | $C_L$ inviscid | $C_L$ viscous | $C_{D,i}$ inviscid | $C_{D,i}$ viscous | $C_{D,p}$ | $C_D$ | $C_L/C_D$ |
|---|---|---|---|---|---|---|---|
| 0  | 0.172 | 0.185 | 0.0012 | 0.0014 | 0.0074 | 0.0088 | 21.0 |
| 4  | 0.503 | 0.540 | 0.0101 | 0.0116 | 0.0081 | 0.0197 | 27.4 |
| 8  | 0.829 | 0.843 | 0.0273 | 0.0283 | 0.0105 | 0.0388 | 21.7 |
| 12 | 1.146 | 1.097 | 0.0521 | 0.0481 | 0.0172 | 0.0653 | 16.8 |
| 14 | 1.301 | 1.192 | 0.0669 | 0.0571 | 0.0228 | 0.0799 | 14.9 |

"Inviscid" is the VLM meta-model wing; "viscous" is the result of this method.

At low angles the viscous wing lifts about 7% more than the inviscid one, and
its induced drag rises with the lift. Towards 12° the polars bend towards
stall and the viscous lift falls below the inviscid one.

The 7% gain comes not from viscosity but from the thickness of the airfoil,
which the thin-surface VLM does not model. To separate the two effects, run
the same coupling with the inviscid XFOIL lift curve of NACA 2412
(`spl_ZzvJssXVaX5e`, lift slope 1.10 × $2\pi$) in place of the viscous polar:

```python
cl_inviscid_model = load_model("spl_ZzvJssXVaX5e")    # c_l(alpha_2D [deg]), no Re
_, wing_thick = viscous_wing(4.0, 25.0, 0.30, 0.4, 8,
                             polar_cl=lambda a, Re: cl_inviscid_model(a))
```

| $\alpha$ [deg] | $C_L$ thin, inviscid (VLM) | $C_L$ thick, inviscid | $C_L$ thick, viscous |
|---|---|---|---|
| 0  | 0.172 | 0.189 | 0.185 |
| 4  | 0.503 | 0.544 | 0.540 |
| 8  | 0.829 | 0.894 | 0.843 |
| 12 | 1.146 | 1.235 | 1.097 |

Thickness raises $C_L$ by 8–10%. Viscosity takes back 1–2% at low angles, 6%
at 8° and 11% at 12°. This run is only a diagnostic: the inviscid XFOIL curve
is not part of the method, and it must not replace $c_l^{thin}$ in the
induced angle (section 2.3).

**Symmetric airfoil.** For NACA 0009 use its own polars and set
$\alpha_0 = \alpha_{md} = c_{d,i,min} = 0$ (replace `alpha_0`, `alpha_md` and
`cdi_min` by zeros).

**Other airfoils.** Any polars with the signature `polar(alpha_deg, Re)` can be
passed through `polar_cl` and `polar_cd0`. The $\alpha_0$, $\alpha_{md}$ and
$c_{d,i,min}$ meta-models must then belong to the same airfoil.

## Checks

**Inviscid limit.** With the thin-airfoil polar $c_l^{thin}$ in place of
$c_l^{2D}$ and $c_{d0}^{2D} = 0$, the method returns $c_{l,\Gamma}^{inv}$,
$c_{d,i}^{inv}$ and $c_{l,a}^{inv}$ of the meta-model to machine precision
($<10^{-15}$) for $\alpha$ = −4°…10°. The viscous coupling therefore adds only
what the polars change.

**Local downwash.** The assumption of section 3 was tested against a full
nonlinear lifting-line solution that uses the same XFOIL polars, for an AR =
8, TR = 0.4 wing at Re = $2.4\cdot10^5$…$6\cdot10^5$. In this test both
solutions use the same lifting-line physics, so the difference isolates the
assumption:

| $\alpha$ [deg] | $C_L$ exact | local downwash | frozen downwash |
|---|---|---|---|
| 0  | 0.193 | +0.02% | +1.3% |
| 4  | 0.567 | −0.01% | +1.6% |
| 8  | 0.887 | +0.01% | +0.2% |
| 12 | 1.156 | +0.1%  | −0.7% |
| 14 | 1.252 | +0.3%  | −0.9% |

The section lift agrees within 0.006 up to 8° ($\eta$ < 0.95), and within
0.02–0.035 at 12–14° where stall starts to redistribute the loading. The wing
induced drag agrees within 0.25% up to 8° and within 1% at 14°. For a uniform
change of the lift slope (−10% and +7% tested) the local-downwash $C_L$ is
exact.

## Assumptions and limits

- **Strip theory.** Each station is treated as a 2D airfoil at its effective
  angle; spanwise flow and 3D boundary-layer effects are ignored. This is the
  standard assumption of lifting-line-type methods and is good for unswept,
  moderate-to-high aspect-ratio wings before stall.
- **Stall.** Past the maximum of the section lift curves, the coupled
  equation can have more than one solution and the iteration may not
  converge (the function then warns). Results near and beyond the wing's
  maximum lift should be treated as estimates.
- **Planar wake.** The VLM keeps the wake in the wing plane, so its downwash
  is perpendicular to the wing rather than to the freestream. This gives the
  $-c_{d,i}\tan\alpha$ term in $c_{l,a}$. With a wake that follows the
  freestream the lift would be closer to $c_{l,\Gamma}$; the difference is
  about 1% of the lift at 12°.
- **Ranges.** Meta-models: $\eta$ = 0.005–0.995, TR = 0.2–1, AR = 6–12,
  unswept quarter-chord line, no twist. Polars: Re = $10^5$…$2\cdot10^6$ and
  $\alpha_{eff}$ = −16.5°…17°. The function raises an error when the Reynolds
  number is out of range.
- **Polar quality.** At Re ≈ $10^5$ XFOIL is sensitive to laminar separation
  bubbles (its zero-lift angle there is −1.4° instead of −2.2°), so results
  for very small or slow wings are less reliable. The fit errors of the
  surfaces are RMSE 0.007 for $c_l^{2D}$ and 0.0003 for $c_{d0}^{2D}$.
- **Mach number.** The method is incompressible unless the polars include
  compressibility.
