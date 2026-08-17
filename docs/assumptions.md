# v0 assumptions

Every one of these is wrong. That is the point: writing them down now means each
later version has a specific claim to disprove, and a number to put on it.

Ordered by how much damage each one is doing to the lap time.

---

## The physics

### 1. The car is a point mass

No length, no width, no wheelbase, no centre of gravity height. The four
contact patches are one contact patch. The car cannot pitch, roll, or yaw; it
has no transient response at all.

Consequently there is no load transfer — under braking the front axle is
carrying the same vertical load as when parked. Real load transfer is what makes
braking-while-turning genuinely hard, and it is why the rear axle runs out of
grip first on corner entry.

**Breaks in:** v3.

### 2. No aerodynamics

Grip does not depend on speed. `mu` is the same at 60 km/h and at 280 km/h, and
there is no drag.

This is the assumption doing the most damage, and it does it asymmetrically:

- **Fast corners are badly underestimated.** A car with downforce corners harder
  the faster it goes. In v0 the Parabólica gets the same μ as the hairpin.
- **Straights are overestimated,** because nothing resists acceleration except
  the top speed cap.

The two errors point in opposite directions and partially cancel in the total,
which is exactly why a lap time in the right range is *not* evidence that the
model is right.

**Breaks in:** v1. It also breaks the maths, not just the numbers: with
downforce, `v = sqrt(mu*g/kappa)` stops being explicit, because grip depends on
the speed you are solving for. That equation becomes a root-find.

### 3. Longitudinal and lateral grip are independent budgets

The car brakes at 100% while cornering at 100%. There is no friction ellipse,
so the g-g diagram this model produces is a **box**, and `out/*_gg.png` plots the
friction circle over it so the gap is impossible to miss.

This is unphysical and it makes the car too fast, mostly on corner entry and
exit where a real driver is trading one axis against the other.

**Already measurable:** `--combined` switches on an ellipse. It costs the
reference sports car **2.65 s** at Estoril. That number is a preview, not a
result, because without load transfer and load sensitivity the ellipse is only
half the story.

**Breaks in:** v3.

### 4. Constant maximum longitudinal acceleration

One number, `ax_max`, from 0 to 280 km/h. Reality: a car is traction-limited at
low speed and power-limited at high speed, so the available acceleration falls
off roughly as 1/v once the engine is the constraint.

A single constant has to be an average over the speed range that matters, which
means it is too low out of slow corners and far too high at the top end. The
top-speed cap `v_max` is a crude patch over the missing drag-vs-power balance.

There are no gears either — no shift time, no falling out of the power band.

**Breaks in:** v2.

### 5. Constant maximum braking

`ax_brake` is constant. In reality braking is limited by aero drag plus
downforce at high speed (so a downforce car brakes *harder* from 280 than from
120) and by tyre grip lower down. Constant braking underestimates the first
part of a braking zone.

This one is the least wrong of the five: braking is closer to genuinely
friction-limited than acceleration is.

**Breaks in:** v1 (aero contribution), refined in v3.

### 6. `mu` is a single number

One scalar stands in for the entire tyre model: load sensitivity, camber,
slip angle, temperature, pressure, surface, rubber laid down, track
temperature, and the difference between front and rear axles.

The most important thing it hides is **load sensitivity** — a tyre's friction
coefficient *falls* as vertical load rises, which is why load transfer costs
grip overall and why a heavier car is slower even when grip-limited.

**Breaks in:** v3.

### 7. Mass does not affect the lap time

Not an approximation — an exact consequence of the others. Cornering gives
`m v² κ = μ m g`, so mass cancels. `ax_max` and `ax_brake` are specified as
accelerations rather than forces, so mass cancels there too.

There is a test asserting this (`TestMassInvariance`), and it should start
failing as soon as the physics is real:

- **v1:** downforce is a *force*. Its acceleration contribution is `F/m`, so a
  heavier car gets less benefit from the same wing.
- **v2:** acceleration becomes `F_traction/m`, i.e. power-to-weight.
- **v3:** load transfer scales with mass, and tyre load sensitivity turns that
  into a real time loss.

Mass is carried through v0 unused so that these are one-line changes.

### 8. Quasi-steady state

The car is assumed to be in instantaneous equilibrium at every point: it can
switch from full braking to full cornering to full acceleration with no
transient. No suspension dynamics, no tyre relaxation length, no weight
transfer taking time to settle.

**Breaks in:** not in this roadmap. A transient model is a different project.

### 9. Perfect driver, single line

The car is exactly on the centreline, at the limit, everywhere on the lap. No
driver error, no lift-and-coast, no traffic, no tyre or fuel degradation.

Crucially, **the centreline is not the racing line.** A real driver straightens
corners out — using the full track width to open up the radius — and the racing
line through a corner has a materially larger radius than the centreline. So
this assumption makes the model **pessimistic**, partially offsetting the
optimism of assumptions 3 and 4.

**Breaks in:** not in this roadmap. Racing-line optimisation is its own project
and needs track width, which OSM does not reliably provide.

### 10. Flat track

No elevation, no banking, no camber. Estoril has real elevation change — the
segment names in the OSM data literally say so (*Descida para a Curva 3*,
*Subida para a VIP*). A descent into a braking zone reduces effective braking;
a crest unloads the car and costs grip.

Gravity is treated as acting perpendicular to the track surface everywhere.

**Breaks in:** unscheduled. Needs an elevation source (SRTM), and it is a
smaller effect than 2, 3 and 4.

---

## The geometry

### 11. The OSM centreline is the truth

The circuit comes from hand-digitised OpenStreetMap ways. There is no guarantee
the mapper traced the centreline rather than an edge, and different segments
were digitised by different people at different times — visible in the data as
kinks at way boundaries.

Two checks constrain this:

- Lap length comes out **+0.02%** against the homologated 4182 m, and nothing in
  the pipeline is fitted to that figure.
- Corner radii agree with a circumcircle estimate taken directly from the raw
  nodes to within **~15% RMS**.

### 12. The curvature pipeline is a choice, and it costs ±1.3 s

Extracting κ(s) needs three parameters: the pre-resampling spacing, the spline
smoothing σ, and the width of the Savitzky-Golay window on κ. Too little
smoothing and noise invents corners; too much and real corners get rounded off
and the lap physically shrinks.

Across settings that all reproduce the lap length correctly, **the lap time
varies by ±1.3 s (2.4%)**. That is the model's honest resolution. Any claim
smaller than that is noise.

The chosen defaults (pre-resample 8 m, σ = 0.5 m, κ-filter 35 m) were calibrated
against the independent circumcircle estimate — deliberately **not** against the
lap time, which would have been circular.

### 13. Zero track width

The centreline is the only line available, and the car has no width. See
assumption 9 — this is the same limitation seen from the geometry side.

---

## What this means for reading the v0 number

`1:47.0` for the reference sports car sits in the plausible range for a fast
road car at Estoril. That is reassuring and it is **not** validation.

The errors are large and they point in both directions:

| assumption | direction |
|---|---|
| no downforce in fast corners | too slow |
| centreline instead of racing line | too slow |
| uncoupled grip (box g-g) | too fast |
| constant `ax_max`, no drag | too fast |

A model can land on a believable lap time with every one of its parts wrong,
provided the errors happen to cancel. The only way to find out is to add the
physics one layer at a time and watch which direction each layer moves the
number — which is what v1 through v3 are for.
