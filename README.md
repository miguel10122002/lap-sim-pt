# lap-sim-pt

A lap time simulator for Portuguese circuits, starting with the Autódromo do Estoril. Built in the open, one version at a time, with the error bars shown rather than hidden.

**Status: v0** — point-mass, no aerodynamics. Estoril in `1:47.0` for a generic sports car.

---

## Result

```
circuit   Autódromo do Estoril  (4183 m, clockwise)
car       generic sports car: m=1400 kg, mu=1.45, ax_max=5.5 m/s^2, ax_brake=13.0 m/s^2

  LAP TIME   1:47.005
  avg speed  140.7 km/h
  top speed  280.8 km/h
  min speed   46.2 km/h  (Variante / Gancho)
  peak lat    1.45 g
```

![Estoril v0 speed profile](out/estoril_generic_sports_car_v0.png)

The three limit curves and the final profile that is their minimum, with the
curvature that produced them underneath.

| car | v0 lap time |
|---|---|
| generic sports car | 1:47.0 |
| hot hatch | 2:08.1 |
| formula student | 2:14.1 |

The Formula Student car being *slower* than the hot hatch is not a bug: it is geared for autocross and tops out around 120 km/h, which is a catastrophe on a circuit with a 900 m main straight. The model is telling the truth about a car in the wrong place.

## Error bars

Two independent numbers say the geometry is sound, and one says how much to trust the lap time:

- **Lap length** comes out at 4182.8 m against a homologated 4182 m — **+0.02%**. Nothing in the pipeline is fitted to that number, so it is a genuine check.
- **Corner radii** agree with an independent circumcircle estimate taken straight off the raw OSM nodes to within ~15% RMS.
- **Lap time varies by ±1.3 s (2.4%)** across curvature-pipeline settings that all reproduce the lap length correctly.

That ±1.3 s is the honest resolution of this model right now. Any conclusion smaller than that is noise, and this is *before* counting the physics that v0 simply does not have.

## Running it

```bash
pip install -r requirements.txt

python scripts/build_track.py --circuit estoril   # OSM -> centreline + kappa(s)
python scripts/run_v0.py     --circuit estoril    # solve + figures into out/
python -m pytest tests/ -q                        # 28 tests
```

`build_track.py` uses a cached OSM extract committed to `data/raw/`; pass `--refetch` to pull a fresh one from Overpass.

## The algorithm

Quasi-steady-state, three passes. This is what every lap simulator does, and it is worth internalising:

1. **Lateral limit** — at each point the corner radius caps speed: `v = sqrt(mu*g/kappa)`. On its own this profile is impossible; it jumps from hairpin to straight instantly.
2. **Forward pass** — starting from the slowest point on the lap, integrate forward under the available longitudinal acceleration, clipping to the lateral limit. Enforces *you cannot leave a corner faster than you can accelerate out of it*.
3. **Backward pass** — the same in reverse under braking. Enforces *you must already be slow enough when you arrive*.
4. **Final profile** is the point-by-point minimum of the three.
5. **Lap time** is `∫ ds/v(s)`.

Starting both passes at the **global minimum** of the lateral limit is what makes a single sweep around the closed lap exact instead of iterative: no point can force the slowest corner slower still, so it is a fixed point of both passes.

### Getting kappa(s) right is the actual work

![Estoril geometry and curvature](out/estoril_geometry.png)


The solver is forty lines. The curvature profile is where the error budget lives, and it took three attempts:

- **Smoothing spline, not interpolating.** Curvature is a second derivative, so it amplifies digitising noise brutally. A 0.5 m misplaced node over a 10 m baseline invents a 50 m radius in the middle of a straight.
- **Uniform pre-resampling before fitting.** This was the fix that mattered. Mappers put 8 nodes on a 900 m straight and one every 2 m in a chicane, and a smoothing spline spends its residual budget *per point* — so the straights soaked up all the smoothing while the corners kept their kinks. Resampling to uniform spacing first makes the budget uniform per *metre*. Before this fix, corner radii bounced non-monotonically with the smoothing parameter (a noise signature); after it, they hold steady.
- **Calibrated against an independent estimate**, not against the lap time. Circumcircle radii computed directly from the raw nodes over a 60 m baseline gave the target; the spline parameters were chosen to match it while preserving lap length.

## What v0 assumes

Five parameters: mass, μ, max acceleration, max braking, top speed. **Mass currently does nothing** — the car is grip-limited everywhere, so it cancels exactly. There is a test asserting that, and it stops being true the moment aero arrives.

Every assumption, and which version breaks it, is in [`docs/assumptions.md`](docs/assumptions.md). The short version of the biggest three:

- **No aerodynamics.** Grip is speed-independent, so fast corners are badly underestimated. → v1
- **Constant longitudinal acceleration.** No torque curve, no gears, no drag, so the straights are optimistic. → v2
- **Grip is uncoupled.** The car brakes at 100% while cornering at 100%; the g-g diagram is a box, not an ellipse. → v3

That last one is already measurable: `--combined` turns on a friction ellipse and costs the sports car **2.65 s**.

## Roadmap

| version | adds | breaks |
|---|---|---|
| **v0** ✅ | point mass, three-pass solver, OSM geometry | — |
| v1 | downforce and drag, speed-dependent grip | explicit corner speed becomes implicit |
| v2 | torque curve, gear ratios, transmission losses | constant `ax_max` |
| v3 | friction ellipse, load transfer, tyre load sensitivity | uncoupled grip; mass finally matters everywhere |

Then: correlate against published times for cars of known specification, and document *why* it is wrong, not just by how much.

## Data

Circuit geometry from [OpenStreetMap](https://www.openstreetmap.org/), © OpenStreetMap contributors, licensed [ODbL](https://opendatacommons.org/licenses/odbl/). The cached Overpass extract is in `data/raw/`.

The stitcher pulls every `highway=raceway` way in a bounding box, joins them into closed loops by shared node id, and picks the loop matching the homologated length — which correctly rejects the pit lane, the long-lap loop and the kart track without any manual editing.

## Licence

MIT — see [LICENSE](LICENSE).
