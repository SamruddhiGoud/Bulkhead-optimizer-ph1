# Bulkhead optimisation after floodable length

Research prototype for the workflow selected in the log entry dated
**1 June 2026**:

1. predict an initial bulkhead arrangement using a floodable-length screen;
2. run damage cases and residual-stability checks;
3. identify weak locations;
4. optimise the weak locations in a later stage.

The active hull is `geometry files/rcv_stab.stp`. The older KCS file is retained
only as a small test fixture.

## Current Loading Condition

The current RCV run uses:

| Input | Value |
| --- | ---: |
| Displacement | 1313 t |
| Seawater density | 1.025 t/m3 |
| LCG | 36.255 m |
| TCG | 0.000 m |
| KG | 4.603 m |

The STEP coordinate frame is preserved. The hull extends longitudinally from
`x = -1.0 m` to `x = 74.0 m`.

## What Has Been Implemented

### 1. STEP hull preprocessing

`extract_step_sections.py`:

- imports the closed STEP solid with OpenCascade;
- slices it at 61 transverse stations;
- reconstructs each closed transverse section as a polygon;
- stores those polygons in `examples/rcv_stab_screening.json`;
- derives a reference draft from displacement and water density.

The current reference draft is approximately `1.3433 m`.

### 2. Initial bulkhead prediction

`bulkhead_optimizer.py`:

- estimates reserve volume from the sectional polygons;
- uses a configurable floodable-volume fraction;
- marches longitudinally to create an initial arrangement;
- generates 10 compartments for the current RCV configuration.

This is a heuristic floodable-length screen, not a regulatory floodable-length
calculation.

### 3. Damage-case generation

For each predicted compartment, three cases are created:

- full-width flooding;
- port-side flooding;
- starboard-side flooding.

The current arrangement therefore produces 30 damage cases.

### 4. Damaged equilibrium

For each case, the solver uses the lost-buoyancy method. It iterates sinkage,
trim, and heel until the following residuals are small:

- submerged volume matches `displacement / water density`;
- longitudinal CG-to-CB lever approaches zero;
- transverse CG-to-CB lever approaches zero.

The supplied displacement, LCG, TCG, and KG are explicit inputs.

### 5. Screening outputs

For each converged damage case, the program records:

- sinkage, trim, and heel;
- minimum residuary freeboard and its location;
- residual GZ screening curve over 20 degrees;
- maximum GZ and area under the screening curve;
- threshold violations.

The current assumed RF threshold is `0.10 m`. This is a configurable early
design margin, not an IMO-prescribed value. Override it without editing the
model:

```powershell
python bulkhead_optimizer.py examples\rcv_stab_screening.json --out output_rcv_rf150 --rf-min 1.50
```

Current RF sensitivity:

| RF threshold | Failing cases |
| --- | ---: |
| 0.10 m | 0 |
| 0.50 m | 0 |
| 1.00 m | 0 |
| 1.25 m | 0 |
| 1.50 m | 1 |
| 1.75 m | 9 |
| 2.00 m | 25 |

The first full-width compartment is the first case to fail when the RF design
margin is raised to `1.50 m`.

### 6. IMO-style residual-stability screen

The code now reports the residual-stability checks recorded in the research
log. These are configurable screening checks. They are not, by themselves, a
statutory IMO/SOLAS compliance assessment for the selected river cruise vessel:

| Check | Configured value |
| --- | ---: |
| Maximum equilibrium heel when deck edge is immersed | 15 deg |
| Relaxed maximum heel when deck edge is not immersed | 17 deg |
| Positive residual GZ range beyond equilibrium | 20 deg |
| Minimum maximum residual GZ within that range | 0.10 m |
| Minimum area under the residual GZ curve | 0.0175 m.rad |

The program evaluates these checks independently for every generated damage
case and writes pass/fail columns to `output_rcv/damage_cases.csv`.

Opening immersion is reported as **not evaluated** because protected and
unprotected openings have not yet been supplied as geometry or metadata.

Outputs are written to:

- `output_rcv/report.json`;
- `output_rcv/damage_cases.csv`;
- `output_rcv/rf_curve.svg`.

At the current `RF_min = 0.10 m` setting, RF is not the governing failure mode.
The latest baseline run evaluates 60 cases and flags all of them because the
positive residual GZ range does not reach 20 degrees before deck-edge immersion
or curve termination.

## Current Pre-Optimisation Diagnostics

The June 2026 working state is now:

| Issue | Current status |
| --- | --- |
| Bulkheads too uniform | Still not solved. The current floodable-length predictor now tends to hit the minimum compartment length through most of the parallel body. Treat the generated bulkheads as a diagnostic arrangement, not an optimised arrangement. |
| No failed cases | Solved for screening purposes after correcting the GZ range check. The current baseline flags all generated cases because positive residual GZ range is less than 20 degrees before deck-edge immersion or curve termination. |
| RF curve almost flat | Partly addressed. `--sweep-damage-length` now creates an independent sliding damage RF sweep in `damage_sweep.csv` and `damage_sweep.svg`. RF is still not the governing failure mode in the current model. |
| KG above deck edge | Reclassified. The supplied KG can be plausible for a river cruise vessel with superstructure, but the STEP file only represents the hull/margin geometry. The vertical datum and downflooding openings still need confirmation. |
| GZ values too large | Partly addressed. GZ range and area are now clipped when deck edge immerses during the heel sweep, which prevents counting a full 20 degrees when the deck edge is already immersed. Values are still screening values, not statutory GZ calculations. |

Latest baseline command:

```powershell
python bulkhead_optimizer.py examples\rcv_stab_screening.json --out output_rcv --sweep-damage-length 11.25 --sweep-spacing 5.0
```

Latest baseline result:

- predicted compartments: 20;
- evaluated damage cases: 60;
- RF pass count: 60 / 60;
- heel pass count: 60 / 60;
- GZ range pass count: 0 / 60;
- GZ max pass count: 60 / 60;
- GZ area pass count: 60 / 60.

This means optimisation should not start yet. The next modelling decision is
whether the deck-edge/margin-line definition is correct for the vessel with
superstructure. If it is correct, the dominant problem is residual GZ range. If
it is not correct, the GZ range failures may be artificial.

## Not Yet Implemented

The following work remains outside the completed scope:

- automatic optimisation of weak bulkhead positions;
- real compartment boundaries imported from CAD;
- permeability by compartment type;
- tank free-surface moments;
- openings and downflooding checks;
- progressive flooding and cross-flooding;
- regulatory SOLAS probabilistic damage-case generation;
- statutory residual GZ assessment, opening checks, and independent validation;
- structural, operational, and cost constraints for optimisation.

The current output is an early-design screening result. It must not be treated
as an IMO/SOLAS compliance result.

## Important Warning

The supplied `KG = 4.603 m` is above the `3.55 m` deck-edge depth represented
by the STEP hull. This may be valid if elevated weights or superstructure are
included in the loading condition, but it should be confirmed.

## Run

Install the STEP reader once:

```powershell
python -m pip install --target .deps -r requirements-step.txt
```

Regenerate sectional polygons from the RCV hull:

```powershell
python extract_step_sections.py "geometry files\rcv_stab.stp" --displacement 1313 --water-density 1.025 --cg 36.255 0 4.603 --stations 61 --out examples\rcv_stab_screening.json
```

Run the damage screen:

```powershell
python bulkhead_optimizer.py examples\rcv_stab_screening.json --out output_rcv
```

Run tests:

```powershell
python -m unittest discover -s tests -v
```
