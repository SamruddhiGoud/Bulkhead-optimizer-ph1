Here is a **complete, production‑ready README** for your repository. It covers the tool’s purpose, installation, usage, input/output, methodology, validation, and future directions.

---

```markdown
# Bulkhead Optimizer – Phase 1  
**Damage‑Stability‑Driven Subdivision Synthesis for Inland Passenger Ships**

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

---

## Overview

This tool automatically places transverse watertight bulkheads so that a vessel satisfies the **final stage damage stability criteria** of the **IRS Stability Requirements for Inland Waterways Passenger Ships (Revision 1, July 2022)**.  

It uses a **greedy heuristic** that:
- Simulates **single‑compartment** and **two‑compartment** flooding.
- Computes the non‑linear equilibrium (added weight method, including heeling moment from passengers).
- Evaluates the residual GZ curve (righting lever, area, range, margin line).
- Inserts a new bulkhead at the midpoint of the worst failing case (single or pair).
- Repeats until all criteria are satisfied or a maximum number of bulkheads is reached.

The output is a **validated subdivision plan** that guarantees survival after flooding of **any one compartment** and **any two adjacent compartments**.

---

## Features

- **Full IRS 2022 final stage criteria**  
  - Heel angle ≤ 10° (including passenger heeling moment)  
  - Residual GZ ≥ 0.02 m up to 25° or downflooding  
  - Residual GZ area ≥ 0.0025 m·rad  
  - Bulkhead deck margin line (deck – 0.1 m) not immersed  

- **Robust equilibrium solver**  
  - Added weight method with sequential 1‑D Brent solvers (no Jacobian, stable).  
  - Permeability = 0.95 (customisable).  
  - Heeling moment from passengers (IRS 3.4.1) included in transverse equilibrium.

- **Greedy two‑compartment optimisation**  
  - Evaluates every single compartment and every adjacent pair.  
  - Inserts a bulkhead at the midpoint of the worst failing case.  
  - Respects minimum and maximum compartment length constraints.

- **Input from STEP or pre‑extracted JSON**  
  - Includes a helper script (`extract_step_sections.py`) to generate sectional JSON from a STEP hull solid.  
  - A `patch_depth_3.5.py` script to set the correct bulkhead deck height when the STEP file does not include the superstructure.

- **Clear output**  
  - CSV tables for single‑ and two‑compartment assessments.  
  - SVG plot of residual freeboard with bulkhead positions.  
  - JSON report with bulkhead coordinates and pass/fail status.

---
```
## Installation

### 1. Clone the repository
```bash
git clone https://github.com/SamruddhiGoud/Bulkhead-optimizer-ph1.git
cd Bulkhead-optimizer-ph1
```

### 2. Create a conda environment (recommended)
The tool relies on `pythonocc-core` for STEP import and `scipy` for numerical solvers.
```bash
conda create -n occ_env python=3.10
conda activate occ_env
conda install -c conda-forge pythonocc-core=7.7.2 numpy scipy
```

### 3. (Optional) Install additional dependencies
```bash
pip install -r requirements-step.txt   # if you plan to use STEP extraction
```

---

## Usage

### 1. Prepare your hull model

#### Option A: From a STEP file (recommended)
```bash
python extract_step_sections.py rcv_stab.stp --out rcv_model.json
```
Then set the correct bulkhead deck height (ask your naval architect). For example, if the deck is 3.5 m above baseline:
```bash
python patch_depth_3.5.py   # creates rcv_model_bhd_3.5.json
```

#### Option B: Use an existing JSON model
If you already have a JSON file with stations, draft, displacement, and CG, you can skip the STEP extraction and directly patch the depth.

### 2. Run the two‑compartment bulkhead optimizer
```bash
python inland_optimizer_2comp.py rcv_model_bhd_3.5.json --out results_2comp_final --max-bulkheads 15
```
- `--out` : output folder (created if not exists).  
- `--max-bulkheads` : maximum number of internal bulkheads to try (default 15).  

The algorithm will print each insertion step. Example output:
```
Iteration 1: inserted bulkhead at 3.688 m (due to single failure: Single0)
...
All single compartments and all adjacent pairs pass after 10 bulkheads.
```
After completion, the output folder contains:
- `final_compartments.csv` – single‑compartment assessment  
- `two_compartment_pairs.csv` – adjacent‑pair assessment  
- `rf_curve.svg` – residual freeboard curve with bulkhead positions  
- `report.json` – structured summary

### 3. Validate against an existing design (optional)
Use the provided `check_mentor.py` script to test any user‑defined bulkhead arrangement. Edit the `bulkheads` list inside the script, then run:
```bash
python check_mentor.py
```
This will assess every single compartment and every adjacent pair against the same IRS criteria and report pass/fail.

---

## Input File Format (JSON)

The tool expects a JSON model with the following structure (example from `rcv_model_bhd_3.5.json`):

- `stations` : list of transverse sections; each has `x` (m), `breadth` (m), `depth` (m), and optionally `polygon` (list of [y, z] points).  
- `num_passengers` : used to compute the heeling moment (IRS 3.4.1).  (not in our current json)
- `min_compartment_length` : the shortest allowed compartment length; the algorithm will not split below this value.  
- `max_compartment_length` : the longest allowed compartment length; used as a soft constraint (the algorithm may produce longer if needed, but respects it as a cap).

---

## Output Interpretation

- **PASS** – the compartment (or pair) satisfies **all** IRS final stage criteria.  
- **FAIL** – one or more criteria are violated; the `reasons` field lists the specific failures (e.g., heel > 10°, margin line immersed, insufficient GZ or area).  
- The greedy algorithm stops when **all single compartments** and **all adjacent pairs** pass. The final bulkheads are printed in metres from aft perpendicular.

---

## Methodology Summary

1. **Equilibrium solver**  
   - Uses the **added weight method** (floodwater weight added at compartment centroid).  
   - Solves sequentially for sinkage, trim, and heel using `scipy.optimize.brentq` (1‑D bracketing).  
   - Includes the **heeling moment from passengers** (IRS 3.4.1) as a fixed transverse moment.

2. **GZ curve**  
   - Computes residual GZ from equilibrium heel up to 25° or downflooding angle (whichever comes first).  
   - Determines downflooding when residual freeboard becomes negative.  
   - Integrates area and extracts maximum GZ.

3. **Greedy two‑compartment optimisation**  
   - Starts with only the aft and forward end bulkheads.  
   - At each iteration:  
     - Creates compartments from current bulkheads.  
     - Assesses every single compartment and every adjacent pair.  
     - If all pass, stops.  
     - Otherwise, identifies the worst failing case (single or pair) using a vulnerability score.  
     - Inserts a new bulkhead at the midpoint of the failing case (or the larger of the two compartments if a pair fails).  
   - Repeats until all criteria pass or `max_bulkheads` is reached.

---

## Validation

We tested the tool on a 75 m river cruise vessel (displacement 1313 t, KG 4.603 m, bulkhead deck 3.5 m).  
- The **mentor’s empirical design** (bulkheads at 2.0, 10.5, 17.5, 21.5, 33.0, 43.0, 51.0, 60.0, 65.0, 69.5 m) passed all single compartments but failed the **two‑compartment** requirement for the pair spanning 2.0–17.5 m (margin line immersed, zero residual GZ).  
- The **optimiser** produced 11 compartments:  
  `[-1.0, 3.688, 8.375, 13.062, 17.75, 27.125, 36.5, 45.875, 55.25, 59.938, 64.625, 74.0]`.  
  **All single compartments and all adjacent pairs passed**.

This demonstrates that the greedy heuristic can automatically detect and fix vulnerabilities that traditional rule‑of‑thumb subdivision might miss, thereby improving safety.

---

## Limitations & Future Work

- **Greedy algorithm** – not a global optimiser; it minimises the number of bulkheads *implicitly* but does not guarantee the absolute minimum.  
- **Intermediate flooding stages** (25%, 50%, 75% flood build‑up) are not modelled; only the final stage is checked.  
- **Cross‑flooding** and **free‑surface effect** are not included.  
- **Two‑compartment** damage is evaluated for **full beam** damage only; asymmetric damage (port/starboard) is not yet implemented.  
- **Performance** – each equilibrium solve can take 1‑2 seconds; optimisation with 15 iterations may take a few minutes.

**Planned for Phase 2:**  
- Genetic algorithm to truly minimise bulkhead count and positions.  
- Intermediate flooding stages.  
- Cross‑flooding and free‑surface correction.  
- Support for port/starboard asymmetric damage.

---

## License

This project is released under the **MIT License** – free to use, modify, and distribute for academic and commercial purposes.

---

## Contact & Contributions

For questions, bug reports, or feature requests, please [open an issue](https://github.com/SamruddhiGoud/Bulkhead-optimizer-ph1/issues) on GitHub. Contributions are welcome via pull requests.

**Author:** Samruddhi Goud – [GitHub Profile](https://github.com/SamruddhiGoud)

---

*This tool is provided as a proof‑of‑concept for preliminary design. Always verify final subdivision plans with a certified classification society or approved software before construction.*
```
