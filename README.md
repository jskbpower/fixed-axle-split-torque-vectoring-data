# Fixed axle split rear torque vectoring data

Numerical records for the revised article *Rear Torque Vectoring Feedforward for Lap Time Optimisation with a Fixed Axle Split in a Three Motor Electric Vehicle*, by Longjie Ren and Lin Chen. Version 2.1.0 provides the revised comparison with tyre aligning moments and constraints at the three interior collocation points in each interval.

The front axle receives 35% of positive drive torque. The two rear motors share the residual 65%. The study uses two uniform friction multipliers, 0.92 and 0.60. Zhejiang, Shanghai, Milford and Madrid supplied the calibration runs. Suzuka, Nürburgring and Sepang were held out. All times refer to this simulation model.

## Start here

- `results/surface_transfer.csv` identifies the 70 principal laps. Join it to `trajectories/index.csv` and `diagnostics/full_collocation.csv` on `trajectory_id`. Use the file field, as the identifiers are stable study keys with gaps.
- `results/summary.csv` gives the development, held-out and seven-circuit totals. Use the `held_out` rows to reproduce the primary comparison. Lap time excludes numerical penalties. Objective values include them.
- `additional/index.csv` identifies 39 separate laps for numerical and conventional-controller checks. Eighteen use the updated vehicle equations. The other 21 document the change of formulation before the addition of aligning moments.
- `checks/` contains the revision history, two held-out mesh tests, a constraint comparison on dry Suzuka, a power check and 62 paired short replays. Its 18 trajectory files represent ten extra grid runs and eight branch records. The four branches retaining interior limits reuse the corresponding principal solutions. Keep the four relaxed solutions out of the principal comparison.
- `DATA_DICTIONARY.md` explains units, labels, array order and diagnostic limits. `tables.csv` lists the number of records and fields in each study table.
- The code under `scripts/` checks recorded data and refits control laws. It does not require a MATLAB installation, a vehicle simulator or a lap optimiser.

## Results on the three held-out circuits

Savings are relative to equal rear torque on the same surface. For retention, divide the summed savings by the sum saved by free rear allocation on the same circuits, then multiply by 100. Sum before rounding. Negative entries mean a longer total time.

| Evaluation road | Calibration and allocation | Saving (s) | Retained (%) |
| --- | --- | ---: | ---: |
| Dry | Dry constant | 1.769 | 41.64 |
| Dry | Dry gain map | 2.316 | 54.51 |
| Dry | Free rear allocation | 4.249 | 100.00 |
| Wet | Dry constant | −1.222 | −19.22 |
| Wet | Dry gain map | 2.141 | 33.66 |
| Wet | Wet constant | 4.146 | 65.18 |
| Wet | Wet gain map | 5.621 | 88.37 |
| Wet | Free rear allocation | 6.361 | 100.00 |

## Numerical comparisons

| Case | Nominal 3 m | Finer 1.5 m | Alternative 3 m start |
| --- | ---: | ---: | ---: |
| Dry Suzuka, constant minus map (s) | 0.116062 | 0.106481 | 0.178843 |
| Wet Sepang, constant minus map (s) | 0.557647 | 0.568019 | — |
| Dry Suzuka, map retention (%) | 47.60 | 51.57 | — |
| Wet Sepang, map retention (%) | 93.42 | 94.10 | — |

The alternative start repeats only the constant and the map. The equal and free laps were reoptimised for each finer grid. A dash means the comparison was not run. These measurements quantify sensitivity of local solutions on two circuits.

On dry Suzuka, a separate test removed only the interior path and slew constraints. Both versions retained dynamics at the three interior points in each interval. Reinstating the limits reduced the saving over equal torque from 1.603 to 0.776 s for the map, and from 1.640 to 1.631 s for free allocation. Map retention fell from 97.74% to 47.60%. The time difference between the two feedforward laws changed by 0.003 s. Each relaxed solution violated some of the omitted limits. Tables S16 and S17 separate historical changes from this within-model comparison.

## Running the checks

Use an extracted copy with Python 3.11. The checks were run with Python 3.11.5, NumPy 1.24.3 and SciPy 1.11.1. Run the following from the directory containing this file. Leave assertions enabled. Preserve line endings for checksum verification.

```sh
python -m pip install -r requirements.txt
python -B scripts/check_cases.py
python -B scripts/check_additional.py
python -B scripts/check_grid.py
python -B scripts/check_yaw_balance.py
python -B scripts/check_fit.py
python -B scripts/refit_coefficients.py
python -B scripts/check_manoeuvres.py
python -B scripts/check_comparisons.py
python -B scripts/check_switch.py
python -B scripts/check_replay.py
```

- The first check verifies the size and SHA-256 digest of each file listed in `manifest_sha256.csv`. The manifest omits itself. It then integrates the 70 recorded trajectories, checks motor limits and pedal overlap and evaluates the allocation laws. The next checks cover the additional laps, event counts, response statistics, comparisons at common stations and matched inputs.
- The yaw check reconstructs the cubic yaw-rate history over each interval, differentiates it at each of the 356,610 internal points and verifies the moment balance using the exported force-moment and aligning-moment histories.
- Refitting uses the archived free-allocation trajectories. It prints 20 solutions, comprising the full fit and four leave-one-development-circuit-out fits for each law and road. Check the predictions and loss as well as the coefficients, since different numerical libraries can return slightly different parameters on flat portions of the loss.
- The manoeuvre script recomputes steering differences, paired yaw increments and step sensitivity for the three vehicle manoeuvres. Primary transient statistics are also reproduced from the exported time histories. The code uses the recorded results for the smaller integration step.
- The three additional scripts check the mesh, historical and power summaries, the four paired constraint tests and the short replay records. The last script reconstructs the common driver inputs and both constrained torque sequences, then checks response differences at two integration steps.

## Scope

Version 1.1.0 records the original discretisation. Here, the original 77-lap diagnostic, 63 matched historical cases and the intermediate dry runs have separate identifiers or files. In particular, the first four steps in Table S16 track changes before the vehicle model was updated. Within those steps the appropriate baseline is in `diagnostics/historical_baseline.csv`. The last row is the current calculation. Changing the vehicle equations also changes the fitted parameters and can change the local solution.

The allocation rule is imposed at the mesh nodes. Linear interpolation supplies the control for each interior point. Re-evaluating the nonlinear law there can give a different torque. The package reports these discrepancies. Passing the checks at a finite set of points establishes neither feasibility at all continuous times nor global optimality. The archived problem residuals come from the solver and the study verification tools. Public scripts read those fields, check them against the acceptance thresholds and recompute the quantities listed above.

The three manoeuvres use numerical vehicle models. The circle compares trims at common targets. The steering cycle and acceleration in a bend replay the same prescribed commands. These tests do not measure an experimental lap time or a closed-loop lap with a tracking driver. The tyre identification files, simulator models, commercial libraries and lap optimisation program are excluded. The numerical records and scripts support an independent check of the reported comparisons and calibration.
