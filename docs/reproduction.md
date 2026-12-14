# Reproducing the PTS study

[Build PTS](../README.md#build-on-windows-x64) first. Run all commands from the repository root in the same PowerShell session. To check the stored tables and the SHA-256 fingerprints of the selected source files and model inputs, only Python 3.12 is required.

```powershell
$py = '.\.venv\Scripts\python.exe'
$study = 'docs/papers/pts-hybrid-kernel'
& $py -B "$study/prototype/reproduction/host.py" --files
```

The source fingerprints refer to this public distribution. The reference tables and numerical summaries retain the study values. Rebuilt executables can vary with compiler version, build directory and debug metadata. The checks compare numerical outputs independently of executable bytes. Use the standard Python interpreter with assertions enabled.

## Steam cycle

The [plant](../tests/models/M4-SYS01/model.yaml), [initial conditions](../tests/models/M4-SYS01/initial-condition.sinic), [initialization](../tests/models/M4-SYS01/scenario-initialize.yaml), [control program](../tests/models/M4-SYS01/scenario-runtime.yaml) and [solver settings](../tests/models/M4-SYS01/solver-rt.yaml) define the 20 MW case. The scripts impose a load reduction at 40.2 s and restore the load at 46.2 s. The experiment runs for 60 s with a 20 ms base cycle.

```powershell
& $py -B "$study/transient/reproduction/cycle.py" --run --files
& $py -B "$study/prototype/reproduction/feedback.py" --run --files
& $py -m pip install -r requirements-study.txt
& $py -B "$study/prototype/reproduction/host.py" --run --files
```

| Script | What to look for | Reference |
| --- | --- | --- |
| [cycle.py](papers/pts-hybrid-kernel/transient/reproduction/cycle.py) | Reconstruct generator torque from the shaft balance. The separate comparison executable moves the phase projection and changes two cycle ends at 41.72 s and 54.50 s. | [Torque and phase checks](papers/pts-hybrid-kernel/transient/data/audit.json) · [time series](papers/pts-hybrid-kernel/transient/data/cycle.csv) · [differences](papers/pts-hybrid-kernel/transient/data/differences.csv) |
| [feedback.py](papers/pts-hybrid-kernel/prototype/reproduction/feedback.py) | Compare governor periods of 20, 100 and 200 ms. Some constrained runs deliberately fail. The rejected 41.6–41.8 s request must return the eight unchanged values at 41.6 s. | [Checks](papers/pts-hybrid-kernel/prototype/data/tests.json) · [sampled values](papers/pts-hybrid-kernel/prototype/data/feedback.csv) |
| [host.py](papers/pts-hybrid-kernel/prototype/reproduction/host.py) | Validate the packaged FMU with FMPy. Compare eight outputs across the embedded, native and FMI paths at 3,000 cycle ends for each governor period, then introduce a one-cycle valve delay. | [Interface comparisons](papers/pts-hybrid-kernel/prototype/data/host.json) |

The peak chest-pressure difference between the 20 and 200 ms controller cases is 30.884 kPa at full cycle resolution and 30.733 kPa on the 200 ms output grid. Reporting the sampling interval matters for the peak.

The scripts store temporary results in dedicated subdirectories under `out/development/`. Allow about 100 MB for trajectories plus space for the comparison build and the temporary FMU. Routine CLI output is sampled every ten cycles. The phase, retry and interface checks need individual cycles. The comparison target builds a separate translation unit in the build directory and leaves the solver source unchanged.

## P16

The public distribution contains the case model and scripts. Keep the scans, digitized readings and any tables or plots combining observations with simulations on your own machine. The plotting script reads both initial power labels from the local inputs. The three distributed CSV files contain only M4-SYS01 simulation results.

The field case uses measurements digitized from scanned figures. Obtain the following reports from Lund University and save them in a local folder such as `out/reports`. Keep the original PDF bytes so that the page coordinates can be verified.

| Local filename | Source | Use |
| --- | --- | --- |
| `p16t.pdf` | K. Eklund, [Linear Drum Boiler-Turbine Models](https://lucris.lub.lu.se/ws/portalfiles/portal/4403156/8525171.pdf), 1971, figs. 5.5 and 5.10 | Valve position, pressure, water level and power |
| `data3192.pdf` | R. D. Bell and K. J. Åström, [Dynamic Models for Boiler-Turbine Alternator Units](https://lucris.lub.lu.se/ws/portalfiles/portal/4724874/8777992.pdf), TFRT-3192, 1987, PDF pages 91 and 94 | Fuel, steam and feedwater inputs |

```powershell
& $py -m pip install -r requirements-study.txt
& $py -B "$study/prototype/field/prepare.py" out/reports
& $py -B "$study/prototype/reproduction/drum_dynamics.py"
```

[prepare.py](papers/pts-hybrid-kernel/prototype/field/prepare.py) verifies the scans, digitizes the curves and checks all four tables before simulation. It writes the inputs to `out/development/p16/inputs`. If a scan is replaced by a different edition, check the calibration before using it. The extraction runs offline and does not redistribute the source documents.

[drum_dynamics.py](papers/pts-hybrid-kernel/prototype/reproduction/drum_dynamics.py) uses the [C++ case](papers/pts-hybrid-kernel/prototype/reproduction/p16.cpp) and [circulation equations](papers/pts-hybrid-kernel/prototype/reproduction/circulation.hpp). At each load, 18 first-pulse points calibrate two gains. The next 11 points score the second pulse without resetting the state. Read the four lines beginning with `Table 1` for the root-mean-square errors. Imposed steam flow is an input, so its prediction error is omitted. The script checks the time series against the reference digest and writes `out/development/p16/results/p16_dynamics.csv`.

## Figures

Use ReportLab and the Times New Roman family installed on Windows. After the P16 run, generate all seven figures with the command below. Add `--steam` to skip the field figure if you only ran the steam cycle.

```powershell
& $py -B "$study/prototype/reproduction/diagrams.py"
```

The PDFs are written to `out/development/figures/`. The steam-cycle plots use the published numerical tables. The field plot uses the locally reconstructed time series.
