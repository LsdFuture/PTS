# PTS · Power and Thermal Simulation System

[中文说明](README.zh-CN.md) · [Model a steam cycle](#model-a-steam-cycle) · [Build](#build-on-windows-x64) · [Run a load change](#run-a-load-change) · [License](LICENSE)

PTS computes steady initial conditions and simulates transients and closed-loop control in power and thermal systems. It solves the fluid network, heat exchangers and rotating machinery together so you can follow changes in pressure, flow, temperature, shaft speed and valve position after a load change.

**Build a plant with configuration files. The equipment equations and solver run in C++20.** To use existing components, edit the model, initial conditions and operating scenario. The `sim-cli` command compiles, initializes and runs the model. Python can drive an external controller, automate runs or analyze results. This distribution includes source code and command-line tools. The graphical interface is outside its scope.

## Modeling capabilities

`sim-cli model catalog` lists 38 available components, including pipe segments, boundaries, devices and connections. Each entry identifies the component type (`type_id`), where it belongs in the model (`source_section`), its `ports` and its parameter `fields`.

| Area | Examples |
| --- | --- |
| Fluid networks | Pipe segments, flow paths, boundaries, two-phase control volumes, single-phase compressible flow and phase change |
| Pumps, valves and shafts | Centrifugal pumps, actuated regulating valves, check valves, double-inertia shafts, motors and generators |
| Steam cycles | Steam turbine stage groups, U-tube and once-through steam generators, surface condensers, deaerators and closed feedwater heaters |
| Gas systems and heat transfer | Compressors, gas turbines, two-stream and multi-medium heat exchangers, thermal walls, thermal capacitance and heat pipes |
| Control and co-simulation | Built-in PI controllers, timed events, input rate limits, [native signal process](docs/signal-module.md) and [FMI 2.0 Co-Simulation](docs/fmi-module.md) |

PTS includes SEUIF97 for water and steam and a fixed-composition ideal gas model for helium–xenon mixtures. Carbon dioxide calculations require a separate CoolProp runtime. Some acceleration options also require a `.ptsprop` property table.

## Model a steam cycle

The [M4-SYS01 example](tests/models/M4-SYS01/) models a 20 MW class steam cycle. The diagram shows the main water and steam circuit, shaft and speed controller. It omits the primary circuit, cooling water and blowdown branch.

```mermaid
flowchart LR
    SG[Steam generator] --> V[Steam valve] --> T[Steam turbine]
    T --> C[Condenser] --> P[Feedwater pump] --> SG
    T -->|Drive torque| S[Turbine-generator shaft]
    L[Load torque] --> S
    S -.->|Speed| G[PI governor]
    G -.->|Opening command| V
```

### 1. Define the network, initial conditions and scenario

Start by copying the example directory. All six input files use **strict JSON syntax**, including the files with a `.yaml` extension. Field names indicate units, such as pascals for `pressure_pa` and kelvin for `temperature_k`.

| File | What to configure |
| --- | --- |
| [model.yaml](tests/models/M4-SYS01/model.yaml) | Select the fluid and property backend in `fluid_systems`. Define the network in `pipe_segments` and `flow_paths`. Add equipment and boundaries through `devices`, `connections` and `boundary_ports`. |
| [initial-condition.sinic](tests/models/M4-SYS01/initial-condition.sinic) | Give each component its initial state by ID, such as the pressure and temperature of a pipe segment. Use SI units. |
| [scenario-initialize.yaml](tests/models/M4-SYS01/scenario-initialize.yaml) and [solver-initialize.yaml](tests/models/M4-SYS01/solver-initialize.yaml) | Set boundary conditions and convergence settings for steady initialization. |
| [scenario-runtime.yaml](tests/models/M4-SYS01/scenario-runtime.yaml) and [solver-rt.yaml](tests/models/M4-SYS01/solver-rt.yaml) | Define time-dependent boundaries, input events and controllers. Choose the time step, allowed substeps and iteration limits. |

### 2. Connect a feedwater pump

Look up `centrifugal_pump_v1` in the catalog. Its `source_section` is `connections`. The example places this [pump entry](tests/models/M4-SYS01/model.yaml#L334-L358) in the `connections` array of `model.yaml`. The pump draws water from the condenser hotwell and discharges into the feedwater header. Its mechanical port connects to the load end of the pump shaft.

```json
{
  "id": "main_feedwater_pump",
  "type": "centrifugal_pump_v1",
  "inlet":  { "pipe_segment": "hotwell_and_pump_suction" },
  "outlet": { "pipe_segment": "feedwater_header" },
  "shaft":  { "device": "feedwater_pump_shaft", "port": "load_shaft" },
  "characteristic": {
    "design_volume_flow_m3_s": 0.02698,
    "design_head_m": 646.0,
    "design_speed_rad_s": 314.1592653589793,
    "shutoff_head_ratio": 1.15
  },
  "hydraulic_efficiency": 0.78,
  "minimum_liquid_mass_fraction": 0.999,
  "maximum_mass_flow_kg_s": 40.0,
  "maximum_torque_nm": 1500.0,
  "nominal_speed_rad_s": 314.1592653589793
}
```

`design_head_m` specifies a head of 646 m at the design point. During a run, the [centrifugal pump model](src/devices/centrifugal_pump.cpp) evaluates the head `H` at the current flow and speed, computes the pressure rise `Δp = ρgH` and couples the pump to the shaft through efficiency and power balance. The pump characteristic and the network together determine the actual flow.

### 3. Solve the coupled system

1. **Compile the model.** The [model compiler](src/model/minimal_compiler.cpp) checks IDs, ports and parameters, maps unknowns to equations and writes a `.simpkg` model package.
2. **Initialize at steady conditions.** PTS holds the time-zero boundaries and inputs fixed. It uses the supplied initial states as a starting point to solve the physical equations for the transient run.
3. **Advance in time.** The [equation assembler](src/solver/network_equation_assembly.cpp) applies backward Euler to mass and energy accumulation terms and combines the conservation laws with equipment equations. The [solver](src/solver/five_equation_network.cpp) updates the state with Newton iterations and uses KLU for each sparse linear solve.
4. **Close the loop.** In this example the governor reads turbine speed every 20 ms and updates the steam valve command. Valve motion changes steam flow and turbine torque, which in turn affects shaft speed.

## Build on Windows x64

Install Git, Python 3.12 and Visual Studio 2022 with the MSVC x64 C++ tools, Windows SDK, CMake 3.25 or newer and Ninja. Open PowerShell in a short local path. If you already have a checkout, start at `python -m venv` in the repository root.

```powershell
git clone https://github.com/LsdFuture/PTS.git
Set-Location PTS
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install conan==2.30.0
.\tools\configure_windows.cmd
.\tools\build_dev_windows.cmd
.\tools\test_windows.cmd
```

On first use, Conan downloads the [locked dependencies](conan.lock). Set `VS_ROOT` to select a Visual Studio installation or `CONAN_HOME` to reuse a package cache. The following example uses the bundled SEUIF97 library and requires no external measurements.

## Run a load change

Run the three steps below in the same PowerShell session. They write all generated files to `out/development/quickstart/results`.

### 1. Validate, compile and initialize

```powershell
$cli = '.\build\dev-windows-msvc\sim-cli.exe'
$case = '.\tests\models\M4-SYS01'
$out = '.\out\development\quickstart\results'
New-Item -ItemType Directory -Force -Path $out | Out-Null

& $cli model catalog --output "$out/catalog.json"
& $cli model validate "$case/model.yaml" --initial "$case/initial-condition.sinic"
& $cli model compile "$case/model.yaml" --initial "$case/initial-condition.sinic" `
    --output "$out/plant.simpkg"
& $cli model initialize "$out/plant.simpkg" --solver "$case/solver-initialize.yaml" `
    --scenario "$case/scenario-initialize.yaml" --output "$out/ready.simpkg"
& $cli model inspect "$out/ready.simpkg" --output "$out/inspect.json"
```

Look for `"valid": true` in the validation report. `catalog.json` describes the available components. `inspect.json` describes the compiled system, which has 111 degrees of freedom in this example. The initialized package is `ready.simpkg`.

### 2. Reduce the load torque at 40 seconds

Lower the generator load torque target by 10% from 63,662 N·m and save a separate scenario in `step.yaml`. The input rate limit of 6,000 N·m per second makes the applied torque fall gradually.

```powershell
$scenario = Get-Content "$case/scenario-runtime.yaml" -Raw -Encoding UTF8 | ConvertFrom-Json
$scenario.events = @(
    @{
        event_time_s = 40.0
        input_id = 'generator_load'
        value = 57295.8
        stable_id = 'load_down'
        priority = 0
        sequence = 1
    }
)
$scenario | ConvertTo-Json -Depth 64 | Set-Content "$out/step.yaml" -Encoding UTF8

& $cli model run "$out/ready.simpkg" --solver "$case/solver-rt.yaml" `
    --scenario "$out/step.yaml" --cycles 2500 --run-mode fast --offline-ignore-deadline `
    --trajectory-sample-every-cycles 10 --output "$out/trajectory.csv" `
    --engineering-output "$out/engineering.csv" --status-report-json "$out/status.json"
```

The outer step is 0.02 s, so 2,500 cycles cover 50 s of simulated time. The solver can take 1, 2 or 4 substeps per cycle. Writing every 10 cycles gives a 0.2 s output interval without changing the integration step. This offline run uses fast mode with real-time deadline checks disabled.

### 3. Check the run and read the response

```powershell
Get-Content "$out/status.json" -Raw | ConvertFrom-Json |
    Format-Table status, committed_cycle, simulation_time_s
Import-Csv "$out/engineering.csv" |
    Where-Object { [double]$_.time_s -in 40,42,44,50 } |
    ForEach-Object {
        [pscustomobject]@{
            time_s = $_.time_s
            rpm = [math]::Round([double]$_.'turbine_generator_shaft.driver_speed_rpm', 1)
            valve_pct = [math]::Round(100 * [double]$_.'main_steam_regulating_valve.opening', 1)
            pump_kg_s = [math]::Round([double]$_.'main_feedwater_pump.total_mass_flow_kg_s', 2)
        }
    } | Format-Table
```

On success, `status` is `COMPLETED` and `committed_cycle` is `2500`. The solver states are in `trajectory.csv`. The derived engineering quantities, including speed in rpm, are in `engineering.csv`. These rounded values come from one simulation of this example.

| Time (s) | Turbine speed (rpm) | Steam valve opening (%) | Pump flow (kg/s) |
| ---: | ---: | ---: | ---: |
| 40 | 3000.0 | 97.2 | 27.19 |
| 42 | 3042.0 | 81.0 | 27.13 |
| 44 | 3016.6 | 66.0 | 26.49 |
| 50 | 3003.7 | 73.0 | 26.48 |

The turbine speeds up as the resisting torque falls. The governor reduces the valve opening and speed returns close to 3,000 rpm. To try a different load reduction, change the event `value` and repeat steps 2 and 3. If you change the pump parameters, network topology or initial state, repeat from step 1 to compile and initialize again.

## Extensions and further examples

- **Add equipment equations** using the [device interfaces](include/pts/devices/), [equation block interface](include/pts/solver/equation_block.hpp) and [C++ implementations](src/devices/) as guides. Connect the new parameters and ports in the model compiler.
- **Connect an external controller** with the [Python signal client](tests/tools/verify_signal_module.py) or the [FMI export guide](docs/fmi-module.md).
- [Additional examples and reproduction steps](docs/reproduction.md) cover closed-loop comparisons and other tests. Cases that use third-party measurements require local input preparation. The repository excludes those readings.

Original PTS code, models, scripts and documentation use the [MIT license](LICENSE). Imported components retain their own licenses. See [third-party notices](THIRD_PARTY_NOTICES.md).
