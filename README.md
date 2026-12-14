# PTS · Power and Thermal Simulation System

[中文说明](README.zh-CN.md) · [Reproduce the study](docs/reproduction.md) · [License](LICENSE)

PTS solves thermal-fluid network and equipment equations as one implicit system. A controller can run inside the model, exchange signals with a native process, or drive an FMI 2.0 Co-Simulation instance. The examples show what the controller sees when a phase changes, the solver retries a step, or an entire communication interval fails.

This repository accompanies *PTS for transient simulation and closed-loop testing of thermal-fluid networks in power plants*. It contains the C++20 kernel, command-line tools, two study cases and their reproduction scripts. The graphical interface is outside this release.

| Case | What the experiment measures | Start here |
| --- | --- | --- |
| Öresundsverket P16–G16, 160 MW | Drum pressure, water level, steam flow and electrical power during two valve disturbances at each of two loads | [Drum model](docs/papers/pts-hybrid-kernel/prototype/reproduction/circulation.hpp) · [Prepare field inputs](docs/reproduction.md#p16) |
| M4-SYS01, 20 MW class | Applied generator torque, controller sampling, valve delay, phase transitions and step retries | [Plant model](tests/models/M4-SYS01/model.yaml) · [Run the experiment](docs/reproduction.md#steam-cycle) |

## Build on Windows x64

Use Visual Studio 2022 with the MSVC x64 C++ tools, Windows SDK, CMake 3.25 or newer and Ninja. The reference build used MSVC 19.44 and Python 3.12.7. From PowerShell at the repository root, run the following commands. A short local checkout path is recommended for Windows build tools.

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install conan==2.30.0
.\tools\configure_windows.cmd
.\tools\build_dev_windows.cmd
.\tools\test_windows.cmd
.\build\dev-windows-msvc\sim-cli.exe model --help
```

The configure script locates Visual Studio, detects a Conan profile when needed and installs the [locked dependencies](conan.lock). The default Conan cache is `.conan2` under the checkout. Set `VS_ROOT` or `CONAN_HOME` before configuring to choose an existing installation or cache. The first setup needs network access unless the packages are already cached.

## Try a closed loop

```powershell
$study = 'docs/papers/pts-hybrid-kernel'
.\.venv\Scripts\python.exe -B "$study/prototype/reproduction/feedback.py" --run --files
```

The script compiles and initializes the plant, moves its governor between the kernel and the native signal process, and checks the resulting trajectories. It also exercises five iteration limits and verifies that a rejected request returns the previous state. This example uses the bundled SEUIF97 water and steam library. It requires neither external field data nor an optional property runtime.

See [Reproduction](docs/reproduction.md) for the full experiment, the two Lund source reports, FMI validation and figure generation. The comparison is an offline test of simulated time and control behavior. It provides no guarantee of a real-time deadline or safe operation of a physical plant.

## Source map

| Directory | Contents |
| --- | --- |
| [include/pts](include/pts/) and [src](src/) | Solver, device equations, property backends, model compilation, runtime and application services |
| [apps](apps/) | Model CLI, signal process, benchmark and optional property tools |
| [tools](tools/) | Windows build, test and export scripts |
| [Study materials](docs/papers/pts-hybrid-kernel/) | Reproduction code and reference tables for the paper |
| [Interfaces](docs/signal-module.md) | Native signal protocol and [FMI adapter](docs/fmi-module.md) |

## Licensing

Original PTS code, models and scripts are available under the [MIT license](LICENSE). Imported components retain their own licenses, including LGPL-2.1-or-later for KLU and BTF. See [third-party notices](THIRD_PARTY_NOTICES.md). The paper manuscripts, third-party scans and field readings are excluded. The extraction scripts reconstruct the field inputs locally from the cited reports.
