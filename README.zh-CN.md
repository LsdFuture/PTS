# PTS 动力与热力仿真系统

[English](README.md) · [建模示例](#如何建立汽水循环模型) · [构建](#在-windows-x64-上构建) · [运行降载算例](#运行降载算例) · [许可证](LICENSE)

PTS 用于动力与热力系统的稳态初始化、瞬态仿真和闭环控制试验。它把管网、换热设备和旋转机械的方程联立求解，可以跟踪负荷变化后各处的压力、流量、温度、转速和阀门开度。

**用配置文件搭建系统，用 C++20 实现设备方程和求解器。** 使用已有组件时，编辑模型、初值和工况文件即可。命令行工具 `sim-cli` 负责编译模型、初始化和计算。Python 可用于接入外部控制器、批量运行算例和分析结果。公开版提供源码和命令行工具，不含图形界面。

## 模型能力

`sim-cli model catalog` 列出当前可用的 38 种组件，包括管段、边界、设备和连接件。目录中的 `type_id`、`source_section`、`ports` 和 `fields` 分别说明组件类型、在模型中的位置、端口和参数。

| 类别 | 代表性组件与能力 |
| --- | --- |
| 流体管网 | 管段、流路、边界、气液两相控制体、单相可压缩流动、相变 |
| 泵阀与轴系 | 离心泵、带执行机构的调节阀、止回阀、双惯量轴系、电动机、发电机 |
| 热力循环 | 汽轮机级组、U 形管和直流蒸汽发生器、表面式凝汽器、除氧器、闭式给水加热器 |
| 气体与传热 | 压气机、燃气透平、双流体和多介质换热器、热壁、热容、热管 |
| 控制与联算 | 内置 PI 控制器、定时事件、输入变化率限制、[原生信号进程](docs/signal-module.md)、[FMI 2.0 联合仿真](docs/fmi-module.md) |

工质可选水和水蒸气、氦氙混合气及二氧化碳。仓库自带 SEUIF97 水和水蒸气物性库及定组成氦氙理想气体模型。二氧化碳计算需另行准备 CoolProp 运行库，部分加速选项还需要 `.ptsprop` 物性表。

## 如何建立汽水循环模型

以 [M4-SYS01](tests/models/M4-SYS01/) 的 20 MW 级汽水循环为例。下图保留了汽水主回路、轴系和转速控制，省略了一次侧、冷却水和排污支路。

```mermaid
flowchart LR
    SG[蒸汽发生器] --> V[主汽调节阀] --> T[汽轮机级组]
    T --> C[凝汽器] --> P[给水泵] --> SG
    T -->|驱动转矩| S[汽轮发电机轴系]
    L[负载转矩] --> S
    S -.->|转速| G[PI 调速器]
    G -.->|开度指令| V
```

### 1. 定义拓扑、初值和工况

算例文件使用 **严格的 JSON 语法**，包括扩展名为 `.yaml` 的文件。例如，`pressure_pa` 用帕斯卡，`temperature_k` 用开尔文。新建算例时，可以先复制整个目录，再按下表修改。

| 文件 | 要设置的内容 |
| --- | --- |
| [model.yaml](tests/models/M4-SYS01/model.yaml) | 在 `fluid_systems` 选择工质和物性库，在 `pipe_segments` 和 `flow_paths` 定义管网，用 `devices`、`connections` 和 `boundary_ports` 接入设备和边界。 |
| [initial-condition.sinic](tests/models/M4-SYS01/initial-condition.sinic) | 按组件 ID 给出初始状态，例如管段的压力和温度。使用 SI 单位。 |
| [scenario-initialize.yaml](tests/models/M4-SYS01/scenario-initialize.yaml) 和 [solver-initialize.yaml](tests/models/M4-SYS01/solver-initialize.yaml) | 指定稳态初始化的边界条件和收敛设置。 |
| [scenario-runtime.yaml](tests/models/M4-SYS01/scenario-runtime.yaml) 和 [solver-rt.yaml](tests/models/M4-SYS01/solver-rt.yaml) | 设置随时间变化的边界、输入事件和控制器，以及计算步长、子步和迭代上限。 |

### 2. 连接一台给水泵

在组件目录中查找 `centrifugal_pump_v1`，可以看到 `source_section` 为 `connections`。因此，示例中的[给水泵配置](tests/models/M4-SYS01/model.yaml#L334-L358)写在 `model.yaml` 的 `connections` 数组里。泵的进口接凝汽器热井和吸水管段，出口接给水母管，机械端接给水泵轴系的负载端口。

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

`design_head_m` 给出设计点扬程 646 m。运行时，[离心泵模型](src/devices/centrifugal_pump.cpp)根据流量和转速求出当前扬程 `H`，由 `Δp = ρgH` 计算压升，再通过效率和轴功率关系把泵与轴系耦合起来。实际流量由泵特性和管网共同决定。

### 3. 从设备方程到瞬态计算

1. **编译模型。** [模型编译器](src/model/minimal_compiler.cpp)检查组件 ID、端口和参数，建立未知量与方程的对应关系，写出 `.simpkg` 模型包。
2. **稳态初始化。** 固定初始时刻的边界和输入，以初值文件中的状态为起点，求解物理方程，得到瞬态计算的起始状态。
3. **逐步计算。** [方程组装模块](src/solver/network_equation_assembly.cpp)用后向欧拉法离散质量和能量的累积项，把守恒方程与设备方程组装在一起。[求解器](src/solver/five_equation_network.cpp)通过牛顿迭代修正状态，用 KLU 求解每次迭代中的稀疏线性方程组。
4. **闭环反馈。** 本例的调速器每 20 ms 读取一次汽轮机转速，更新主汽调节阀的开度指令。阀门动作改变蒸汽流量和汽轮机转矩，进而影响转速。

## 在 Windows x64 上构建

安装 Git、Python 3.12 和 Visual Studio 2022。选择 MSVC x64 C++ 工具、Windows SDK、CMake 3.25 或更高版本及 Ninja。建议在较短的路径下打开 PowerShell，依次执行以下命令。已有仓库时，直接在仓库根目录从 `python -m venv` 开始。

```powershell
git clone https://github.com/LsdFuture/PTS.git
Set-Location PTS
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install conan==2.30.0
.\tools\configure_windows.cmd
.\tools\build_dev_windows.cmd
.\tools\test_windows.cmd
```

首次配置时，Conan 按[锁文件](conan.lock)下载依赖。可以通过 `VS_ROOT` 指定 Visual Studio 目录，通过 `CONAN_HOME` 复用缓存。以下算例使用 SEUIF97，无需外部试验数据。

## 运行降载算例

在同一个 PowerShell 窗口中完成以下三步。所有新文件都写入 `out/development/quickstart/results`。

### 1. 校验、编译并初始化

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

校验通过时应看到 `"valid": true`。`catalog.json` 列出可用组件，`inspect.json` 描述已编译的系统。本例有 111 个自由度，初始化后的模型包为 `ready.simpkg`。

### 2. 在第 40 秒调低负载转矩

将发电机负载转矩目标从 63,662 N·m 调低 10%，保存为独立工况 `step.yaml`。模型将转矩变化率限制为每秒 6,000 N·m，所以实际施加的转矩会逐渐下降。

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

本例的外层步长为 0.02 s，2,500 个周期对应 50 s 仿真时间。求解器允许把一个周期分成 1、2 或 4 个子步。每 10 个周期写一次结果，即每 0.2 s 一条，采样间隔不改变计算步长。这里采用离线快速模式，关闭了实时截止时间检查。

### 3. 检查状态，读取转速、阀门开度和泵流量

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

正常完成时，`status` 为 `COMPLETED`，`committed_cycle` 为 `2500`。`trajectory.csv` 保存求解状态，`engineering.csv` 提供转速等工程量。下面是本例的一次仿真结果，数值已四舍五入。

| 仿真时间 (s) | 汽轮机转速 (r/min) | 主汽阀开度 (%) | 给水泵流量 (kg/s) |
| ---: | ---: | ---: | ---: |
| 40 | 3000.0 | 97.2 | 27.19 |
| 42 | 3042.0 | 81.0 | 27.13 |
| 44 | 3016.6 | 66.0 | 26.49 |
| 50 | 3003.7 | 73.0 | 26.48 |

负载转矩下降后，汽轮机先加速。调速器减小主汽阀开度，转速随后回到接近 3,000 r/min。要比较不同降载幅度，修改事件的 `value` 后重跑第 2、3 步即可。修改泵参数、管网拓扑或初值后，需要从第 1 步重新编译和初始化。

## 扩展与参考

- 新增设备方程时，可参考[设备接口](include/pts/devices/)、[方程块接口](include/pts/solver/equation_block.hpp)和 [C++ 设备实现](src/devices/)，并在模型编译器中接入相应参数与端口。
- 接入外部控制器时，可参考 [Python 信号客户端](tests/tools/verify_signal_module.py)和 [FMI 导出步骤](docs/fmi-module.md)。
- [更多算例与复算步骤](docs/reproduction.md)介绍了闭环控制对比等试验。需要第三方试验数据的算例在本地准备输入，仓库不分发这些读数。

PTS 自有代码、模型、脚本和文档采用 [MIT 许可证](LICENSE)。第三方组件保留各自的许可证，详见[第三方声明](THIRD_PARTY_NOTICES.md)。
