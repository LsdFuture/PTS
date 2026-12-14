# PTS 动力与热力仿真系统

[English](README.md) · [完整复算步骤](docs/reproduction.md) · [第三方依赖](THIRD_PARTY_NOTICES.md)

PTS 在同一隐式方程组中求解动力系统管网和设备。控制器可以内置于求解程序，也可以通过原生信号进程或 FMI 2.0 接入。算例用于分析控制器在相态切换、子步重试和请求失败时读到的机组状态。

本仓库对应《动力系统管网瞬态分析与闭环试验软件 PTS》，公开计算内核、命令行工具、论文算例及复算脚本。图形界面、论文稿件、第三方报告和现场读数未纳入发布。

## 在 Windows x64 上构建

安装 Python 3.12 和 Visual Studio 2022，选择 C++ x64 工具、Windows SDK、CMake 3.25 或更高版本及 Ninja。在仓库根目录打开 PowerShell。

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install conan==2.30.0
.\tools\configure_windows.cmd
.\tools\build_dev_windows.cmd
.\tools\test_windows.cmd
```

初次配置会按锁文件获取依赖。已有 Conan 缓存时可设置 `CONAN_HOME`。构建脚本会自动定位 Visual Studio，也可通过 `VS_ROOT` 指定安装目录。构建后先执行以下命令检查存档，再运行闭环对照。

```powershell
$study = 'docs/papers/pts-hybrid-kernel'
$py = '.\.venv\Scripts\python.exe'
& $py -B "$study/prototype/reproduction/host.py" --files
& $py -B "$study/prototype/reproduction/feedback.py" --run --files
```

## 论文算例

- **第 3 节的 160 MW 机组试验**使用瑞典 Öresundsverket 电站的两组调节阀扰动记录。按[输入准备说明](docs/reproduction.md#p16)从隆德大学的两份报告提取数据，复算表 1 和图 3。试验在每个负荷点用第一次扰动标定，第二次扰动计分。
- **第 4、5 节的 20 MW 级汽水循环**使用 [M4-SYS01](tests/models/M4-SYS01/)。[完整复算步骤](docs/reproduction.md#steam-cycle)涵盖转矩反算、控制周期、指令延迟、接口一致性、相态投影和失败回退。结果反映软件在给定模型下的表现，不能用来证明真实机组的预测精度或 Windows 的硬实时能力。

两组算例都使用随源码提供的 SEUIF97。可选的二氧化碳物性工具另需相应资源。PTS 自有代码、模型和脚本采用 [MIT 许可证](LICENSE)，KLU、BTF 等第三方组件保留原许可证。
