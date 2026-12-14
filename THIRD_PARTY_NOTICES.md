# Third-party notices

The MIT license at the repository root applies to the original PTS code, scripts, models and documentation. The imported libraries and headers keep their own notices and terms. This repository distributes source. Binaries produced by local builds and FMU exports are excluded.

| Dependency | Role and version | License and source |
| --- | --- | --- |
| SEUIF97 | Water and steam properties, 1.2.2 | [MIT](third_party/SEUIF97-1.2.2/LICENSE) · [source revision](third_party/SEUIF97-1.2.2/SOURCE.json) · [local patches](third_party/SEUIF97-1.2.2/PATCHES.md) |
| SuiteSparse | Sparse linear solves, 7.12.2 including KLU 2.3.6 | [Source and revision](third_party/SuiteSparse-7.12.2/SOURCE.json) · [component notices](third_party/SuiteSparse-7.12.2/LICENSE.txt) · [integration notes](third_party/SuiteSparse-7.12.2/PATCHES.md) |
| Modelica Association FMI headers | FMI 2.0.5 | BSD-2-Clause in [each header](third_party/fmi-2.0.5/include/) · [source revision](third_party/fmi-2.0.5/SOURCE.json) |
| nlohmann/json | JSON, 3.12.0 | [MIT](third_party/licenses/nlohmann-json.txt) · [upstream](https://github.com/nlohmann/json) |
| CLI11 | CLI parsing, 2.5.0 | [BSD-3-Clause](third_party/licenses/CLI11.txt) · [upstream](https://github.com/CLIUtils/CLI11) |
| FlatBuffers | Model format, 25.12.19 | [Apache-2.0](third_party/licenses/FlatBuffers.txt) · [upstream](https://github.com/google/flatbuffers) |
| CoolProp | Optional external runtime, 8.0.0 | [MIT](third_party/licenses/CoolProp-8.0.0.txt) · [upstream](https://github.com/CoolProp/CoolProp) |
| Cantera | Development reference for helium–xenon transport, 3.2.0 | [BSD-3-Clause](third_party/licenses/Cantera-3.2.0.txt) · [provenance](tests/reference/hexe-transport/provenance.yaml) |

SuiteSparse KLU and BTF use [LGPL-2.1-or-later](third_party/licenses/LGPL-2.1.txt). PTS builds each as a separate, replaceable DLL. AMD, COLAMD and SuiteSparse_config use BSD-3-Clause. Individual build files carry their own notices. The corresponding sources are in [third_party/SuiteSparse-7.12.2](third_party/SuiteSparse-7.12.2/). The upstream manuals, example programs and unrelated components are omitted.

Conan resolves CLI11, nlohmann/json and FlatBuffers using [conan.lock](conan.lock). The Python tools are installed separately. The optional Cantera-derived helium–xenon transport data are identified in the source. The paper cases use SEUIF97 throughout.

Before redistributing a generated FMU or native bundle, review the terms for its DLLs, the corresponding library sources and the Microsoft Visual C++ runtime supplied by the local toolchain. The GitHub source distribution contains no Microsoft runtime binaries or third-party field reports.
