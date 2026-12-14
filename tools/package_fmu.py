"""Export a self-contained Windows x64 FMI 2.0 Co-Simulation FMU.

Python is an export-time tool only. The FMU executes native packaged binaries.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import queue
import shutil
import subprocess
import tempfile
import threading
import uuid
import xml.etree.ElementTree as ET
import zipfile

ROOT = Path(__file__).resolve().parents[1]


def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def write_json(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")


def inspect_module(runtime, timeout):
    environment = os.environ.copy()
    environment["PATH"] = str(Path(os.environ["SystemRoot"])/"System32")
    for name in ("PTS_COOLPROP_DLL", "PTS_CO2_PROPERTY_PACKAGE"):
        environment.pop(name, None)
    for name, file in (("PTS_COOLPROP_DLL", "CoolProp.dll"), ("PTS_CO2_PROPERTY_PACKAGE", "co2-certified.ptsprop")):
        if (runtime/file).is_file():
            environment[name] = str(runtime/file)
    process = subprocess.Popen([str(runtime/"pts-signal-module.exe"), "--config", "module.json"],
        cwd=runtime, env=environment, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        text=True, encoding="utf-8", errors="replace", creationflags=subprocess.CREATE_NO_WINDOW)
    replies = queue.Queue()
    def read():
        replies.put(process.stdout.readline())
    reader = threading.Thread(target=read, daemon=True)
    reader.start()
    try:
        message = json.loads(replies.get(timeout=timeout))
        if message.get("event") != "ready":
            raise ValueError(f"Exported module rejected configuration: {message}")
        process.stdin.write('{"request_id":1,"op":"close"}\n')
        process.stdin.flush()
        process.communicate(timeout=5)
        return message
    finally:
        if process.poll() is None:
            process.kill()
            process.communicate(timeout=5)
        reader.join(timeout=1)


def model_description(catalog, definition):
    root = ET.Element("fmiModelDescription", fmiVersion="2.0", modelName=catalog["model_id"],
        guid=definition["guid"], generationTool="PTS FMI 2.0 exporter", variableNamingConvention="flat",
        numberOfEventIndicators="0", description="PTS native signal-only co-simulation; internal solver retained")
    ET.SubElement(root, "CoSimulation", modelIdentifier="pts_fmi2", needsExecutionTool="false",
        canHandleVariableCommunicationStepSize="false", canInterpolateInputs="false", maxOutputDerivativeOrder="0",
        canRunAsynchronuously="false", canBeInstantiatedOnlyOncePerProcess="false",
        canNotUseMemoryManagementFunctions="true", canGetAndSetFMUstate="false",
        canSerializeFMUstate="false", providesDirectionalDerivative="false")
    units = ET.SubElement(root, "UnitDefinitions")
    for unit in sorted({v["unit"] for v in definition["variables"] if v.get("unit")}):
        node = ET.SubElement(units, "Unit", name=unit)
        # Unknown engineering units remain named units, never guessed conversions.
        si = {"1": {}, "s": {"s":"1"}, "K": {"K":"1"}, "Pa": {"kg":"1", "m":"-1", "s":"-2"},
            "W": {"kg":"1", "m":"2", "s":"-3"}, "kg/s": {"kg":"1", "s":"-1"},
            "rad/s": {"rad":"1", "s":"-1"}, "N*m": {"kg":"1", "m":"2", "s":"-2"},
            "V": {"kg":"1","m":"2","s":"-3","A":"-1"},"A":{"A":"1"},
            "Ohm":{"kg":"1","m":"2","s":"-3","A":"-2"}}
        if unit in si:
            ET.SubElement(node, "BaseUnit", **si[unit])
    logs = ET.SubElement(root, "LogCategories")
    ET.SubElement(logs, "Category", name="logStatusError", description="PTS initialization, input and step diagnostics")
    experiment = dict(startTime="0", stepSize=repr(definition["step_size_s"]))
    if definition["duration_s"] is not None:
        experiment["stopTime"] = repr(definition["duration_s"])
    ET.SubElement(root, "DefaultExperiment", **experiment)
    variables = ET.SubElement(root, "ModelVariables")
    outputs = []
    for index, variable in enumerate(definition["variables"]):
        output = variable["causality"] == "output"
        attrs = dict(name=variable["name"], valueReference=str(index), causality=variable["causality"],
            variability=variable.get("variability", "discrete" if variable.get("allowed_values") else "continuous"),
            description=variable.get("description", variable.get("label", variable["id"])))
        if output:
            attrs["initial"] = "calculated"
            outputs.append(index+1)  # FMI ModelStructure uses 1-based XML indices.
        scalar = ET.SubElement(variables, "ScalarVariable", **attrs)
        real = {}
        if variable.get("unit"):
            real["unit"] = variable["unit"]
        if not output:
            real.update(start=repr(variable["start"]), min=repr(variable["minimum"]), max=repr(variable["maximum"]))
        ET.SubElement(scalar, "Real", **real)
    structure = ET.SubElement(root, "ModelStructure")
    # Outputs are committed dynamic states/measurements, not direct feedthrough.
    for group in ("Outputs", "InitialUnknowns"):
        if outputs:
            node = ET.SubElement(structure, group)
            for index in outputs:
                ET.SubElement(node, "Unknown", index=str(index), dependencies="")
    ET.indent(root, space="  ")
    return ET.tostring(root, encoding="utf-8", xml_declaration=True)


def export(configuration, output, with_property_runtime=False, response_timeout_s=120, model_assumptions=None):
    configuration, output = Path(configuration).resolve(), Path(output).resolve()
    if output.exists():
        raise FileExistsError("FMU output already exists; choose a new name (no overwrite)")
    if output.suffix.lower() != ".fmu":
        raise ValueError("Output file must have .fmu extension")
    if not math.isfinite(response_timeout_s) or response_timeout_s <= 0:
        raise ValueError("Response timeout must be positive and finite")
    config = load(configuration)
    if config["time"]["role"] != "slave" or config["time"].get("pacing", "external") != "external":
        raise ValueError("FMI Co-Simulation requires time.role=slave and pacing=external; internal controls are independent")
    adapter = ROOT/"build/dev-windows-msvc/pts_fmi2.dll"
    if not adapter.is_file():
        raise FileNotFoundError("Build pts_fmi2 with tools\\build_dev_windows.cmd first")
    output.parent.mkdir(parents=True, exist_ok=True)
    # This uniquely owned directory is the only directory removed by this tool.
    with tempfile.TemporaryDirectory(prefix="pts-fmu-", dir=output.parent) as temporary:
        stage = Path(temporary)
        resources, binaries = stage/"resources", stage/"binaries/win64"
        resources.mkdir()
        binaries.mkdir(parents=True)
        command = ["powershell.exe", "-NoProfile", "-NonInteractive", "-ExecutionPolicy", "Bypass",
            "-File", str(ROOT/"tools/package_signal_module.ps1"), "-Configuration", str(configuration),
            "-OutputDirectory", str(resources/"runtime")]
        if with_property_runtime:
            command.append("-WithPropertyRuntime")
        subprocess.run(command, cwd=ROOT, check=True, capture_output=True, timeout=120)
        ready = inspect_module(resources/"runtime", response_timeout_s)
        catalog, frame = ready["catalog"], ready["frame"]
        variables = []
        for item in sorted(catalog["inputs"], key=lambda item: item["id"]):
            if item["source"] != "external":
                continue
            variable = dict(item, name="input."+item["id"], causality="input", start=float(item["initial_value"]))
            if not all(math.isfinite(variable[key]) for key in ("start", "minimum", "maximum")):
                raise ValueError(f"Non-finite exported input metadata: {item['id']}")
            variables.append(variable)
        for item in sorted(catalog["outputs"], key=lambda item: item["id"]):
            variables.append(dict(item, name="output."+item["id"], causality="output", start=float(frame["values"][item["id"]])))
        if not variables:
            raise ValueError("At least one exported signal is required")
        duration = None if catalog.get("run_until_stopped", False) else catalog["duration_s"]-frame["simulation_time_s"]
        if duration is not None and duration <= 0:
            raise ValueError("No remaining scenario duration")
        definition = dict(schema_version=1, guid="{"+str(uuid.uuid4())+"}", model_identifier="pts_fmi2",
            step_size_s=catalog["communication_step_s"], duration_s=duration,
            response_timeout_s=response_timeout_s, variables=variables)
        write_json(resources/"fmi2.json", definition)
        write_json(resources/"signal-catalog.json", catalog)
        # Explicit mapping to standard FMI variables; the file itself carries no
        # alternate execution/read protocol and is covered by pts-manifest.json.
        if "control_catalog" in catalog:
            write_json(resources/"control-catalog.json", catalog["control_catalog"])
        if model_assumptions:
            write_json(resources/"model-assumptions.json", model_assumptions)
        (stage/"modelDescription.xml").write_bytes(model_description(catalog, definition))
        shutil.copy2(adapter, binaries/adapter.name)
        documentation = stage/"documentation"
        documentation.mkdir()
        shutil.copy2(ROOT/"docs/fmi-module.md", documentation/"fmi-module.md")
        shutil.copy2(ROOT/"docs/signal-module.md", documentation/"signal-module.md")
        shutil.copytree(ROOT/"third_party/fmi-2.0.5", documentation/"fmi-standard")
        licenses = documentation/"licenses"
        licenses.mkdir()
        for name, source in {
            "SEUIF97.txt": ROOT/"third_party/SEUIF97-1.2.2/LICENSE",
            "SuiteSparse.txt": ROOT/"third_party/SuiteSparse-7.12.2/LICENSE.txt",
        }.items():
            shutil.copy2(source, licenses/name)
        shutil.copy2(ROOT/"LICENSE", licenses/"PTS.txt")
        for name in ("nlohmann-json", "CLI11", "FlatBuffers"):
            shutil.copy2(ROOT/"third_party/licenses"/(name+".txt"), licenses)
        if with_property_runtime:
            shutil.copy2(ROOT/"third_party/licenses/CoolProp-8.0.0.txt", licenses/"CoolProp.txt")
        manifest = dict(schema_version=1, interface="FMI 2.0 Co-Simulation", platform="win64", signal_only=True,
            step_size_s=definition["step_size_s"], property_runtime_included=with_property_runtime, files=[])
        for file in sorted(stage.rglob("*")):
            if file.is_file():
                manifest["files"].append(dict(path=file.relative_to(stage).as_posix(), bytes=file.stat().st_size,
                    sha256=hashlib.sha256(file.read_bytes()).hexdigest()))
        write_json(resources/"pts-manifest.json", manifest)
        files = sorted(file for file in stage.rglob("*") if file.is_file())
        completed = stage/"completed.fmu"
        with zipfile.ZipFile(completed, "x", compression=zipfile.ZIP_DEFLATED) as archive:
            for file in files:
                archive.write(file, file.relative_to(stage).as_posix())
        # Windows rename is atomic and refuses an existing destination. The
        # temporary file is on the same volume; never publish a partial ZIP.
        os.rename(completed, output)
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--configuration", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--with-property-runtime", action="store_true")
    parser.add_argument("--response-timeout-s", type=float, default=120)
    arguments = parser.parse_args()
    print(export(arguments.configuration, arguments.output, arguments.with_property_runtime, arguments.response_timeout_s))
