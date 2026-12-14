"""Regenerate the controlled He-Xe transport reference with Cantera 3.2.0."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import cantera as ct


HELIUM_MOLE_FRACTION = 0.717202565428384
XENON_MOLE_FRACTION = 0.282797434571616
TEMPERATURES_K = (250, 300, 400, 500, 600, 800, 1000, 1200, 1500)
PRESSURE_PA = 100000.0

PHASE_YAML = """
units: {length: cm, quantity: mol, activation-energy: J/mol}
phases:
- name: hexe
  thermo: ideal-gas
  kinetics: gas
  elements: [He, Xe]
  species: [He, Xe]
  reactions: none
  transport: mixture-averaged
  state:
    T: 300.0
    P: 1.0e5
    X: {He: 0.717202565428384, Xe: 0.282797434571616}
species:
- name: He
  composition: {He: 1}
  thermo:
    model: NASA7
    temperature-ranges: [200.0, 1000.0, 2000.0]
    data:
    - [2.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    - [2.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
  transport:
    model: gas
    geometry: atom
    diameter: 2.576
    well-depth: 10.2
    polarizability: 0.204
- name: Xe
  composition: {Xe: 1}
  thermo:
    model: NASA7
    temperature-ranges: [200.0, 1000.0, 2000.0]
    data:
    - [2.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    - [2.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
  transport:
    model: gas
    geometry: atom
    diameter: 4.047
    well-depth: 231.0
    polarizability: 4.044
"""


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if ct.__version__ != "3.2.0":
        raise RuntimeError(f"Cantera 3.2.0 is required, found {ct.__version__}")

    gas = ct.Solution(yaml=PHASE_YAML, name="hexe")
    composition = {"He": HELIUM_MOLE_FRACTION, "Xe": XENON_MOLE_FRACTION}
    rows: list[dict[str, float]] = []
    for temperature_k in TEMPERATURES_K:
        gas.TPX = temperature_k, PRESSURE_PA, composition
        viscosity = gas.viscosity
        conductivity = gas.thermal_conductivity
        rows.append(
            {
                "temperature_k": temperature_k,
                "pressure_pa": PRESSURE_PA,
                "helium_mole_fraction": HELIUM_MOLE_FRACTION,
                "xenon_mole_fraction": XENON_MOLE_FRACTION,
                "dynamic_viscosity_pa_s": viscosity,
                "thermal_conductivity_w_m_k": conductivity,
                "prandtl_number": gas.cp_mass * viscosity / conductivity,
            }
        )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
