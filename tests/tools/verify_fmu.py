"""Independent FMPy import, stepping and production-CLI equivalence checks."""
from __future__ import annotations

from pathlib import Path
import sys
import uuid

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"tools"))
from fmpy import extract, read_model_description
from fmpy.fmi2 import FMU2Slave, fmi2Terminated
from fmpy.validation import validate_fmu
from package_fmu import export


class FMU:
    def __init__(self, archive, directory, start=0, stop=.2, initialize=True):
        self.description = read_model_description(str(archive), validate=True)
        self.directory = Path(extract(str(archive), unzipdir=str(directory)))
        self.variables = {v.name: v.valueReference for v in self.description.modelVariables}
        self.slave = FMU2Slave(guid=self.description.guid, unzipDirectory=str(self.directory),
            modelIdentifier=self.description.coSimulation.modelIdentifier, instanceName="pts_"+uuid.uuid4().hex)
        self.slave.instantiate()
        self.stepping = False
        if initialize:
            try:
                self.initialize(start, stop)
            except Exception:
                self.slave.freeInstance()
                raise

    def initialize(self, start=0, stop=.2):
        self.slave.setupExperiment(startTime=start, stopTime=stop)
        self.slave.enterInitializationMode()
        self.slave.exitInitializationMode()
        self.stepping = True

    def get(self, *names):
        return self.slave.getReal([self.variables[name] for name in names])

    def close(self):
        try:
            if self.stepping and not self.slave.getBooleanStatus(fmi2Terminated):
                try:
                    self.slave.terminate()
                except Exception:
                    pass
        finally:
            self.slave.freeInstance()
