"""Exercise the real headless executable as an independent external program."""
from __future__ import annotations

import json
import os
from pathlib import Path
import queue
import subprocess
import threading

ROOT = Path(__file__).resolve().parents[2]
CLI = ROOT/"build/dev-windows-msvc/sim-cli.exe"
HOST = ROOT/"build/dev-windows-msvc/pts-signal-module.exe"


def property_environment():
    return os.environ.copy()


def write(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")


def load(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def configuration(target, water=False, master=False):
    return dict(schema_version=1, model_package=str(target/"model.simpkg"), solver=str(target/"solver.yaml"),
        scenario=str(target/"scenario.yaml"),
        time=dict(role="master" if master else "slave", communication_step_s=.02,
                  pacing="wall_clock" if master else "external", enforce_compute_deadline=False),
        inputs=[dict(id="command", control_id="device:hp_stage_group.admission_fraction" if water else "device:compressor_drive_shaft.driving_torque_nm",
                     source="external"),
                dict(id="internal", control_id="device:turbine_generator_shaft.load_torque_nm" if water else "device:compressor_inlet_volume.external_heat_w",
                     source="internal")],
        outputs=([dict(id="pressure", pipe_segment_id="steam_header", measurement_id="pressure_pa"),
                  dict(id="speed", device_id="turbine_generator_shaft", measurement_id="driver_speed_rad_s")]
                 if water else [dict(id="speed", device_id="compressor_drive_shaft", measurement_id="driver_speed_rad_s"),
                                dict(id="flow", device_id="main_compressor", measurement_id="mass_flow_kg_s")]))


class Host:
    def __init__(self, output, name, config, executable=HOST, cwd=ROOT, environment=None):
        path = output/(name+".json")
        write(path, config)
        self.log = []
        self.process = subprocess.Popen([str(executable), "--config", str(path)], cwd=cwd, env=environment or property_environment(), stdin=subprocess.PIPE,
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, encoding="utf-8", errors="replace",
            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        self.received = queue.Queue()
        def read():
            for line in self.process.stdout:
                self.received.put(line)
            self.received.put(None)
        self.reader = threading.Thread(target=read, daemon=True)
        self.reader.start()
        self.ready = self.receive()

    def receive(self):
        line = self.received.get(timeout=30)
        require(line is not None, "module exited without a protocol reply")
        data = json.loads(line)
        self.log.append(data)
        return data

    def request(self, op, **kwargs):
        self.process.stdin.write(json.dumps(dict(request_id=len(self.log), op=op, **kwargs))+"\n")
        self.process.stdin.flush()
        return self.receive()

    def close(self):
        if self.process.poll() is None:
            try:
                self.request("close")
                self.process.stdin.close()
                self.process.wait(timeout=5)
            except Exception:
                self.process.kill()
                self.process.wait(timeout=5)
        self.process.stdout.close()
        self.process.stderr.close()
