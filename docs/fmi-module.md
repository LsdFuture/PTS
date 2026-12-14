# FMI 2.0 Co-Simulation

The Windows x64 FMU launches one [native signal process](signal-module.md) per instance. It exposes external controls as `input.<id>` and selected measurements as `output.<id>`. The master advances time at a fixed communication interval. Inputs are held during the interval, and the returned outputs correspond to a committed frame.

[host.py](papers/pts-hybrid-kernel/prototype/reproduction/host.py) constructs the initialized model and configuration, calls [the packager](../tools/package_fmu.py), validates the FMU with FMPy, and compares it with native and embedded controls. The generated archive is temporary. To export a separate local FMU from a prepared slave configuration, run the following at the repository root.

```powershell
python tools/package_fmu.py --configuration module.json --output steam.fmu
```

The adapter supports synchronous scalar signals. Model Exchange, variable communication intervals, conservation ports and external FMU state rollback are outside its scope. The native process handles interval failure internally. The controller comparison checks interface consistency within PTS.
