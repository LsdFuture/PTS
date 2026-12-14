# Native signal process

The `pts-signal-module` executable runs one PTS model. Pass a JSON configuration with `--config` and communicate using one UTF-8 JSON object per line on stdin and stdout. See [the case configuration](papers/pts-hybrid-kernel/prototype/reproduction/feedback.py) and [Python client](../tests/tools/verify_signal_module.py).

The steam-cycle experiment uses externally paced slave mode. The communication interval must be an integer multiple of the model's 20 ms base step. The process integrates every base step within each interval. The control configuration specifies which commands are external.

1. Read the initial `ready` event and its committed frame. Use `describe` for the signal catalog.
2. Send `set_inputs` with `values`, a strictly increasing `sequence` and the most recently committed `expected_cycle`. PTS validates an entire batch before staging it. The last valid input is held until replaced.
3. Request `step` at the same `expected_cycle`. Check both the outer `ok` field and the returned frame's `status`. The frame reports the cycle, simulation time, values and received and applied sequence numbers.
4. If any base step fails, the process restores the state at the beginning of the interval. The returned frame reports `interval_rolled_back`. A failed session permits inspection with `read` and termination with `close`.
5. Send `close` when finished.

The exchange tests compare eight outputs at common simulation times. The process does not guarantee a wall-clock deadline.
