# OpenQC Progress Event Protocol

OpenQC emits structured progress updates via `job_runner::ProgressEvent::Progress` and forwards them over the JSON-RPC 2.0 stdio server (`openqc --rpc`) as notification method `event.progress`.

## JSON Schema (`event.progress` params)

```json
{
  "job_id": "job-1",
  "stage": "SCF",
  "stage_index": 1,
  "stage_count": 2,
  "index": 4,
  "total": 128,
  "fraction": 0.62,
  "eta_secs": 1.2,
  "message": "SCF Cycle   4/128 | E=-76.010505986 | dE=-1.2e-4 | RMS=3.4e-4 | [F,D]=2.1e-3 | conv 62% | 0.31 s/cyc | est.~4 (~1.2s)"
}
```

## Field Definitions

| Field | Type | Description |
|---|---|---|
| `job_id` | string | RPC job identifier (added by `openqc --rpc`). |
| `stage` | string | Active stage label (`SCF`, `Opt`, `Freq`, `Scan`, `IRC`, `MP2`, etc.). |
| `stage_index` | integer | 1-based current stage index. |
| `stage_count` | integer | Total planned stages in this job. |
| `index` | integer | Current step/cycle/displacement index within the stage. |
| `total` | integer or null | Maximum or expected count for this stage (`6N+1` for Freq). |
| `fraction` | number or null | Progress fraction in `[0, 1]`, or `null` when indeterminate (e.g. `Opt`). |
| `eta_secs` | number or null | Estimated remaining seconds (approximate), or `null` if unavailable. |
| `message` | string | Human-readable status line matching the `.log` output. |
