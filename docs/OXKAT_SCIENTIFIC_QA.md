# OXKAT deterministic scientific QA

## Purpose

Successful first-generation calibration produces a lightweight scientific
QA report in scientific_qa.json.

The report contains deterministic measurements derived from the published
scientific products and recognized processing log records.

Scientific QA is independent of MAASAI and does not determine scientific
acceptance, run selection, experiment optimization or downstream execution.

## Execution

The CAESAR OXKAT runner generates the report after successful 1GC
scientific execution and scientific product publication.

The helper operates on the published derived Measurement Sets,
calibration tables, diagnostic logs and plot inventories.

It opens scientific tables in read-only mode.

It does not read the full visibility DATA, MODEL_DATA or CORRECTED_DATA
columns or modify the original registered Measurement Set.

## Report contract

The versioned JSON document contains:

- Producer and scientific stage identity.
- Effective scientific configuration.
- Observation and spectral metadata.
- Diagnostic coverage and measurement limitations.
- Compact scientific summary.
- Detailed scientific measurements when the report-size budget permits.

The report generation status is COMPLETE, PARTIAL or UNAVAILABLE.

These values describe diagnostic availability and coverage, not
scientific acceptance.

## Visibility flagging

Final visibility flagging is independently measured from FLAG and
FLAG_ROW using exact sample counts over the processed rows.

Overall statistics include autocorrelations.

Cross-correlation statistics exclude autocorrelations.

Detailed measurements may include field, antenna, scan, polarization
and channel coverage.

Measurement Sets are measured independently. Working and target
Measurement Set statistics must not be summed because their scientific
contents may overlap.

Partial scans are explicitly identified and are not random samples.

## Calibration solutions

CASA calibration-table diagnostics distinguish stored elements, flagged
elements, unflagged non-finite elements and valid elements.

Complex calibration parameters are summarized using amplitude and
circular phase statistics.

Real calibration parameters retain their signs and declared units.

Signal-to-noise statistics are provided when supported.

Stored solution validity does not establish completeness relative to
the theoretically expected solution set.

Directly solved and interpolated parameter values are not assumed to be
distinguishable from the final table contents.

## Processing log diagnostics

Recognized solver interval records, calibration warnings, interpolation
messages, anomalous flagging percentages and flux-density log excerpts
are summarized.

Mirrored log records are deduplicated using the maximum multiplicity
of identical normalized records across inspected files.

This is an estimate of mirrored log duplication rather than a globally
unique scientific-event reconstruction.

Frequency-dependent warnings can be associated with actual working-MS
channel coordinates and supported configured frequency selections.

The resulting overlap is an approximate channel-center measurement,
not an exact reconstruction of CASA selection semantics.

Baseline-dependent flagging is distinguished from unconditional
frequency exclusion.

## Diagnostic plots

Existing gain and visibility plots are inventoried using logical
directory and member identities.

Images are not copied into the QA report or individually registered
as new pipeline artifacts.

The report does not claim that image contents were visually inspected.

## Resource limits and failures

The helper uses bounded scientific column reads, an overall diagnostic
time budget and a serialized JSON size limit.

Detailed diagnostics may be omitted with explicit coverage accounting.

A diagnostic generation failure does not invalidate already published
scientific products.

Consumers must treat unavailable diagnostics as scientific evidence
limitations.

## Standalone execution

Inside an OXKAT-compatible scientific environment:

    python3 /opt/caesar/oxkat_1gc_scientific_qa.py \
        --results /path/to/published/results \
        --output /path/to/new/scientific_qa.json \
        --max-seconds 900

When executing from the active run workspace, the --effective-config
option imports the run-local scientific configuration.

Standalone execution does not register artifacts or modify any
existing pipeline scientific assessment.

Do not write a retrospective diagnostic report into an existing
retained artifact directory.

## Task-aware CASA log diagnostics

Scientific log parsing reconstructs multiline warning records and
per-spectral-window solver statistics.

Gaincal, bandpass and fluxscale task boundaries provide scientific
operation associations when available.

Repeated operations writing or appending to the same calibration
table remain distinct.

Solver interval statistics are reported separately from the validity
of stored calibration parameter elements.

Flux-density measurements include the transfer calibrator, reference
frequency, reported flux density, uncertainty, SNR and sample count.

Observed task completion and output-table writes are retained as
execution evidence. They are not scientific acceptance decisions.

## Temporal calibration diagnostics

Single-parameter-channel calibration solutions are grouped by comparable
antenna, field, spectral window, observation and parameter coordinates.

Temporal statistics include within-series amplitude or real-parameter
variation and wrapped phase changes between available solutions.

Global phase dispersion is not interpreted as temporal instability.

Frequency-resolved bandpass temporal diagnostics are not implemented
by this initial single-channel measurement.

Calibration parameter units are retained when explicitly declared.

All-zero stored SNR values are identified as uninformative solver
metadata rather than interpreted as scientific failure.

## Logs-only standalone validation

Use --logs-only to inspect scientific logs and working-MS spectral
metadata without reading visibility flag or calibration parameter arrays.

This mode is intended for standalone diagnostic development.

Its report is explicitly marked LOGS_ONLY and cannot be interpreted
as a complete scientific QA measurement.

Production scientific QA continues to use the full measurement mode.

## FLAG scientific QA

Successful FLAG execution produces a deterministic scientific_qa.json
report after scientific product publication and imaging preview generation.

The FLAG report uses the common scientific QA envelope with producer
stage FLAG and a stage-specific scientific summary.

It independently measures final target Measurement Set flagging using
the existing read-only FLAG and FLAG_ROW measurement infrastructure.

Tricolour-reported original and final flagging fractions are retained
separately from independently measured final Measurement Set fractions.

Imaging statistics, source-finding measurements and retained preview
associations are aggregated from previews/image_qa.json.

The original imaging QA report remains the detailed imaging catalog.
The compact scientific QA report does not regenerate imaging products
or repeat source finding.

The report does not establish scientific acceptance or visual inspection.

Historical imaging QA reports without imaging family metadata remain
supported. Missing metadata is not inferred.

Standalone execution supports an explicitly supplied imaging QA report:

    python3 /opt/caesar/oxkat_flag_scientific_qa.py \
        --results /path/to/flag/results \
        --target TARGET \
        --target-ms TARGET.ms \
        --image-qa /path/to/image_qa.json \
        --output /path/to/new/scientific_qa.json \
        --max-seconds 900

The effective-config option must only be used with the corresponding
active run-local scientific configuration.

Do not modify historical retained scientific products.
