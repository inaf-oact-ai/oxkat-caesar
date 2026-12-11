# OXKAT deterministic scientific QA

## Common scientific QA infrastructure

### Purpose and responsibilities

OXKAT scientific QA provides deterministic measurements derived
from published scientific products and recognized processing logs.

The diagnostic layer is independent of MAASAI.

It does not determine scientific acceptance, preferred run selection,
experiment optimization or downstream execution.

Diagnostic generation failures do not invalidate successfully
published scientific products.

### Source architecture

The scientific QA implementation consists of shared scientific
measurement infrastructure and stage-specific diagnostic modules.

| Module | Responsibility |
| --- | --- |
| oxkat_scientific_qa_common.py | Shared measurements, statistics, resource limits and report publication |
| oxkat_1gc_scientific_qa.py | First-generation calibration diagnostics |
| oxkat_flag_scientific_qa.py | Target flagging and initial imaging diagnostics |

Stage-specific modules depend on the common module rather than
on the implementation of another scientific stage.

Additional scientific stages may reuse the same measurement and
reporting infrastructure.

### Scientific QA report contract

Each supported scientific stage publishes scientific_qa.json.

The producer section identifies the application, scientific stage
and diagnostic implementation version.

The versioned JSON document contains:

- Schema and producer identity.
- Effective scientific configuration.
- Observation and spectral metadata.
- Diagnostic coverage and measurement limitations.
- Diagnostic failures.
- Compact stage-specific scientific summary.
- Detailed measurements when the report-size budget permits.
- Source artifact provenance where available.
- Explicit report compaction information where applicable.

The report generation status is COMPLETE, PARTIAL or UNAVAILABLE.

These values describe diagnostic availability and coverage rather
than scientific acceptance.

A PARTIAL report may contain complete primary measurements together
with omitted detailed records.

Measurement coverage must be interpreted independently of serialized
report compaction.

### Read-only scientific product access

Scientific tables are opened using the read-only pyrap interface.

Scientific data are processed using bounded column reads.

The QA implementation does not modify the original registered
Measurement Set or retained upstream scientific products.

Visibility DATA, MODEL_DATA and CORRECTED_DATA amplitude arrays
are not read by the visibility flagging measurement implementation.

### Visibility flagging measurements

Final visibility flagging is independently measured from FLAG and
FLAG_ROW using exact sample counts over the processed rows.

Overall statistics include autocorrelations.

Cross-correlation statistics exclude autocorrelations.

Detailed measurements may include field, antenna, scan, polarization
and channel coverage.

A cross-correlation contributes to the diagnostics of both
participating antennas.

Antenna-specific denominators must not be summed into a global
visibility sample count.

Measurement Sets are measured independently.

Working and target Measurement Set statistics must not be summed
because their scientific contents may overlap.

Partial scans are explicitly identified and are not representative
random samples.

### Statistical measurement conventions

Statistical accumulators process bounded scientific arrays without
retaining all individual measurements.

Population statistics identify their finite-value counts.

Circular phase statistics account for phase wrapping.

Physical flagging fractions are derived from valid integer sample
counts.

Unavailable fractions with zero denominators are represented by null.

Non-finite scientific scalar values are represented using portable
JSON null values rather than nonstandard NaN or Infinity literals.

### Spectral coverage

Spectral coverage measurements use actual Measurement Set channel
centers, channel widths and measured flagging counts.

Fully flagged channel intervals are reported using channel indices.

Channel-width sums with remaining unflagged samples describe nominal
spectral coverage.

They are not exact estimates of effective imaging bandwidth or
scientific sensitivity.

### Resource limits and report compaction

The common diagnostic infrastructure bounds scientific column reads,
diagnostic execution time and serialized report size.

The default report size limit is 256 KiB.

Stage-specific compaction policies may omit verbose detailed records
while preserving their scientific summary.

If additional compaction is necessary, detailed diagnostic sections
are explicitly omitted.

The primary report envelope, scientific summary, measurement coverage,
limitations, diagnostic failures and source provenance are preserved.

Compaction metadata records which sections or records were omitted.

The implementation does not silently truncate JSON bytes or remove
arbitrary scientific summary values.

If the primary summary exceeds the report budget, report publication
fails explicitly.

Reports are published atomically.

### Standalone execution principles

Standalone diagnostic execution supports read-only historical
scientific products.

It does not register artifacts or modify existing pipeline scientific
assessments.

Do not write retrospective QA reports into retained scientific
artifact directories.

Effective configuration must only be imported from the corresponding
active run-local scientific configuration.

Do not assume that current container defaults describe historical
scientific executions.

## 1GC scientific QA

### Scientific objectives

First-generation calibration QA describes the scientific properties
of calibrated visibility data and calibration solutions.

It measures visibility flagging, stored calibration solution validity,
spectral coverage, calibration behavior and recognized solver
diagnostics.

### Execution and product publication

The OXKAT runner generates scientific QA after successful 1GC
scientific execution and scientific product publication.

The stage-specific implementation operates on published derived
Measurement Sets, calibration tables, processing logs and diagnostic
plot inventories.

### Effective scientific configuration

The report captures selected calibration settings from the active
run-local OXKAT configuration when available.

These include reference antenna policy, calibrator information,
frequency and baseline selections and relevant calibration options.

Configuration values describe the effective settings rather than
scientific acceptance decisions.

### Calibration solutions

CASA calibration-table diagnostics distinguish stored elements,
flagged elements, unflagged non-finite elements and valid elements.

Complex calibration parameters are summarized using amplitude
and circular phase statistics.

Real calibration parameters retain their signs and declared units.

Signal-to-noise statistics are provided when supported.

Stored solution validity does not establish completeness relative
to the theoretically expected solution set.

Directly solved and interpolated parameter values are not assumed
to be distinguishable from the final table contents.

### Processing log diagnostics

Recognized solver interval records, calibration warnings,
interpolation messages, anomalous flagging percentages and
flux-density log excerpts are summarized.

Mirrored log records are deduplicated using the maximum
multiplicity of identical normalized records across inspected files.

This estimates mirrored log duplication rather than reconstructing
globally unique scientific events.

### Task-aware CASA log diagnostics

Scientific log parsing reconstructs multiline warning records
and per-spectral-window solver statistics.

Gaincal, bandpass and fluxscale task boundaries provide scientific
operation associations when available.

Repeated operations writing or appending to the same calibration
table remain distinct.

Solver interval statistics are reported separately from the
validity of stored calibration parameter elements.

Observed task completion and output-table writes are retained
as execution evidence.

They are not scientific acceptance decisions.

### Frequency-dependent warnings

Frequency-dependent warnings can be associated with actual
working-MS channel coordinates and supported configured
frequency selections.

The resulting overlap is an approximate channel-center measurement,
not an exact reconstruction of CASA selection semantics.

Baseline-dependent flagging is distinguished from unconditional
frequency exclusion.

### Flux-density transfer

Flux-density measurements include the transfer calibrator,
reference frequency, reported flux density, uncertainty, SNR
and sample count where available.

Reported uncertainties do not necessarily include every
systematic contribution to absolute flux-scale uncertainty.

### Temporal calibration diagnostics

Single-parameter-channel calibration solutions are grouped by
comparable antenna, field, spectral window, observation and
parameter coordinates.

Temporal statistics include within-series amplitude or real
parameter variation and wrapped phase changes between
available solutions.

Global phase dispersion is not interpreted as temporal instability.

Frequency-resolved bandpass temporal diagnostics are not
implemented by this initial single-channel measurement.

Calibration parameter units are retained when explicitly declared.

All-zero stored SNR values are identified as uninformative solver
metadata rather than interpreted as scientific failure.

Verbose temporal extreme examples may be omitted by the 1GC
compaction policy while retaining primary statistical measurements.

### Diagnostic plot inventory

Existing gain and visibility plots are inventoried using logical
directory and member identities.

Images are not copied into the QA report or individually registered
as new pipeline artifacts.

The report does not claim that image contents were visually inspected.

### Logs-only standalone validation

Use --logs-only to inspect scientific logs and working-MS spectral
metadata without reading visibility flag or calibration parameter
arrays.

This mode is intended for standalone diagnostic development.

Its report is explicitly marked LOGS_ONLY and cannot be interpreted
as a complete scientific QA measurement.

Production scientific QA continues to use the full measurement mode.

### Standalone execution

Inside an OXKAT-compatible scientific environment:

```bash
python3 /opt/caesar/oxkat_1gc_scientific_qa.py \
	--results /path/to/published/results \
	--output /path/to/new/scientific_qa.json \
	--max-seconds 900
```

When executing from the corresponding active run workspace,
--effective-config imports the run-local scientific configuration.

## FLAG scientific QA

### Scientific objectives

FLAG scientific QA describes the scientific properties of the
flagged target Measurement Set, initial imaging products and
cleaning mask.

It combines independent visibility flagging measurements with
reported processing diagnostics and existing imaging QA measurements.

### Execution and product publication

The OXKAT runner generates FLAG scientific QA after successful
target flagging, initial imaging, product publication and
imaging preview generation.

The stage-specific implementation publishes scientific_qa.json
using the common report envelope with producer stage FLAG.

The detailed imaging catalog remains available separately as
previews/image_qa.json.

### Effective scientific configuration

Relevant effective imaging and FLAG-related configuration values
are captured from the active run-local OXKAT configuration
when available.

Requested overrides alone do not establish the complete effective
configuration of a historical scientific execution.

### Independent target Measurement Set flagging

Final target Measurement Set flagging is measured using the
common FLAG and FLAG_ROW scientific measurement infrastructure.

Overall and cross-correlation fractions retain their measured
sample counts and row coverage.

Spectral and polarization diagnostics retain their individual
data-description identities.

The primary summary includes fully flagged channel ranges,
channel flagging quantiles and nominal channel-width coverage
where available.

Representative antenna, field and scan records are selected
by the highest measured flagged fractions.

Group omission counts are retained.

These selected groups are not a representative statistical sample.

### Tricolour-reported flagging statistics

Recognized Tricolour summary records provide original and
final reported flagging fractions.

Additional flagging is reported as an absolute fraction change.

The fraction of originally unflagged data additionally removed
is calculated where the denominator is defined and the reported
flagging fraction has not decreased.

Previously fully flagged antennas are distinguished from antennas
that became fully flagged during the processing stage.

Tricolour-reported fractions remain distinct from independently
measured final Measurement Set flagging fractions.

Antenna and baseline fractions are not averaged into global
visibility flagging measurements.

### Imaging QA aggregation

The FLAG implementation aggregates existing scientific measurements
from previews/image_qa.json.

It does not regenerate imaging products, repeat preview generation
or rerun source finding.

The primary summary preserves the principal imaging product
identities, image metadata and sampled statistics.

Detailed frequency-dependent products and preview descriptions
remain available in the original imaging QA report.

Imaging family metadata is preserved when available.

Historical reports without imaging family metadata remain supported.

Missing scientific metadata is not inferred.

### Restored image and residual diagnostics

Dirty, restored, residual and model images are distinguished
by their original FITS product identities.

Sampled image statistics include measured finite-pixel coverage,
robust RMS, median, sampled extrema and available percentiles.

Image dimensions, sampling stride, reported units and restoring
beam dimensions are retained where available.

Sampled extrema are not necessarily full-resolution image extrema.

A sampled preview may undersample the restoring beam.

### Primary beam and cleaning mask diagnostics

Primary-beam-corrected images, beam response maps and weight maps
are preserved as distinct scientific product types.

Primary beam correction can intentionally exclude regions
and increase local noise.

Cleaning mask extrema describe the measured sample but do not
establish a quantitative mask coverage fraction.

Inherited FITS unit metadata does not independently establish
the physical meaning of mask, beam or weight-map values.

### BANE background and noise measurements

BANE background and RMS map statistics are retained separately
from restored-image measurements.

The median RMS-map value describes the typical sampled local
noise estimate.

The robust RMS of the RMS map describes dispersion of local
noise estimates across the sampled image.

These are different scientific quantities.

### Aegean source-finding diagnostics

Source-finding execution status, component and island counts,
representative flux distributions and brightest component
measurements are preserved.

Peak and integrated flux measurements retain their declared units.

The compact summary preserves a bounded selection of the brightest
component records.

The original imaging QA report retains the detailed source-finding
measurements.

Fitted catalog peak fluxes are distinct from sampled image
pixel extrema.

### Preview associations and scientific provenance

Selected diagnostic PNGs are associated with their scientific
product identities, preview roles, relative artifact paths,
sample bounds and display representations.

These associations describe the available preview inventory.

They do not establish that preview contents were visually inspected.

Different diagnostic roles may produce identical preview contents
when their selected positions and crop bounds coincide.

The source imaging QA report SHA-256 digest and schema identity
are retained in the report provenance section.

Provenance is preserved independently of detailed report compaction.

A standalone external imaging QA input is explicitly identified.

### Measurement limitations

The current imaging diagnostics use strided pixel samples.

Full-resolution image extrema and beam-scale morphology are not
established by these sampled measurements.

Mask coverage fraction is not inferred from mask extrema alone.

WSClean convergence and stopping diagnostics remain available
through execution logs; a dedicated quantitative convergence
parser is not part of this implementation.

Diagnostic measurements do not independently establish
scientific acceptability.

### Standalone execution

Inside an OXKAT-compatible scientific environment:

```bash
python3 /opt/caesar/oxkat_flag_scientific_qa.py \
	--results /path/to/flag/results \
	--target TARGET \
	--target-ms TARGET.ms \
	--output /path/to/new/scientific_qa.json \
	--max-seconds 900
```

For historical scientific products, an independently generated
imaging QA report can be supplied explicitly:

```bash
python3 /opt/caesar/oxkat_flag_scientific_qa.py \
	--results /path/to/flag/results \
	--target TARGET \
	--target-ms TARGET.ms \
	--image-qa /path/to/image_qa.json \
	--output /path/to/new/scientific_qa.json \
	--max-seconds 900
```

The --effective-config option must only be used with the
corresponding active run-local scientific configuration.

## Second-generation calibration diagnostics

### Native calibration product publication

OXKAT second-generation calibration produces native CubiCal
parameter databases in addition to its imaging products.

The primary calibration database and its associated parameter
skeleton are retained under the published GAINTABLES directory.

The CubiCal diagnostic directory is retained separately within
GAINTABLES and may contain suggested baseline-based corrections,
solver statistics, effective configuration, processing logs and
diagnostic visualizations.

A suggested baseline-based correction database must not be
interpreted as the primary antenna-based calibration solution
database.

Publication validates the primary database and skeleton before
relocating private scientific products into their published
destinations.

### Effective configuration diagnostics

CubiCal effective parsets identify the active Jones terms and
their corresponding solver configuration.

Inactive template sections do not establish that a calibration
operation was executed.

The deterministic configuration parser preserves the native
effective options without evaluating configuration expressions.

### Processing log diagnostics

CubiCal processing diagnostics retain reported observation
dimensions, calibration selection, visibility flagging categories,
native parameter dimensions, execution timing and available
chunk-level summary statistics.

Reported solver statistics are not independently measured
calibration solution counts.

Successful native calibration and successful CASA-format gain
table export are distinct conditions.

Calibration execution completion does not independently establish
scientific convergence.

WSClean processing diagnostics distinguish intermediate minor-loop
events from terminal imaging conditions, including major and minor
iteration limits.

An iteration-limited deconvolution may produce scientifically
useful images without establishing threshold convergence.

### Native scientific artifact integrity

Native CubiCal parameter readers can regenerate associated
parameter skeleton files during database loading.

Scientific diagnostics must not load registered native databases
in place when doing so could modify their associated artifacts.

Native database inspection must operate on private diagnostic
copies and be restricted to trusted scientific products.

Native numerical measurement and scientific report integration
are implemented separately from the configuration and processing
log parsers.

### Deterministic 2GC scientific QA producer

The second-generation calibration scientific QA producer is
implemented in oxkat_2gc_scientific_qa.py.

The producer aggregates effective scientific configuration,
CubiCal processing diagnostics, native parameter measurements,
solver statistics, independent Measurement Set flagging
measurements and family-specific imaging diagnostics.

Native calibration databases are measured without reconstructing
interpolated solution cubes. Native parameter coverage distinguishes
omitted coordinates, retained masks, non-finite values and valid
finite elements.

Complex matrix measurements distinguish diagonal and off-diagonal
elements. The phase of a zero-valued complex element is not measured.

BBC diagnostics distinguish autocorrelations and the two ordered
cross-correlation baseline orientations.

Native database and statistics measurements execute in individual
resource-limited subprocesses using private temporary scientific
product copies.

Only trusted application-generated native products are supported.
Resource-limited subprocess execution is not a sandbox for
untrusted serialized Python objects.

Reported solver convergence fractions outside their physical
domain are retained as inconsistent diagnostics. They are not
silently corrected or interpreted as verified convergence.

Native delay parameters remain in native normalized-frequency
coordinates until their physical conversion has been established.

Image families are assessed independently. Descriptive pre/post
calibration metric changes do not establish identical effective
visibility support or independently verified image equivalence.

Diagnostic coverage and scientific acceptance remain separate.

### Production scientific QA integration

The OXKAT container packages the deterministic scientific QA
producers for 1GC, FLAG and 2GC together with their shared
measurement and diagnostic dependencies.

For a successfully executed 2GC stage, the scientific runner:

1. Validates and publishes the derived scientific products.
2. Publishes project metadata and processing diagnostics.
3. Generates imaging QA and selected visual previews.
4. Generates the deterministic scientific_qa.json report.
5. Writes the final execution manifest.

Scientific QA is an optional diagnostic operation. Its failure,
unavailability or incomplete measurement coverage does not
invalidate successfully published scientific processing products.

The 2GC scientific QA invocation uses the effective configuration
from the private run-specific OXKAT workspace.

The native calibration measurement subprocesses have individual
resource limits, while the complete scientific QA invocation is
subject to an outer execution timeout.

The scientific report is generated directly in the results
directory. Its relative filename is included in the execution
manifest when the report is available.

The primary CubiCal parameter database, associated skeleton and
native diagnostic directory remain part of the existing published
GAINTABLES scientific artifact.

Preparation-only executions do not generate deterministic 2GC
scientific QA.
