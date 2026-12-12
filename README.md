# SphinGOlipID

SphinGOlipID annotates sphingolipids in positive and negative ion MS/MS data.
Use the desktop interface or the Python and command-line tools to inspect
fragment evidence, verify retention times and export annotations and peak areas.
The wheel includes the search engine and both spectral libraries.

## Install v1.0.0

Install the [v1.0.0 wheel](https://github.com/yzzx02/SphinGOlipID/releases/tag/v1.0.0)
in a Python 3.10+ environment. The wheel includes both spectral libraries.

```powershell
python -m pip install ./sphingolipid_toolkit-1.0.0-py3-none-any.whl
sphingolipid-gui
```

For a source installation, install Git LFS first, then run the following commands.

```powershell
git lfs install
git clone --branch v1.0.0 https://github.com/yzzx02/SphinGOlipID.git
cd SphinGOlipID
git lfs pull
python -m pip install -e .
```

Choose the workflow that matches the acquisition.

| Workflow | Inputs | Peak detection |
| --- | --- | --- |
| Untargeted | Centroided MS1/MS2 mzML | R and XCMS centWave |
| Target list | mzML and one or more CSV/XLSX target lists | Python, including MS2-only acquisitions |

Both modes use the same identification engine. The target-list mode runs without R or XCMS.

The current engine and both libraries use `sphingolipid-integrity-20261212`.
The bundled positive and negative indexes contain **753,576** and **348,895**
records respectively, totaling **1,102,471**. Their SHA-256 values are in
`src/sphingolipid_toolkit/data/library_revision.json`.

The positive library includes
`[C2H5NO+H]+` (m/z 60.044390) as optional Other evidence for eligible
protonated d/t sphingolipids. A distinct centroid above 0.5% of the base
peak can support an already admitted candidate. Missing this ion has no
cost, including for Hex-IPC and spectra acquired above m/z 60. A peak at
exactly 0.5% contributes neither a match nor a score. The optional ion is
excluded from the initial Other denominator. It cannot confirm a
headgroup or chain. The coverage counts in the manifest include conventional
sum compositions and headgroup-methylated CAEP. Monohydroxy/deoxy bases,
KetoSPB, backbone N-methylation and site-ambiguous acetylated families are
outside this revision. The ion is added only for `[M+H]+`.

The identification library reports dihexosylceramides as **Hex2Cer**. The
3,252 positive-ion entries stored under the historical name LacCer use this
name in candidate lists, reference lookups, and exported annotations. The
two-hexose composition does not establish sugar identity or linkage.

Python 3.10 or later is required. Compressed MSP files, SQLite indexes and the
historical reference-name catalog are tracked by Git LFS and bundled in the
package. An incomplete or fingerprint-mismatched bundled index is rejected.

The positive library distinguishes diagnostic glycan ions from auxiliary
glycosidic fragments. Auxiliary fragments contribute to Other above 0.5% of
the original base peak. GM2 and GM3 use HG/LCB/Other weights of 60/20/20.
For these two positive classes, admission requires at least half the precursor's
core HG channels. Protonated GM3 requires two of four. Count distinct matched
peaks across Y/Z and B together. Chain resolution additionally requires a
composition-specific LCB water-loss peak at or above 1% of the base peak.
GM2(36:1;O2) also has a singly ammoniated sum-composition entry. GM1, GD1,
GT1 and GD3 use HG/LCB/Other weights of 60/20/20. Their Y/Z and B ions
retain separate admission requirements and share the HG score. The strongest
diagnostic headgroup peak and the strongest eligible LCB dehydration peak
supply the HG and LCB scores, respectively.
GD2, Gal-Fuc-GM1, Gal-Fuc-GD1 and the 32 glycan-composition families also
use HG/LCB/Other at 60/20/20. Diagnostic glycan fragments score in HG.
A sum-composition entry without an LCB product receives zero LCB points.
The protonated 3-ketosphinganine reference is reported as KetoSPB(m18:0)
(one free hydroxyl, neutral formula C18H37NO2). Its required formaldehyde-loss
ion at m/z 270.2791 supplies the LCB score (60%). Water loss at 282.2791,
the candidate C17H36N+ ion at 254.2842 and residual precursor at 300.2897
can supply Other support (40%). The product formula at 254.2842 is provisional.

For protonated Cer candidates with an m-series long-chain base, the search
also checks a neutral loss of 30.010565 Da from the protonated base
(`LCB-CH2O`) and from the intact precursor (`M+H-CH2O`). A distinct peak
above 0.5% of the raw base peak can contribute to Other after the candidate
passes its existing evidence gates. These mass differences are provisional
assignments and do not establish a cleavage mechanism.
Negative AHexCer requires evidence for the external fatty acid anion, the
corresponding neutral fatty acid loss and the ceramide product. An external
acyl loss cannot confirm the LCB. Hex-IPC uses the complete hydrated composition.
Negative PE-Cer+O and PI-Cer+O use a dihydroxy base and a hydroxy fatty acid.
The protonated PE-Cer reference excludes sodium products.

Evidence JSON and exported fragment lists use Neu5Ac for the
291.0954 Da sialic acid residue. For protonated GM3, Y0/Y1/Y2 retain zero,
one or two hexose residues on ceramide; the corresponding Z ions have lost
one additional water. For example, Z0 · −Neu5Ac−2Hex−H2O is the dehydrated
ceramide ion. The evidence pool and score contribution are recorded separately
from the ion name. `SphingolipidIdentifier.find_candidates(mz)` returns stable
rule names. Pass `display=True` for a presentation copy. Keep rule names,
including auxiliary markers, when building or scoring a library. Chain reports
preserve the LCB/FA order and hydroxyl annotations.

The non-targeted desktop workflow also requires R with `xcms`, `MSnbase`,
`mzR`, `jsonlite` and `BiocParallel`. Add `Rscript` to PATH; Windows installations
under `Program Files/R` are also detected. There is no silent detector fallback.
XCMS 4.8.0 / R 4.5.2 is the locally validated combination.

## Identify

```powershell
sphingolipid-gui
sphingolipid-targeted sample.mzML --target-list targets.csv --output targeted.xlsx
sphingolipid-untargeted sample1.mzML sample2.mzML --output results.xlsx
sphingolipid-identify sample.mzML --output identifications.xlsx --fragment-ppm 20
sphingolipid-ms2 --input-dir RAW --precursor-dir TARGETS --output-dir RESULTS --files 1-6
sphingolipid-targeted-mzml --data-dir DATA --output-dir RESULTS --fragment-da 0.3
```

In **Analysis Setup**, choose **Targeted List (no XCMS)** to import
Agilent, MassHunter, project or generic CSV/XLSX targets. The Python workflow
integrates same-polarity MS1 EICs and can identify pure MS2 acquisitions.
A trace with fewer than two distinct retention times has no integrable area
and exports a blank. A measured zero area is retained. Target windows must
have finite bounds. All mzML modes use same-polarity MS1 scans for precursor
refinement. Supplied charges must be nonzero integers consistent with polarity.
See the [target-list workflow](docs/TARGETED_MZML_WORKFLOW.md).

For the default non-targeted mode, the original Tkinter setup and review layout is retained. Select one or more
centroided mzML files containing MS1/MS2 and an output XLSX path; no target table
is required. XCMS centWave extracts each file's actual local MS1 chromatographic
peaks serially. Peak-width limits (seconds), noise and S/N are editable, along
with MS1 tolerance, MS2 tolerance (ppm or Da), minimum score and Top-N. The MS1
tolerance also supplies centWave's consecutive-scan ROI ppm setting.
The GUI uses the same current MS2 engine as the text and mzML commands.
The separate historical text command still uses paired
`hilic-msms-{i}.txt` and `hilic-msms-{i}.xlsx` target tables; the two folders can
be supplied separately. Targeted mzML input uses mzML files and targetlist CSVs.
`sphingolipid-identify` can identify native mzML directly without those targetlists.
Historical MS1 workbooks do not provide identification candidates; no such
workbook is required for current matching.

| Setting | Default |
| --- | --- |
| Precursor tolerance | 10 ppm |
| Fragment tolerance, text / direct mzML | 20 ppm |
| Fragment tolerance, targeted mzML | 10 ppm |
| Absolute fragment tolerance | `--fragment-da` replaces ppm |
| Minimum total score | 50 / 100 |
| Candidates requested | 3; existing score/count ranking and ties retained |

For the desktop / `sphingolipid-untargeted` workflow, Top-N defaults to **1**.
Its centWave settings default to peakwidth 5–60 s, noise 1000, S/N 3,
prefilter `(3, noise)`, MS1/ROI tolerance 10 ppm and mzdiff −0.001.
These are application defaults; they do not claim to be the upstream XCMS
defaults. Positive mode is selected initially; negative mode can be selected.
See [centWave parameter documentation](https://sneumann.github.io/xcms/reference/findChromPeaks-centWave.html).

No cross-file alignment or gap filling is performed. Local XCMS peak IDs,
measured boundaries and areas are retained. Apex RT, intensity and centroid m/z
are measured from the MS1 EIC inside those boundaries. An acquired MS2 needs a
confirmed measured preceding MS1 and one unambiguous local peak of the same
file and polarity. Missing detection never creates an MS2-only feature.
Each feature retains the native candidate order from one best acquired
spectrum, chosen by its first-ranked score, matched-fragment count, then
acquisition order. Fragments from different scans are never combined.

The defaults above preserve existing workflow choices. Actual tolerances are
recorded in results. Use `--top-n 1` to request Top1 under the current ranking
policy; equal scores do not override the matched-fragment-count split.

## Matching and scoring

The desktop, command-line and Python interfaces use the same search engine.
The package includes an attributed implementation of the LipidGate MS/MS
engine. It runs independently of the LipidGate application.

Precursor ppm errors use the theoretical mass as denominator on both sides
of the window. Fragment matching drops nonfinite peaks, merges identical
observed masses at maximum intensity and maximizes the number of one-to-one
matches across overlapping windows. Supporting Other peaks count with
raw experimental support strictly above 0.5% of the base peak. Shared d/t chain
confirmation uses composition-specific LCB-H2O / LCB-2H2O at inclusive 1%.
Only retained candidates set the reference for a subsequent tie. See
[evidence requirements](docs/ENGINE.md).

Protonated Lyso-SM, SM, Cer1P and Gb4 allocate 60 points to headgroup evidence,
20 to long-chain-base evidence and 20 to supporting fragments. Protonated
CAEP and PG-Cer use HG/LCB/Other (60/20/20) at both reporting levels.
An independent product of the specified base supports chain resolution.
Eligible headgroup-only matches and historical sum-composition entries are
reported at sum composition, with no points for missing LCB evidence. Positive SL retains its FAH
pool for acyl-related products.

## Python API

```python
from sphingolipid_toolkit import SphinGOlipIDConfig
from sphingolipid_toolkit.ms2_pipeline import run_batch
from sphingolipid_toolkit.engine import IdentificationConfig, SphingolipidIdentifier

config = SphinGOlipIDConfig.from_single_input_dir(
    "./data/raw_ms2", "./outputs/ms2_results", file_indices=(1,),
    fragment_ppm=20, min_total_score=50, top_n=1,
)
result_files = run_batch(config)

with SphingolipidIdentifier(IdentificationConfig(fragment_ppm=20, top_n=1)) as identifier:
    rows = identifier.identify(538.5199, [(264.2686, 100.0)], polarity="+")
```

The curated MSP files store record IDs, metadata, fragment groups and ordered
peaks. The bundled SQLite indexes preserve these fields for fast precursor
searches. Each polarity has its own MSP file and index.

## Results and reference names

Outputs contain reference-engine pool scores, matched-fragment counts, rank,
reporting resolution and `ms2_evidence_json`. Compatibility columns support the
existing review and RT tools without rescoring candidates. Excel cells exceeding
the format limit retain complete evidence in an adjacent content-addressed JSON
file. Workbook copies verify referenced evidence against its SHA-256 before
export. Other strings longer than 32,767 characters, including targetlist_rows,
are stored in the long_text worksheet. Use the long_text_sha256 value in the
original cell to select the matching sha256 rows and concatenate text in ascending
part order. Scan and XCMS peak IDs are text, including any leading zeros.

The non-targeted workbook contains `annotations` (one selected acquisition per
local feature, with its Top-N candidates), `features` (all detected local peaks,
including unannotated peaks), `spectrum_matches` (every passing acquired-spectrum
result), `spectrum_audit` (local-association decisions), `parameters` and
`input_files` (actual R/XCMS versions and source paths). Scores, gates, native
scan IDs, ranking and full MS2 evidence remain unchanged. Keep adjacent
`ms2-evidence-*.json.gz` files with the workbook; GUI Save As copies the bundle.
The desktop results tab opens `annotations` by default and can preview each
worksheet. Search and score filters apply to the whole selected sheet.
**ECN Review & Export** offers optional retention-time fitting and an Excel
annotation table with one measured peak-area column per sample. IOLS and RANSAC
fit independently. The adjustable window (default ±0.20 min) sets the initial
RANSAC consensus and the final recovery for both methods. Among increasing fits
with R² ≥ 0.99, ECN selects the linear model with the most recovered points, or
compares quadratic fits if neither linear fit qualifies. Short-series medians
use rank 1 only, with a 0.10 min inversion tolerance. Invalid area strings
raise a validation error. See the
[desktop guide](docs/GUI_GUIDE.md) for review and export details.

The historical 85,710-row MS1 list is a type/name crosswalk, not a library-size
target or an identification candidate grid. Current eligible chain combinations
remain authoritative. Of 112 retained sphingolipid type names, 105 have current
MS2 class/family coverage (DMS only at d18:1); seven remain reference-only. This is type availability,
not measured recall, exact-isomer resolution or coverage of every historical
composition. Myriocin is archived separately as non-sphingolipid.
See [the type coverage table](docs/sphingolipid_type_coverage.md) and
[the eight-type literature review](docs/sphingolipid_literature_review_20261110.md).

## Retention-time review

Use `rt_iup.py` to fit retention-time series and `annotation_report.py` to
review and export results. Retention time provides a separate check on the
spectral annotation. Fragment evidence determines the reporting level.

## Development

```powershell
python -m pytest -q
python -m compileall src tests
```

See the [engine and library reference](docs/ENGINE.md) for data provenance,
evidence requirements and interpretation limits.
