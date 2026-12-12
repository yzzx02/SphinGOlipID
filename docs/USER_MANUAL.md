# SphinGOlipID v1.0.0 user manual

Follow the [installation instructions](../README.md#install-v100) and start
the desktop interface with `sphingolipid-gui`.

## Analyze mzML data

Choose **Untargeted** for chromatographic feature detection with XCMS centWave.
Use **Targeted List (no XCMS)** for known targets supplied as CSV or Excel
tables. The [desktop guide](GUI_GUIDE.md) describes input selection,
peak review and workbook export.

```shell
sphingolipid-untargeted sample.mzML --output results.xlsx
sphingolipid-targeted sample.mzML --target-list targets.csv --output targeted.xlsx
```

For a direct MS/MS search, run `sphingolipid-identify sample.mzML --output matches.xlsx`.
Use the [engine reference](ENGINE.md) to interpret the evidence and resolution.

## Run the paired text and Excel example

From a source checkout, use the bundled [input files](INPUT_FORMAT.md).

```shell
sphingolipid-ms2 --input-dir tests/data/raw_ms2 --precursor-dir tests/data/precursors --output-dir outputs/example --files 1-6 --fragment-ppm 20 --min-total-score 50 --top-n 3
```

## Review and export

In the desktop results window, inspect the observed peaks against the matched
ions. Choose **ECN Review & Export** to review retention times and export
per-sample peak areas. Keep any adjacent compressed evidence files with the
workbook. Use **Save As** to copy the full set.
