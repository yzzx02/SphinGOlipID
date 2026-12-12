# Target-list mzML workflow

Run the Python workflow with one or more mzML files and target lists. A directory recursively imports CSV and XLSX files. Select one ion polarity per run.

```powershell
sphingolipid-targeted sample.mzML --target-list targets.csv Targetlist-1.xlsx --output results.xlsx --polarity + --precursor-ppm 10 --fragment-da 0.03 --rt-tolerance-min 0.50 --top-n 1
```

| Format | Mass and time | Optional fields |
| --- | --- | --- |
| Agilent TargetedMSMSTable | Prec. m/z, Ret. Time (min) | On (TRUE/1/yes enabled), Delta Ret. Time (min), Collision Energy |
| Project Excel | target, RT | 下限/上限 (m/z), Formula, Abund |
| MassHunter compound list | Precursor, RT | Start/End (minutes), Area, Abund |
| Generic CSV/XLSX | mz or m/z, rt | mz_min, mz_max, Start, End, Area, Abund |

CSV encoding is detected among UTF-8 with optional BOM, GB18030 and Windows-1252. Excel imports the active worksheet. Source row numbers include the header and comment rows.

Explicit mass and RT bounds take priority. Agilent delta RT is the total acquisition width centered on RT. A delta of 1 minute around RT 5 gives 4.5–5.5 minutes. Missing bounds use precursor ppm and ±0.50 min by default. [Agilent acquisition guide, p. 17](https://www.agilent.com/cs/library/usermanuals/public/usermanual-familiarization-Q-TOF-G3335-90206EN_B-agilent.pdf#page=17)

Duplicate merging uses the same center, bounds, formula and table quantitation. Use `--no-merge-duplicates` to retain every enabled row. Each target receives a T-prefixed feature ID, also stored as `xcms_peak_id`. Within overlapping windows, the closest target wins using normalized mass and time offsets. Input order breaks exact ties.

Same-polarity MS1 scans supply a summed EIC. The apex mass is the intensity-weighted centroid at its maximum. Area is trapezoidal integration in intensity-seconds between scans in the time window. Pure MS2 acquisitions retain the table Area and Abund, with missing values left blank. The workbook keeps the MS2 acquisition time separate from the MS1 apex.

The six worksheets are `annotations`, `features`, `spectrum_matches`, `spectrum_audit`, `parameters` and `input_files`. Keep the adjacent `ms2-evidence-*.json.gz` with the workbook. Each best acquisition retains the frozen r10 engine's candidate ranking and full fragment evidence. Use ECN Review & Export in the desktop application for an annotation table with per-sample areas.

The existing directory-batch command retains its separate raw, fitted and feature workbooks:

```powershell
sphingolipid-targeted-mzml --data-dir DATA --targetlist-dir TARGETS --output-dir RESULTS --polarity + --fragment-ppm 10 --min-total-score 50 --top-n 3
```
