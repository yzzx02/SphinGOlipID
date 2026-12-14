# SphinGOlipID

SphinGOlipID annotates sphingolipids in LC–MS/MS data. Review matched fragments, inspect possible in-source fragments, verify retention times with ECN and IUP, and export annotations and peak areas to Excel.

**[Download for Windows](https://github.com/yzzx02/SphinGOlipID/archive/refs/heads/main.zip)** · [中文使用指南](docs/GUI_GUIDE.md) · [Python wheel](https://github.com/yzzx02/SphinGOlipID/releases/tag/v1.0.0)

## Start on Windows

1. Extract the complete ZIP on 64-bit Windows.
2. Double-click **Start_SphinGOlipID.bat**. Keep the setup window open until the desktop appears.
3. Choose a workflow, add centroided mzML files, select an output workbook and click **Run Analysis**.

The launcher reuses compatible Python, R and XCMS installations. If components are missing, stay online during the first launch. Setup can take several minutes. If XCMS is unavailable, MS/MS identification and target-list analysis remain available. Untargeted peak areas will be blank.

## Try one sample

Use [Cer_positive.mzML](examples/Cer_positive.mzML) in positive mode with the default settings. This small synthetic example contains two matching MS/MS scans for **Cer(d18:1/16:0) [M+H]+** at one chromatographic peak.

| Workflow | Input | Peak areas |
| --- | --- | --- |
| Untargeted | The mzML file | XCMS centWave |
| Targeted List | The same mzML and [MassHunter_Targets.csv](examples/MassHunter_Targets.csv) | Extracted ion chromatograms without XCMS |

The Agilent template contains one enabled target at **m/z 538.5194**, charge +1, RT 0.667 min, full time window 0.40 min, medium isolation width (~4 m/z) and collision energy 40 eV. Replace the example row with your own targets before acquisition. Set the precursor matching tolerance separately in the desktop.

Open the result workbook in SphinGOlipID to review each spectrum. With CAMERA available, both workflows flag suspected M+1 and M+2 isotopes in MS1 data. The Windows launcher attempts to install this optional R package. If unavailable, only isotope annotation is skipped. Review the spectra before excluding a hit, as a distinct lipid can coelute at a similar m/z. Keep the accompanying evidence file with the workbook. Multiple samples can be aligned and exported together.

## Libraries

- **MS/MS** · The ZIP and wheel include 753,576 positive and 348,895 negative theoretical spectra (1,102,471 total). MS/MS annotation uses class-specific fragment evidence and intensity saturation.
- **[MS1 reference CSV](https://raw.githubusercontent.com/yzzx02/SphinGOlipID/main/src/sphingolipid_toolkit/data/SphinGOlipID_MS1.csv)** · 79,261 entries across 112 reference classes. Each row gives the standardized name, formula, adduct, theoretical positive-ion m/z and reference class. Aliases can share a composition. Accurate mass alone cannot resolve chains or isomers.

## Python 3.10 or later

Download the [v1.0.0 wheel](https://github.com/yzzx02/SphinGOlipID/releases/tag/v1.0.0) and run these commands in its directory. For untargeted peak detection with this installation, configure R and XCMS separately. Install the Bioconductor package CAMERA for isotope annotation.

```powershell
python -m pip install ./sphingolipid_toolkit-1.0.0-py3-none-any.whl
sphingolipid-gui
```

The search engine incorporates [LipidGate](licenses/LipidGate-MIT.txt).
