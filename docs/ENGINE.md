# MS/MS engine and reference libraries

SphinGOlipID v1.0.0 packages an independent copy of the LipidGate reference
engine under the [MIT license](../licenses/LipidGate-MIT.txt). The
[engine manifest](../config/engine_revision.json) identifies the upstream
source. The [library manifest](../src/sphingolipid_toolkit/data/library_revision.json)
identifies the distributed spectra and search indexes.

| Polarity | Spectra | Files in the package data directory |
| --- | ---: | --- |
| Positive | 753,576 | `ms2/sphingolipid_positive.msp.gz` and `ms2/sphingolipid_positive.sqlite` |
| Negative | 348,895 | `ms2/sphingolipid_negative.msp.gz` and `ms2/sphingolipid_negative.sqlite` |

## Reading a result

A precursor match selects candidates in the appropriate polarity and charge
state. Class-specific rules then evaluate headgroup products, backbone ions,
acyl fragments and neutral losses. A high total score cannot replace required
evidence. Only candidates with sufficient chain-specific support receive a
chain assignment. Other matches can be reported at sum composition.

The [scoring guide](../README.md#matching-and-scoring) describes peak matching
and intensity thresholds. The evidence JSON records individual assignments.
Display names such as Neu5Ac preserve the roles used for scoring.

## Interpretation limits

The 85,710-row reference-name catalog maps aliases to lipid types. A catalog
entry alone cannot establish a structure. A Hex2Cer annotation establishes the
two-hexose composition without distinguishing sugar identity or linkage.

The N,N-dimethylSo(d18:1) entry requires two nitrogen-related headgroup products
including m/z 110.0964. For SHexSPB(d22:3), both the sulfate-loss and
sulfated-hexose-loss products must occur in the same spectrum. See the
[type coverage table](sphingolipid_type_coverage.md) for the supported families.
