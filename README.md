[![Abcdspec-compliant](https://img.shields.io/badge/ABCD_Spec-v1.1-green.svg)](https://github.com/brain-life/abcd-spec)

# pyfMRIqc fMRI QC, Williams et al. 2023

Runs the pyfMRIqc quality-control protocol from the FMRI Open QC project on one functional run and its T1w:
the cinnqc minimal preprocessing with FSL, the pyfMRIqc report, and the paper's quantitative criteria, which
rate the run **include**, **uncertain** or **exclude**. The paper's qualitative checklist is printed on the
report page for a person to complete.

The protocol comes from:

> Williams B, Hedger N, McNabb CB, Rossetti GMK, Christakou A (2023). Inter-rater reliability of functional
> MRI data quality control assessments: A standardised protocol and practical guide using pyfMRIqc.
> *Front. Neurosci.* 17:1070413. https://doi.org/10.3389/fnins.2023.1070413

Pipeline: cinnqc 0.1.0 (https://github.com/bwilliams96/cinnqc, commit cacfc6e). `pyfMRIqc.py` is the copy
cinnqc ships (pyfMRIqc by Michael Lindner and Brendan Williams, GPL-3.0), with one change: it uses the
`MPLBACKEND` environment variable instead of always TkAgg, so it runs without a display. `shim/easygui.py`
stands in for easygui, whose dialogs pyfMRIqc only opens when run without options. Part of the brainlife.io
Apps built from the Frontiers Research Topic *Demonstrating Quality Control (QC) Procedures in fMRI*
(https://www.frontiersin.org/research-topics/33922).

## Steps (as in cinnqc)

1. `bet <T1w> -m`, then `fast -t 1` for the white-matter map
2. `mcflirt -refvol 0 -plots` (plus `-rmsabs -rmsrel` for the regressors output) and `fslroi` for the first volume
3. `epi_reg` to the T1w, then the T1w brain mask is moved into functional space (`flirt`, threshold 0.5)
4. `pyfMRIqc.py -s 25 -k <mask> -m <par>` (25% of the lowest-intensity voxels outside the mask for SNR)

## Inputs

| Input | Datatype |
|---|---|
| `t1w` | `neuro/anat/t1w` |
| `func` | `neuro/func/task` (rest or task) |

## Outputs

| Output | Datatype | Contents |
|---|---|---|
| `report` | `report/html` | `index.html` (rating, measures, the qualitative checklist), the pyfMRIqc HTML report and images, `qc_verdict.json` |
| `regressors` | `neuro/regressors` | MCFLIRT motion estimates with absolute and relative RMS displacement |

Both outputs carry the tag `qc-include`, `qc-uncertain` or `qc-exclude`, with the measures in `meta.qc`.

## Rating (paper Table 2)

| Criterion | Exclude | Marginal (uncertain) |
|---|---|---|
| relative movements larger than the voxel size | any | |
| relative movements > 0.5 mm | more than 5 | |
| max absolute motion | > 2 mm | > 1.5 mm |
| slice-wise SNR | < 99 | 99 to 150 |

Slices without an SNR value are ignored, as the paper's footnote says. The footnote also asks raters to use
judgement for slices that are mostly outside the brain: this App treats a slice as such when its brain mask
covers less than half the area of the largest slice's, and a low SNR there makes the run uncertain rather than
excluded. The paper's include/uncertain/exclude decision also needs its qualitative checks (aberrant pyfMRIqc
output, T1w and EPI distortion, atypical brain structure), which the report lists for a person to do.

## Example results

Test runs on brainlife.io (quartz @ IU, December 2026) on three subjects of [ds000030](https://openneuro.org/datasets/ds000030) (UCLA Consortium for Neuropsychiatric Phenomics, the source of the Open QC task data), resting state (`rest`) and the paired-associates encoding task (`pamenc`).

| Subject | Run | Rating | Why |
|---|---|---|---|
| 10506 | pamenc | uncertain | slice-wise SNR below 150 in the 4 lowest slices (24 to 89), which hold little brain, plus 2 slices at 117 and 149 |
| 10506 | rest | uncertain | slice-wise SNR below 150 in the 4 lowest slices (40 to 119), plus 1 slice at 145 |
| 10517 | pamenc | include | lowest slice SNR 242 |
| 10517 | rest | include | lowest slice SNR 316 |
| 10523 | pamenc | uncertain | slice-wise SNR below 150 in the 5 lowest slices (63 to 113), plus 2 slices at 130 and 146 |
| 10523 | rest | uncertain | slice-wise SNR below 150 in the 2 lowest slices (98 and 120) |

Every "uncertain" here comes from the bottom slices of the field of view, which cut through little brain.
Judge those slices by eye in the report. Each data object carries a `qc-<rating>` tag, and the slice SNRs are in `meta.qc`.

## Running locally

```
echo '{"t1": "t1.nii.gz", "bold": "bold.nii.gz"}' > config.json
./main      # needs singularity; or run run.py with FSL's Python in brainlife/fsl:6.0.7.22
```

## Resources

2 cores, 16 GB, up to 4 hours (about 15 minutes for a 240-volume run).
