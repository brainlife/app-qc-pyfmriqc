#!/usr/bin/env python3
"""pyfMRIqc QC on brainlife.io, following Williams et al. (2023).

Williams B, Hedger N, McNabb CB, Rossetti GMK, Christakou A (2023). Inter-rater reliability of
functional MRI data quality control assessments: A standardised protocol and practical guide
using pyfMRIqc. Front. Neurosci. 17:1070413.
Pipeline: cinnqc 0.1.0 (https://github.com/bwilliams96/cinnqc), whose steps are repeated here:
  anat.brain_extract   bet <T1w> -m
  anat.tissue_seg      fast -t 1 (white-matter map for epi_reg)
  func.motion_correct  mcflirt -refvol 0 -plots ; fslroi <bold> example_func 0 1
  func.epi_reg         epi_reg, then the T1w brain mask is moved into functional space
  func.pyfmriqc        pyfMRIqc.py -s 25 -k <mask> -m <par> (the copy cinnqc ships)
Then the paper's quantitative criteria (Table 2) give an automatic include / uncertain /
exclude rating; the qualitative checks (Table 3) are left to a person reading the report.
"""
import glob
import json
import math
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.abspath("work")

# Table 2 of the paper.
MAX_ABS_EXCLUDE = 2.0      # mm
MAX_ABS_MARGINAL = 1.5     # mm
REL_05_MAX = 5             # more than 5 relative movements > 0.5 mm excludes
SNR_EXCLUDE = 99.0         # slice-wise SNR below 99 excludes
SNR_MARGINAL = 150.0       # 99 to 150 is marginal


def fail(message):
    print("ERROR: " + message, file=sys.stderr)
    sys.exit(1)


def run(cmd, cwd=None, env=None):
    print("+ " + " ".join(str(c) for c in cmd), flush=True)
    subprocess.run([str(c) for c in cmd], cwd=cwd, env=env, check=True)


def preprocess(t1, bold):
    """cinnqc's FSL steps, with its file names."""
    os.makedirs(WORK, exist_ok=True)
    w = lambda name: os.path.join(WORK, name)
    run(["bet", t1, w("anat_bet"), "-m"])
    run(["fast", "-t", "1", "-o", w("anat_tissue-seg"), w("anat_bet.nii.gz")])
    run(["mcflirt", "-in", bold, "-out", w("func_motion-corrected"), "-plots", "-refvol", "0",
         "-rmsabs", "-rmsrel"])
    run(["fslroi", bold, w("func_example-func"), "0", "1"])
    run(["epi_reg", "--epi=" + w("func_example-func"), "--t1=" + t1, "--t1brain=" + w("anat_bet.nii.gz"),
         "--out=" + w("func_epi-reg"), "--wmseg=" + w("anat_tissue-seg_pve_2.nii.gz")])
    run(["convert_xfm", "-omat", w("func_epi-reg-anat2func.mat"), "-inverse", w("func_epi-reg.mat")])
    run(["flirt", "-in", w("anat_bet_mask.nii.gz"), "-ref", w("func_example-func"),
         "-out", w("func_epi-reg-brain_mask.nii.gz"), "-init", w("func_epi-reg-anat2func.mat"), "-applyxfm"])
    run(["fslmaths", w("func_epi-reg-brain_mask.nii.gz"), "-thr", "0.5", "-bin", w("func_brain_mask.nii.gz")])
    return w("func_motion-corrected.nii.gz"), w("func_motion-corrected.par"), w("func_brain_mask.nii.gz")


def pyfmriqc(func, par, mask, snr_percent):
    out = os.path.join(WORK, "pyfmriqc")
    os.makedirs(out, exist_ok=True)
    env = dict(os.environ, MPLBACKEND="Agg",
               PYTHONPATH=os.pathsep.join(filter(None, [os.path.join(HERE, "shim"), os.environ.get("PYTHONPATH")])))
    run([sys.executable, os.path.join(HERE, "pyfMRIqc.py"), "-n", func, "-s", str(snr_percent),
         "-k", mask, "-m", par, "-o", out, "-x"], env=env)
    return out


def parse_textfile(out):
    files = glob.glob(os.path.join(out, "pyfMRIqc_textfile_*.txt"))
    if not files:
        fail("pyfMRIqc wrote no text summary")
    text = open(files[0]).read()

    def value(label):
        m = re.search(r"^\s*" + re.escape(label) + r":\s*([-+0-9.eE]+|nan)", text, re.M)
        return float(m.group(1)) if m else None

    snrs = [float(x) for x in re.findall(r"\[\s*([-+0-9.eE]+|nan)\s*\]", text.split("ALL Slice SNRs:")[1].split("\n")[0])] \
        if "ALL Slice SNRs:" in text else []
    voxel = re.search(r"Voxel Size:\s*([0-9.]+)x([0-9.]+)x([0-9.]+)", text)
    return {
        "num_volumes": value("Num Volumes"),
        "voxel_size_mm": [float(v) for v in voxel.groups()] if voxel else None,
        "mean_voxel_snr": value("Mean voxel SNR"),
        "min_slice_snr": value("Min Slice SNR"),
        "max_slice_snr": value("Max Slice SNR"),
        "slice_snrs": snrs,
        "mean_absolute_movement_mm": value("Mean absolute Movement"),
        "max_absolute_movement_mm": value("Max absolute Movement"),
        "mean_relative_movement_mm": value("Mean relative Movement"),
        "max_relative_movement_mm": value("Max relative Movement"),
        "relative_movements_gt_0.1mm": value("Relative movements (>0.1mm)"),
        "relative_movements_gt_0.5mm": value("Relative movements (>0.5mm)"),
        "relative_movements_gt_voxelsize": value("Relative movements (>voxelsize)"),
    }


def edge_slices(mask):
    """Slices whose brain-mask area is under half of the largest slice's (mostly non-brain).

    Table 2's footnote: such slices have lower slice-wise SNR and the rater should use
    discretion, so a low SNR there makes the scan uncertain rather than excluded.
    """
    import nibabel as nib
    import numpy as np
    area = (nib.load(mask).get_fdata() > 0).sum(axis=(0, 1))
    return {int(i) for i in np.nonzero(area < 0.5 * area.max())[0]}


def rate(m, edges=frozenset()):
    """Table 2. Slices with NaN SNR are not used (the paper's footnote)."""
    exclude, marginal = [], []
    if (m["relative_movements_gt_voxelsize"] or 0) > 0:
        exclude.append("relative movements > voxel size: %d" % m["relative_movements_gt_voxelsize"])
    if (m["relative_movements_gt_0.5mm"] or 0) > REL_05_MAX:
        exclude.append("relative movements > 0.5 mm: %d (more than %d)" % (m["relative_movements_gt_0.5mm"], REL_05_MAX))
    mx = m["max_absolute_movement_mm"]
    if mx is not None and mx > MAX_ABS_EXCLUDE:
        exclude.append("max absolute motion %.2f mm > %.1f mm" % (mx, MAX_ABS_EXCLUDE))
    elif mx is not None and mx > MAX_ABS_MARGINAL:
        marginal.append("max absolute motion %.2f mm > %.1f mm (marginal)" % (mx, MAX_ABS_MARGINAL))
    snrs = [s for s in m["slice_snrs"] if not math.isnan(s)]
    low = [(i, s) for i, s in enumerate(m["slice_snrs"]) if not math.isnan(s) and s < SNR_EXCLUDE and i not in edges]
    mid = [(i, s) for i, s in enumerate(m["slice_snrs"]) if not math.isnan(s) and SNR_EXCLUDE <= s < SNR_MARGINAL and i not in edges]
    edge_low = [(i, s) for i, s in enumerate(m["slice_snrs"]) if not math.isnan(s) and s < SNR_MARGINAL and i in edges]
    if edge_low:
        marginal.append("slice-wise SNR < %d in %d edge slice(s) with little brain (judge by eye): %s"
                        % (SNR_MARGINAL, len(edge_low), ", ".join("slice %d = %.0f" % x for x in edge_low[:8])))
    if low:
        exclude.append("slice-wise SNR < %d in %d slice(s): %s" % (SNR_EXCLUDE, len(low),
                       ", ".join("slice %d = %.0f" % x for x in low[:8])))
    if mid:
        marginal.append("slice-wise SNR %d-%d in %d slice(s): %s" % (SNR_EXCLUDE, SNR_MARGINAL, len(mid),
                        ", ".join("slice %d = %.0f" % x for x in mid[:8])))
    if not snrs:
        marginal.append("no slice-wise SNR values could be computed")
    rating = "exclude" if exclude else ("uncertain" if marginal else "include")
    return rating, exclude, marginal


def write_regressors(par, out):
    """MCFLIRT estimates (radians, mm) with absolute and relative RMS displacement (mm)."""
    os.makedirs(out, exist_ok=True)
    rows = [l.split() for l in open(par) if l.strip()]
    absr = [l.strip() for l in open(par.replace(".par", "_abs.rms")) if l.strip()]
    relr = ["0"] + [l.strip() for l in open(par.replace(".par", "_rel.rms")) if l.strip()]
    names = ["rot_x", "rot_y", "rot_z", "trans_x", "trans_y", "trans_z", "rms_abs", "rms_rel"]
    with open(os.path.join(out, "regressors.tsv"), "w") as f:
        f.write("\t".join(names) + "\n")
        for i, r in enumerate(rows):
            f.write("\t".join(r[:6] + [absr[i] if i < len(absr) else "n/a", relr[i] if i < len(relr) else "n/a"]) + "\n")
    desc = {"rot_x": "Rotation about x (radians), MCFLIRT.", "rot_y": "Rotation about y (radians), MCFLIRT.",
            "rot_z": "Rotation about z (radians), MCFLIRT.", "trans_x": "Translation along x (mm), MCFLIRT.",
            "trans_y": "Translation along y (mm), MCFLIRT.", "trans_z": "Translation along z (mm), MCFLIRT.",
            "rms_abs": "Absolute RMS displacement from the reference volume (mm), MCFLIRT.",
            "rms_rel": "Relative RMS displacement from the previous volume (mm), MCFLIRT; 0 for the first volume."}
    json.dump({k: {"Description": v} for k, v in desc.items()}, open(os.path.join(out, "regressors.json"), "w"), indent=1)


CHECKLIST = """<!doctype html><meta charset="utf-8"><title>pyfMRIqc QC</title>
<style>body{font:15px/1.5 system-ui,sans-serif;max-width:860px;margin:24px auto;padding:0 16px}
td,th{border-bottom:1px solid #ddd;padding:4px 8px;text-align:left}.include{color:#1a7f37}.uncertain{color:#9a6700}.exclude{color:#cf222e}</style>
<h1>pyfMRIqc quality control</h1>
<p>Automatic rating from the quantitative criteria of Williams et al. (2023), Table 2:
<b class="%(rating)s">%(RATING)s</b></p>
%(reasons)s
<p><a href="%(report)s">Open the pyfMRIqc report</a></p>
<h2>Measures</h2><table>%(rows)s</table>
<h2>Still to check by eye (Table 3)</h2>
<p>The paper rates a scan <i>include</i> only when these also pass; a scan that passes the numbers but shows
marginal problems here is <i>uncertain</i>, and a clear problem here means <i>exclude</i>.</p>
<ul>
<li><b>Aberrant pyfMRIqc output</b>: plots or tables that indicate problematic EPI data, supported by visual inspection of the functional data.</li>
<li><b>T1w signal distortion</b>: visual abnormalities in the T1w image, such as ringing artefacts, that would impair registration to a standard template.</li>
<li><b>EPI signal distortion</b>: visual abnormalities in the mean image of the pyfMRIqc report or the first volume that would impair registration to a standard template.</li>
<li><b>Atypical brain structure</b>: morphology that would impair registration to a standard template (pathological or not).</li>
</ul>
<p>Slices with a large share of non-brain voxels can have low slice-wise SNR; the paper asks raters to use
their judgement there. This App counts a slice as such an edge slice when its brain mask covers less than half the
area of the largest slice's, and a low SNR there makes the rating <i>uncertain</i> instead of <i>exclude</i>.
Check flagged slices against the mean image.</p>
"""


def write_report(qc_dir, out, rating, exclude, marginal, metrics):
    html = os.path.join(out, "html")
    if os.path.exists(html):
        shutil.rmtree(html)
    shutil.copytree(qc_dir, html)
    report = [os.path.basename(p) for p in glob.glob(os.path.join(html, "pyfMRIqc_HTML_*.html"))]
    reasons = "".join('<p class="exclude">exclude: %s</p>' % r for r in exclude) + \
        "".join('<p class="uncertain">marginal: %s</p>' % r for r in marginal)
    rows = "".join("<tr><th>%s</th><td>%s</td></tr>" % (k, v) for k, v in metrics.items() if k != "slice_snrs")
    page = CHECKLIST % {"rating": rating, "RATING": rating.upper(), "reasons": reasons,
                        "report": "html/" + (report[0] if report else ""), "rows": rows}
    open(os.path.join(out, "index.html"), "w").write(page)
    open(os.path.join(html, "qc_summary.html"), "w").write(page.replace('href="html/', 'href="'))


def main():
    os.environ.setdefault("FSLOUTPUTTYPE", "NIFTI_GZ")
    os.environ.setdefault("MPLBACKEND", "Agg")
    config = json.load(open("config.json"))
    t1, bold = config.get("t1"), config.get("bold")
    for key, path in (("t1", t1), ("bold", bold)):
        if not path or not os.path.exists(path):
            fail("config '%s' is missing or not a file" % key)
    t1, bold = os.path.abspath(t1), os.path.abspath(bold)
    snr_percent = int(config.get("snr_percent") or 25)

    func, par, mask = preprocess(t1, bold)
    qc_dir = pyfmriqc(func, par, mask, snr_percent)
    metrics = parse_textfile(qc_dir)
    edges = edge_slices(mask)
    metrics["edge_slices"] = sorted(edges)
    rating, exclude, marginal = rate(metrics, edges)
    verdict = {"rating": rating, "exclude_reasons": exclude, "marginal_reasons": marginal, "metrics": metrics,
               "rated_from": "quantitative criteria only (Table 2); qualitative checks (Table 3) are manual",
               "protocol": "Williams et al. 2023 (doi:10.3389/fnins.2023.1070413)"}

    write_report(qc_dir, "report", rating, exclude, marginal, metrics)
    json.dump(verdict, open(os.path.join("report", "html", "qc_verdict.json"), "w"), indent=1)
    write_regressors(par, "regressors")

    tags = ["qc-" + rating, "pyfmriqc"]
    meta = {"qc": verdict}
    messages = [{"type": {"include": "success", "uncertain": "warning", "exclude": "error"}[rating],
                 "msg": "pyfMRIqc quantitative rating: %s (qualitative checks still to do)" % rating.upper()}]
    messages += [{"type": "error", "msg": "exclude: " + r} for r in exclude]
    messages += [{"type": "warning", "msg": "marginal: " + r} for r in marginal]
    json.dump({"brainlife": messages, "report": {"tags": tags, "meta": meta},
               "regressors": {"tags": tags, "meta": meta}}, open("product.json", "w"), indent=1)
    print("++ rating: %s" % rating)
    if not config.get("keep_work"):
        shutil.rmtree(WORK, ignore_errors=True)


if __name__ == "__main__":
    main()
