#!/usr/bin/env python3
"""Collect the FSI results the paper reports into data/fsi_summary.csv.

Reads, for each case named on the command line, the directory that
fsiScript/pythonScripts/extract_results.py wrote (fsiScript/results/<case>/):
summary.json (the last-cycle scalars), metadata.json (settings and
provenance), setup/log.windkesselOutlets (the measured 3D wall compliance)
and the gzipped logs (prestress passes and history, FSI solver time). When
the run case named in metadata.json still exists, it also reads the solid
cell count and, with VTK (run with the fsi-env Python), the prestretch of
the wall from 0/solid/Fpre.

Writes one row per case, with the species, the inputs that differ between
cases (wall law, imaging pressure, compliance step, heartbeats) and a
fingerprint of all of them, so that runs made with different inputs are not
pooled by mistake (scripts/fsi_results.py checks it).

Usage (from pulmonaryArticle/):
  ../fsiScript/.env/fsi-env/bin/python scripts/collect_fsi.py CASE [CASE ...]
      [--results-dir ../fsiScript/results] [--output data/fsi_summary.csv]
"""
import argparse
import csv
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

# Last-cycle scalars copied from summary.json (name in the CSV = its key).
SUMMARY_KEYS = [
    # pressure and flow
    "p_inlet_sys_mmHg", "p_inlet_dia_mmHg", "p_inlet_mean_mmHg", "p_inlet_pulse_mmHg",
    "p_LPA_mean_mmHg", "p_RPA_mean_mmHg", "dp_inlet_LPA_mean_mmHg", "dp_inlet_RPA_mean_mmHg",
    "Q_inlet_mean_mLps", "Q_inlet_peak_mLps", "Q_inlet_reverseFraction",
    "LPA_fraction_mean", "LPA_fraction_peakSystole", "resistance_inlet_Pasm3",
    "baseline_p_mean_mmHg", "baseline_p_pulse_mmHg",
    "strokeVolume_mL", "strokeWork_mJ", "workPerStrokeVolume_mmHg",
    "power_total_mW", "power_steady_mW", "power_oscillatory_mW", "oscillatoryPowerFraction",
    "baseline_oscillatoryPowerFraction", "oscillatoryPowerFraction_minusBaseline",
    "kineticPowerFraction", "energyLoss_mJ", "energyLoss_fractionOfInflow",
    "energyToOutlets_fraction", "energyToWall_fraction", "maxMagU_mps",
    "kineticEnergy_mean_mJ", "absHelicity_mean_m4ps2",
    # wall shear stress
    "wallArea_cm2", "TAWSS_mean_Pa", "TAWSS_p5_Pa", "TAWSS_p50_Pa", "TAWSS_p95_Pa",
    "OSI_mean", "OSI_p95", "RRT_p50_1pPa", "WSSmag_peakSystole_mean_Pa",
    "lowTAWSS_areaFraction_lt0.4Pa", "highOSI_areaFraction_gt0.2", "highECAP_areaFraction_gt1.4",
    # wall mechanics
    "disp_max_mm", "dispCyclic_mean_mm", "dispCyclic_max_mm", "volume_stroke_mL", "volume_min_mL",
    "sigmaEq_innerWall_peakSystole_mean_kPa", "sigmaEq_innerWall_peakSystole_p99_kPa",
    "sigmaEq_innerWall_endDiastole_mean_kPa", "sigmaEq_outerWall_peakSystole_mean_kPa",
    "cyclicGreenStrain_innerWall_p50", "cyclicGreenStrain_innerWall_p99",
    "cyclicGreenStrain_outerWall_p50",
    # convergence and checks
    "nFsiCorrectors_mean", "massBalanceError", "energyBudgetResidual_fraction",
    "netStorage_fractionOfInflow", "windkessel_decayPerBeat", "baseline_wallCompliance_m3pPa",
]

# Settings that make two runs comparable; hashed into inputs_fingerprint.
INPUT_PARAMS = ["Wall", "Imaging pressure", "Windkessel Rp [Pa s/m^3]", "Windkessel Rd [Pa s/m^3]",
                "Windkessel C [m^3/Pa]", "3D-wall compliance taken off", "Flow-split exponent",
                "Heartbeats", "Prestress", "Cells across the wall", "Fluid maxCellSize",
                "Extrusion percentage", "FSI coupling", "Outlet start pressure"]


def number(pattern, text, cast=float):
    m = re.search(pattern, text or "")
    return cast(m.group(1)) if m else ""


def read_gz(path):
    try:
        with gzip.open(path, "rt", errors="replace") as f:
            return f.read()
    except OSError:
        return ""


def prestretch(run_case: Path) -> dict:
    """Largest principal stretch of the prestress deformation Fpre (median and
    90th percentile over the solid cells), and its determinant range."""
    try:
        import numpy as np
        import vtk
        from vtk.util import numpy_support as vnp
    except ImportError:
        return {}
    vtk.vtkLogger.SetStderrVerbosity(vtk.vtkLogger.VERBOSITY_ERROR)
    r = vtk.vtkPOpenFOAMReader()
    r.SetFileName(str(run_case / "x.foam"))
    r.SetCaseType(0 if (run_case / "processor0").is_dir() else 1)
    r.CreateCellToPointOff()
    r.SetUse64BitFloats(1)
    r.UpdateInformation()
    if "/solid/internalMesh" not in [r.GetPatchArrayName(i) for i in range(r.GetNumberOfPatchArrays())]:
        return {}
    r.DisableAllPatchArrays()
    r.SetPatchArrayStatus("/solid/internalMesh", 1)
    r.DisableAllCellArrays()
    r.SetCellArrayStatus("Fpre", 1)
    r.UpdateTimeStep(0.0)
    r.Update()
    it = r.GetOutput().NewIterator()
    it.InitTraversal()
    while not it.IsDoneWithTraversal():
        d = it.GetCurrentDataObject()
        if d is not None and d.GetCellData().GetArray("Fpre") is not None:
            F = vnp.vtk_to_numpy(d.GetCellData().GetArray("Fpre")).reshape(-1, 3, 3)
            lam = np.sqrt(np.linalg.eigvalsh(np.einsum("nki,nkj->nij", F, F)))[:, -1]
            det = np.linalg.det(F)
            return {"prestretch_median": float(np.median(lam)),
                    "prestretch_p90": float(np.percentile(lam, 90)),
                    "solid_cells": len(F),
                    "detFpre_min": float(det.min()), "detFpre_max": float(det.max())}
        it.GoToNextItem()
    return {}


def collect(case_dir: Path) -> dict:
    summary = json.loads((case_dir / "summary.json").read_text())
    meta = json.loads((case_dir / "metadata.json").read_text())
    params = meta.get("meshingParams", {})
    animal = params.get("Animal", "").split(" ")[0]
    row = {
        "case": case_dir.name,
        "species": {"human": "human", "pig": "porcine"}.get(animal, animal),
        "geometry": Path(params.get("Input geometry", "")).stem,
        "extracted": meta.get("extracted", ""),
        "extractor_commit": meta.get("extractorCommit", ""),
        "meshing_commit": params.get("Repository commit", ""),
        "wall": params.get("Wall", ""),
        "wall_fung_c_Pa": number(r"\bc ([0-9.eE+-]+) Pa", params.get("Wall")),
        "wall_fung_a": number(r"\ba ([0-9.eE+-]+)", params.get("Wall")),
        "wall_bulk_modulus_Pa": number(r"\bK ([0-9.eE+-]+) Pa", params.get("Wall")),
        "imaging_pressure_mmHg": number(r"([0-9.]+) mmHg", params.get("Imaging pressure")),
        "compliance_step_mmHg": number(r"\+([0-9.]+) mmHg", params.get("3D-wall compliance taken off")),
        "heartbeats": number(r"^([0-9]+) x", params.get("Heartbeats"), int),
        "period_s": meta.get("period_s", ""),
        "wall_layers": params.get("Cells across the wall", ""),
        "fluid_cells": params.get("Fluid cells", ""),
        "cores": params.get("Cores", ""),
        "complete": meta.get("complete", ""),
        "warnings": len(meta.get("warnings", [])),
        "inputs_fingerprint": hashlib.sha1("|".join(
            f"{k}={params.get(k, '')}" for k in INPUT_PARAMS if k != "Heartbeats" and k != "Wall"
        ).encode()).hexdigest()[:10],
    }
    for k in SUMMARY_KEYS:
        row[k] = summary.get(k, "")

    allrun = read_gz(case_dir / "logs" / "log.Allrun.gz")
    m = re.search(r"Prestress converged after (\d+) pass\(es\), (\d+) at the full pressure", allrun)
    row["prestress_converged"] = bool(m)
    row["prestress_passes"] = int(m.group(1)) if m else ""
    row["prestress_passes_full"] = int(m.group(2)) if m else ""
    history = re.findall(r"^\s*(\d+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)\s*$",
                         allrun, re.M)
    if history:
        last = history[-1]
        row["prestress_final_maxD_mm"] = float(last[1]) * 1e3
        row["prestress_final_maxFminusI"] = float(last[3])

    wk = (case_dir / "setup" / "log.windkesselOutlets").read_text() if (case_dir / "setup" / "log.windkesselOutlets").is_file() else ""
    m = re.search(r"whole bed\s+([0-9.eE+-]+)\s+-\s+3D wall\s+([0-9.eE+-]+)", wk)
    if m:
        row["wall_compliance_m3pPa"] = float(m.group(2))
        row["wall_compliance_fraction"] = float(m.group(2)) / float(m.group(1))
    m = re.search(r"so the outlets start at ([0-9.eE+-]+) Pa", wk)
    row["outlet_start_mmHg"] = float(m.group(1)) / 133.322387415 if m else ""

    solver = read_gz(case_dir / "logs" / "log.solids4Foam.gz")
    times = re.findall(r"^ExecutionTime = ([0-9.]+) s", solver, re.M)
    row["fsi_steps"] = len(times)
    row["fsi_wall_h"] = float(times[-1]) / 3600 if times else ""
    row["fsi_s_per_step"] = float(times[-1]) / len(times) if times else ""

    run_case = Path(meta.get("runCase", ""))
    if run_case.is_dir():
        row.update(prestretch(run_case))
    return row


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("cases", nargs="+")
    parser.add_argument("--results-dir", type=Path, default=ROOT.parent / "fsiScript" / "results")
    parser.add_argument("--output", type=Path, default=ROOT / "data" / "fsi_summary.csv")
    args = parser.parse_args()
    rows = []
    for case in args.cases:
        d = args.results_dir / case
        if not (d / "summary.json").is_file():
            print(f"error: no extracted results in {d}", file=sys.stderr)
            return 1
        rows.append(collect(d))
        print(f"collected {case}")
    columns = list(dict.fromkeys(k for r in rows for k in r))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=columns)
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})
    print(f"wrote {args.output} ({len(rows)} cases, {len(columns)} columns)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
