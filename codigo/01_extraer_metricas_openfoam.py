#!/usr/bin/env pvpython
# -*- coding: utf-8 -*-
"""
01_extraer_metricas_openfoam.py
Extrae metricas reales y auditables de las 3 simulaciones OpenFOAM en D:\\RESULTADOS_OPENFOAM:
  1. resumen_checkmesh.csv / .json (Control V1)
  2. balance_masa_temporal.csv / balance_masa_resumen.json (Control V4 + desbordes en tapa_canal)
  3. perfiles_longitudinales_3d.csv (cortes ortogonales al eje s de la rapida, poza y curva de salida)
  4. presiones_y_cavitacion_poza.json / presiones_base_poza.csv (presiones en base_canal y cavitacion a 3,631 msnm)

Uso:
  "C:\\Program Files\\ParaView 6.2.0\\bin\\pvpython.exe" 01_extraer_metricas_openfoam.py
"""

import os
import re
import csv
import json
import gzip
import math
import numpy as np
import paraview.simple as pvs
import vtk
from vtk.util.numpy_support import vtk_to_numpy

BASE_OF = r"D:\RESULTADOS_OPENFOAM\V2_RESULTADOS\V2_CORREGIDO_RUNPOD"
IBER_CSV = r"C:\Users\GIGABYTE\Downloads\FLUJO_LIBRE_FIN\TRABAJO1\modelo2d\rapida_malla2_0.25m.gid\resultados_simulacion_iber.csv"
OUT_DIR = r"c:\Users\GIGABYTE\Downloads\FLUJO_LIBRE_FIN\TRABAJO2\resultados"
os.makedirs(OUT_DIR, exist_ok=True)

CASES = [
    {
        "id": "M3_gruesa",
        "folder": "01_caso_malla_gruesa_v2",
        "label": "Malla 1 (Gruesa v3)",
        "h_poza_m": 0.250,
        "end_time": 20.0,
        "steady_times": [16.0, 17.0, 18.0, 19.0, 20.0],
        "vol_times": [0.0, 5.0, 10.0, 15.0, 16.0, 17.0, 18.0, 19.0, 20.0],
        "t_start_msg": "0 -> 20 s (arranque en frio setFields, reanudada t=9 s)",
    },
    {
        "id": "M2_media",
        "folder": "02_caso_malla_media_v2",
        "label": "Malla 2 (Media v3)",
        "h_poza_m": 0.125,
        "end_time": 15.0,
        "steady_times": [11.0, 12.0, 13.0, 14.0, 15.0],
        "vol_times": [0.0, 3.0, 6.0, 9.0, 11.0, 12.0, 13.0, 14.0, 15.0],
        "t_start_msg": "0 -> 15 s (mapFields desde Gruesa v2 t=20 s, maxCo=2.5)",
    },
    {
        "id": "M1_fina",
        "folder": "03_caso_malla_fina_v2",
        "label": "Malla 3 (Fina v3)",
        "h_poza_m": 0.0625,
        "end_time": 15.0,
        "steady_times": [11.0, 12.0, 13.0, 14.0, 15.0],
        "vol_times": [0.0, 3.0, 6.0, 9.0, 11.0, 12.0, 13.0, 14.0, 15.0],
        "t_start_msg": "0 -> 15 s (mapFields desde Media v2 t=15 s, maxCo=3.0->6.5)",
    },
]

# ---------------------------------------------------------------------------
# 1. PARSE log.checkMesh & log.snappyHexMesh
# ---------------------------------------------------------------------------
def parse_checkmesh_and_snappy():
    rows = []
    for c in CASES:
        cdir = os.path.join(BASE_OF, c["folder"])
        with open(os.path.join(cdir, "log.checkMesh"), "r", errors="ignore") as f:
            txt = f.read()
        with open(os.path.join(cdir, "log.snappyHexMesh"), "r", errors="ignore") as f:
            stxt = f.read()

        def grab_int(pattern, default=0):
            m = re.search(pattern, txt)
            return int(m.group(1)) if m else default

        def grab_float(pattern, default=0.0):
            m = re.search(pattern, txt)
            return float(m.group(1).rstrip(".")) if m else default

        patches = {}
        for pm in re.finditer(r"^\s*(base_canal|paredes_canal|tapa_canal|entrada_agua|entrada_aire|entrada_canal|salida_canal)\s+(\d+)\s+(\d+)", txt, re.M):
            patches[pm.group(1)] = {"faces": int(pm.group(2)), "points": int(pm.group(3))}

        # Execution time in snappyHexMesh
        snappy_times = re.findall(r"Finished meshing in\s*=\s*([0-9.]+)\s*s", stxt)
        snappy_s = float(snappy_times[-1]) if snappy_times else None
        if snappy_s is None:
            ex_times = re.findall(r"ExecutionTime\s*=\s*([0-9.]+)\s*s", stxt)
            snappy_s = float(ex_times[-1]) if ex_times else None

        cells = grab_int(r"cells:\s+(\d+)")
        tot_vol = grab_float(r"Total volume\s*=\s*([0-9.eE+\-]+)")
        h_eff = (tot_vol / cells) ** (1.0 / 3.0) if cells > 0 else 0.0

        m_sk = re.search(r"Max skewness\s*=\s*([0-9.eE+\-]+),\s*(\d+)\s+highly skew", txt)
        max_skew = float(m_sk.group(1)) if m_sk else grab_float(r"Max skewness\s*=\s*([0-9.eE+\-]+)")
        n_skew = int(m_sk.group(2)) if m_sk else 0

        m_no = re.search(r"Mesh non-orthogonality Max:\s*([0-9.]+)\s+average:\s*([0-9.]+)", txt)
        no_max = float(m_no.group(1)) if m_no else 0.0
        no_avg = float(m_no.group(2)) if m_no else 0.0

        num_pat = r"([0-9]+(?:\.[0-9]+)?(?:[eE][+\-]?\d+)?)"
        m_fa = re.search(rf"Minimum face area\s*=\s*{num_pat}\.\s*Maximum face area\s*=\s*{num_pat}\.", txt)
        min_fa = float(m_fa.group(1)) if m_fa else 0.0
        max_fa = float(m_fa.group(2)) if m_fa else 0.0

        m_vol = re.search(rf"Min volume\s*=\s*{num_pat}\.\s*Max volume\s*=\s*{num_pat}\.", txt)
        min_v = float(m_vol.group(1)) if m_vol else 0.0
        max_v = float(m_vol.group(2)) if m_vol else 0.0

        m_fail = re.search(r"Failed\s+(\d+)\s+mesh checks", txt)
        failed_checks = int(m_fail.group(1)) if m_fail else 0

        row = {
            "id": c["id"],
            "folder": c["folder"],
            "label": c["label"],
            "h_poza_m": c["h_poza_m"],
            "h_eff_global_m": round(h_eff, 6),
            "points": grab_int(r"points:\s+(\d+)"),
            "faces": grab_int(r"faces:\s+(\d+)"),
            "internal_faces": grab_int(r"internal faces:\s+(\d+)"),
            "cells": cells,
            "faces_per_cell": grab_float(r"faces per cell:\s*([0-9.]+)"),
            "hexahedra": grab_int(r"hexahedra:\s+(\d+)"),
            "prisms": grab_int(r"prisms:\s+(\d+)"),
            "tet_wedges": grab_int(r"tet wedges:\s+(\d+)"),
            "polyhedra": grab_int(r"polyhedra:\s+(\d+)"),
            "max_aspect_ratio": grab_float(r"Max aspect ratio\s*=\s*([0-9.]+)"),
            "min_face_area_m2": min_fa,
            "max_face_area_m2": max_fa,
            "min_cell_vol_m3": min_v,
            "max_cell_vol_m3": max_v,
            "total_vol_m3": tot_vol,
            "non_ortho_max_deg": no_max,
            "non_ortho_avg_deg": no_avg,
            "max_skewness": max_skew,
            "highly_skew_faces": n_skew,
            "failed_checks": failed_checks,
            "faces_base_canal": patches.get("base_canal", {}).get("faces", 0),
            "faces_paredes_canal": patches.get("paredes_canal", {}).get("faces", 0),
            "faces_tapa_canal": patches.get("tapa_canal", {}).get("faces", 0),
            "faces_entrada_agua": patches.get("entrada_agua", {}).get("faces", 0),
            "faces_entrada_aire": patches.get("entrada_aire", {}).get("faces", 0),
            "faces_entrada_canal": patches.get("entrada_agua", {}).get("faces", 0) + patches.get("entrada_aire", {}).get("faces", 0) + patches.get("entrada_canal", {}).get("faces", 0),
            "faces_salida_canal": patches.get("salida_canal", {}).get("faces", 0),
            "snappy_time_s": snappy_s,
        }
        rows.append(row)

    csv_path = os.path.join(OUT_DIR, "resumen_checkmesh.csv")
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    with open(os.path.join(OUT_DIR, "resumen_checkmesh.json"), "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=2, ensure_ascii=False)
    print(f"[OK] Saved {csv_path} ({len(rows)} meshes)")
    return rows


# ---------------------------------------------------------------------------
# 2. MASS BALANCE & TAPA OVERTOPPING
# ---------------------------------------------------------------------------
def read_patch_fluxes(filepath, patches):
    opener = gzip.open if filepath.endswith(".gz") else open
    with opener(filepath, "rt", errors="ignore") as f:
        text = f.read()
    idx = text.find("boundaryField")
    if idx < 0:
        return {p: 0.0 for p in patches}
    btext = text[idx:]
    res = {}
    for p in patches:
        m = re.search(r"\b" + re.escape(p) + r"\s*\{(.*?)\}", btext, re.S)
        if not m:
            res[p] = 0.0
            continue
        block = m.group(1)
        m_u = re.search(r"value\s+uniform\s+([eE0-9.+\-]+)", block)
        if m_u:
            res[p] = float(m_u.group(1))
            continue
        m_nu = re.search(r"value\s+nonuniform\s+List<scalar>\s*(\d+)\s*\((.*?)\)", block, re.S)
        if m_nu:
            res[p] = float(np.fromstring(m_nu.group(2), sep=" ").sum())
            continue
        res[p] = 0.0
    return res


def extract_mass_balance():
    temporal_rows = []
    summary = {}
    patches = ["entrada_agua", "entrada_aire", "salida_canal", "tapa_canal"]

    for c in CASES:
        cdir = os.path.join(BASE_OF, c["folder"])
        # Find all 0.5 s folders
        tdirs = []
        for name in os.listdir(cdir):
            if re.match(r"^\d+(\.\d+)?$", name):
                tv = float(name)
                if abs(tv * 2.0 - round(tv * 2.0)) < 1e-6 and tv > 0:
                    tdirs.append((tv, name))
        tdirs.sort(key=lambda x: x[0])

        for tv, tname in tdirs:
            f_ap = os.path.join(cdir, tname, "alphaPhi0.water.gz")
            f_ph = os.path.join(cdir, tname, "phi.gz")
            if not (os.path.exists(f_ap) and os.path.exists(f_ph)):
                continue
            ap = read_patch_fluxes(f_ap, patches)
            ph = read_patch_fluxes(f_ph, patches)
            q_w_in = -ap["entrada_agua"]
            q_w_air = ap["entrada_aire"]
            q_w_sal = ap["salida_canal"]
            q_w_tapa = ap["tapa_canal"]
            q_phi_in = -ph["entrada_agua"]
            q_phi_air = ph["entrada_aire"]
            q_phi_sal = ph["salida_canal"]
            q_phi_tapa = ph["tapa_canal"]
            err_phi_pct = abs(ph["entrada_agua"] + ph["entrada_aire"] + ph["salida_canal"] + ph["tapa_canal"]) / max(abs(ph["entrada_agua"]), 1e-9) * 100.0
            temporal_rows.append({
                "case_id": c["id"],
                "time_s": tv,
                "Q_water_in_m3s": round(q_w_in, 6),
                "Q_water_in_airpatch_m3s": round(q_w_air, 6),
                "Q_water_salida_m3s": round(q_w_sal, 6),
                "Q_water_tapa_m3s": round(q_w_tapa, 6),
                "Q_water_total_out_m3s": round(q_w_sal + q_w_tapa, 6),
                "Q_phi_in_m3s": round(q_phi_in, 6),
                "Q_phi_salida_m3s": round(q_phi_sal, 6),
                "Q_phi_tapa_m3s": round(q_phi_tapa + q_phi_air, 6),
                "mixture_balance_err_pct": round(err_phi_pct, 6),
            })

        # Compute exact domain water volume V_w(t) at vol_times + tapa spatial breakdown at end_time
        reader = pvs.OpenFOAMReader(FileName=os.path.join(cdir, "canal.foam"))
        reader.MeshRegions = ["internalMesh", "patch/tapa_canal"]
        reader.CellArrays = ["alpha.water", "U"]
        reader.UpdatePipelineInformation()

        vols_series = []
        tapa_bins = {}
        for tv in c["vol_times"]:
            reader.UpdatePipeline(time=tv)
            mb = pvs.servermanager.Fetch(reader)
            internal = None
            tapa = None

            def walk(node):
                nonlocal internal, tapa
                for i in range(node.GetNumberOfBlocks()):
                    nm = node.GetMetaData(i).Get(vtk.vtkCompositeDataSet.NAME()) if node.HasMetaData(i) else ""
                    blk = node.GetBlock(i)
                    if blk is None:
                        continue
                    if isinstance(blk, vtk.vtkMultiBlockDataSet):
                        walk(blk)
                    elif "internalMesh" in nm:
                        internal = blk
                    elif "tapa_canal" in nm:
                        tapa = blk

            walk(mb)
            cs = vtk.vtkCellSizeFilter()
            cs.SetInputData(internal)
            cs.ComputeVolumeOn()
            cs.Update()
            vols = vtk_to_numpy(cs.GetOutput().GetCellData().GetArray("Volume"))
            alpha = vtk_to_numpy(internal.GetCellData().GetArray("alpha.water"))
            vw = float((alpha * vols).sum())
            vols_series.append({"time_s": tv, "water_volume_m3": round(vw, 4)})

            if abs(tv - c["end_time"]) < 1e-6:
                cc = vtk.vtkCellCenters()
                cc.SetInputData(tapa)
                cc.Update()
                tpts = vtk_to_numpy(cc.GetOutput().GetPoints().GetData())
                cs_t = vtk.vtkCellSizeFilter()
                cs_t.SetInputData(tapa)
                cs_t.ComputeAreaOn()
                cs_t.Update()
                tareas = vtk_to_numpy(cs_t.GetOutput().GetCellData().GetArray("Area"))
                ta = vtk_to_numpy(tapa.GetCellData().GetArray("alpha.water"))
                tU = vtk_to_numpy(tapa.GetCellData().GetArray("U"))
                tq = ta * tU[:, 2] * tareas
                zones = [
                    ("Entrada y Codo Superior (X=105-119 m)", 105.0, 120.0),
                    ("Rapida Tramos 1-4 (X=42-105 m)", 42.0, 105.0),
                    ("Poza Disipadora USBR II (X=27-42 m)", 27.0, 42.0),
                    ("Transicion y Curva Salida (X=10-27 m)", 10.0, 27.0),
                    ("Tramo Recto Final (X=0-10 m)", -1.0, 10.0),
                ]
                for zname, x0, x1 in zones:
                    m = (tpts[:, 0] >= x0) & (tpts[:, 0] < x1)
                    tapa_bins[zname] = {
                        "wet_faces_alpha_gt_0_1": int(((ta > 0.1) & m).sum()),
                        "max_alpha": round(float(ta[m].max()), 4) if m.any() else 0.0,
                        "Q_z_est_m3s": round(float(tq[m].sum()), 4),
                    }

        # Steady window stats
        st_rows = [r for r in temporal_rows if r["case_id"] == c["id"] and r["time_s"] >= c["steady_times"][0]]
        v_start = [v["water_volume_m3"] for v in vols_series if abs(v["time_s"] - c["steady_times"][0]) < 1e-6][0]
        v_end = [v["water_volume_m3"] for v in vols_series if abs(v["time_s"] - c["steady_times"][-1]) < 1e-6][0]
        dt_steady = c["steady_times"][-1] - c["steady_times"][0]
        dv_dt = (v_end - v_start) / dt_steady

        q_in_m = float(np.mean([r["Q_water_in_m3s"] for r in st_rows]))
        q_sal_m = float(np.mean([r["Q_water_salida_m3s"] for r in st_rows]))
        q_tapa_m = float(np.mean([r["Q_water_tapa_m3s"] for r in st_rows]))
        q_phi_sal_m = float(np.mean([r["Q_phi_salida_m3s"] for r in st_rows]))
        err_phi_m = float(np.mean([r["mixture_balance_err_pct"] for r in st_rows]))
        err_phi_max = float(np.max([r["mixture_balance_err_pct"] for r in st_rows]))
        water_closure_err_pct = abs(q_in_m - (q_sal_m + q_tapa_m + dv_dt)) / q_in_m * 100.0

        summary[c["id"]] = {
            "steady_window_s": [c["steady_times"][0], c["steady_times"][-1]],
            "Q_water_in_mean_m3s": round(q_in_m, 4),
            "Q_water_salida_mean_m3s": round(q_sal_m, 4),
            "Q_water_tapa_mean_m3s": round(q_tapa_m, 4),
            "Q_water_total_out_mean_m3s": round(q_sal_m + q_tapa_m, 4),
            "dVw_dt_steady_m3s": round(dv_dt, 4),
            "water_balance_closure_err_pct": round(water_closure_err_pct, 2),
            "Q_phi_salida_mean_m3s": round(q_phi_sal_m, 4),
            "mixture_balance_err_mean_pct": round(err_phi_m, 5),
            "mixture_balance_err_max_pct": round(err_phi_max, 5),
            "water_volume_series": vols_series,
            "tapa_overtopping_zones_end": tapa_bins,
        }

    csv_path = os.path.join(OUT_DIR, "balance_masa_temporal.csv")
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(temporal_rows[0].keys()))
        w.writeheader()
        w.writerows(temporal_rows)
    with open(os.path.join(OUT_DIR, "balance_masa_resumen.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"[OK] Saved {csv_path} ({len(temporal_rows)} rows) and balance_masa_resumen.json")
    return summary


# ---------------------------------------------------------------------------
# 3. ORTHOGONAL LONGITUDINAL PROFILES & 4. BASIN PRESSURES / CAVITATION
# ---------------------------------------------------------------------------
def build_centerline_stations():
    """Build orthogonal slice stations from Iber Malla 2 centerline + exact chainage s."""
    rows = []
    with open(IBER_CSV, "r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows.append((
                float(r["Distancia_Aprox_Inlet_m"]),
                float(r["Coord_X"]),
                float(r["Coord_Y"]) + 35.85,
                float(r["Cota_Fondo_Z"]),
            ))
    arr = np.array(rows)
    # Group by unique chainage s (rounded to 0.01 m)
    s_unique = np.unique(np.round(arr[:, 0], 2))
    cl_s, cl_x, cl_y, cl_z_iber = [], [], [], []
    for su in s_unique:
        m = np.abs(arr[:, 0] - su) < 0.015
        cl_s.append(su)
        cl_x.append(arr[m, 1].mean())
        cl_y.append(arr[m, 2].mean())
        cl_z_iber.append(arr[m, 3].mean())
    cl_s = np.array(cl_s)
    cl_x = np.array(cl_x)
    cl_y = np.array(cl_y)
    cl_z_iber = np.array(cl_z_iber)

    # Target chainages: control stations + dense sampling in basin (85..104 m) & curve (105..128 m)
    target_s = [
        1.0, 3.0, 6.5, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 65.0,
        72.0, 78.0, 81.72, 84.5, 87.23, 88.5, 90.0, 91.5, 93.0, 94.5,
        96.0, 97.5, 99.0, 100.83, 102.03, 103.5, 105.5, 108.0, 110.5,
        112.5, 114.5, 116.5, 120.0, 124.0, 128.0
    ]
    stations = []
    for ts in target_s:
        idx = int(np.argmin(np.abs(cl_s - ts)))
        i0 = max(0, idx - 2)
        i1 = min(len(cl_s) - 1, idx + 2)
        tx = cl_x[i1] - cl_x[i0]
        ty = cl_y[i1] - cl_y[i0]
        norm = math.hypot(tx, ty)
        tx, ty = tx / norm, ty / norm
        # Nominal channel width from Trabajo 1
        if cl_s[idx] < 81.72:
            b_nom = 2.0
        elif cl_s[idx] < 87.23:
            b_nom = 2.0 + (cl_s[idx] - 81.72) / (87.23 - 81.72)
        elif cl_s[idx] <= 102.03:
            b_nom = 3.0
        elif cl_s[idx] <= 104.28:
            b_nom = 3.0 - (cl_s[idx] - 102.03) / (104.28 - 102.03)
        else:
            b_nom = 2.0
        stations.append({
            "s_m": round(float(cl_s[idx]), 2),
            "X_c": float(cl_x[idx]),
            "Y_c": float(cl_y[idx]),
            "Z_iber_m": float(cl_z_iber[idx]),
            "tx": tx,
            "ty": ty,
            "b_nom": b_nom,
        })
    return stations


def extract_profiles_and_cavitation():
    stations = build_centerline_stations()
    profile_rows = []
    cav_summary = {}
    base_poza_rows = []

    # Atmospheric pressure at 3,631 m.s.n.m. (standard ISA barometric formula)
    z_alt = 3631.2
    p_atm_alt = 101325.0 * (1.0 - 2.25577e-5 * z_alt) ** 5.25588  # ~64,619 Pa
    p_v_15C = 1705.0  # Pa at 15 C
    p_atm_sea = 101325.0

    for c in CASES:
        cdir = os.path.join(BASE_OF, c["folder"])
        reader = pvs.OpenFOAMReader(FileName=os.path.join(cdir, "canal.foam"))
        reader.MeshRegions = ["internalMesh", "patch/base_canal"]
        reader.CellArrays = ["alpha.water", "U", "p", "p_rgh", "k", "omega", "nut"]
        reader.UpdatePipelineInformation()

        # Accumulate time-averaged slice metrics over steady_times
        acc = {st["s_m"]: [] for st in stations}

        for tv in c["steady_times"]:
            reader.UpdatePipeline(time=tv)
            mb = pvs.servermanager.Fetch(reader)
            internal = None
            base_patch = None

            def walk(node):
                nonlocal internal, base_patch
                for i in range(node.GetNumberOfBlocks()):
                    nm = node.GetMetaData(i).Get(vtk.vtkCompositeDataSet.NAME()) if node.HasMetaData(i) else ""
                    blk = node.GetBlock(i)
                    if blk is None:
                        continue
                    if isinstance(blk, vtk.vtkMultiBlockDataSet):
                        walk(blk)
                    elif "internalMesh" in nm:
                        internal = blk
                    elif "base_canal" in nm:
                        base_patch = blk

            walk(mb)

            for st in stations:
                pl = vtk.vtkPlane()
                pl.SetOrigin(st["X_c"], st["Y_c"], 15.0)
                pl.SetNormal(st["tx"], st["ty"], 0.0)
                cutter = vtk.vtkCutter()
                cutter.SetCutFunction(pl)
                cutter.SetInputData(internal)
                cutter.Update()
                poly = cutter.GetOutput()
                if poly.GetNumberOfCells() == 0:
                    continue

                cc = vtk.vtkCellCenters()
                cc.SetInputData(poly)
                cc.Update()
                pts = vtk_to_numpy(cc.GetOutput().GetPoints().GetData())
                # Keep only cells belonging to the local channel cross-section (within 3.5 m of centerline XY)
                d2 = (pts[:, 0] - st["X_c"]) ** 2 + (pts[:, 1] - st["Y_c"]) ** 2
                local_mask = d2 <= 3.5 ** 2
                if not local_mask.any():
                    continue

                cs = vtk.vtkCellSizeFilter()
                cs.SetInputData(poly)
                cs.ComputeAreaOn()
                cs.Update()
                areas = vtk_to_numpy(cs.GetOutput().GetCellData().GetArray("Area"))[local_mask]
                pts = pts[local_mask]
                a = vtk_to_numpy(poly.GetCellData().GetArray("alpha.water"))[local_mask]
                U = vtk_to_numpy(poly.GetCellData().GetArray("U"))[local_mask]
                p = vtk_to_numpy(poly.GetCellData().GetArray("p"))[local_mask]
                k_arr = vtk_to_numpy(poly.GetCellData().GetArray("k"))[local_mask]

                u_stream = U[:, 0] * st["tx"] + U[:, 1] * st["ty"]
                umag = np.linalg.norm(U, axis=1)
                qw = float((a * u_stream * areas).sum())
                aw = float((a * areas).sum())
                wet = a > 0.5
                z_bed = float(pts[:, 2].min())

                if aw > 1e-6 and wet.any():
                    umean_mag = float((a * umag * areas).sum() / aw)
                    ustream_mean = float((a * u_stream * areas).sum() / aw)
                    umax = float(umag[wet].max())
                    ustream_min = float(u_stream[wet].min())  # < 0 indicates reverse roller flow!
                    z_surf_max = float(pts[wet, 2].max())
                    # Weighted water surface Z above bed
                    h_mean = aw / st["b_nom"]
                    h_max = z_surf_max - z_bed
                    fr_loc = abs(ustream_mean) / math.sqrt(9.81 * max(h_mean, 1e-4))
                    p_min = float(p[wet].min())
                    p_max = float(p[wet].max())
                    p_mean = float((a * p * areas).sum() / aw)
                    k_mean = float((a * k_arr * areas).sum() / aw)
                else:
                    umean_mag = ustream_mean = umax = ustream_min = 0.0
                    z_surf_max = z_bed
                    h_mean = h_max = fr_loc = p_min = p_max = p_mean = k_mean = 0.0

                acc[st["s_m"]].append({
                    "time": tv,
                    "Q_water": qw,
                    "Area_w": aw,
                    "h_mean": h_mean,
                    "h_max": h_max,
                    "z_bed": z_bed,
                    "z_surf_max": z_surf_max,
                    "U_mean": umean_mag,
                    "U_stream": ustream_mean,
                    "U_stream_min": ustream_min,
                    "U_max": umax,
                    "Fr_local": fr_loc,
                    "p_min": p_min,
                    "p_max": p_max,
                    "p_mean": p_mean,
                    "k_mean": k_mean,
                })

            # On the final timestep, extract base_canal pressures inside cajaPoza (X: 25..42, Y: 29..41)
            if abs(tv - c["end_time"]) < 1e-6 and base_patch is not None:
                cc_b = vtk.vtkCellCenters()
                cc_b.SetInputData(base_patch)
                cc_b.Update()
                bpts = vtk_to_numpy(cc_b.GetOutput().GetPoints().GetData())
                m_poza = (bpts[:, 0] >= 25.0) & (bpts[:, 0] <= 42.0) & (bpts[:, 1] >= 29.0) & (bpts[:, 1] <= 41.0)
                bp = vtk_to_numpy(base_patch.GetCellData().GetArray("p"))[m_poza]
                ba = vtk_to_numpy(base_patch.GetCellData().GetArray("alpha.water"))[m_poza]
                bnut = vtk_to_numpy(base_patch.GetCellData().GetArray("nut"))[m_poza]
                bk = vtk_to_numpy(base_patch.GetCellData().GetArray("k"))[m_poza]
                bpts_p = bpts[m_poza]

                wet_b = ba > 0.5
                bp_w = bp[wet_b]
                bpts_w = bpts_p[wet_b]

                idx_min = int(np.argmin(bp_w))
                idx_max = int(np.argmax(bp_w))

                # Subzones inside stilling basin:
                # Chute blocks Detalle B roughly around X=[37.5, 40.0], Z > 3.05
                # Dentated sill Detalle A roughly around X=[25.0, 27.5]
                m_blocks = wet_b & (bpts_p[:, 0] >= 37.0) & (bpts_p[:, 0] <= 40.5) & (bpts_p[:, 2] >= 3.03)
                m_floor = wet_b & (bpts_p[:, 0] >= 27.5) & (bpts_p[:, 0] < 37.0)
                m_sill = wet_b & (bpts_p[:, 0] >= 25.0) & (bpts_p[:, 0] < 27.5)

                # Reference incident velocity for cavitation index: V_in_basin (use 15.44 m/s Iber/3D toe speed AND 19.73 m/s 1D speed)
                v_ref_3d = 15.5  # will also report exact sigma with local toe U_max / U_mean
                v_ref_1d = 19.7331
                pmin_val = float(bp_w[idx_min])
                sigma_alt_3d = (p_atm_alt + pmin_val - p_v_15C) / (0.5 * 1000.0 * v_ref_3d ** 2)
                sigma_alt_1d = (p_atm_alt + pmin_val - p_v_15C) / (0.5 * 1000.0 * v_ref_1d ** 2)
                sigma_sea_3d = (p_atm_sea + pmin_val - p_v_15C) / (0.5 * 1000.0 * v_ref_3d ** 2)

                cav_summary[c["id"]] = {
                    "time_s": tv,
                    "wet_faces_in_poza": int(wet_b.sum()),
                    "p_min_Pa": round(pmin_val, 1),
                    "p_min_coord": [round(float(v), 3) for v in bpts_w[idx_min]],
                    "p_p01_Pa": round(float(np.percentile(bp_w, 1)), 1),
                    "p_p05_Pa": round(float(np.percentile(bp_w, 5)), 1),
                    "p_mean_Pa": round(float(bp_w.mean()), 1),
                    "p_p95_Pa": round(float(np.percentile(bp_w, 95)), 1),
                    "p_max_Pa": round(float(bp_w[idx_max]), 1),
                    "p_max_coord": [round(float(v), 3) for v in bpts_w[idx_max]],
                    "blocks_p_min_Pa": round(float(bp[m_blocks].min()), 1) if m_blocks.any() else None,
                    "blocks_p_max_Pa": round(float(bp[m_blocks].max()), 1) if m_blocks.any() else None,
                    "floor_p_min_Pa": round(float(bp[m_floor].min()), 1) if m_floor.any() else None,
                    "floor_p_max_Pa": round(float(bp[m_floor].max()), 1) if m_floor.any() else None,
                    "sill_p_min_Pa": round(float(bp[m_sill].min()), 1) if m_sill.any() else None,
                    "sill_p_max_Pa": round(float(bp[m_sill].max()), 1) if m_sill.any() else None,
                    "p_atm_3631m_Pa": round(p_atm_alt, 1),
                    "p_vapor_15C_Pa": p_v_15C,
                    "p_abs_min_3631m_Pa": round(p_atm_alt + pmin_val, 1),
                    "sigma_cav_3631m_V15_5": round(sigma_alt_3d, 3),
                    "sigma_cav_3631m_V19_7": round(sigma_alt_1d, 3),
                    "sigma_cav_sealevel_V15_5": round(sigma_sea_3d, 3),
                    "nut_mean_wet": round(float(bnut[wet_b].mean()), 6),
                    "k_mean_wet": round(float(bk[wet_b].mean()), 4),
                }

                # Save sampled base_canal pressure points in poza for Fine mesh (or all 3)
                if c["id"] == "M1_fina":
                    for i in range(0, len(bp_w), 5):
                        base_poza_rows.append({
                            "X": round(float(bpts_w[i, 0]), 4),
                            "Y": round(float(bpts_w[i, 1]), 4),
                            "Z": round(float(bpts_w[i, 2]), 4),
                            "p_Pa": round(float(bp_w[i]), 2),
                        })

        # Aggregate steady-state mean, std, and final-time values per station
        for st in stations:
            items = acc[st["s_m"]]
            if not items:
                continue
            final_it = items[-1]
            def m_std(key):
                vals = [it[key] for it in items]
                return float(np.mean(vals)), float(np.std(vals))

            qw_m, qw_s = m_std("Q_water")
            hm_m, hm_s = m_std("h_mean")
            hx_m, _ = m_std("h_max")
            um_m, um_s = m_std("U_mean")
            us_m, _ = m_std("U_stream")
            usmin_m, _ = m_std("U_stream_min")
            ux_m, _ = m_std("U_max")
            fr_m, _ = m_std("Fr_local")
            pmin_m, _ = m_std("p_min")
            pmax_m, _ = m_std("p_max")
            pmean_m, _ = m_std("p_mean")

            profile_rows.append({
                "case_id": c["id"],
                "s_m": st["s_m"],
                "X_c": round(st["X_c"], 3),
                "Y_c": round(st["Y_c"], 3),
                "b_nom_m": round(st["b_nom"], 3),
                "z_bed_OF_m": round(final_it["z_bed"], 3),
                "z_bed_Iber_m": round(st["Z_iber_m"], 3),
                "Q_water_mean_m3s": round(qw_m, 4),
                "Q_water_std_m3s": round(qw_s, 4),
                "Q_water_final_m3s": round(final_it["Q_water"], 4),
                "h_mean_m": round(hm_m, 4),
                "h_mean_std_m": round(hm_s, 4),
                "h_mean_final_m": round(final_it["h_mean"], 4),
                "h_max_mean_m": round(hx_m, 4),
                "h_max_final_m": round(final_it["h_max"], 4),
                "U_mean_ms": round(um_m, 3),
                "U_mean_std_ms": round(um_s, 3),
                "U_mean_final_ms": round(final_it["U_mean"], 3),
                "U_stream_ms": round(us_m, 3),
                "U_stream_min_ms": round(usmin_m, 3),
                "U_max_mean_ms": round(ux_m, 3),
                "Fr_local_mean": round(fr_m, 3),
                "p_min_mean_Pa": round(pmin_m, 1),
                "p_max_mean_Pa": round(pmax_m, 1),
                "p_mean_mean_Pa": round(pmean_m, 1),
                "p_min_final_Pa": round(final_it["p_min"], 1),
                "p_max_final_Pa": round(final_it["p_max"], 1),
            })

    p_csv = os.path.join(OUT_DIR, "perfiles_longitudinales_3d.csv")
    with open(p_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(profile_rows[0].keys()))
        w.writeheader()
        w.writerows(profile_rows)

    bp_csv = os.path.join(OUT_DIR, "presiones_base_poza.csv")
    if base_poza_rows:
        with open(bp_csv, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(base_poza_rows[0].keys()))
            w.writeheader()
            w.writerows(base_poza_rows)

    with open(os.path.join(OUT_DIR, "presiones_y_cavitacion_poza.json"), "w", encoding="utf-8") as f:
        json.dump(cav_summary, f, indent=2, ensure_ascii=False)

    print(f"[OK] Saved {p_csv} ({len(profile_rows)} rows), {bp_csv} ({len(base_poza_rows)} pts), presiones_y_cavitacion_poza.json")


if __name__ == "__main__":
    print("=== Step 2: Extracting OpenFOAM 3D Metrics ===")
    parse_checkmesh_and_snappy()
    extract_mass_balance()
    extract_profiles_and_cavitation()
    print("=== Extraction Completed Successfully ===")
