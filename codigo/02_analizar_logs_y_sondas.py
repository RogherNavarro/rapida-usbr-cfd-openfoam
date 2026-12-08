#!/usr/bin/env pvpython
# -*- coding: utf-8 -*-
"""
02_analizar_logs_y_sondas.py
Extrae y audita:
  1. Convergencia de residuales, Courant efectivo, deltaT y errores de continuidad
     desde log.interFoam.runpod + log.interFoam.resume (Malla Media) y tiempos de ejecucion.
  2. Series temporales de las 7 sondas (probesControl: alpha.water, p_rgh, U) en las 3 mallas,
     uniendo de forma monotona los reinicios de Malla Media.

Salidas en TRABAJO2/resultados/:
  - convergencia_logs_media.csv
  - convergencia_resumen.json
  - sondas_resumen_estadistico.csv
  - sondas_series_submuestreadas.csv
"""

import os
import re
import csv
import json
import numpy as np

BASE_OF = r"D:\RESULTADOS_OPENFOAM\V2_RESULTADOS\V2_CORREGIDO_RUNPOD"
OUT_DIR = r"c:\Users\GIGABYTE\Downloads\FLUJO_LIBRE_FIN\TRABAJO2\resultados"
os.makedirs(OUT_DIR, exist_ok=True)

PROBE_LABELS = [
    ("Sonda 0 (Entrada canal)", (118.0, 1.45, 32.3)),
    ("Sonda 1 (Fin Tramo 1)", (81.9, 15.07, 23.35)),
    ("Sonda 2 (Rampa/Caida)", (40.5, 32.85, 5.7)),
    ("Sonda 3 (Pie rapida / Dados B)", (38.0, 34.0, 3.2)),
    ("Sonda 4 (Centro Poza USBR II)", (34.0, 35.6, 3.2)),
    ("Sonda 5 (Fin Poza / Rodillo)", (29.5, 37.35, 3.35)),
    ("Sonda 6 (Canal de salida)", (19.0, 42.0, 2.25)),
    ("Sonda 7 (Codo sup. sumergida)", (112.0, 1.85, 31.35)),
    ("Sonda 8 (Curva parabolica solera)", (50.0, 28.78, 13.35)),
    ("Sonda 9 (Poza solera eje)", (36.0, 34.8, 3.12)),
    ("Sonda 10 (Curva salida sumergida)", (15.0, 42.28, 1.32)),
]


def parse_interfoam_log(filepath):
    """Parse OpenFOAM interFoam log line by line into time-step records."""
    records = []
    cur = None

    re_co = re.compile(r"^Courant Number mean:\s*([0-9.eE+\-]+)\s+max:\s*([0-9.eE+\-]+)")
    re_ico = re.compile(r"^Interface Courant Number mean:\s*([0-9.eE+\-]+)\s+max:\s*([0-9.eE+\-]+)")
    re_dt = re.compile(r"^deltaT\s*=\s*([0-9.eE+\-]+)")
    re_time = re.compile(r"^Time\s*=\s*([0-9.eE+\-]+)")
    re_alpha = re.compile(r"Solving for alpha\.water, Initial residual = ([0-9.eE+\-]+), Final residual = ([0-9.eE+\-]+)")
    re_prgh = re.compile(r"Solving for p_rgh, Initial residual = ([0-9.eE+\-]+), Final residual = ([0-9.eE+\-]+)")
    re_k = re.compile(r"Solving for k, Initial residual = ([0-9.eE+\-]+), Final residual = ([0-9.eE+\-]+)")
    re_w = re.compile(r"Solving for omega, Initial residual = ([0-9.eE+\-]+), Final residual = ([0-9.eE+\-]+)")
    re_cont = re.compile(r"time step continuity errors : sum local = ([0-9.eE+\-]+), global = ([0-9.eE+\-]+), cumulative = ([0-9.eE+\-]+)")
    re_ph1 = re.compile(r"Phase-1 volume fraction = ([0-9.eE+\-]+)")
    re_exec = re.compile(r"ExecutionTime = ([0-9.eE+\-]+) s\s+ClockTime = ([0-9.eE+\-]+) s")

    def empty_rec():
        return {
            "Time": None, "deltaT": None,
            "Co_mean": None, "Co_max": None,
            "InterfaceCo_mean": None, "InterfaceCo_max": None,
            "alpha_init_res": None, "alpha_final_res": None,
            "p_rgh_init_res": None, "p_rgh_final_res": None,
            "k_init_res": None, "k_final_res": None,
            "omega_init_res": None, "omega_final_res": None,
            "cont_local": None, "cont_global": None, "cont_cumulative": None,
            "phase1_vol_frac": None,
            "ExecutionTime_s": None, "ClockTime_s": None,
        }

    with open(filepath, "r", errors="ignore") as f:
        for line in f:
            m = re_co.search(line)
            if m:
                if cur is not None and cur["Time"] is not None and cur["ExecutionTime_s"] is not None:
                    records.append(cur)
                cur = empty_rec()
                cur["Co_mean"] = float(m.group(1))
                cur["Co_max"] = float(m.group(2))
                continue
            if cur is None:
                continue
            m = re_ico.search(line)
            if m:
                cur["InterfaceCo_mean"] = float(m.group(1))
                cur["InterfaceCo_max"] = float(m.group(2))
                continue
            m = re_dt.match(line)
            if m:
                cur["deltaT"] = float(m.group(1))
                continue
            m = re_time.match(line)
            if m:
                cur["Time"] = float(m.group(1))
                continue
            m = re_alpha.search(line)
            if m:
                if cur["alpha_init_res"] is None:
                    cur["alpha_init_res"] = float(m.group(1))
                cur["alpha_final_res"] = float(m.group(2))
                continue
            m = re_prgh.search(line)
            if m:
                if cur["p_rgh_init_res"] is None:
                    cur["p_rgh_init_res"] = float(m.group(1))
                cur["p_rgh_final_res"] = float(m.group(2))
                continue
            m = re_k.search(line)
            if m:
                cur["k_init_res"] = float(m.group(1))
                cur["k_final_res"] = float(m.group(2))
                continue
            m = re_w.search(line)
            if m:
                cur["omega_init_res"] = float(m.group(1))
                cur["omega_final_res"] = float(m.group(2))
                continue
            m = re_cont.search(line)
            if m:
                cur["cont_local"] = float(m.group(1))
                cur["cont_global"] = float(m.group(2))
                cur["cont_cumulative"] = float(m.group(3))
                continue
            m = re_ph1.search(line)
            if m:
                cur["phase1_vol_frac"] = float(m.group(1))
                continue
            m = re_exec.search(line)
            if m:
                cur["ExecutionTime_s"] = float(m.group(1))
                cur["ClockTime_s"] = float(m.group(2))
                continue

    if cur is not None and cur["Time"] is not None and cur["ExecutionTime_s"] is not None:
        records.append(cur)

    # Monotonic stitching across warm restarts appended to the same log
    clean = []
    for rec in records:
        t_cur = rec["Time"]
        if clean and t_cur <= clean[-1]["Time"] + 1e-12:
            while clean and clean[-1]["Time"] >= t_cur - 1e-12:
                clean.pop()
        clean.append(rec)
    return clean


def log_stats(stitched):
    def arr(k):
        return np.array([r[k] for r in stitched if r[k] is not None], dtype=float)
    co_m = arr("Co_mean")
    co_x = arr("Co_max")
    ico_x = arr("InterfaceCo_max")
    dt = arr("deltaT")
    pf = arr("p_rgh_final_res")
    pi = arr("p_rgh_init_res")
    af = arr("alpha_final_res")
    kf = arr("k_final_res")
    wf = arr("omega_final_res")
    cl = arr("cont_local")
    cc = arr("cont_cumulative")
    return {
        "total_steps_logged": len(stitched),
        "time_range_s": [round(stitched[0]["Time"], 4), round(stitched[-1]["Time"], 4)] if stitched else [],
        "deltaT_min_s": float(dt.min()) if len(dt) else 0.0,
        "deltaT_mean_s": float(dt.mean()) if len(dt) else 0.0,
        "deltaT_max_s": float(dt.max()) if len(dt) else 0.0,
        "Co_mean_avg": float(co_m.mean()) if len(co_m) else 0.0,
        "Co_max_mean": float(co_x.mean()) if len(co_x) else 0.0,
        "Co_max_p99": float(np.percentile(co_x, 99)) if len(co_x) else 0.0,
        "Co_max_global": float(co_x.max()) if len(co_x) else 0.0,
        "InterfaceCo_max_mean": float(ico_x.mean()) if len(ico_x) else 0.0,
        "InterfaceCo_max_global": float(ico_x.max()) if len(ico_x) else 0.0,
        "alpha_final_res_mean": float(af.mean()) if len(af) else 0.0,
        "alpha_final_res_max": float(af.max()) if len(af) else 0.0,
        "p_rgh_init_res_median": float(np.median(pi)) if len(pi) else 0.0,
        "p_rgh_final_res_mean": float(pf.mean()) if len(pf) else 0.0,
        "p_rgh_final_res_max": float(pf.max()) if len(pf) else 0.0,
        "k_final_res_mean": float(kf.mean()) if len(kf) else 0.0,
        "omega_final_res_mean": float(wf.mean()) if len(wf) else 0.0,
        "cont_local_max": float(cl.max()) if len(cl) else 0.0,
        "cont_cumulative_final": float(cc[-1]) if len(cc) else 0.0,
    }


def save_subsampled_csv(stitched, out_name):
    step = max(1, len(stitched) // 2000)
    sub = stitched[::step]
    if stitched and sub[-1] is not stitched[-1]:
        sub.append(stitched[-1])
    csv_path = os.path.join(OUT_DIR, out_name)
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(sub[0].keys()))
        w.writeheader()
        w.writerows(sub)
    print(f"[OK] Saved {csv_path} ({len(sub)}/{len(stitched)} steps)")


def analyze_logs():
    log_g = os.path.join(BASE_OF, "01_caso_malla_gruesa_v2", "log.interFoam.v2")
    log_m = os.path.join(BASE_OF, "02_caso_malla_media_v2", "log.interFoam.v2")
    log_f = os.path.join(BASE_OF, "03_caso_malla_fina_v2", "log.interFoam.v2")

    rec_g = parse_interfoam_log(log_g)
    rec_m = parse_interfoam_log(log_m)
    rec_f = parse_interfoam_log(log_f)

    save_subsampled_csv(rec_g, "convergencia_logs_gruesa.csv")
    save_subsampled_csv(rec_m, "convergencia_logs_media.csv")
    save_subsampled_csv(rec_f, "convergencia_logs_fina.csv")

    summary = {
        "malla_gruesa_logs": log_stats(rec_g),
        "malla_media_logs": log_stats(rec_m),
        "malla_fina_logs": log_stats(rec_f),
        "case_wallclock_notes": {
            "01_caso_malla_gruesa_v2": "286,924 celdas | 0->20 s en ~3.75 h (16 nucleos @ 5 GHz, maxCo=0.5, reanudada t=9 s tras ajuste de espray)",
            "02_caso_malla_media_v2": "497,693 celdas | 0->15 s en ~1.62 h (16 nucleos, mapFields desde 01 t=20 s, ajuste maxCo=2.5 / maxAlphaCo=2.0 en t=0.8 s)",
            "03_caso_malla_fina_v2": "1,874,394 celdas | 0->15 s en ~3.85 h (16 nucleos, mapFields desde 02 t=15 s, maxCo escalonado 3.0->5.0->5.5->6.5 / maxAlphaCo hasta 5.5)",
        },
    }

    with open(os.path.join(OUT_DIR, "convergencia_resumen.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"[OK] Saved convergencia_resumen.json (Gruesa={len(rec_g)}, Media={len(rec_m)}, Fina={len(rec_f)} pasos)")


def read_probe_file(filepath, is_vector=False):
    times = []
    vals = []
    with open(filepath, "r", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            if is_vector:
                parts = re.findall(r"\(([^)]+)\)", s)
                t_str = s.split()[0]
                if len(parts) == len(PROBE_LABELS):
                    times.append(float(t_str))
                    vals.append([[float(x) for x in p.split()] for p in parts])
            else:
                toks = s.split()
                if len(toks) == len(PROBE_LABELS) + 1:
                    times.append(float(toks[0]))
                    vals.append([float(x) for x in toks[1:]])
    return np.array(times, dtype=float), np.array(vals, dtype=float)


def load_stitched_probes(case_folder):
    pdir = os.path.join(BASE_OF, case_folder, "postProcessing", "probesControl")
    subdirs = [d for d in os.listdir(pdir) if re.match(r"^\d+(\.\d+)?$", d)]
    subdirs.sort(key=lambda d: float(d))

    # Read each subdir and stitch monotonically without overlap
    segments = []
    for sd in subdirs:
        fp_a = os.path.join(pdir, sd, "alpha.water")
        fp_p = os.path.join(pdir, sd, "p_rgh")
        fp_u = os.path.join(pdir, sd, "U")
        if not (os.path.exists(fp_a) and os.path.exists(fp_p) and os.path.exists(fp_u)):
            continue
        ta, va = read_probe_file(fp_a, is_vector=False)
        tp, vp = read_probe_file(fp_p, is_vector=False)
        tu, vu = read_probe_file(fp_u, is_vector=True)
        n = min(len(ta), len(tp), len(tu))
        if n == 0:
            continue
        segments.append((ta[:n], va[:n], vp[:n], vu[:n]))

    if not segments:
        return None

    # Stitch from earliest to latest: truncate earlier segment at start time of next segment
    t_all, a_all, p_all, u_all = [], [], [], []
    for idx, (t, a, p, u) in enumerate(segments):
        if idx + 1 < len(segments):
            t_next = segments[idx + 1][0][0]
            m = t < t_next
            t, a, p, u = t[m], a[m], p[m], u[m]
        t_all.append(t)
        a_all.append(a)
        p_all.append(p)
        u_all.append(u)

    return (
        np.concatenate(t_all),
        np.concatenate(a_all, axis=0),
        np.concatenate(p_all, axis=0),
        np.concatenate(u_all, axis=0),
    )


def analyze_probes():
    cases = [
        ("M3_gruesa", "01_caso_malla_gruesa_v2", (15.0, 20.0)),
        ("M2_media",  "02_caso_malla_media_v2",  (10.0, 15.0)),
        ("M1_fina",   "03_caso_malla_fina_v2",   (10.0, 15.0)),
    ]

    summary_rows = []
    series_rows = []

    for cid, folder, (t0, t1) in cases:
        res = load_stitched_probes(folder)
        if res is None:
            continue
        t, a, p_rgh, U = res
        umag = np.linalg.norm(U, axis=2)

        # Steady window mask
        mw = (t >= t0) & (t <= t1)
        for pi in range(len(PROBE_LABELS)):
            pname, (px, py, pz) = PROBE_LABELS[pi]
            aw = a[mw, pi]
            pw = p_rgh[mw, pi]
            uw = umag[mw, pi]
            uxw = U[mw, pi, 0]
            uyw = U[mw, pi, 1]
            uzw = U[mw, pi, 2]

            summary_rows.append({
                "case_id": cid,
                "probe_id": pi,
                "probe_name": pname,
                "X": px, "Y": py, "Z": pz,
                "window_s": f"{t0:.0f}-{t1:.0f}",
                "n_samples": int(mw.sum()),
                "alpha_mean": round(float(aw.mean()), 4),
                "alpha_std": round(float(aw.std()), 4),
                "U_mag_mean_ms": round(float(uw.mean()), 4),
                "U_mag_std_ms": round(float(uw.std()), 4),
                "U_mag_min_ms": round(float(uw.min()), 4),
                "U_mag_max_ms": round(float(uw.max()), 4),
                "Ux_mean_ms": round(float(uxw.mean()), 4),
                "Uy_mean_ms": round(float(uyw.mean()), 4),
                "Uz_mean_ms": round(float(uzw.mean()), 4),
                "p_rgh_mean_Pa": round(float(pw.mean()), 1),
                "p_rgh_std_Pa": round(float(pw.std()), 1),
                "p_rgh_min_Pa": round(float(pw.min()), 1),
                "p_rgh_max_Pa": round(float(pw.max()), 1),
            })

        # Subsample full time series to ~600 points for plotting
        step = max(1, len(t) // 600)
        idxs = list(range(0, len(t), step))
        if idxs[-1] != len(t) - 1:
            idxs.append(len(t) - 1)
        for k in idxs:
            row = {"case_id": cid, "time_s": round(float(t[k]), 5)}
            for pi in [2, 3, 4, 5, 6, 7, 8, 9, 10]:
                row[f"p{pi}_alpha"] = round(float(a[k, pi]), 5)
                row[f"p{pi}_Umag"] = round(float(umag[k, pi]), 4)
                row[f"p{pi}_Ux"] = round(float(U[k, pi, 0]), 4)
                row[f"p{pi}_prgh"] = round(float(p_rgh[k, pi]), 2)
            series_rows.append(row)

    sum_csv = os.path.join(OUT_DIR, "sondas_resumen_estadistico.csv")
    with open(sum_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)

    ser_csv = os.path.join(OUT_DIR, "sondas_series_submuestreadas.csv")
    with open(ser_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(series_rows[0].keys()))
        w.writeheader()
        w.writerows(series_rows)

    print(f"[OK] Saved {sum_csv} ({len(summary_rows)} rows) and {ser_csv} ({len(series_rows)} rows)")


if __name__ == "__main__":
    print("=== Step 3: Analyzing OpenFOAM Logs & Probes ===")
    analyze_logs()
    analyze_probes()
    print("=== Logs & Probes Analysis Completed ===")
