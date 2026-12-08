#!/usr/bin/env pvpython
# -*- coding: utf-8 -*-
"""
03_comparar_1d_2d_3d_y_gci.py
Calcula:
  1. Control V2: Independencia de malla y Grid Convergence Index (GCI, Celik et al. 2008 / Roache 1994)
     usando las 3 mallas reales (M3 Gruesa, M2 Media, M1 Fina).
  2. Comparacion cuantitativa directa 1D (Python 6x6 / Rapidas) vs 2D (Iber) vs 3D (OpenFOAM).

Salidas en TRABAJO2/resultados/:
  - independencia_malla_gci.csv / .json
  - comparacion_1d_2d_3d.csv / comparacion_resumen.json
"""

import os
import csv
import json
import math
import numpy as np

OUT_DIR = r"c:\Users\GIGABYTE\Downloads\FLUJO_LIBRE_FIN\TRABAJO2\resultados"
IBER_CSV = r"C:\Users\GIGABYTE\Downloads\FLUJO_LIBRE_FIN\TRABAJO1\modelo2d\rapida_malla2_0.25m.gid\resultados_simulacion_iber.csv"


def load_csv(path):
    with open(path, "r", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def compute_gci(phi3, phi2, phi1, r32=2.0, r21=2.0):
    """
    Celik et al. (2008) ASME J. Fluids Eng. GCI calculation.
    phi3: coarse, phi2: medium, phi1: fine.
    """
    eps32 = phi3 - phi2
    eps21 = phi2 - phi1
    ea21 = abs((phi1 - phi2) / phi1) * 100.0 if abs(phi1) > 1e-12 else 0.0
    ea32 = abs((phi2 - phi3) / phi2) * 100.0 if abs(phi2) > 1e-12 else 0.0

    if abs(eps32) < 1e-12 or abs(eps21) < 1e-12:
        return {
            "R_ratio": 0.0, "regime": "Convergencia exacta",
            "p_apparent": 2.0, "p_used": 2.0,
            "phi_ext_21": phi1, "ea21_pct": ea21, "ea32_pct": ea32,
            "e_ext21_pct": 0.0, "GCI_fine21_pct": 0.0,
        }

    R = eps21 / eps32
    s = 1.0 if R > 0 else -1.0

    if 0.0 < R < 1.0:
        regime = "Convergencia monotonica"
    elif -1.0 < R < 0.0:
        regime = "Convergencia oscilatoria"
    elif R >= 1.0:
        regime = "Divergencia monotonica local"
    else:
        regime = "Oscilacion divergente"

    # Fixed point iteration for p
    p = 1.0
    converged_p = False
    if abs(R) < 0.99:
        for _ in range(200):
            arg = abs(eps32 / eps21)
            q = math.log(abs((r21 ** p - s) / (r32 ** p - s))) if abs(r32 ** p - s) > 1e-12 else 0.0
            p_new = abs(math.log(arg) + q) / math.log(r21)
            if abs(p_new - p) < 1e-6:
                p = p_new
                converged_p = True
                break
            p = 0.5 * p + 0.5 * p_new
            if p < 0.05 or p > 10.0:
                break

    # Safety clamp / standard second-order fallback for oscillatory or extreme apparent orders (Roache 1994 / Celik 2008)
    p_apparent = p if converged_p else float("nan")
    p_used = p if (converged_p and 0.5 <= p <= 3.0) else (2.0 if not converged_p or p > 3.0 else 1.0)

    denom = r21 ** p_used - 1.0
    phi_ext = (r21 ** p_used * phi1 - phi2) / denom
    e_ext = abs((phi_ext - phi1) / phi_ext) * 100.0 if abs(phi_ext) > 1e-12 else 0.0
    gci_fine = (1.25 * ea21) / denom

    return {
        "R_ratio": round(R, 4),
        "regime": regime,
        "p_apparent": round(p_apparent, 3) if not math.isnan(p_apparent) else None,
        "p_used": round(p_used, 3),
        "phi_ext_21": round(phi_ext, 4),
        "ea21_pct": round(ea21, 3),
        "ea32_pct": round(ea32, 3),
        "e_ext21_pct": round(e_ext, 3),
        "GCI_fine21_pct": round(gci_fine, 3),
    }


def run_gci_analysis():
    meshes = json.load(open(os.path.join(OUT_DIR, "resumen_checkmesh.json"), encoding="utf-8"))
    profiles = load_csv(os.path.join(OUT_DIR, "perfiles_longitudinales_3d.csv"))
    cav = json.load(open(os.path.join(OUT_DIR, "presiones_y_cavitacion_poza.json"), encoding="utf-8"))
    probes = load_csv(os.path.join(OUT_DIR, "sondas_resumen_estadistico.csv"))

    # Helper to look up profile slice or zone average
    def prof_slice(cid, s_target):
        sub = [r for r in profiles if r["case_id"] == cid]
        best = min(sub, key=lambda r: abs(float(r["s_m"]) - s_target))
        return best

    def prof_zone_avg(cid, s0, s1, col):
        vals = [float(r[col]) for r in profiles if r["case_id"] == cid and s0 <= float(r["s_m"]) <= s1]
        return float(np.mean(vals))

    def probe_val(cid, pid, col):
        for r in probes:
            if r["case_id"] == cid and int(r["probe_id"]) == pid:
                return float(r[col])
        return 0.0

    # Global grid ratios from N_cells:
    n3 = next(m["cells"] for m in meshes if m["id"] == "M3_gruesa")
    n2 = next(m["cells"] for m in meshes if m["id"] == "M2_media")
    n1 = next(m["cells"] for m in meshes if m["id"] == "M1_fina")
    r32_glob = (n2 / n3) ** (1.0 / 3.0)
    r21_glob = (n1 / n2) ** (1.0 / 3.0)

    # Local cajaPoza refinement ratio is exact 2.0 (0.25 -> 0.125 -> 0.0625 m)
    qois = [
        {
            "qoi": "Tirante medio en Poza USBR II (s=88.5-100.8 m)",
            "unit": "m",
            "m3": prof_zone_avg("M3_gruesa", 88.5, 100.85, "h_mean_m"),
            "m2": prof_zone_avg("M2_media",  88.5, 100.85, "h_mean_m"),
            "m1": prof_zone_avg("M1_fina",   88.5, 100.85, "h_mean_m"),
            "r32": 2.0, "r21": 2.0,
        },
        {
            "qoi": "Tirante en umbral terminal de Poza (s=102.0 m)",
            "unit": "m",
            "m3": float(prof_slice("M3_gruesa", 102.03)["h_mean_m"]),
            "m2": float(prof_slice("M2_media",  102.03)["h_mean_m"]),
            "m1": float(prof_slice("M1_fina",   102.03)["h_mean_m"]),
            "r32": 2.0, "r21": 2.0,
        },
        {
            "qoi": "Velocidad media en pie de rapida (s=87.2 m)",
            "unit": "m/s",
            "m3": float(prof_slice("M3_gruesa", 87.23)["U_mean_ms"]),
            "m2": float(prof_slice("M2_media",  87.23)["U_mean_ms"]),
            "m1": float(prof_slice("M1_fina",   87.23)["U_mean_ms"]),
            "r32": r32_glob, "r21": r21_glob,
        },
        {
            "qoi": "Velocidad media en zona de rodillo de Poza (s=93-100.8 m)",
            "unit": "m/s",
            "m3": prof_zone_avg("M3_gruesa", 93.0, 100.85, "U_mean_ms"),
            "m2": prof_zone_avg("M2_media",  93.0, 100.85, "U_mean_ms"),
            "m1": prof_zone_avg("M1_fina",   93.0, 100.85, "U_mean_ms"),
            "r32": 2.0, "r21": 2.0,
        },
        {
            "qoi": "Velocidad media en Sonda 5 (Fin de Poza / Rodillo)",
            "unit": "m/s",
            "m3": probe_val("M3_gruesa", 5, "U_mag_mean_ms"),
            "m2": probe_val("M2_media",  5, "U_mag_mean_ms"),
            "m1": probe_val("M1_fina",   5, "U_mag_mean_ms"),
            "r32": 2.0, "r21": 2.0,
        },
        {
            "qoi": "Presion media de fondo en Poza USBR II (base_canal)",
            "unit": "kPa",
            "m3": cav["M3_gruesa"]["p_mean_Pa"] / 1000.0,
            "m2": cav["M2_media"]["p_mean_Pa"] / 1000.0,
            "m1": cav["M1_fina"]["p_mean_Pa"] / 1000.0,
            "r32": 2.0, "r21": 2.0,
        },
        {
            "qoi": "Presion maxima de estancamiento en dados (base_canal)",
            "unit": "kPa",
            "m3": cav["M3_gruesa"]["p_max_Pa"] / 1000.0,
            "m2": cav["M2_media"]["p_max_Pa"] / 1000.0,
            "m1": cav["M1_fina"]["p_max_Pa"] / 1000.0,
            "r32": 2.0, "r21": 2.0,
        },
        {
            "qoi": "Presion minima de succion en Poza (base_canal)",
            "unit": "kPa",
            "m3": cav["M3_gruesa"]["p_min_Pa"] / 1000.0,
            "m2": cav["M2_media"]["p_min_Pa"] / 1000.0,
            "m1": cav["M1_fina"]["p_min_Pa"] / 1000.0,
            "r32": 2.0, "r21": 2.0,
        },
    ]

    gci_rows = []
    for item in qois:
        res = compute_gci(item["m3"], item["m2"], item["m1"], item["r32"], item["r21"])
        row = {
            "qoi": item["qoi"],
            "unit": item["unit"],
            "M3_gruesa": round(item["m3"], 4),
            "M2_media": round(item["m2"], 4),
            "M1_fina": round(item["m1"], 4),
            "r32": round(item["r32"], 4),
            "r21": round(item["r21"], 4),
            **res,
        }
        gci_rows.append(row)

    csv_path = os.path.join(OUT_DIR, "independencia_malla_gci.csv")
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(gci_rows[0].keys()))
        w.writeheader()
        w.writerows(gci_rows)
    with open(os.path.join(OUT_DIR, "independencia_malla_gci.json"), "w", encoding="utf-8") as f:
        json.dump({"global_r32": round(r32_glob, 4), "global_r21": round(r21_glob, 4), "items": gci_rows}, f, indent=2, ensure_ascii=False)
    print(f"[OK] Saved {csv_path} ({len(gci_rows)} QoIs)")


def run_1d_2d_3d_comparison():
    profiles = load_csv(os.path.join(OUT_DIR, "perfiles_longitudinales_3d.csv"))

    # Load Iber Malla 2 CSV
    iber_rows = []
    with open(IBER_CSV, "r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            iber_rows.append((
                float(r["Distancia_Aprox_Inlet_m"]),
                float(r["Tirante_Max_h_m"]),
                float(r["Velocidad_Max_v_ms"]),
                float(r["Cota_Fondo_Z"]),
            ))
    iber_arr = np.array(iber_rows)

    def iber_at_s(s_target):
        m = np.abs(iber_arr[:, 0] - s_target) < 0.30
        if not m.any():
            idx = np.argmin(np.abs(iber_arr[:, 0] - s_target))
            m = np.abs(iber_arr[:, 0] - iber_arr[idx, 0]) < 0.10
        sub = iber_arr[m]
        return float(sub[:, 1].mean()), float(sub[:, 1].max()), float(sub[:, 2].mean()), float(sub[:, 3].mean())

    # Exact Trabajo 1 1D values from TRABAJO1/04_RESULTADOS.md
    stations_1d = [
        (3.00,   "Sec. 0: Inicio Rapida (0+003.00)",          0.8646, 4.2792, 1.4693),
        (40.00,  "Sec. 1: Fin Tramo 1 (0+040.00)",             0.3228, 11.4621, 6.4411),
        (65.00,  "Sec. 2: P.C. Parabola (0+065.00)",           0.2972, 12.4496, 7.2912),
        (81.72,  "Sec. 3: P.T. Parabola (0+081.72)",           0.2119, 17.4624, 12.1121),
        (87.23,  "Sec. 4: Pie Rapida / Dados B (0+087.23)",    0.1250, 19.7331, 17.8198),
        (94.50,  "Poza Centro USBR II (0+094.50)",             None,   None,    None),
        (100.83, "Sec. 5: Fin Solera Poza (0+100.83)",         3.0883, 0.7987,  0.1451),
        (102.03, "Sec. 6: Umbral Terminal Poza (0+102.03)",    2.2915, 1.0764,  0.2270),
        (108.00, "Zona III-B: Canal Salida Recto (0+108.00)",  None,   None,    None),
        (112.50, "Zona III-C: Curva Horizontal (0+112.50)",    None,   None,    None),
        (124.00, "Zona III-D: Tramo Recto Final (0+124.00)",   None,   None,    None),
    ]

    def of_at_s(cid, s_target):
        sub = [r for r in profiles if r["case_id"] == cid]
        return min(sub, key=lambda r: abs(float(r["s_m"]) - s_target))

    comp_rows = []
    for s_m, name, h1d, v1d, fr1d in stations_1d:
        h2d_med, h2d_max, v2d_med, z2d = iber_at_s(s_m)
        of_f = of_at_s("M1_fina", s_m)
        of_m = of_at_s("M2_media", s_m)
        of_g = of_at_s("M3_gruesa", s_m)

        comp_rows.append({
            "s_m": s_m,
            "station": name,
            "h_1D_m": h1d if h1d is not None else "",
            "V_1D_ms": v1d if v1d is not None else "",
            "Fr_1D": fr1d if fr1d is not None else "",
            "h_2D_Iber_med_m": round(h2d_med, 4),
            "h_2D_Iber_max_m": round(h2d_max, 4),
            "V_2D_Iber_med_ms": round(v2d_med, 3),
            "h_3D_Fina_med_m": of_f["h_mean_m"],
            "h_3D_Fina_max_m": of_f["h_max_mean_m"],
            "V_3D_Fina_med_ms": of_f["U_mean_ms"],
            "Umax_3D_Fina_ms": of_f["U_max_mean_ms"],
            "Fr_3D_Fina": of_f["Fr_local_mean"],
            "Q_3D_Fina_m3s": of_f["Q_water_mean_m3s"],
            "p_min_3D_Fina_kPa": round(float(of_f["p_min_mean_Pa"]) / 1000.0, 2),
            "p_max_3D_Fina_kPa": round(float(of_f["p_max_mean_Pa"]) / 1000.0, 2),
            "h_3D_Media_med_m": of_m["h_mean_m"],
            "V_3D_Media_med_ms": of_m["U_mean_ms"],
            "h_3D_Gruesa_med_m": of_g["h_mean_m"],
            "V_3D_Gruesa_med_ms": of_g["U_mean_ms"],
        })

    # Compute zone-wise comparison metrics between OpenFOAM 3D (Fina) and Iber 2D
    zones = [
        ("Zona I: Rapida (s=3-87.2 m)", 3.0, 87.3),
        ("Zona II: Poza Disipadora USBR II (s=88.5-102.1 m)", 88.5, 102.1),
        ("Zona III: Canal de Salida y Curva (s=103.5-128.0 m)", 103.5, 128.1),
    ]
    zone_metrics = {}
    sub_f = [r for r in profiles if r["case_id"] == "M1_fina"]
    for zname, s0, s1 in zones:
        pts = [r for r in sub_f if s0 <= float(r["s_m"]) <= s1]
        dh, dv = [], []
        h3_list, h2_list, v3_list, v2_list = [], [], [], []
        for r in pts:
            h2m, _, v2m, _ = iber_at_s(float(r["s_m"]))
            h3m = float(r["h_mean_m"])
            v3m = float(r["U_mean_ms"])
            dh.append(h3m - h2m)
            dv.append(v3m - v2m)
            h3_list.append(h3m); h2_list.append(h2m)
            v3_list.append(v3m); v2_list.append(v2m)
        dh = np.array(dh); dv = np.array(dv)
        zone_metrics[zname] = {
            "N_slices": len(pts),
            "h_3D_mean_m": round(float(np.mean(h3_list)), 4),
            "h_2D_mean_m": round(float(np.mean(h2_list)), 4),
            "RMSE_h_m": round(float(np.sqrt(np.mean(dh ** 2))), 4),
            "MAE_h_m": round(float(np.mean(np.abs(dh))), 4),
            "Bias_h_3D_minus_2D_m": round(float(np.mean(dh)), 4),
            "V_3D_mean_ms": round(float(np.mean(v3_list)), 3),
            "V_2D_mean_ms": round(float(np.mean(v2_list)), 3),
            "RMSE_V_ms": round(float(np.sqrt(np.mean(dv ** 2))), 3),
            "Bias_V_3D_minus_2D_ms": round(float(np.mean(dv)), 3),
        }

    c_csv = os.path.join(OUT_DIR, "comparacion_1d_2d_3d.csv")
    with open(c_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(comp_rows[0].keys()))
        w.writeheader()
        w.writerows(comp_rows)
    with open(os.path.join(OUT_DIR, "comparacion_resumen.json"), "w", encoding="utf-8") as f:
        json.dump(zone_metrics, f, indent=2, ensure_ascii=False)
    print(f"[OK] Saved {c_csv} and comparacion_resumen.json")


if __name__ == "__main__":
    print("=== Step 4: GCI & 1D-2D-3D Comparison ===")
    run_gci_analysis()
    run_1d_2d_3d_comparison()
    print("=== Step 4 Completed ===")
