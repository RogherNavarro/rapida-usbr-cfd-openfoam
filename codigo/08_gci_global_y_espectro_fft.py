#!/usr/bin/env pvpython
# -*- coding: utf-8 -*-
"""
08_gci_global_y_espectro_fft.py
Paso 2 (/goal v2):
  1. Analisis espectral FFT de fluctuaciones turbulentas en probesControl (Sondas 1, 3, 4, 5, 6).
  2. GCI global en TODA la estructura de 128.67 m (6 zonas hidraulicas, Celik et al. 2008).
  3. Tabla comparativa cuantitativa de mallas Iber 2D (0.50->0.125 m) vs. OpenFOAM 3D.
  4. Comparacion densa (136 estaciones) 1D vs. Iber 2D Malla 3 (0.125 m) vs. OpenFOAM 3D Fina.
"""

import os
import sys
import csv
import json
import math
import numpy as np

COD_DIR = r"c:\Users\GIGABYTE\Downloads\FLUJO_LIBRE_FIN\TRABAJO2\codigo"
RES_DIR = r"c:\Users\GIGABYTE\Downloads\FLUJO_LIBRE_FIN\TRABAJO2\resultados"
IBER_M3_CSV = r"C:\Users\GIGABYTE\Downloads\FLUJO_LIBRE_FIN\TRABAJO1\modelo2d\rapida_malla3_0.125m.gid\resultados_simulacion_iber.csv"
sys.path.insert(0, COD_DIR)

import importlib
mod_sondas = importlib.import_module("02_analizar_logs_y_sondas")
mod_gci = importlib.import_module("03_comparar_1d_2d_3d_y_gci")


def load_csv(name):
    with open(os.path.join(RES_DIR, name), "r", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def load_json(name):
    with open(os.path.join(RES_DIR, name), "r", encoding="utf-8") as f:
        return json.load(f)


# ---------------------------------------------------------------------------
# 1. SPECTRAL FFT ANALYSIS OF PROBES
# ---------------------------------------------------------------------------
def run_fft_analysis():
    cases = [
        ("M3_gruesa", "01_caso_malla_gruesa_v2", (15.0, 20.0)),
        ("M2_media",  "02_caso_malla_media_v2",  (10.0, 15.0)),
        ("M1_fina",   "03_caso_malla_fina_v2",   (10.0, 15.0)),
    ]
    target_probes = [1, 3, 4, 5, 6, 7, 8, 9, 10]
    dt_uni = 0.001  # 1000 Hz sampling -> Nyquist 500 Hz
    L_p = 13.604
    h_1 = 0.16
    V_1 = 15.185

    fft_rows = []
    fft_summary = {}

    for cid, folder, (t0, t1) in cases:
        res = mod_sondas.load_stitched_probes(folder)
        if res is None:
            continue
        t, a, p_rgh, U = res
        t_grid = np.arange(t0, t1, dt_uni)
        n_fft = len(t_grid)
        win = np.hanning(n_fft)
        win_norm = np.sum(win ** 2)
        freqs = np.fft.rfftfreq(n_fft, d=dt_uni)
        f_mask = (freqs >= 0.2) & (freqs <= 50.0)

        fft_summary[cid] = {}
        for pi in target_probes:
            p_uni = np.interp(t_grid, t, p_rgh[:, pi])
            ux_uni = np.interp(t_grid, t, U[:, pi, 0])
            p_fluc = (p_uni - p_uni.mean()) / 1000.0  # kPa fluctuations
            ux_fluc = ux_uni - ux_uni.mean()

            psd_p = (np.abs(np.fft.rfft(p_fluc * win)) ** 2) / (win_norm / dt_uni) * 2.0
            psd_u = (np.abs(np.fft.rfft(ux_fluc * win)) ** 2) / (win_norm / dt_uni) * 2.0

            # Dominant peaks in 0.2..50 Hz
            f_sub = freqs[f_mask]
            pp_sub = psd_p[f_mask]
            pu_sub = psd_u[f_mask]
            f_dom_p = float(f_sub[int(np.argmax(pp_sub))]) if pp_sub.sum() > 0 else 0.0
            f_dom_u = float(f_sub[int(np.argmax(pu_sub))]) if pu_sub.sum() > 0 else 0.0
            f_cent_p = float(np.sum(f_sub * pp_sub) / np.sum(pp_sub)) if pp_sub.sum() > 0 else 0.0
            f_cent_u = float(np.sum(f_sub * pu_sub) / np.sum(pu_sub)) if pu_sub.sum() > 0 else 0.0

            fft_summary[cid][f"probe_{pi}"] = {
                "probe_name": mod_sondas.PROBE_LABELS[pi][0],
                "p_rms_kPa": round(float(np.std(p_fluc)), 3),
                "ux_rms_ms": round(float(np.std(ux_fluc)), 3),
                "f_dom_p_Hz": round(f_dom_p, 2),
                "T_dom_p_s": round(1.0 / f_dom_p, 3) if f_dom_p > 0 else None,
                "f_cent_p_Hz": round(f_cent_p, 2),
                "f_dom_ux_Hz": round(f_dom_u, 2),
                "f_cent_ux_Hz": round(f_cent_u, 2),
                "St_Lp_p": round(f_dom_p * L_p / V_1, 3),
                "St_h1_p": round(f_dom_p * h_1 / V_1, 4),
            }

            if pi in [3, 4, 5]:
                for fv, pv_val, uv_val in zip(f_sub, pp_sub, pu_sub):
                    fft_rows.append({
                        "case_id": cid,
                        "probe_id": pi,
                        "freq_Hz": round(float(fv), 3),
                        "psd_p_kPa2_Hz": round(float(pv_val), 6),
                        "psd_ux_m2s2_Hz": round(float(uv_val), 6),
                    })

    csv_p = os.path.join(RES_DIR, "espectro_fft_sondas.csv")
    with open(csv_p, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(fft_rows[0].keys()))
        w.writeheader()
        w.writerows(fft_rows)
    with open(os.path.join(RES_DIR, "espectro_fft_resumen.json"), "w", encoding="utf-8") as f:
        json.dump(fft_summary, f, indent=2, ensure_ascii=False)
    print(f"[OK] Saved {csv_p} ({len(fft_rows)} rows) and espectro_fft_resumen.json")


# ---------------------------------------------------------------------------
# 2. FULL-STRUCTURE GCI & MESH TRADE-OFF VS IBER 2D
# ---------------------------------------------------------------------------
def run_global_gci_and_mesh_table():
    dense = load_csv("perfiles_densos_1m_estructura_completa.csv")
    pz = load_json("presiones_y_esfuerzos_por_zona_completa.json")["zones"]
    ez = load_json("balance_energetico_por_zona.json")
    cm = load_json("resumen_checkmesh.json")
    conv = load_json("convergencia_resumen.json")

    def at_s(cid, s_target, col):
        sub = [r for r in dense if r["case_id"] == cid]
        best = min(sub, key=lambda r: abs(float(r["s_m"]) - s_target))
        return float(best[col])

    def zone_avg(cid, s0, s1, col):
        vals = [float(r[col]) for r in dense if r["case_id"] == cid and s0 <= float(r["s_m"]) <= s1]
        return float(np.mean(vals))

    def pz_val(cid, patch, zsubstr, key):
        for zname, item in pz[cid][patch].items():
            if zsubstr in zname:
                return float(item[key])
        return 0.0

    def ez_val(cid, zsubstr, key):
        for item in ez[cid]:
            if zsubstr in item["zone"]:
                return float(item[key])
        return 0.0

    qois = [
        ("I-A: Codo Sup. tirante máx. (s=6.5 m)", "m", at_s("M3_gruesa", 6.5, "h_max_m"), at_s("M2_media", 6.5, "h_max_m"), at_s("M1_fina", 6.5, "h_max_m"), 2.0, 2.0),
        ("I-B: Rápida Fin Tramo 1 velocidad (s=40.0 m)", "m/s", at_s("M3_gruesa", 40.0, "U_mean_ms"), at_s("M2_media", 40.0, "U_mean_ms"), at_s("M1_fina", 40.0, "U_mean_ms"), 2.0, 2.0),
        ("I-B: Rápida P.C. velocidad (s=65.0 m)", "m/s", at_s("M3_gruesa", 65.0, "U_mean_ms"), at_s("M2_media", 65.0, "U_mean_ms"), at_s("M1_fina", 65.0, "U_mean_ms"), 2.0, 2.0),
        ("I-C: Curva Parabólica velocidad P.T. (s=81.7 m)", "m/s", at_s("M3_gruesa", 81.72, "U_mean_ms"), at_s("M2_media", 81.72, "U_mean_ms"), at_s("M1_fina", 81.72, "U_mean_ms"), 2.0, 2.0),
        ("I-C: Curva Parabólica presión mín. solera", "kPa", pz_val("M3_gruesa", "base_canal", "I-C:", "p_min_kPa"), pz_val("M2_media", "base_canal", "I-C:", "p_min_kPa"), pz_val("M1_fina", "base_canal", "I-C:", "p_min_kPa"), 2.0, 2.0),
        ("I-D: Pie rápida velocidad media (s=87.2 m)", "m/s", at_s("M3_gruesa", 87.23, "U_mean_ms"), at_s("M2_media", 87.23, "U_mean_ms"), at_s("M1_fina", 87.23, "U_mean_ms"), 2.0, 2.0),
        ("II: Poza USBR II tirante medio (s=88.5-100.8 m)", "m", zone_avg("M3_gruesa", 88.5, 100.85, "h_mean_m"), zone_avg("M2_media", 88.5, 100.85, "h_mean_m"), zone_avg("M1_fina", 88.5, 100.85, "h_mean_m"), 2.0, 2.0),
        ("II: Poza USBR II velocidad zona rodillo (s=93-100.8 m)", "m/s", zone_avg("M3_gruesa", 93.0, 100.85, "U_mean_ms"), zone_avg("M2_media", 93.0, 100.85, "U_mean_ms"), zone_avg("M1_fina", 93.0, 100.85, "U_mean_ms"), 2.0, 2.0),
        ("II: Poza USBR II disipación de energía ΔH", "m", ez_val("M3_gruesa", "II:", "dH_m"), ez_val("M2_media", "II:", "dH_m"), ez_val("M1_fina", "II:", "dH_m"), 2.0, 2.0),
        ("II: Poza USBR II presión máx. dados Detalle B", "kPa", pz_val("M3_gruesa", "base_canal", "II:", "p_max_kPa"), pz_val("M2_media", "base_canal", "II:", "p_max_kPa"), pz_val("M1_fina", "base_canal", "II:", "p_max_kPa"), 2.0, 2.0),
        ("II: Poza USBR II presión mín. dados Detalle B", "kPa", pz_val("M3_gruesa", "base_canal", "II:", "p_min_kPa"), pz_val("M2_media", "base_canal", "II:", "p_min_kPa"), pz_val("M1_fina", "base_canal", "II:", "p_min_kPa"), 2.0, 2.0),
        ("III-C: Curva Salida tirante máx. (s=112.5 m)", "m", at_s("M3_gruesa", 112.5, "h_max_m"), at_s("M2_media", 112.5, "h_max_m"), at_s("M1_fina", 112.5, "h_max_m"), 2.0, 2.0),
        ("III-C: Curva Salida velocidad media (s=112.5 m)", "m/s", at_s("M3_gruesa", 112.5, "U_mean_ms"), at_s("M2_media", 112.5, "U_mean_ms"), at_s("M1_fina", 112.5, "U_mean_ms"), 2.0, 2.0),
        ("III-C: Curva Salida fuerza en muros (paredes_canal)", "kN", pz_val("M3_gruesa", "paredes_canal", "III-C:", "total_normal_force_kN"), pz_val("M2_media", "paredes_canal", "III-C:", "total_normal_force_kN"), pz_val("M1_fina", "paredes_canal", "III-C:", "total_normal_force_kN"), 2.0, 2.0),
    ]

    gci_rows = []
    for label, unit, v3, v2, v1, r32, r21 in qois:
        res = mod_gci.compute_gci(v3, v2, v1, r32, r21)
        gci_rows.append({
            "qoi": label, "unit": unit,
            "M3_gruesa": round(v3, 4), "M2_media": round(v2, 4), "M1_fina": round(v1, 4),
            "r32": r32, "r21": r21, **res,
        })

    g_csv = os.path.join(RES_DIR, "independencia_malla_gci_global.csv")
    with open(g_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(gci_rows[0].keys()))
        w.writeheader()
        w.writerows(gci_rows)
    with open(os.path.join(RES_DIR, "independencia_malla_gci_global.json"), "w", encoding="utf-8") as f:
        json.dump(gci_rows, f, indent=2, ensure_ascii=False)
    print(f"[OK] Saved {g_csv} ({len(gci_rows)} QoIs)")

    # Mesh comparison Iber 2D vs OpenFOAM 3D
    comp_meshes = [
        {"modelo": "Iber 2D — Malla 1", "dimension": "2D (SWE promediado en Z)", "elementos_celdas": 1032, "resolucion_rapida_m": "0.500", "resolucion_poza_m": "0.500 (sin dados 3D)", "resolucion_dados_m": "No resueltos", "tiempo_calculo": "~1 min (PC)", "enfoque_dominio": "Estructura completa (128.67 m)"},
        {"modelo": "Iber 2D — Malla 2", "dimension": "2D (SWE promediado en Z)", "elementos_celdas": 2064, "resolucion_rapida_m": "0.250", "resolucion_poza_m": "0.250 (sin dados 3D)", "resolucion_dados_m": "No resueltos", "tiempo_calculo": "~1-2 min (PC)", "enfoque_dominio": "Estructura completa (128.67 m)"},
        {"modelo": "Iber 2D — Malla 3 (Fina)", "dimension": "2D (SWE promediado en Z)", "elementos_celdas": 8256, "resolucion_rapida_m": "0.125", "resolucion_poza_m": "0.125 (sin dados 3D)", "resolucion_dados_m": "No resueltos", "tiempo_calculo": "~3 min (PC)", "enfoque_dominio": "Estructura completa (128.67 m)"},
        {"modelo": "OpenFOAM 3D — Malla 1 (Gruesa v3)", "dimension": "3D (RANS + VOF)", "elementos_celdas": cm[0]["cells"], "resolucion_rapida_m": "0.500 (entrada_agua 0.125)", "resolucion_poza_m": "0.250 (Nivel 1, parabola 0.25)", "resolucion_dados_m": "0.03125 (Nivel 4 fijo)", "tiempo_calculo": "3.75 h (16 cores @ 5 GHz)", "enfoque_dominio": "Estructura completa v3 (+4.20 m techo)"},
        {"modelo": "OpenFOAM 3D — Malla 2 (Media v3)", "dimension": "3D (RANS + VOF)", "elementos_celdas": cm[1]["cells"], "resolucion_rapida_m": "0.250 (entrada_agua 0.125)", "resolucion_poza_m": "0.125 (Nivel 2, parabola 0.25)", "resolucion_dados_m": "0.03125 (Nivel 4 fijo)", "tiempo_calculo": "1.62 h (16 cores, maxCo 2.5)", "enfoque_dominio": "Estructura completa v3 (+4.20 m techo)"},
        {"modelo": "OpenFOAM 3D — Malla 3 (Fina v3)", "dimension": "3D (RANS + VOF)", "elementos_celdas": cm[2]["cells"], "resolucion_rapida_m": "0.125 sup / 0.50 núcleo (entrada_agua 0.0625)", "resolucion_poza_m": "0.0625 (Nivel 3, parabola 0.125)", "resolucion_dados_m": "0.03125 (Nivel 4 fijo)", "tiempo_calculo": "3.85 h (16 cores, maxCo 3.0-6.5)", "enfoque_dominio": "Estructura completa v3 (+4.20 m techo)"},
    ]
    m_csv = os.path.join(RES_DIR, "comparacion_mallas_iber_vs_openfoam.csv")
    with open(m_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(comp_meshes[0].keys()))
        w.writeheader()
        w.writerows(comp_meshes)
    print(f"[OK] Saved {m_csv}")


# ---------------------------------------------------------------------------
# 3. FULL-STRUCTURE 136-STATION COMPARISON: 3D FINA VS IBER MALLA 3 (0.125 m)
# ---------------------------------------------------------------------------
def run_full_128m_comparison():
    dense = load_csv("perfiles_densos_1m_estructura_completa.csv")
    iber_rows = []
    with open(IBER_M3_CSV, "r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            iber_rows.append((
                float(r["Distancia_Aprox_Inlet_m"]),
                float(r["Tirante_Max_h_m"]),
                float(r["Velocidad_Max_v_ms"]),
                float(r["Cota_Fondo_Z"]),
            ))
    ib = np.array(iber_rows)

    def iber_m3_at_s(s_val):
        m = np.abs(ib[:, 0] - s_val) < 0.25
        if not m.any():
            idx = int(np.argmin(np.abs(ib[:, 0] - s_val)))
            m = np.abs(ib[:, 0] - ib[idx, 0]) < 0.15
        sub = ib[m]
        return float(sub[:, 1].mean()), float(sub[:, 1].max()), float(sub[:, 2].mean()), float(sub[:, 3].mean())

    sub_f = [r for r in dense if r["case_id"] == "M1_fina"]
    sub_m = {float(r["s_m"]): r for r in dense if r["case_id"] == "M2_media"}
    sub_g = {float(r["s_m"]): r for r in dense if r["case_id"] == "M3_gruesa"}

    comp_rows = []
    zone_acc = {}
    for r in sub_f:
        sm = float(r["s_m"])
        zn = r["zone"]
        h2m, h2x, v2m, z2 = iber_m3_at_s(sm)
        h3m = float(r["h_mean_m"])
        h3x = float(r["h_max_m"])
        v3m = float(r["U_mean_ms"])
        rm = sub_m.get(sm, r)
        rg = sub_g.get(sm, r)
        comp_rows.append({
            "s_m": sm, "zone": zn,
            "z_bed_OF_m": r["z_bed_OF_m"], "z_bed_IberM3_m": round(z2, 3),
            "h_2D_IberM3_med_m": round(h2m, 4), "h_2D_IberM3_max_m": round(h2x, 4), "V_2D_IberM3_med_ms": round(v2m, 3),
            "h_3D_Fina_med_m": h3m, "h_3D_Fina_max_m": h3x, "V_3D_Fina_med_ms": v3m,
            "Q_3D_Fina_m3s": r["Q_water_mean_m3s"], "Fr_3D_Fina": r["Fr_local"],
            "alpha_coriolis": r["alpha_coriolis"], "H_total_3D_m": r["H_total_3D_m"],
            "h_3D_Media_med_m": rm["h_mean_m"], "V_3D_Media_med_ms": rm["U_mean_ms"],
            "h_3D_Gruesa_med_m": rg["h_mean_m"], "V_3D_Gruesa_med_ms": rg["U_mean_ms"],
        })
        zone_acc.setdefault(zn, []).append((h3m, h2m, h3x, h2x, v3m, v2m, float(r["Q_water_mean_m3s"]), float(r["U_sec_mean_ms"]), float(r["alpha_coriolis"])))

    zone_summary = {}
    for zn, items in zone_acc.items():
        arr = np.array(items)
        dh = arr[:, 0] - arr[:, 1]
        dv = arr[:, 4] - arr[:, 5]
        zone_summary[zn] = {
            "N_stations": len(items),
            "Q_3D_mean_m3s": round(float(arr[:, 6].mean()), 3),
            "h_3D_med_m": round(float(arr[:, 0].mean()), 4),
            "h_2D_IberM3_med_m": round(float(arr[:, 1].mean()), 4),
            "h_3D_max_peak_m": round(float(arr[:, 2].max()), 4),
            "h_2D_IberM3_max_peak_m": round(float(arr[:, 3].max()), 4),
            "RMSE_h_m": round(float(np.sqrt(np.mean(dh ** 2))), 4),
            "Bias_h_m": round(float(dh.mean()), 4),
            "V_3D_med_ms": round(float(arr[:, 4].mean()), 3),
            "V_2D_IberM3_med_ms": round(float(arr[:, 5].mean()), 3),
            "RMSE_V_ms": round(float(np.sqrt(np.mean(dv ** 2))), 3),
            "Bias_V_ms": round(float(dv.mean()), 3),
            "U_sec_mean_ms": round(float(arr[:, 7].mean()), 3),
            "alpha_coriolis_mean": round(float(arr[:, 8].mean()), 3),
        }

    c_csv = os.path.join(RES_DIR, "comparacion_completa_128m_1d_2d_3d.csv")
    with open(c_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(comp_rows[0].keys()))
        w.writeheader()
        w.writerows(comp_rows)
    with open(os.path.join(RES_DIR, "comparacion_completa_128m_resumen.json"), "w", encoding="utf-8") as f:
        json.dump(zone_summary, f, indent=2, ensure_ascii=False)
    print(f"[OK] Saved {c_csv} ({len(comp_rows)} stations) and comparacion_completa_128m_resumen.json")


if __name__ == "__main__":
    print("=== Step 2 (/goal v2): Global GCI, FFT Spectra & 128m Comparison ===")
    run_fft_analysis()
    run_global_gci_and_mesh_table()
    run_full_128m_comparison()
    print("=== Step 2 Completed ===")
