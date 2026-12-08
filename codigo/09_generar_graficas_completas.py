#!/usr/bin/env pvpython
# -*- coding: utf-8 -*-
"""
09_generar_graficas_completas.py
Genera/actualiza las graficas cientificas (300 DPI) para toda la estructura de 128.67 m:
  - fig_V2_independencia_malla_gci.png (actualizada a 6 zonas)
  - fig_R2_comparacion_1d_2d_3d.png (actualizada a cortes densos 1 m e Iber Malla 3 0.125 m)
  - fig_R3_linea_energia_coriolis_y_disipacion.png (nueva)
  - fig_R4_curva_parabolica_no_hidrostatica.png (nueva)
  - fig_R5_perfiles_transversales_y_curvas.png (nueva)
  - fig_R6_espectro_fft_y_esfuerzos_pared.png (nueva)
"""

import os
import csv
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RES_DIR = r"c:\Users\GIGABYTE\Downloads\FLUJO_LIBRE_FIN\TRABAJO2\resultados"
FIG_DIR = r"c:\Users\GIGABYTE\Downloads\FLUJO_LIBRE_FIN\TRABAJO2\figuras"
IBER_M3_CSV = r"C:\Users\GIGABYTE\Downloads\FLUJO_LIBRE_FIN\TRABAJO1\modelo2d\rapida_malla3_0.125m.gid\resultados_simulacion_iber.csv"
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 9.3,
    "axes.titlesize": 10.3,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.3,
    "legend.fontsize": 7.8,
    "xtick.labelsize": 8.3,
    "ytick.labelsize": 8.3,
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "axes.grid": True,
    "grid.alpha": 0.3,
    "grid.linestyle": "--",
})


def load_csv(name):
    with open(os.path.join(RES_DIR, name), "r", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def load_json(name):
    with open(os.path.join(RES_DIR, name), "r", encoding="utf-8") as f:
        return json.load(f)


def fig_v2_global_gci():
    rows = load_csv("independencia_malla_gci_global.csv")
    # Pick 4 representative QoIs across full structure:
    # idx 1: Fin Tramo 1 U (s=40 m), idx 6: Poza h_mean, idx 8: Poza dH_m, idx 10: Poza p_min
    picks = [
        (1, "(A) Velocidad Media en Rápida (Fin Tramo 1, s = 40 m)", "Velocidad (m/s)"),
        (6, "(B) Tirante Medio en Poza USBR Tipo II (s = 88.5–100.8 m)", "Tirante medio (m)"),
        (8, "(C) Disipación Energética ΔH en Poza USBR Tipo II", "ΔH (m)"),
        (10, "(D) Succión Extrema en Bloques Detalle 'B' (Poza)", "Presión mínima (kPa)"),
    ]
    h_vals = np.array([0.250, 0.125, 0.0625])

    fig, axs = plt.subplots(2, 2, figsize=(12.2, 8.4))
    fig.suptitle("Control V2: Independencia de Malla y GCI en la Estructura Completa (Celik et al., 2008)", fontsize=12, fontweight="bold")

    for ax, (idx, title, ylabel) in zip(axs.flat, picks):
        r = rows[idx]
        y = np.array([float(r["M3_gruesa"]), float(r["M2_media"]), float(r["M1_fina"])])
        y_ext = float(r["phi_ext_21"])
        gci_pct = float(r["GCI_fine21_pct"])
        err = abs(y[2]) * gci_pct / 100.0

        ax.plot(h_vals, y, "o-", color="#2b6cb0", linewidth=2.0, markersize=7, label="OpenFOAM (Gruesa, Media, Fina)")
        ax.errorbar([0.0625], [y[2]], yerr=[err], fmt="s", color="#e53e3e", capsize=5, linewidth=1.6, label=f"Banda GCI_fina = {gci_pct:.2f}%")
        ax.scatter([0.0], [y_ext], marker="*", s=140, color="#38a169", zorder=5, label=f"Richardson (h→0): {y_ext:.3f} {r['unit']}")
        ax.axhline(y_ext, color="#38a169", linestyle=":", alpha=0.6)

        ymin = min(y.min(), y[2] - err, y_ext)
        ymax = max(y.max(), y[2] + err, y_ext)
        span = max(ymax - ymin, 0.2)
        ax.set_ylim(ymin - 0.18 * span, ymax + 0.24 * span)

        for hv, yv in zip(h_vals, y):
            ax.annotate(f"{yv:.3f}", (hv, yv), textcoords="offset points", xytext=(0, 8), ha="center", fontsize=8)
        if idx == 10:
            ax.axhline(-62.9, color="#9b2c2c", linestyle="--", linewidth=1.2, label="Límite cavitación 3,631 msnm (-62.9 kPa)")
            ax.set_ylim(min(-220, ymin - 0.15 * span), -45)

        ax.set_xlabel("Tamaño de celda en poza / escala local h (m)")
        ax.set_ylabel(ylabel)
        ax.set_xlim(-0.02, 0.28)
        ax.invert_xaxis()
        ax.set_title(title)
        ax.legend(loc="best", fontsize=7.8)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    out = os.path.join(FIG_DIR, "fig_V2_independencia_malla_gci.png")
    plt.savefig(out)
    plt.close(fig)
    print(f"[OK] {out}")


def fig_r2_dense_comparison():
    rows = load_csv("comparacion_completa_128m_1d_2d_3d.csv")
    dense = load_csv("perfiles_densos_1m_estructura_completa.csv")
    sub_f = [r for r in dense if r["case_id"] == "M1_fina"]

    s = np.array([float(r["s_m"]) for r in rows])
    h2m = np.array([float(r["h_2D_IberM3_med_m"]) for r in rows])
    v2m = np.array([float(r["V_2D_IberM3_med_ms"]) for r in rows])
    h3m = np.array([float(r["h_3D_Fina_med_m"]) for r in rows])
    h3x = np.array([float(r["h_3D_Fina_max_m"]) for r in rows])
    v3m = np.array([float(r["V_3D_Fina_med_ms"]) for r in rows])
    h3m_med = np.array([float(r["h_3D_Media_med_m"]) for r in rows])
    v3m_med = np.array([float(r["V_3D_Media_med_ms"]) for r in rows])
    h3m_gru = np.array([float(r["h_3D_Gruesa_med_m"]) for r in rows])
    v3m_gru = np.array([float(r["V_3D_Gruesa_med_ms"]) for r in rows])

    pmin_f = np.array([float(r["p_min_Pa"]) for r in sub_f]) / 1000.0
    pmax_f = np.array([float(r["p_max_Pa"]) for r in sub_f]) / 1000.0
    pmean_f = np.array([float(r["p_mean_Pa"]) for r in sub_f]) / 1000.0

    s_1d = [3.0, 40.0, 65.0, 81.72, 87.23, 100.83, 102.03]
    h_1d = [0.8646, 0.3228, 0.2972, 0.2119, 0.1250, 3.0883, 2.2915]
    v_1d = [4.2792, 11.4621, 12.4496, 17.4624, 19.7331, 0.7987, 1.0764]

    fig, axs = plt.subplots(3, 1, figsize=(12.6, 10.8), sharex=True)
    fig.suptitle("Comparación Densa en Toda la Estructura (136 Cortes): 1D (Python 6×6) vs. 2D (Iber Malla 3, 0.125 m) vs. 3D (OpenFOAM)", fontsize=11.5, fontweight="bold")

    for ax in axs:
        ax.axvspan(0, 15, color="#e6fffa", alpha=0.55, zorder=0, label="I-A Codo Sup. (0–15 m)" if ax is axs[0] else None)
        ax.axvspan(65, 81.72, color="#ebf8ff", alpha=0.65, zorder=0, label="I-C Parábola (65–81.7 m)" if ax is axs[0] else None)
        ax.axvspan(87.23, 102.03, color="#fefcbf", alpha=0.60, zorder=0, label="II Poza USBR II (87.2–102 m)" if ax is axs[0] else None)
        ax.axvspan(109.0, 115.5, color="#fed7d7", alpha=0.40, zorder=0, label="III-C Curva Salida (109–115.5 m)" if ax is axs[0] else None)

    ax = axs[0]
    ax.plot(s_1d, h_1d, "ko--", linewidth=1.4, markersize=4.5, label="1D (Python 6×6)")
    ax.plot(s, h2m, color="#3182ce", linewidth=1.8, label="2D (Iber Malla 3, 0.125 m)")
    ax.plot(s, h3m_gru, color="#a0aec0", linewidth=1.0, label="3D Gruesa (h_med)")
    ax.plot(s, h3m_med, color="#2f855a", linewidth=1.1, label="3D Media (h_med)")
    ax.plot(s, h3m, color="#e53e3e", linewidth=1.7, label="3D Fina (h_med)")
    ax.plot(s, h3x, color="#9b2c2c", linestyle=":", linewidth=1.3, label="3D Fina (h_max lámina)")
    ax.set_ylabel("Tirante h (m)")
    ax.set_ylim(0, max(3.6, float(h3x.max()) * 1.10))
    ax.set_title("(A) Perfil Longitudinal de Tirantes en las 6 Zonas Hidráulicas")
    ax.legend(loc="upper left", ncol=3, fontsize=7.3)

    ax = axs[1]
    ax.plot(s_1d, v_1d, "ko--", linewidth=1.4, markersize=4.5, label="1D (Python 6×6)")
    ax.plot(s, v2m, color="#3182ce", linewidth=1.8, label="2D (Iber Malla 3, 0.125 m)")
    ax.plot(s, v3m_gru, color="#a0aec0", linewidth=1.0, label="3D Gruesa")
    ax.plot(s, v3m_med, color="#2f855a", linewidth=1.1, label="3D Media")
    ax.plot(s, v3m, color="#e53e3e", linewidth=1.7, label="3D Fina (U_med)")
    ax.set_ylabel("Velocidad media (m/s)")
    ax.set_ylim(0, max(22.5, float(v3m.max()) * 1.12, float(v2m.max()) * 1.12))
    ax.set_title("(B) Evolución de la Velocidad Media a lo Largo de los 128 m")
    ax.legend(loc="upper left", ncol=3, fontsize=7.6)

    ax = axs[2]
    ax.fill_between(s, pmin_f, pmax_f, color="#feb2b2", alpha=0.42, label="Envolvente [p_min, p_max] 3D Fina")
    ax.plot(s, pmax_f, color="#c53030", linewidth=1.2, label="p_max impacto/estancamiento (kPa)")
    ax.plot(s, pmean_f, color="#2b6cb0", linewidth=1.3, label="p_media húmeda (kPa)")
    ax.plot(s, pmin_f, color="#805ad5", linewidth=1.2, label="p_min succión (kPa)")
    ax.axhline(0, color="black", linewidth=0.8)
    ax.axhline(-62.9, color="#742a2a", linestyle="--", linewidth=1.3, label="Presión de vapor relativa a 3,631 msnm (-62.9 kPa)")
    ax.set_xlabel("Progresiva longitudinal s (m)")
    ax.set_ylabel("Presión manométrica (kPa)")
    ax.set_title("(C) Envolvente de Presiones No Hidrostáticas 3D (Malla Fina) y Riesgo de Cavitación")
    ax.legend(loc="upper left", ncol=2, fontsize=7.6)

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    out = os.path.join(FIG_DIR, "fig_R2_comparacion_1d_2d_3d.png")
    plt.savefig(out)
    plt.close(fig)
    print(f"[OK] {out}")


def fig_r3_energy_coriolis():
    dense = load_csv("perfiles_densos_1m_estructura_completa.csv")
    ez = load_json("balance_energetico_por_zona.json")["M1_fina"]
    sub_f = [r for r in dense if r["case_id"] == "M1_fina"]

    s = np.array([float(r["s_m"]) for r in sub_f])
    zb = np.array([float(r["z_bed_OF_m"]) for r in sub_f])
    ht = np.array([float(r["H_total_3D_m"]) for r in sub_f])
    hp = np.array([float(r["H_piezo_3D_m"]) for r in sub_f])
    ac = np.array([float(r["alpha_coriolis"]) for r in sub_f])
    bm = np.array([float(r["beta_boussinesq"]) for r in sub_f])
    usec = np.array([float(r["U_sec_mean_ms"]) for r in sub_f])

    fig, axs = plt.subplots(3, 1, figsize=(12.2, 10.4))
    fig.suptitle("Línea de Energía Total 3D, Coeficientes de Coriolis (αc) / Boussinesq (βm) y Disipación por Zona", fontsize=11.8, fontweight="bold")

    # A: Energy line
    ax = axs[0]
    ax.plot(s, zb, color="#4a5568", linewidth=1.8, label="Cota de solera Z_bed (OpenFOAM 3D)")
    ax.plot(s, hp, color="#3182ce", linewidth=1.4, label="Cota piezométrica H_piezo (Z + p/γ)")
    ax.plot(s, ht, color="#e53e3e", linewidth=2.0, label="Línea de Energía Total H_3D (ponderada por flujo)")
    ax.axvspan(87.23, 102.03, color="#fefcbf", alpha=0.55, label="Poza Disipadora USBR II")
    ax.set_xlabel("Progresiva longitudinal s (m)"); ax.set_ylabel("Cota energética local (m)")
    ax.set_title("(A) Evolución de la Energía Mecánica Total H(s) desde Entrada hasta Descarga")
    ax.legend(loc="upper right", fontsize=8)

    # B: Coriolis & Boussinesq
    ax = axs[1]
    ax.plot(s, np.clip(ac, 0.9, 3.0), color="#c53030", linewidth=1.6, label="Coeficiente de Coriolis αc (acotado a 3.0 para lectura)")
    ax.plot(s, np.clip(bm, 0.9, 2.5), color="#2b6cb0", linewidth=1.4, label="Coeficiente de Boussinesq βm")
    ax.axhline(1.0, color="black", linestyle="--", linewidth=1.0, label="Valor uniforme 1D (αc = βm = 1.0)")
    ax2 = ax.twinx()
    ax2.plot(s, usec, color="#38a169", alpha=0.65, linewidth=1.1, label="Velocidad secundaria |U_sec| (m/s)")
    ax2.set_ylabel("Velocidad secundaria |U_sec| (m/s)", color="#2f855a"); ax2.grid(False)
    ax.set_xlabel("Progresiva longitudinal s (m)"); ax.set_ylabel("Factor adimensional (-)")
    ax.set_title("(B) Desviación Respecto al Perfil Uniforme 1D y Flujo Secundario Tridimensional")
    l1, lb1 = ax.get_legend_handles_labels(); l2, lb2 = ax2.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, loc="upper left", fontsize=7.6)

    # C: Zone dissipation bars
    ax = axs[2]
    znames = [item["zone"].replace(": ", "\n") for item in ez]
    dhs = [item["dH_m"] for item in ez]
    etas = [item["eta_dissipation_pct"] for item in ez]
    zx = np.arange(len(znames))
    w = 0.35
    b1 = ax.bar(zx - w/2, dhs, width=w, color="#dd6b20", label="Pérdida de energía ΔH (m)")
    ax2c = ax.twinx()
    b2 = ax2c.bar(zx + w/2, etas, width=w, color="#319795", label="Eficiencia local η_E (%)")
    ax2c.grid(False)
    for bar, v in zip(b1, dhs):
        ytxt = v + 0.35 if v >= 0 else v - 1.35
        ax.text(bar.get_x() + bar.get_width()/2, ytxt, f"{v:.2f} m", ha="center", fontsize=7.6, fontweight="bold")
    for bar, v in zip(b2, etas):
        ytxt = v + 1.8 if v >= 0 else v - 6.0
        ax2c.text(bar.get_x() + bar.get_width()/2, ytxt, f"{v:.1f}%", ha="center", fontsize=7.6, fontweight="bold")
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_xticks(zx); ax.set_xticklabels(znames, fontsize=8)
    ax.set_ylabel("Pérdida de carga ΔH (m)")
    ax2c.set_ylabel("Eficiencia de disipación local η_E (%)", color="#285e61")
    ax.set_ylim(-3.2, max(dhs) * 1.25)
    ax2c.set_ylim(-15.0, max(etas) * 1.25)
    ax.set_title("(C) Balance Energético y Eficiencia de Disipación por Zona Hidráulica (Malla Fina)")
    l1, lb1 = ax.get_legend_handles_labels(); l2, lb2 = ax2c.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, loc="upper right", fontsize=8)

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    out = os.path.join(FIG_DIR, "fig_R3_linea_energia_coriolis_y_disipacion.png")
    plt.savefig(out)
    plt.close(fig)
    print(f"[OK] {out}")


def fig_r4_parabola_nonhydrostatic():
    pjson = load_json("presiones_y_esfuerzos_por_zona_completa.json")
    parab = pjson["parabola_analytical_vs_3D"]
    dense = load_csv("perfiles_densos_1m_estructura_completa.csv")

    s_p = np.array([r["s_m"] for r in parab])
    p_bed_m = np.array([r["p_bed_mean_3D_Pa"] for r in parab]) / 1000.0
    p_bed_min = np.array([r["p_bed_min_3D_Pa"] for r in parab]) / 1000.0
    p_hyd = np.array([r["p_hydro_cos_Pa"] for r in parab]) / 1000.0
    p_ana = np.array([r["p_analytical_Pa"] for r in parab]) / 1000.0
    R_curv = np.array([r["R_curv_m"] for r in parab])
    V_3d = np.array([r["U_3D_ms"] for r in parab])
    cent_g = (V_3d ** 2) / (9.81 * R_curv)
    sigma_bed = (64661.0 + p_bed_min * 1000.0 - 1705.0) / (0.5 * 1000.0 * V_3d ** 2)

    # Also M2_media p_bed_mean in s=65..82
    sub_m = [r for r in dense if r["case_id"] == "M2_media" and 65.0 <= float(r["s_m"]) <= 81.72]
    sm_s = [float(r["s_m"]) for r in sub_m]
    sm_p = [float(r["p_bed_mean_Pa"]) / 1000.0 for r in sub_m]

    fig, axs = plt.subplots(1, 2, figsize=(12.8, 5.2))
    fig.suptitle("Zona I-C (Curva Vertical Parabólica, s = 65–81.72 m): Descompresión Centrífuga No Hidrostática vs. Teoría Analítica", fontsize=11.5, fontweight="bold")

    ax = axs[0]
    ax.plot(s_p, p_hyd, "k--", linewidth=1.4, label="Teoría hidrostática (ρgh·cosθ)")
    ax.plot(s_p, p_ana, color="#3182ce", linewidth=1.8, label="Teoría centrífuga analítica (ρgh·cosθ - ρhV²/R)")
    ax.plot(s_p, p_bed_m, "o-", color="#e53e3e", linewidth=1.6, markersize=4, label="OpenFOAM 3D Fina (p_bed media)")
    ax.plot(sm_s, sm_p, "s:", color="#2f855a", linewidth=1.2, markersize=3.5, label="OpenFOAM 3D Media (p_bed media)")
    ax.plot(s_p, p_bed_min, color="#805ad5", linewidth=1.4, label="OpenFOAM 3D Fina (p_bed mínima)")
    ax.axhline(0, color="black", linewidth=0.8)
    ax.axhline(-62.9, color="#742a2a", linestyle="--", linewidth=1.2, label="Límite cavitación 3,631 msnm (-62.9 kPa)")
    ax.set_xlabel("Progresiva s (m)"); ax.set_ylabel("Presión manométrica de fondo (kPa)")
    ax.set_title("(A) Presión de Fondo 3D vs. Hidrostática y Analítica Centrífuga")
    ax.legend(loc="lower left", fontsize=7.4)

    ax = axs[1]
    ax.plot(s_p, R_curv, "o-", color="#2b6cb0", linewidth=1.6, markersize=4, label="Radio de curvatura R(s) (m)")
    ax.set_xlabel("Progresiva s (m)"); ax.set_ylabel("Radio de curvatura R (m)", color="#2b6cb0")
    ax2 = ax.twinx()
    ax2.plot(s_p, cent_g, "^--", color="#dd6b20", linewidth=1.4, markersize=4, label="Aceleración centrífuga V²/(gR)")
    ax2.plot(s_p, sigma_bed, "s-", color="#9b2c2c", linewidth=1.5, markersize=4, label="Índice de cavitación σ(p_min)")
    ax2.axhline(0.25, color="#9b2c2c", linestyle=":", linewidth=1.1, label="Umbral σ_crítico ≈ 0.25 (superficie lisa)")
    ax2.set_ylabel("Aceleración (g) / Índice σ (-)")
    ax2.grid(False)
    ax.set_title("(B) Curvatura Parabólica, Aceleración Centrífuga y Margen σ")
    l1, lb1 = ax.get_legend_handles_labels(); l2, lb2 = ax2.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, loc="upper left", fontsize=7.4)

    plt.tight_layout(rect=[0, 0, 1, 0.93])
    out = os.path.join(FIG_DIR, "fig_R4_curva_parabolica_no_hidrostatica.png")
    plt.savefig(out)
    plt.close(fig)
    print(f"[OK] {out}")


def fig_r5_transverse_profiles():
    rows = load_csv("perfiles_transversales_detallados.csv")
    picks = [
        (6.5,  "(A) Codo Superior 31° (s = 6.5 m)"),
        (84.5, "(B) Expansión Divergente 2→3 m (s = 84.5 m)"),
        (94.5, "(C) Centro Poza USBR II (s = 94.5 m)"),
        (112.5,"(D) Ápice Curva Salida (s = 112.5 m)"),
    ]

    fig, axs = plt.subplots(2, 2, figsize=(12.2, 8.2))
    fig.suptitle("Perfiles Transversales de Tirante h(η) y Velocidad Secundaria: OpenFOAM 3D Fina vs. Iber 2D Malla 3 (0.125 m)", fontsize=11.3, fontweight="bold")

    for ax, (st_t, title) in zip(axs.flat, picks):
        sub = sorted([r for r in rows if abs(float(r["s_m"]) - st_t) < 0.3], key=lambda x: float(x["eta_center_m"]))
        eta = np.array([float(r["eta_center_m"]) for r in sub])
        h3 = np.array([float(r["h_3D_Fina_m"]) for r in sub])
        u3 = np.array([float(r["U_3D_Fina_ms"]) for r in sub])
        us3 = np.array([float(r["U_sec_3D_Fina_ms"]) for r in sub])
        h2 = np.array([float(r["h_2D_IberM3_m"]) if r["h_2D_IberM3_m"] != "" else np.nan for r in sub])

        ax.plot(eta, h3, "o-", color="#e53e3e", linewidth=1.8, markersize=5, label="OpenFOAM 3D Fina: h(η)")
        if not np.all(np.isnan(h2)):
            ax.plot(eta, h2, "s--", color="#3182ce", linewidth=1.6, markersize=5, label="Iber 2D Malla 3 (0.125 m): h(η)")
        ax2 = ax.twinx()
        ax2.plot(eta, u3, "^:", color="#2f855a", linewidth=1.2, markersize=4, label="3D Fina: |U| (m/s)")
        ax2.plot(eta, us3, "d:", color="#805ad5", linewidth=1.1, markersize=3.5, label="3D Fina: |U_sec| (m/s)")
        ax2.set_ylabel("Velocidad (m/s)", fontsize=8.3); ax2.grid(False)
        ax.set_xlabel("Coordenada transversal η desde eje (m) [izq < 0 < der]")
        ax.set_ylabel("Tirante h (m)")
        ax.set_title(title)
        l1, lb1 = ax.get_legend_handles_labels(); l2, lb2 = ax2.get_legend_handles_labels()
        ax.legend(l1 + l2, lb1 + lb2, loc="best", fontsize=7.2)

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out = os.path.join(FIG_DIR, "fig_R5_perfiles_transversales_y_curvas.png")
    plt.savefig(out)
    plt.close(fig)
    print(f"[OK] {out}")


def fig_r6_fft_and_zone_forces():
    frows = load_csv("espectro_fft_sondas.csv")
    fsum = load_json("espectro_fft_resumen.json")["M1_fina"]
    prows = load_csv("presiones_y_esfuerzos_por_zona_completa.csv")

    fig, axs = plt.subplots(1, 2, figsize=(13.2, 5.4))
    fig.suptitle("Análisis Espectral FFT de Pulsaciones en la Poza y Solicitaciones Hidrodinámicas en las 6 Zonas", fontsize=11.5, fontweight="bold")

    # A: FFT of pressure in M1_fina probes 3, 4, 5
    ax = axs[0]
    for pi, col, lab in [
        (3, "#dd6b20", "Sonda 3 (Pie / Dados B)"),
        (4, "#e53e3e", "Sonda 4 (Centro Poza)"),
        (5, "#2b6cb0", "Sonda 5 (Rodillo Fin Poza)"),
    ]:
        sub = [r for r in frows if r["case_id"] == "M1_fina" and int(r["probe_id"]) == pi]
        ff = np.array([float(r["freq_Hz"]) for r in sub])
        pp = np.array([float(r["psd_p_kPa2_Hz"]) for r in sub])
        info = fsum[f"probe_{pi}"]
        ax.loglog(ff, np.maximum(pp, 1e-6), color=col, linewidth=1.3, label=f"{lab}: f_dom={info['f_dom_p_Hz']} Hz (St_Lp={info['St_Lp_p']})")
    ax.set_xlabel("Frecuencia f (Hz)")
    ax.set_ylabel("Densidad espectral de potencia PSD_p (kPa²/Hz)")
    ax.set_xlim(0.2, 50.0)
    ax.set_title("(A) Espectro FFT de Fluctuaciones de Presión (Malla Fina v3, 10–15 s)")
    ax.legend(loc="lower left", fontsize=7.6)

    # B: Zone pressure extremes on base_canal & paredes_canal (M1_fina)
    ax = axs[1]
    z_order = [
        ("I-A:", "I-A\nCodo Sup."),
        ("I-B:", "I-B\nRápida 1-2"),
        ("I-C:", "I-C\nParábola"),
        ("I-D:", "I-D\nExpansión"),
        ("II:",  "II\nPoza USBR"),
        ("III-AB:", "III-AB\nTransic."),
        ("III-C:", "III-C\nCurva Sal."),
        ("III-D:", "III-D\nFinal"),
    ]
    zx = np.arange(len(z_order))
    b_pmax, b_pmin, w_pmax = [], [], []
    for pref, _ in z_order:
        rb = [r for r in prows if r["case_id"] == "M1_fina" and r["patch"] == "base_canal" and r["zone"].startswith(pref)]
        rw = [r for r in prows if r["case_id"] == "M1_fina" and r["patch"] == "paredes_canal" and r["zone"].startswith(pref)]
        b_pmax.append(float(rb[0]["p_max_kPa"]) if rb else 0.0)
        b_pmin.append(float(rb[0]["p_min_kPa"]) if rb else 0.0)
        w_pmax.append(float(rw[0]["p_max_kPa"]) if rw else 0.0)

    w = 0.27
    ax.bar(zx - w, b_pmax, width=w, color="#e53e3e", label="Solera/Dados: p_máx (kPa)")
    ax.bar(zx,     w_pmax, width=w, color="#3182ce", label="Muros laterales: p_máx (kPa)")
    ax.bar(zx + w, b_pmin, width=w, color="#805ad5", label="Solera/Dados: p_mín succión (kPa)")
    ax.axhline(0, color="black", linewidth=0.8)
    ax.axhline(-62.9, color="#742a2a", linestyle="--", linewidth=1.2, label="Vapor a 3,631 msnm (-62.9 kPa)")
    for i, (vmax, vmin) in enumerate(zip(b_pmax, b_pmin)):
        if abs(vmax) > 15:
            ax.text(i - w, vmax + 4, f"{vmax:.0f}", ha="center", fontsize=7.2, fontweight="bold")
        if vmin < -15:
            ax.text(i + w, vmin - 10, f"{vmin:.0f}", ha="center", fontsize=7.2, fontweight="bold")
    ax.set_xticks(zx); ax.set_xticklabels([lbl for _, lbl in z_order], fontsize=7.8)
    ax.set_ylabel("Presión manométrica extrema (kPa)")
    ax.set_ylim(min(-215, min(b_pmin) * 1.15), max(225, max(b_pmax) * 1.15))
    ax.set_title("(B) Presiones Extremas sobre Solera, Dados y Muros por Zona (Fina v3)", fontsize=9.6)
    ax.legend(loc="upper left", fontsize=7.4)

    plt.tight_layout(rect=[0, 0, 1, 0.93])
    out = os.path.join(FIG_DIR, "fig_R6_espectro_fft_y_esfuerzos_pared.png")
    plt.savefig(out)
    plt.close(fig)
    print(f"[OK] {out}")


if __name__ == "__main__":
    print("=== Step 3 (/goal v2): Generating Full-Structure Matplotlib Figures ===")
    fig_v2_global_gci()
    fig_r2_dense_comparison()
    fig_r3_energy_coriolis()
    fig_r4_parabola_nonhydrostatic()
    fig_r5_transverse_profiles()
    fig_r6_fft_and_zone_forces()
    print("=== Step 3 Completed ===")
