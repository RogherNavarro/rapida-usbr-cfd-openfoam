#!/usr/bin/env pvpython
# -*- coding: utf-8 -*-
"""
04_generar_graficas_matplotlib.py
Genera 6 figuras cientificas de alta resolucion (300 DPI) a partir de los datos reales
en TRABAJO2/resultados/ y TRABAJO1/modelo2d/.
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
IBER_CSV = r"C:\Users\GIGABYTE\Downloads\FLUJO_LIBRE_FIN\TRABAJO1\modelo2d\rapida_malla2_0.25m.gid\resultados_simulacion_iber.csv"
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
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


def fig_v1_mesh_quality():
    meshes = load_json("resumen_checkmesh.json")
    labels = ["Malla 1\n(Gruesa)", "Malla 2\n(Media)", "Malla 3\n(Fina)"]
    x = np.arange(len(meshes))

    fig, axs = plt.subplots(2, 2, figsize=(12.0, 8.2))
    fig.suptitle("Control V1: Calidad y Composición Topológica de las Tres Mallas 3D (checkMesh)", fontsize=12, fontweight="bold")

    # A: Cell types stacked bar (in thousands)
    ax = axs[0, 0]
    hexs = np.array([m["hexahedra"] for m in meshes]) / 1000.0
    polys = np.array([m["polyhedra"] for m in meshes]) / 1000.0
    prisms = np.array([m["prisms"] + m["tet_wedges"] for m in meshes]) / 1000.0
    tot = np.array([m["cells"] for m in meshes]) / 1000.0

    ax.bar(x, hexs, width=0.52, label="Hexaedros", color="#2b6cb0")
    ax.bar(x, polys, width=0.52, bottom=hexs, label="Poliedros", color="#ed8936")
    ax.bar(x, prisms, width=0.52, bottom=hexs + polys, label="Prismas + Cuñas", color="#38a169")
    for i, t in enumerate(tot):
        ax.text(i, t + 18, f"{int(round(t*1000)):,}\nceldas", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax.set_xticks(x); ax.set_xticklabels(labels)
    ax.set_ylabel("Número de celdas (miles)")
    ax.set_ylim(0, tot.max() * 1.18)
    ax.set_title("(A) Distribución de Celdas por Tipo")
    ax.legend(loc="upper left")

    # B: Characteristic cell sizes
    ax = axs[0, 1]
    h_poza = [m["h_poza_m"] * 100.0 for m in meshes]
    h_eff = [m["h_eff_global_m"] * 100.0 for m in meshes]
    h_dados = [3.125, 3.125, 3.125]
    w = 0.25
    ax.bar(x - w, h_poza, width=w, label="Volumen Poza (cajaPoza)", color="#3182ce")
    ax.bar(x, h_eff, width=w, label="Global h_eff = (V/N)^(1/3)", color="#718096")
    ax.bar(x + w, h_dados, width=w, label="Dados y Umbral (Nivel 4 fijo)", color="#e53e3e")
    for i in range(3):
        ax.text(i - w, h_poza[i] + 0.5, f"{h_poza[i]:.2f}", ha="center", va="bottom", fontsize=7.5)
        ax.text(i, h_eff[i] + 0.5, f"{h_eff[i]:.2f}", ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks(x); ax.set_xticklabels(labels)
    ax.set_ylabel("Tamaño característico de celda (cm)")
    ax.set_ylim(0, max(h_poza) * 1.22)
    ax.set_title("(B) Progresión de Resolución Espacial")
    ax.legend(loc="upper right")

    # C: Non-orthogonality
    ax = axs[1, 0]
    no_max = [m["non_ortho_max_deg"] for m in meshes]
    no_avg = [m["non_ortho_avg_deg"] for m in meshes]
    w = 0.30
    ax.bar(x - w/2, no_max, width=w, label="Máxima (°)", color="#dd6b20")
    ax.bar(x + w/2, no_avg, width=w, label="Promedio (°)", color="#319795")
    ax.axhline(70.0, color="#c53030", linestyle="--", linewidth=1.3, label="Límite admisible OpenFOAM (70°)")
    for i in range(3):
        ax.text(i - w/2, no_max[i] + 1.2, f"{no_max[i]:.2f}°", ha="center", fontsize=8)
        ax.text(i + w/2, no_avg[i] + 1.2, f"{no_avg[i]:.2f}°", ha="center", fontsize=8)
    ax.set_xticks(x); ax.set_xticklabels(labels)
    ax.set_ylabel("No ortogonalidad (°)")
    ax.set_ylim(0, 82)
    ax.set_title("(C) No Ortogonalidad (Exige nNonOrthogonalCorrectors = 1)")
    ax.legend(loc="upper right")

    # D: Aspect ratio & skewness
    ax = axs[1, 1]
    ar = [m["max_aspect_ratio"] for m in meshes]
    sk = [m["max_skewness"] for m in meshes]
    w = 0.30
    ax.bar(x - w/2, ar, width=w, label="Relación de aspecto máx.", color="#805ad5")
    ax.bar(x + w/2, sk, width=w, label="Asimetría máx. (1 cara: skewFaces)", color="#d53f8c")
    ax.axhline(4.0, color="#9b2c2c", linestyle=":", linewidth=1.2, label="Umbral checkMesh skewness (4.0)")
    for i in range(3):
        ax.text(i - w/2, ar[i] + 0.25, f"{ar[i]:.2f}", ha="center", fontsize=8)
        ax.text(i + w/2, sk[i] + 0.25, f"{sk[i]:.2f}", ha="center", fontsize=8)
    ax.set_xticks(x); ax.set_xticklabels(labels)
    ax.set_ylabel("Valor adimensional")
    ax.set_ylim(0, max(max(ar) * 1.22, 10.5))
    ax.set_title("(D) Relación de Aspecto y Asimetría Máxima (skew <= 3.5)")
    ax.legend(loc="upper right")

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    out = os.path.join(FIG_DIR, "fig_V1_calidad_malla_comparativa.png")
    plt.savefig(out)
    plt.close(fig)
    print(f"[OK] {out}")


def fig_v2_gci():
    gci_rows = load_csv("independencia_malla_gci.csv")
    # Pick 4 representative QoIs
    sel_idx = [0, 3, 4, 7]  # h_poza, V_rodillo, U_sonda5, p_min_poza
    titles = [
        "(A) Tirante Medio en Poza USBR II (s = 88.5–100.8 m)",
        "(B) Velocidad Media en Zona de Rodillo (s = 93–100.8 m)",
        "(C) Velocidad Media en Sonda 5 (Fin Poza / Rodillo)",
        "(D) Presión Mínima en Solera/Dados de Poza (base_canal)",
    ]
    h_vals = np.array([0.250, 0.125, 0.0625])

    fig, axs = plt.subplots(2, 2, figsize=(12.0, 8.2))
    fig.suptitle("Control V2: Estudio de Independencia de Malla y Extrapolación GCI (Celik et al., 2008)", fontsize=12, fontweight="bold")

    for ax, idx, title in zip(axs.flat, sel_idx, titles):
        r = gci_rows[idx]
        y = np.array([float(r["M3_gruesa"]), float(r["M2_media"]), float(r["M1_fina"])])
        y_ext = float(r["phi_ext_21"])
        gci_pct = float(r["GCI_fine21_pct"])
        err_bar = abs(y[2]) * gci_pct / 100.0
        unit = r["unit"]

        ax.plot(h_vals, y, "o-", color="#2b6cb0", linewidth=2.0, markersize=7, label="Resultados OpenFOAM (M3, M2, M1)")
        ax.errorbar([0.0625], [y[2]], yerr=[err_bar], fmt="s", color="#e53e3e", capsize=5, linewidth=1.6, label=f"Banda GCI_fina = {gci_pct:.2f}%")
        ax.scatter([0.0], [y_ext], marker="*", s=130, color="#38a169", zorder=5, label=f"Extrapolado (h→0): {y_ext:.3f} {unit}")
        ax.axhline(y_ext, color="#38a169", linestyle=":", alpha=0.6)

        for hv, yv, tag in zip(h_vals, y, ["Gruesa (0.25m)", "Media (0.125m)", "Fina (0.0625m)"]):
            ax.annotate(f"{yv:.3f}", (hv, yv), textcoords="offset points", xytext=(0, 8), ha="center", fontsize=8)

        if idx == 7:
            ax.axhline(-62.9, color="#9b2c2c", linestyle="--", linewidth=1.2, label="Umbral cavitación 3,631 msnm (-62.9 kPa)")

        ax.set_xlabel("Tamaño de celda en cajaPoza, h (m)")
        ax.set_ylabel(f"Magnitud ({unit})")
        ax.set_xlim(-0.02, 0.28)
        ax.invert_xaxis()
        ax.set_title(title)
        ax.legend(loc="best", fontsize=7.8)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    out = os.path.join(FIG_DIR, "fig_V2_independencia_malla_gci.png")
    plt.savefig(out)
    plt.close(fig)
    print(f"[OK] {out}")


def fig_v3_convergence():
    rows_f = load_csv("convergencia_logs_fina.csv")
    rows_g = load_csv("convergencia_logs_gruesa.csv")
    conv = load_json("convergencia_resumen.json")

    t = np.array([float(r["Time"]) for r in rows_f])
    dt = np.array([float(r["deltaT"]) for r in rows_f])
    co_max = np.array([float(r["Co_max"]) for r in rows_f])
    co_mean = np.array([float(r["Co_mean"]) for r in rows_f])
    ico_max = np.array([float(r["InterfaceCo_max"]) for r in rows_f])
    p_init = np.array([float(r["p_rgh_init_res"]) for r in rows_f])
    p_fin = np.array([float(r["p_rgh_final_res"]) for r in rows_f])
    a_fin = np.array([max(float(r["alpha_final_res"]), 1e-13) for r in rows_f])
    k_fin = np.array([float(r["k_final_res"]) for r in rows_f])
    w_fin = np.array([float(r["omega_final_res"]) for r in rows_f])
    cloc = np.array([abs(float(r["cont_local"])) for r in rows_f])
    ccum = np.array([float(r["cont_cumulative"]) for r in rows_f])

    tg = np.array([float(r["Time"]) for r in rows_g])
    co_g = np.array([float(r["Co_max"]) for r in rows_g])

    nf = conv["malla_fina_logs"]["total_steps_logged"]
    ng = conv["malla_gruesa_logs"]["total_steps_logged"]

    fig, axs = plt.subplots(3, 1, figsize=(11.5, 9.2), sharex=True)
    fig.suptitle(f"Control V3: Evolución de Residuales, Courant y Continuidad (Malla Fina v3: {nf:,} pasos; Gruesa v3: {ng:,} pasos)", fontsize=11.5, fontweight="bold")

    # A: Residuals (Malla Fina v3)
    ax = axs[0]
    ax.semilogy(t, p_init, color="#a0aec0", alpha=0.65, linewidth=0.9, label="p_rgh (residual inicial)")
    ax.semilogy(t, p_fin, color="#2b6cb0", linewidth=1.1, label="p_rgh (residual final, tol = 1e-7)")
    ax.semilogy(t, k_fin, color="#ed8936", alpha=0.85, linewidth=0.9, label="k (residual final)")
    ax.semilogy(t, w_fin, color="#38a169", alpha=0.85, linewidth=0.9, label="omega (residual final)")
    ax.semilogy(t, a_fin, color="#9f7aea", alpha=0.85, linewidth=0.9, label="alpha.water (residual final, tol = 1e-8)")
    ax.set_ylabel("Residual normalizado")
    ax.set_ylim(1e-13, 1e-1)
    ax.set_title("(A) Convergencia de Residuales por Paso de Tiempo (Malla 3 Fina v3)")
    ax.legend(loc="upper right", ncol=3, fontsize=7.6)

    # B: Courant & deltaT (Fina escalated maxCo vs Gruesa maxCo=0.5 baseline)
    ax = axs[1]
    ax.plot(t, co_max, color="#c53030", linewidth=1.0, label="Co_max Malla Fina v3 (maxCo escalonado 3.0→6.5)")
    ax.plot(t, ico_max, color="#dd6b20", alpha=0.8, linewidth=0.9, label="InterfaceCo_max Malla Fina v3")
    ax.plot(tg, co_g, color="#4a5568", alpha=0.75, linewidth=0.9, label="Co_max Malla Gruesa v3 (base maxCo = 0.50)")
    ax.plot(t, co_mean, color="#2b6cb0", linewidth=1.1, label=f"Co_mean Fina (≈ {co_mean.mean():.3f})")
    ax.axhline(0.5, color="black", linestyle="--", linewidth=1.0, label="Referencia maxCo = 0.50")
    ax.set_ylabel("Número de Courant")
    ax.set_ylim(0, max(float(co_max.max()) * 1.18, 1.5))
    ax.set_title("(B) Número de Courant Efectivo (Gruesa Estándar vs. Fina Acelerada) y Δt Adaptativo")
    ax2 = ax.twinx()
    dt_ms = dt * 1000.0
    ax2.plot(t, dt_ms, color="#38a169", alpha=0.55, linewidth=0.9, label="Δt Fina (ms)")
    ax2.set_ylabel("Δt (ms)", color="#2f855a")
    ax2.set_ylim(0, max(float(dt_ms.max()) * 1.3, 0.5))
    ax2.grid(False)
    lines1, labs1 = ax.get_legend_handles_labels()
    lines2, labs2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labs1 + labs2, loc="upper left", ncol=2, fontsize=7.4)

    # C: Continuity errors
    ax = axs[2]
    ax.semilogy(t, np.maximum(cloc, 1e-13), color="#3182ce", linewidth=0.9, label="|Error de continuidad local por paso| (Fina v3)")
    ax.semilogy(t, np.maximum(np.abs(ccum), 1e-13), color="#805ad5", linewidth=1.2, label="|Error de continuidad acumulado| (Fina v3)")
    ax.set_xlabel("Tiempo físico de simulación (s)")
    ax.set_ylabel("Error de continuidad")
    ax.set_ylim(1e-11, 1e-1)
    ax.set_xlim(0, max(float(tg.max()), float(t.max())))
    ax.set_title("(C) Estabilidad del Error de Continuidad Local y Acumulado (0 FATAL, 0 NaN)")
    ax.legend(loc="lower right", fontsize=8)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    out = os.path.join(FIG_DIR, "fig_V3_convergencia_residuales_courant.png")
    plt.savefig(out)
    plt.close(fig)
    print(f"[OK] {out}")


def fig_v4_mass_balance():
    trows = load_csv("balance_masa_temporal.csv")
    msum = load_json("balance_masa_resumen.json")

    fig, axs = plt.subplots(1, 2, figsize=(13.0, 5.2))
    fig.suptitle("Control V4: Balance de Masa Global (Mezcla φ y Fase Agua α·φ) y Distribución de Desbordes en tapa_canal", fontsize=11.5, fontweight="bold")

    # A: Time evolution of water fluxes for Media and Fina + Mixture error
    ax = axs[0]
    for cid, col, ls, lab in [
        ("M3_gruesa", "#718096", ":", "Gruesa"),
        ("M2_media",  "#2b6cb0", "-", "Media"),
        ("M1_fina",   "#e53e3e", "--", "Fina"),
    ]:
        sub = [r for r in trows if r["case_id"] == cid]
        tt = np.array([float(r["time_s"]) for r in sub])
        q_sal = np.array([float(r["Q_water_salida_m3s"]) for r in sub])
        q_tapa = np.array([float(r["Q_water_tapa_m3s"]) for r in sub])
        q_tot = q_sal + q_tapa
        ax.plot(tt, q_tot, color=col, linestyle=ls, linewidth=1.6, label=f"Q_agua sal.+tapa ({lab})")
        if cid == "M1_fina":
            ax.plot(tt, q_tapa, color="#dd6b20", linestyle="-.", linewidth=1.3, label="Q_agua por tapa_canal (Fina v3)")
            ax.plot(tt, q_sal, color="#38a169", linestyle="-", linewidth=1.5, label="Q_agua por salida_canal (Fina v3)")

    ax.axhline(7.40, color="black", linestyle="--", linewidth=1.3, label="Q_entrada impuesto = 7.40 m³/s")
    ax.set_xlabel("Tiempo físico (s)")
    ax.set_ylabel("Caudal de fase líquida (m³/s)")
    ax.set_ylim(-0.3, 9.2)
    ax.set_title("(A) Tránsito Completo de Q = 7.40 m³/s hacia salida_canal y Espray en Techo")
    ax.legend(loc="lower right", fontsize=7.4)

    # Inset text box with mixture continuity error
    txt = (
        "Balance global mezcla (φ):\n"
        f"• Gruesa: err_med = {msum['M3_gruesa']['mixture_balance_err_mean_pct']:.3f}%\n"
        f"• Media:  err_med = {msum['M2_media']['mixture_balance_err_mean_pct']:.3f}%\n"
        f"• Fina:   err_med = {msum['M1_fina']['mixture_balance_err_mean_pct']:.3f}%\n"
        "(Requisito V4: < 1.00%)"
    )
    ax.text(0.03, 0.56, txt, transform=ax.transAxes, fontsize=7.8,
            bbox=dict(boxstyle="round", facecolor="#edf2f7", edgecolor="#4a5568"))

    # B: Spatial breakdown of tapa_canal water escape
    ax = axs[1]
    zones = [
        "Entrada y Codo Sup.\n(X=105-119 m)",
        "Rápida Tramos 1-4\n(X=42-105 m)",
        "Poza USBR II\n(X=27-42 m)",
        "Trans. y Curva Sal.\n(X=10-27 m)",
        "Tramo Final\n(X=0-10 m)",
    ]
    zkeys = [
        "Entrada y Codo Superior (X=105-119 m)",
        "Rapida Tramos 1-4 (X=42-105 m)",
        "Poza Disipadora USBR II (X=27-42 m)",
        "Transicion y Curva Salida (X=10-27 m)",
        "Tramo Recto Final (X=0-10 m)",
    ]
    zx = np.arange(len(zones))
    w = 0.25
    all_tapa_vals = []
    for offset, cid, col, lab in [(-w, "M3_gruesa", "#718096", "Malla Gruesa v3"), (0.0, "M2_media", "#2b6cb0", "Malla Media v3"), (w, "M1_fina", "#e53e3e", "Malla Fina v3")]:
        vals = [abs(msum[cid]["tapa_overtopping_zones_end"][zk]["Q_z_est_m3s"]) for zk in zkeys]
        all_tapa_vals.extend(vals)
        ax.bar(zx + offset, vals, width=w, color=col, label=lab)
        if cid == "M1_fina":
            for i, v in enumerate(vals):
                ax.text(i + offset, v + 0.004, f"{v:.3f}", ha="center", va="bottom", fontsize=7.3, fontweight="bold")
    ax.set_xticks(zx); ax.set_xticklabels(zones, fontsize=8)
    ax.set_ylabel("Caudal vertical residual por tapa_canal (m³/s)")
    ax.set_ylim(0, max(max(all_tapa_vals, default=0.05) * 1.35, 0.12))
    ax.set_title("(B) Espray Residual Final por tapa_canal (Cero Fuga en Entrada y Poza)")
    ax.legend(loc="upper right", fontsize=8)

    plt.tight_layout(rect=[0, 0, 1, 0.93])
    out = os.path.join(FIG_DIR, "fig_V4_conservacion_masa_y_desborde.png")
    plt.savefig(out)
    plt.close(fig)
    print(f"[OK] {out}")


def fig_r1_probes():
    srows = load_csv("sondas_series_submuestreadas.csv")
    fig, axs = plt.subplots(2, 2, figsize=(12.5, 8.2))
    fig.suptitle("Series Temporales en Sondas de Control dentro de la Poza Disipadora USBR Tipo II (probesControl)", fontsize=12, fontweight="bold")

    colors = {"M3_gruesa": "#718096", "M2_media": "#2b6cb0", "M1_fina": "#e53e3e"}
    labels = {"M3_gruesa": "Malla Gruesa v3 (0–20 s)", "M2_media": "Malla Media v3 (0–15 s)", "M1_fina": "Malla Fina v3 (0–15 s)"}

    def get_series(cid, col):
        sub = [r for r in srows if r["case_id"] == cid]
        return np.array([float(r["time_s"]) for r in sub]), np.array([float(r[col]) for r in sub])

    # A: |U| at Probe 3 (toe) vs Probe 5 (basin end) for Fina & Media
    ax = axs[0, 0]
    for cid in ["M2_media", "M1_fina"]:
        t, u3 = get_series(cid, "p3_Umag")
        _, u5 = get_series(cid, "p5_Umag")
        ax.plot(t, u3, color=colors[cid], linestyle="--", alpha=0.75, linewidth=1.0, label=f"Sonda 3 (Pie rápida) — {cid}")
        ax.plot(t, u5, color=colors[cid], linestyle="-", linewidth=1.3, label=f"Sonda 5 (Fin Poza) — {cid}")
    ax.set_xlabel("Tiempo (s)"); ax.set_ylabel("Magnitud de velocidad |U| (m/s)")
    ax.set_title("(A) Desaceleración del Chorro: Pie de Rápida vs. Rodillo en Poza")
    ax.legend(loc="upper right", fontsize=7.4)

    # B: Ux at Probe 5 (recirculation)
    ax = axs[0, 1]
    for cid in ["M3_gruesa", "M2_media", "M1_fina"]:
        t, ux5 = get_series(cid, "p5_Ux")
        ax.plot(t, ux5, color=colors[cid], linewidth=1.1, alpha=0.88, label=labels[cid])
    ax.axhline(0.0, color="black", linestyle="--", linewidth=1.1, label="Inversión de flujo (Ux > 0 hacia aguas arriba)")
    ax.set_xlabel("Tiempo (s)"); ax.set_ylabel("Componente Ux (m/s)")
    ax.set_title("(B) Fluctuación y Reversión Axial Ux en Sonda 5 (Rodillo Sumergido)")
    ax.legend(loc="lower right", fontsize=7.6)

    # C: alpha.water at Probe 4 & Probe 5
    ax = axs[1, 0]
    for cid in ["M2_media", "M1_fina"]:
        t, a4 = get_series(cid, "p4_alpha")
        _, a5 = get_series(cid, "p5_alpha")
        ax.plot(t, a5, color=colors[cid], linestyle="-", linewidth=1.3, label=f"Sonda 5 (Fin Poza) — {cid}")
        ax.plot(t, a4, color=colors[cid], linestyle=":", alpha=0.8, linewidth=1.1, label=f"Sonda 4 (Centro Poza) — {cid}")
    ax.set_xlabel("Tiempo (s)"); ax.set_ylabel("Fracción de agua α (-)")
    ax.set_ylim(-0.05, 1.08)
    ax.set_title("(C) Ocupación de Agua α en Centro (Sonda 4) y Fin de Poza (Sonda 5)")
    ax.legend(loc="center right", fontsize=7.4)

    # D: p_rgh at Probe 5
    ax = axs[1, 1]
    for cid in ["M3_gruesa", "M2_media", "M1_fina"]:
        t, p5 = get_series(cid, "p5_prgh")
        ax.plot(t, p5 / 1000.0, color=colors[cid], linewidth=1.1, alpha=0.9, label=labels[cid])
    ax.set_xlabel("Tiempo (s)"); ax.set_ylabel("Presión modificada p_rgh (kPa)")
    ax.set_title("(D) Evolución de p_rgh en Sonda 5 (Estabilización del Colchón)")
    ax.legend(loc="lower right", fontsize=7.8)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    out = os.path.join(FIG_DIR, "fig_R1_series_temporales_sondas.png")
    plt.savefig(out)
    plt.close(fig)
    print(f"[OK] {out}")


def fig_r2_1d_2d_3d():
    profs = load_csv("perfiles_longitudinales_3d.csv")

    # Iber 2D binned profile
    iber_rows = []
    with open(IBER_CSV, "r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            iber_rows.append((float(r["Distancia_Aprox_Inlet_m"]), float(r["Tirante_Max_h_m"]), float(r["Velocidad_Max_v_ms"])))
    iber_arr = np.array(iber_rows)
    s_ib = np.unique(np.round(iber_arr[:, 0], 1))
    ib_s, ib_h, ib_hmax, ib_v = [], [], [], []
    for su in s_ib:
        m = np.abs(iber_arr[:, 0] - su) < 0.15
        if m.any():
            ib_s.append(su)
            ib_h.append(iber_arr[m, 1].mean())
            ib_hmax.append(iber_arr[m, 1].max())
            ib_v.append(iber_arr[m, 2].mean())

    # 1D Python 6x6 control points
    s_1d = [3.0, 40.0, 65.0, 81.72, 87.23, 100.83, 102.03]
    h_1d = [0.8646, 0.3228, 0.2972, 0.2119, 0.1250, 3.0883, 2.2915]
    v_1d = [4.2792, 11.4621, 12.4496, 17.4624, 19.7331, 0.7987, 1.0764]

    fig, axs = plt.subplots(3, 1, figsize=(12.2, 10.5), sharex=True)
    fig.suptitle("Comparación Longitudinal 1D (Python 6×6) vs. 2D (Iber) vs. 3D (OpenFOAM VOF) a lo largo de la Progresiva s", fontsize=12, fontweight="bold")

    # Shade Poza USBR Tipo II
    for ax in axs:
        ax.axvspan(87.23, 102.03, color="#fefcbf", alpha=0.55, zorder=0, label="Poza USBR II (87.23–102.03 m)" if ax is axs[0] else None)
        ax.axvspan(109.0, 115.5, color="#fed7d7", alpha=0.35, zorder=0, label="Curva Salida (109–115.5 m)" if ax is axs[0] else None)

    # A: Water depth
    ax = axs[0]
    ax.plot(s_1d, h_1d, "ko--", linewidth=1.5, markersize=5, label="1D (Python 6×6 / Rápidas: resalto confinado)")
    ax.plot(ib_s, ib_h, color="#3182ce", linewidth=1.8, label="2D (Iber Malla 2: barrido en poza)")
    for cid, col, lab in [("M3_gruesa", "#a0aec0", "3D OpenFOAM Gruesa"), ("M2_media", "#2f855a", "3D OpenFOAM Media"), ("M1_fina", "#e53e3e", "3D OpenFOAM Fina")]:
        sub = [r for r in profs if r["case_id"] == cid]
        s_of = [float(r["s_m"]) for r in sub]
        h_of = [float(r["h_mean_m"]) for r in sub]
        ax.plot(s_of, h_of, color=col, linewidth=1.6 if cid=="M1_fina" else 1.2, label=f"{lab} (h_med)")
        if cid == "M1_fina":
            hmax_of = [float(r["h_max_mean_m"]) for r in sub]
            ax.plot(s_of, hmax_of, color="#9b2c2c", linestyle=":", linewidth=1.4, label="3D OpenFOAM Fina (h_max lámina/oleaje)")
    ax.set_ylabel("Tirante / Altura de agua (m)")
    ax.set_ylim(0, 3.4)
    ax.set_title("(A) Perfil de Tirantes: Captura del Resalto Parcial en la Poza por los Dados 3D frente al Barrido 2D")
    ax.legend(loc="upper left", ncol=2, fontsize=7.6)

    # B: Velocity
    ax = axs[1]
    ax.plot(s_1d, v_1d, "ko--", linewidth=1.5, markersize=5, label="1D (Python 6×6)")
    ax.plot(ib_s, ib_v, color="#3182ce", linewidth=1.8, label="2D (Iber Malla 2)")
    for cid, col, lab in [("M3_gruesa", "#a0aec0", "3D Gruesa"), ("M2_media", "#2f855a", "3D Media"), ("M1_fina", "#e53e3e", "3D Fina")]:
        sub = [r for r in profs if r["case_id"] == cid]
        s_of = [float(r["s_m"]) for r in sub]
        v_of = [float(r["U_mean_ms"]) for r in sub]
        ax.plot(s_of, v_of, color=col, linewidth=1.6 if cid=="M1_fina" else 1.2, label=f"{lab} (U_med)")
    ax.set_ylabel("Velocidad media (m/s)")
    ax.set_ylim(0, 22.0)
    ax.set_title("(B) Perfil de Velocidades: Disipación Real en la Poza (16 → 2.2 m/s) y Reaceleración por Pendiente Aguas Abajo")
    ax.legend(loc="upper left", ncol=3, fontsize=7.8)

    # C: Pressure envelope in 3D Fina vs Cavitation limit
    ax = axs[2]
    sub_f = [r for r in profs if r["case_id"] == "M1_fina"]
    s_f = [float(r["s_m"]) for r in sub_f]
    pmin_f = np.array([float(r["p_min_mean_Pa"]) for r in sub_f]) / 1000.0
    pmax_f = np.array([float(r["p_max_mean_Pa"]) for r in sub_f]) / 1000.0
    pmean_f = np.array([float(r["p_mean_mean_Pa"]) for r in sub_f]) / 1000.0
    ax.fill_between(s_f, pmin_f, pmax_f, color="#feb2b2", alpha=0.45, label="Envolvente [p_min, p_max] en sección (3D Fina)")
    ax.plot(s_f, pmax_f, color="#c53030", linewidth=1.3, label="Presión máx. impacto/estancamiento (kPa)")
    ax.plot(s_f, pmean_f, color="#2b6cb0", linewidth=1.4, label="Presión media húmeda (kPa)")
    ax.plot(s_f, pmin_f, color="#805ad5", linewidth=1.3, label="Presión mín. succión (kPa)")
    ax.axhline(0.0, color="black", linestyle="-", linewidth=0.8)
    ax.axhline(-62.9, color="#742a2a", linestyle="--", linewidth=1.4, label="Presión de vapor relativa a 3,631 msnm (-62.9 kPa)")
    ax.set_xlabel("Progresiva longitudinal s desde la entrada (m)")
    ax.set_ylabel("Presión manométrica p (kPa)")
    ax.set_title("(C) Campo de Presiones No Hidrostáticas 3D (Malla Fina) y Margen de Cavitación a 3,631 m.s.n.m.")
    ax.legend(loc="upper left", ncol=2, fontsize=7.8)

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    out = os.path.join(FIG_DIR, "fig_R2_comparacion_1d_2d_3d.png")
    plt.savefig(out)
    plt.close(fig)
    print(f"[OK] {out}")


if __name__ == "__main__":
    print("=== Step 5: Generating Matplotlib Figures ===")
    fig_v1_mesh_quality()
    fig_v2_gci()
    fig_v3_convergence()
    fig_v4_mass_balance()
    fig_r1_probes()
    fig_r2_1d_2d_3d()
    print("=== All 6 Matplotlib Figures Generated ===")
