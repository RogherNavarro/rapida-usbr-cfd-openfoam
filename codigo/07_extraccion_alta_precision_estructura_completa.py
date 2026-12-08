#!/usr/bin/env pvpython
# -*- coding: utf-8 -*-
"""
07_extraccion_alta_precision_estructura_completa.py
Extraccion de alta precision a lo largo de TODA la estructura (128.67 m, 6 zonas hidraulicas)
para las 3 mallas OpenFOAM (promediando 10 pasos estacionarios y cortando cada ~1 m):
  1. perfiles_densos_1m_estructura_completa.csv (~125 estaciones x 3 mallas)
  2. perfiles_transversales_detallados.csv (6 secciones clave: 3D Fina vs Iber Malla 3 0.125 m)
  3. presiones_y_esfuerzos_por_zona_completa.json / .csv (base_canal + paredes_canal + parabola analitica)
  4. balance_energetico_por_zona.json / .csv (H_total, Coriolis alpha_c, Boussinesq beta_m, eta_E)

Uso:
  "C:\\Program Files\\ParaView 6.2.0\\bin\\pvpython.exe" 07_extraccion_alta_precision_estructura_completa.py
"""

import os
import csv
import json
import math
import numpy as np
import paraview.simple as pvs
import vtk
from vtk.util.numpy_support import vtk_to_numpy

BASE_OF = r"D:\RESULTADOS_OPENFOAM\V2_RESULTADOS\V2_CORREGIDO_RUNPOD"
IBER_M3_CSV = r"C:\Users\GIGABYTE\Downloads\FLUJO_LIBRE_FIN\TRABAJO1\modelo2d\rapida_malla3_0.125m.gid\resultados_simulacion_iber.csv"
OUT_DIR = r"c:\Users\GIGABYTE\Downloads\FLUJO_LIBRE_FIN\TRABAJO2\resultados"
os.makedirs(OUT_DIR, exist_ok=True)

CASES = [
    {
        "id": "M3_gruesa",
        "folder": "01_caso_malla_gruesa_v2",
        "steady_times": [15.5, 16.0, 16.5, 17.0, 17.5, 18.0, 18.5, 19.0, 19.5, 20.0],
        "end_time": 20.0,
    },
    {
        "id": "M2_media",
        "folder": "02_caso_malla_media_v2",
        "steady_times": [10.5, 11.0, 11.5, 12.0, 12.5, 13.0, 13.5, 14.0, 14.5, 15.0],
        "end_time": 15.0,
    },
    {
        "id": "M1_fina",
        "folder": "03_caso_malla_fina_v2",
        "steady_times": [10.5, 11.0, 11.5, 12.0, 12.5, 13.0, 13.5, 14.0, 14.5, 15.0],
        "end_time": 15.0,
    },
]

# Physical constants for Millpo Tintay (3,631.2 m.s.n.m.)
Z_ALT = 3631.2
P_ATM_ALT = 101325.0 * (1.0 - 2.25577e-5 * Z_ALT) ** 5.25588  # ~64,661 Pa
P_VAP_15C = 1705.0
RHO_W = 1000.0
G_ACC = 9.81


def load_iber_m3():
    rows = []
    with open(IBER_M3_CSV, "r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows.append((
                float(r["Distancia_Aprox_Inlet_m"]),
                float(r["Coord_X"]),
                float(r["Coord_Y"]) + 35.85,
                float(r["Cota_Fondo_Z"]),
                float(r["Tirante_Max_h_m"]),
                float(r["Velocidad_Max_v_ms"]),
            ))
    return np.array(rows, dtype=float)


def build_dense_centerline(iber_arr):
    s_all = iber_arr[:, 0]
    s_uniq = np.unique(np.round(s_all, 2))
    cl_s, cl_x, cl_y, cl_z = [], [], [], []
    for su in s_uniq:
        m = np.abs(s_all - su) < 0.02
        cl_s.append(su)
        cl_x.append(iber_arr[m, 1].mean())
        cl_y.append(iber_arr[m, 2].mean())
        cl_z.append(iber_arr[m, 3].mean())
    cl_s = np.array(cl_s)
    cl_x = np.array(cl_x)
    cl_y = np.array(cl_y)
    cl_z = np.array(cl_z)

    # Dense ~1 m targets + exact control stations
    targets = sorted(set(
        [round(float(x), 2) for x in np.arange(1.0, 128.5, 1.0)]
        + [3.0, 6.5, 40.0, 65.0, 75.0, 81.72, 84.5, 87.23, 94.5, 100.83, 102.03, 104.28, 112.5, 128.0]
    ))

    stations = []
    seen_s = set()
    for ts in targets:
        idx = int(np.argmin(np.abs(cl_s - ts)))
        sm = round(float(cl_s[idx]), 2)
        if sm in seen_s:
            continue
        seen_s.add(sm)
        i0 = max(0, idx - 3)
        i1 = min(len(cl_s) - 1, idx + 3)
        tx = cl_x[i1] - cl_x[i0]
        ty = cl_y[i1] - cl_y[i0]
        nrm = math.hypot(tx, ty)
        tx, ty = tx / nrm, ty / nrm
        # Left-to-right transverse unit vector n = (-ty, tx)
        nx, ny = -ty, tx
        if sm < 81.72:
            b_nom = 2.0
        elif sm < 87.23:
            b_nom = 2.0 + (sm - 81.72) / (87.23 - 81.72)
        elif sm <= 102.03:
            b_nom = 3.0
        elif sm <= 104.28:
            b_nom = 3.0 - (sm - 102.03) / (104.28 - 102.03)
        else:
            b_nom = 2.0
        stations.append({
            "s_m": sm,
            "X_c": float(cl_x[idx]),
            "Y_c": float(cl_y[idx]),
            "Z_iber_m": float(cl_z[idx]),
            "tx": tx, "ty": ty,
            "nx": nx, "ny": ny,
            "b_nom": b_nom,
        })
    return stations, cl_s, cl_x, cl_y


def map_points_to_s(pts_xy, cl_s, cl_x, cl_y):
    """Map (N,2) XY coordinates to nearest centerline s_m in chunks."""
    n = len(pts_xy)
    out_s = np.empty(n, dtype=float)
    chunk = 4000
    for i0 in range(0, n, chunk):
        i1 = min(n, i0 + chunk)
        dx = pts_xy[i0:i1, 0:1] - cl_x[None, :]
        dy = pts_xy[i0:i1, 1:2] - cl_y[None, :]
        idx = np.argmin(dx * dx + dy * dy, axis=1)
        out_s[i0:i1] = cl_s[idx]
    return out_s


def zone_of_s(s_val):
    if s_val < 15.0:
        return "I-A: Entrada y Codo Superior (0-15 m)"
    if s_val < 65.0:
        return "I-B: Tramos Lineales 1-2 (15-65 m)"
    if s_val < 81.72:
        return "I-C: Curva Vertical Parabolica (65-81.72 m)"
    if s_val < 87.23:
        return "I-D: Caida Inclinada y Expansion (81.72-87.23 m)"
    if s_val <= 102.03:
        return "II: Poza Disipadora USBR Tipo II (87.23-102.03 m)"
    if s_val < 109.0:
        return "III-AB: Transicion y Recto Salida (102.03-109 m)"
    if s_val <= 115.5:
        return "III-C: Curva Horizontal Salida (109-115.5 m)"
    return "III-D: Tramo Recto Final (115.5-128.67 m)"


def parabola_analytical_pressure(s_m, h_m, V_ms):
    """
    Analytical bed pressure on parabolic curve Y(X_par) = -0.25*X_par - 0.014948*X_par^2
    starting at s = 65.0 m (X_par = 0..16.72 m, slope 0.25 -> 0.75).
    Approximates arc length s - 65 to X_par via trapezoidal integration of sqrt(1 + Y'^2).
    """
    if not (65.0 <= s_m <= 81.72):
        return None
    # Invert arc length numerically for X_par in [0, 16.72]
    ds_target = s_m - 65.0
    xs = np.linspace(0.0, 18.0, 1801)
    yp = -0.25 - 2.0 * 0.014948 * xs
    arc = np.concatenate([[0.0], np.cumsum(0.5 * (np.sqrt(1 + yp[:-1]**2) + np.sqrt(1 + yp[1:]**2)) * (xs[1] - xs[0]))])
    x_par = float(np.interp(ds_target, arc, xs))
    dy = -0.25 - 2.0 * 0.014948 * x_par
    d2y = -2.0 * 0.014948  # negative (convex downward? No, Y'' < 0 -> concave downward! Centrifugal pushes UP off bed!)
    cos_th = 1.0 / math.sqrt(1.0 + dy * dy)
    R = ((1.0 + dy * dy) ** 1.5) / abs(d2y)
    # Convex-downward spillway crest/parabola: Y'' < 0 -> fluid curves downward -> centrifugal reduces bed pressure!
    p_hydro = RHO_W * G_ACC * h_m * cos_th
    p_cent = RHO_W * h_m * (V_ms ** 2) / R
    p_ana = p_hydro - p_cent
    return {
        "x_par_m": round(x_par, 3),
        "R_curv_m": round(R, 3),
        "cos_theta": round(cos_th, 4),
        "p_hydro_cos_Pa": round(p_hydro, 1),
        "p_centrifugal_drop_Pa": round(p_cent, 1),
        "p_analytical_Pa": round(p_ana, 1),
    }


def extract_all():
    iber_arr = load_iber_m3()
    stations, cl_s, cl_x, cl_y = build_dense_centerline(iber_arr)
    print(f"[INFO] Built {len(stations)} dense orthogonal stations along s=[{stations[0]['s_m']}, {stations[-1]['s_m']}] m.")

    trans_s_targets = [6.5, 40.0, 75.0, 84.5, 94.5, 112.5]
    trans_stations = {min(stations, key=lambda st: abs(st["s_m"] - ts))["s_m"]: ts for ts in trans_s_targets}

    dense_rows = []
    trans_rows = []
    zone_energy_rows = []
    zone_energy_summary = {}
    zone_press_rows = []
    zone_press_summary = {}

    for c in CASES:
        cid = c["id"]
        cdir = os.path.join(BASE_OF, c["folder"])
        print(f"\n[PROC] {cid} ({len(c['steady_times'])} steady timesteps)...")
        reader = pvs.OpenFOAMReader(FileName=os.path.join(cdir, "canal.foam"))
        reader.MeshRegions = ["internalMesh", "patch/base_canal", "patch/paredes_canal"]
        reader.CellArrays = ["alpha.water", "U", "p", "k", "omega", "nut"]
        reader.UpdatePipelineInformation()

        acc = {st["s_m"]: [] for st in stations}
        trans_acc = {sm: [] for sm in trans_stations.keys()}

        for tv in c["steady_times"]:
            print(f"  [{cid}] t={tv:.1f} s...", flush=True)
            reader.UpdatePipeline(time=tv)
            mb = pvs.servermanager.Fetch(reader)
            internal = None
            base_patch = None
            wall_patch = None

            def walk(node):
                nonlocal internal, base_patch, wall_patch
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
                    elif "paredes_canal" in nm:
                        wall_patch = blk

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
                cd = poly.GetCellData()
                a = vtk_to_numpy(cd.GetArray("alpha.water"))[local_mask]
                U = vtk_to_numpy(cd.GetArray("U"))[local_mask]
                p = vtk_to_numpy(cd.GetArray("p"))[local_mask]
                k_arr = vtk_to_numpy(cd.GetArray("k"))[local_mask]
                w_arr = vtk_to_numpy(cd.GetArray("omega"))[local_mask]

                u_stream = U[:, 0] * st["tx"] + U[:, 1] * st["ty"]
                u_trans = U[:, 0] * st["nx"] + U[:, 1] * st["ny"]
                u_sec = np.sqrt(u_trans ** 2 + U[:, 2] ** 2)
                umag = np.linalg.norm(U, axis=1)

                aw = float((a * areas).sum())
                qw = float((a * u_stream * areas).sum())
                wet = a > 0.5
                z_bed = float(pts[:, 2].min())

                if aw > 1e-6 and wet.any():
                    h_mean = aw / st["b_nom"]
                    z_surf_max = float(pts[wet, 2].max())
                    h_max = z_surf_max - z_bed
                    umean = float((a * umag * areas).sum() / aw)
                    ustream_mean = float((a * u_stream * areas).sum() / aw)
                    ustream_min = float(u_stream[wet].min())
                    umax = float(umag[wet].max())
                    usec_mean = float((a * u_sec * areas).sum() / aw)
                    fr_loc = abs(ustream_mean) / math.sqrt(G_ACC * max(h_mean, 1e-4))

                    # Coriolis alpha_c and Boussinesq beta_m on forward wet flow
                    fwd = (a > 0.1) & (u_stream > 0.1)
                    if fwd.any() and float((a[fwd] * u_stream[fwd] * areas[fwd]).sum()) > 0.05:
                        af = a[fwd] * areas[fwd]
                        aw_f = float(af.sum())
                        us_f = u_stream[fwd]
                        um_f = float((af * us_f).sum() / aw_f)
                        alpha_c = float((af * (us_f ** 3)).sum() / (aw_f * (um_f ** 3)))
                        beta_m = float((af * (us_f ** 2)).sum() / (aw_f * (um_f ** 2)))
                        # Exact flux-weighted 3D Energy Head H(s) and Piezometric Head
                        q_f = float((af * us_f).sum())
                        E_cell = pts[fwd, 2] + p[fwd] / (RHO_W * G_ACC) + (umag[fwd] ** 2) / (2.0 * G_ACC)
                        P_cell = pts[fwd, 2] + p[fwd] / (RHO_W * G_ACC)
                        H_tot = float((af * us_f * E_cell).sum() / q_f)
                        H_piezo = float((af * us_f * P_cell).sum() / q_f)
                    else:
                        alpha_c = 1.0
                        beta_m = 1.0
                        H_tot = z_bed + h_mean + (umean ** 2) / (2.0 * G_ACC)
                        H_piezo = z_bed + h_mean

                    p_min = float(p[wet].min())
                    p_max = float(p[wet].max())
                    p_mean = float((a * p * areas).sum() / aw)

                    # Bed-adjacent pressure (within 0.15 m of z_bed)
                    bed_m = wet & (pts[:, 2] <= z_bed + max(0.15, 0.25 * h_mean))
                    p_bed_mean = float(p[bed_m].mean()) if bed_m.any() else p_mean
                    p_bed_min = float(p[bed_m].min()) if bed_m.any() else p_min

                    k_mean = float((a * k_arr * areas).sum() / aw)
                    w_mean = float((a * w_arr * areas).sum() / aw)
                    eps_mean = float((a * 0.09 * k_arr * w_arr * areas).sum() / aw)

                    # Left / Center / Right transverse depth asymmetry (eta along nx)
                    eta = (pts[:, 0] - st["X_c"]) * st["nx"] + (pts[:, 1] - st["Y_c"]) * st["ny"]
                    half_b = 0.5 * st["b_nom"]
                    strip_w = st["b_nom"] / 3.0
                    m_izq = eta < -half_b / 3.0
                    m_cen = (eta >= -half_b / 3.0) & (eta <= half_b / 3.0)
                    m_der = eta > half_b / 3.0
                    h_izq = float((a[m_izq] * areas[m_izq]).sum() / strip_w) if m_izq.any() else 0.0
                    h_cen = float((a[m_cen] * areas[m_cen]).sum() / strip_w) if m_cen.any() else 0.0
                    h_der = float((a[m_der] * areas[m_der]).sum() / strip_w) if m_der.any() else 0.0
                else:
                    h_mean = h_max = umean = ustream_mean = ustream_min = umax = usec_mean = fr_loc = 0.0
                    alpha_c = beta_m = 1.0
                    H_tot = H_piezo = z_bed
                    p_min = p_max = p_mean = p_bed_mean = p_bed_min = 0.0
                    k_mean = w_mean = eps_mean = h_izq = h_cen = h_der = 0.0

                acc[st["s_m"]].append({
                    "Q_water": qw, "Area_w": aw, "h_mean": h_mean, "h_max": h_max,
                    "h_izq": h_izq, "h_cen": h_cen, "h_der": h_der,
                    "z_bed": z_bed, "U_mean": umean, "U_stream": ustream_mean,
                    "U_stream_min": ustream_min, "U_max": umax, "U_sec": usec_mean,
                    "Fr_local": fr_loc, "alpha_c": alpha_c, "beta_m": beta_m,
                    "H_tot": H_tot, "H_piezo": H_piezo,
                    "p_min": p_min, "p_mean": p_mean, "p_max": p_max,
                    "p_bed_mean": p_bed_mean, "p_bed_min": p_bed_min,
                    "k_mean": k_mean, "w_mean": w_mean, "eps_mean": eps_mean,
                })

                # Detailed 8-strip transverse profile for Malla Fina at signature stations
                if cid == "M1_fina" and st["s_m"] in trans_stations:
                    eta = (pts[:, 0] - st["X_c"]) * st["nx"] + (pts[:, 1] - st["Y_c"]) * st["ny"]
                    edges = np.linspace(-0.5 * st["b_nom"], 0.5 * st["b_nom"], 9)
                    sw = edges[1] - edges[0]
                    strips = []
                    for bi in range(8):
                        bm = (eta >= edges[bi]) & (eta < edges[bi + 1] + (1e-6 if bi == 7 else 0.0))
                        aw_b = float((a[bm] * areas[bm]).sum()) if bm.any() else 0.0
                        hb = aw_b / sw
                        ub = float((a[bm] * umag[bm] * areas[bm]).sum() / aw_b) if aw_b > 1e-6 else 0.0
                        usb = float((a[bm] * u_sec[bm] * areas[bm]).sum() / aw_b) if aw_b > 1e-6 else 0.0
                        strips.append((hb, ub, usb))
                    trans_acc[st["s_m"]].append(strips)

            # Final time: extract full-structure patch pressures & forces on base_canal and paredes_canal
            if abs(tv - c["end_time"]) < 1e-6:
                zone_list = [
                    "I-A: Entrada y Codo Superior (0-15 m)",
                    "I-B: Tramos Lineales 1-2 (15-65 m)",
                    "I-C: Curva Vertical Parabolica (65-81.72 m)",
                    "I-D: Caida Inclinada y Expansion (81.72-87.23 m)",
                    "II: Poza Disipadora USBR Tipo II (87.23-102.03 m)",
                    "III-AB: Transicion y Recto Salida (102.03-109 m)",
                    "III-C: Curva Horizontal Salida (109-115.5 m)",
                    "III-D: Tramo Recto Final (115.5-128.67 m)",
                ]

                def summarize_patch(patch_blk, patch_name):
                    cc_p = vtk.vtkCellCenters()
                    cc_p.SetInputData(patch_blk)
                    cc_p.Update()
                    ppts = vtk_to_numpy(cc_p.GetOutput().GetPoints().GetData())
                    cs_p = vtk.vtkCellSizeFilter()
                    cs_p.SetInputData(patch_blk)
                    cs_p.ComputeAreaOn()
                    cs_p.Update()
                    pareas = vtk_to_numpy(cs_p.GetOutput().GetCellData().GetArray("Area"))
                    pcd = patch_blk.GetCellData()
                    pa = vtk_to_numpy(pcd.GetArray("alpha.water"))
                    pp = vtk_to_numpy(pcd.GetArray("p"))
                    pk = vtk_to_numpy(pcd.GetArray("k"))
                    pnut = vtk_to_numpy(pcd.GetArray("nut"))
                    ps = map_points_to_s(ppts[:, :2], cl_s, cl_x, cl_y)

                    res_z = {}
                    for zn in zone_list:
                        zm = np.array([zone_of_s(sv) == zn for sv in ps]) & (pa > 0.5)
                        if not zm.any():
                            continue
                        pv = pp[zm]
                        ar_z = pareas[zm]
                        pts_z = ppts[zm]
                        imin = int(np.argmin(pv))
                        imax = int(np.argmax(pv))
                        pmin_v = float(pv[imin])
                        pmax_v = float(pv[imax])
                        force_kn = float((pv * ar_z).sum() / 1000.0)
                        area_wet = float(ar_z.sum())
                        # Reference velocity for cavitation per zone
                        v_ref = 15.5 if ("I-C" in zn or "I-D" in zn or "II:" in zn) else 10.5
                        sig_p01 = (P_ATM_ALT + float(np.percentile(pv, 1)) - P_VAP_15C) / (0.5 * RHO_W * v_ref ** 2)
                        sig_min = (P_ATM_ALT + pmin_v - P_VAP_15C) / (0.5 * RHO_W * v_ref ** 2)

                        item = {
                            "case_id": cid,
                            "patch": patch_name,
                            "zone": zn,
                            "wet_faces": int(zm.sum()),
                            "wet_area_m2": round(area_wet, 3),
                            "p_min_kPa": round(pmin_v / 1000.0, 2),
                            "p_p01_kPa": round(float(np.percentile(pv, 1)) / 1000.0, 2),
                            "p_mean_kPa": round(float((pv * ar_z).sum() / area_wet) / 1000.0, 2),
                            "p_p95_kPa": round(float(np.percentile(pv, 95)) / 1000.0, 2),
                            "p_max_kPa": round(pmax_v / 1000.0, 2),
                            "total_normal_force_kN": round(force_kn, 2),
                            "sigma_cav_p01_3631m": round(sig_p01, 3),
                            "sigma_cav_min_3631m": round(sig_min, 3),
                            "k_mean_m2s2": round(float(pk[zm].mean()), 4),
                            "nut_mean_m2s": round(float(pnut[zm].mean()), 6),
                            "p_min_coord": [round(float(x), 2) for x in pts_z[imin]],
                            "p_max_coord": [round(float(x), 2) for x in pts_z[imax]],
                        }
                        res_z[zn] = item
                        zone_press_rows.append({k: v for k, v in item.items() if not isinstance(v, list)})
                    return res_z

                z_base = summarize_patch(base_patch, "base_canal")
                z_wall = summarize_patch(wall_patch, "paredes_canal")
                zone_press_summary[cid] = {"base_canal": z_base, "paredes_canal": z_wall}

        # Aggregate dense 1 m station averages over the 10 steady timesteps
        case_dense = []
        for st in stations:
            items = acc[st["s_m"]]
            if not items:
                continue

            def ms(key):
                vals = [x[key] for x in items]
                return float(np.mean(vals)), float(np.std(vals))

            qw_m, qw_s = ms("Q_water")
            aw_m, _ = ms("Area_w")
            hm_m, _ = ms("h_mean")
            hx_m, _ = ms("h_max")
            hi_m, _ = ms("h_izq")
            hc_m, _ = ms("h_cen")
            hd_m, _ = ms("h_der")
            um_m, _ = ms("U_mean")
            us_m, _ = ms("U_stream")
            usmin_m, _ = ms("U_stream_min")
            ux_m, _ = ms("U_max")
            usec_m, _ = ms("U_sec")
            fr_m, _ = ms("Fr_local")
            ac_m, _ = ms("alpha_c")
            bm_m, _ = ms("beta_m")
            ht_m, _ = ms("H_tot")
            hp_m, _ = ms("H_piezo")
            pmin_m, _ = ms("p_min")
            pmean_m, _ = ms("p_mean")
            pmax_m, _ = ms("p_max")
            pbm_m, _ = ms("p_bed_mean")
            pbmin_m, _ = ms("p_bed_min")
            km_m, _ = ms("k_mean")
            wm_m, _ = ms("w_mean")
            em_m, _ = ms("eps_mean")
            zb = items[-1]["z_bed"]
            p_hydro_ref = RHO_W * G_ACC * hm_m

            row = {
                "case_id": cid,
                "zone": zone_of_s(st["s_m"]),
                "s_m": st["s_m"],
                "X_c": round(st["X_c"], 3),
                "Y_c": round(st["Y_c"], 3),
                "b_nom_m": round(st["b_nom"], 3),
                "z_bed_OF_m": round(zb, 3),
                "z_bed_Iber_m": round(st["Z_iber_m"], 3),
                "Q_water_mean_m3s": round(qw_m, 4),
                "Q_water_std_m3s": round(qw_s, 4),
                "Area_w_mean_m2": round(aw_m, 4),
                "h_mean_m": round(hm_m, 4),
                "h_max_m": round(hx_m, 4),
                "h_izq_m": round(hi_m, 4),
                "h_cen_m": round(hc_m, 4),
                "h_der_m": round(hd_m, 4),
                "U_mean_ms": round(um_m, 3),
                "U_stream_ms": round(us_m, 3),
                "U_stream_min_ms": round(usmin_m, 3),
                "U_max_ms": round(ux_m, 3),
                "U_sec_mean_ms": round(usec_m, 3),
                "Fr_local": round(fr_loc if (fr_loc := fr_m) else 0.0, 3),
                "alpha_coriolis": round(ac_m, 3),
                "beta_boussinesq": round(bm_m, 3),
                "H_total_3D_m": round(ht_m, 3),
                "H_piezo_3D_m": round(hp_m, 3),
                "p_min_Pa": round(pmin_m, 1),
                "p_mean_Pa": round(pmean_m, 1),
                "p_max_Pa": round(pmax_m, 1),
                "p_bed_mean_Pa": round(pbm_m, 1),
                "p_bed_min_Pa": round(pbmin_m, 1),
                "p_hydro_ref_Pa": round(p_hydro_ref, 1),
                "k_mean_m2s2": round(km_m, 4),
                "omega_mean_1s": round(wm_m, 2),
                "eps_mean_m2s3": round(em_m, 3),
            }
            dense_rows.append(row)
            case_dense.append(row)

        # Compute Zone-by-Zone Energy Balance for this mesh
        z_defs = [
            ("I-A: Entrada y Codo Superior", 3.0, 15.0),
            ("I-B: Tramos Lineales 1-2", 15.0, 65.0),
            ("I-C: Curva Vertical Parabolica", 65.0, 81.72),
            ("I-D: Caida y Expansion", 81.72, 87.23),
            ("II: Poza Disipadora USBR II", 87.23, 102.03),
            ("III: Canal Salida y Curva", 102.03, 128.0),
        ]
        h_global_in = min(case_dense, key=lambda r: abs(r["s_m"] - 3.0))["H_total_3D_m"]
        h_global_out = min(case_dense, key=lambda r: abs(r["s_m"] - 128.0))["H_total_3D_m"]
        dh_global = max(h_global_in - h_global_out, 1e-4)

        z_list_out = []
        for zlabel, s0, s1 in z_defs:
            r_in = min(case_dense, key=lambda r: abs(r["s_m"] - s0))
            r_out = min(case_dense, key=lambda r: abs(r["s_m"] - s1))
            sub_z = [r for r in case_dense if s0 <= r["s_m"] <= s1]
            dh_z = r_in["H_total_3D_m"] - r_out["H_total_3D_m"]
            e_avail = r_in["H_total_3D_m"] - r_out["z_bed_OF_m"]
            eta_e = (dh_z / e_avail * 100.0) if e_avail > 0.1 else 0.0
            zitem = {
                "case_id": cid,
                "zone": zlabel,
                "s_range_m": f"{s0:.2f}-{s1:.2f}",
                "H_in_m": r_in["H_total_3D_m"],
                "H_out_m": r_out["H_total_3D_m"],
                "dH_m": round(dh_z, 3),
                "share_of_total_dH_pct": round(dh_z / dh_global * 100.0, 2),
                "eta_dissipation_pct": round(eta_e, 2),
                "alpha_coriolis_mean": round(float(np.mean([r["alpha_coriolis"] for r in sub_z])), 3),
                "beta_boussinesq_mean": round(float(np.mean([r["beta_boussinesq"] for r in sub_z])), 3),
                "U_sec_max_ms": round(float(np.max([r["U_sec_mean_ms"] for r in sub_z])), 3),
                "k_mean_zone": round(float(np.mean([r["k_mean_m2s2"] for r in sub_z])), 4),
            }
            zone_energy_rows.append(zitem)
            z_list_out.append(zitem)
        zone_energy_summary[cid] = z_list_out

        # Aggregate transverse profiles for M1_fina vs Iber Malla 3
        if cid == "M1_fina":
            for sm, ts in sorted(trans_stations.items()):
                st = next(x for x in stations if x["s_m"] == sm)
                arr_t = np.array(trans_acc[sm])  # (n_times, 8, 3)
                h_3d_strips = arr_t[:, :, 0].mean(axis=0)
                u_3d_strips = arr_t[:, :, 1].mean(axis=0)
                us_3d_strips = arr_t[:, :, 2].mean(axis=0)

                # Extract Iber Malla 3 points within +/- 0.35 m along s around sm
                d_s = np.abs(iber_arr[:, 0] - sm)
                m_ib = d_s < 0.35
                ib_pts = iber_arr[m_ib]
                eta_ib = (ib_pts[:, 1] - st["X_c"]) * st["nx"] + (ib_pts[:, 2] - st["Y_c"]) * st["ny"]
                edges = np.linspace(-0.5 * st["b_nom"], 0.5 * st["b_nom"], 9)
                for bi in range(8):
                    eta_c = 0.5 * (edges[bi] + edges[bi + 1])
                    bm_ib = (eta_ib >= edges[bi] - 0.05) & (eta_ib <= edges[bi + 1] + 0.05)
                    h_ib = float(ib_pts[bm_ib, 4].mean()) if bm_ib.any() else float("nan")
                    v_ib = float(ib_pts[bm_ib, 5].mean()) if bm_ib.any() else float("nan")
                    trans_rows.append({
                        "s_m": sm,
                        "zone": zone_of_s(sm),
                        "strip_idx": bi,
                        "eta_center_m": round(float(eta_c), 3),
                        "b_nom_m": round(st["b_nom"], 3),
                        "h_3D_Fina_m": round(float(h_3d_strips[bi]), 4),
                        "U_3D_Fina_ms": round(float(u_3d_strips[bi]), 3),
                        "U_sec_3D_Fina_ms": round(float(us_3d_strips[bi]), 3),
                        "h_2D_IberM3_m": round(h_ib, 4) if not math.isnan(h_ib) else "",
                        "V_2D_IberM3_ms": round(v_ib, 3) if not math.isnan(v_ib) else "",
                    })

    # Analytical vs OpenFOAM comparison along Parabolic Curve (M1_fina)
    parab_ana = []
    for r in [x for x in dense_rows if x["case_id"] == "M1_fina" and 65.0 <= x["s_m"] <= 81.72]:
        ana = parabola_analytical_pressure(r["s_m"], r["h_mean_m"], r["U_mean_ms"])
        if ana:
            parab_ana.append({
                "s_m": r["s_m"],
                "h_3D_m": r["h_mean_m"],
                "U_3D_ms": r["U_mean_ms"],
                "p_bed_mean_3D_Pa": r["p_bed_mean_Pa"],
                "p_bed_min_3D_Pa": r["p_bed_min_Pa"],
                **ana,
            })

    # Save all files
    def write_csv(fn, rows):
        p = os.path.join(OUT_DIR, fn)
        with open(p, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"[OK] Saved {p} ({len(rows)} rows)")

    write_csv("perfiles_densos_1m_estructura_completa.csv", dense_rows)
    write_csv("perfiles_transversales_detallados.csv", trans_rows)
    write_csv("presiones_y_esfuerzos_por_zona_completa.csv", zone_press_rows)
    write_csv("balance_energetico_por_zona.csv", zone_energy_rows)

    with open(os.path.join(OUT_DIR, "presiones_y_esfuerzos_por_zona_completa.json"), "w", encoding="utf-8") as f:
        json.dump({"zones": zone_press_summary, "parabola_analytical_vs_3D": parab_ana}, f, indent=2, ensure_ascii=False)
    with open(os.path.join(OUT_DIR, "balance_energetico_por_zona.json"), "w", encoding="utf-8") as f:
        json.dump(zone_energy_summary, f, indent=2, ensure_ascii=False)
    print("[OK] Saved presiones_y_esfuerzos_por_zona_completa.json and balance_energetico_por_zona.json")


if __name__ == "__main__":
    print("=== Step 1 (/goal v2): High-Precision Full-Structure Extraction ===")
    extract_all()
    print("=== Extraction Completed Successfully ===")
