#!/usr/bin/env pvpython
# -*- coding: utf-8 -*-
"""
10_render_paraview_estructura_completa.py
Genera 5 nuevas vistas 3D (1920x1080, fondo claro) cubriendo el resto de la estructura:
  - pv_08_codo_superior_entrada_3d.png (Entrada y Codo Superior 31 deg)
  - pv_09_curva_parabolica_presion_3d.png (Presion no hidrostatica en Curva Parabolica)
  - pv_10_flujo_secundario_curva_salida.png (Corte transversal en Curva Salida + vectores Dean)
  - pv_11_turbulencia_k_poza_3d.png (Energia cinetica turbulenta k en Poza USBR II)
  - pv_12_presion_muros_curva_salida.png (Presion dinamica sobre muros en Curva de Salida)
"""

import os
import paraview.simple as pvs

pvs._DisableFirstRenderCameraReset()

CASE_FINA = r"D:\RESULTADOS_OPENFOAM\V2_RESULTADOS\V2_CORREGIDO_RUNPOD\03_caso_malla_fina_v2\canal.foam"
FIG_DIR = r"c:\Users\GIGABYTE\Downloads\FLUJO_LIBRE_FIN\TRABAJO2\figuras"
os.makedirs(FIG_DIR, exist_ok=True)


def make_view(bg=(0.97, 0.97, 0.98)):
    view = pvs.CreateView("RenderView")
    view.ViewSize = [1920, 1080]
    view.UseColorPaletteForBackground = 0
    view.BackgroundColorMode = "Single Color"
    view.Background = list(bg)
    view.OrientationAxesVisibility = 1
    view.OrientationAxesLabelColor = [0.1, 0.1, 0.1]
    return view


def add_title(view, text):
    tb = pvs.Text(registrationName="TitleText")
    tb.Text = text
    disp = pvs.Show(tb, view)
    disp.WindowLocation = "Upper Center"
    disp.FontSize = 20
    disp.Bold = 1
    disp.Color = [0.06, 0.06, 0.06]
    return tb, disp


def setup_colorbar(lut, view, title, pos=(0.88, 0.18), length=0.52):
    sb = pvs.GetScalarBar(lut, view)
    sb.Title = title
    sb.ComponentTitle = ""
    sb.TitleColor = [0.06, 0.06, 0.06]
    sb.LabelColor = [0.06, 0.06, 0.06]
    sb.TitleFontSize = 16
    sb.LabelFontSize = 14
    sb.Position = list(pos)
    sb.ScalarBarLength = length
    sb.Visibility = 1
    return sb


def apply_preset_safe(lut, presets):
    for p in presets:
        try:
            if lut.ApplyPreset(p, True):
                return True
        except Exception:
            pass
    return False


def clear_all():
    for src in list(pvs.GetSources().values()):
        try:
            pvs.Delete(src)
        except Exception:
            pass


def render_08_codo_superior():
    clear_all()
    view = make_view()
    reader = pvs.OpenFOAMReader(FileName=CASE_FINA)
    reader.MeshRegions = ["internalMesh", "patch/base_canal", "patch/paredes_canal"]
    reader.CellArrays = ["alpha.water", "U"]
    reader.UpdatePipeline(time=15.0)

    ext_int = pvs.ExtractBlock(Input=reader)
    ext_int.Selectors = ["/Root/internalMesh"]
    c2p = pvs.CellDatatoPointData(Input=ext_int)
    iso = pvs.Contour(Input=c2p)
    iso.ContourBy = ["POINTS", "alpha.water"]
    iso.Isosurfaces = [0.5]

    cl = pvs.Clip(Input=iso)
    cl.ClipType = "Box"
    cl.ClipType.Position = [95.0, -1.0, 26.0]
    cl.ClipType.Length = [25.0, 12.0, 13.0]

    d_iso = pvs.Show(cl, view)
    d_iso.Representation = "Surface"
    pvs.ColorBy(d_iso, ("POINTS", "U", "Magnitude"))
    lut = pvs.GetColorTransferFunction("U")
    apply_preset_safe(lut, ["Turbo", "Jet", "Cool to Warm"])
    lut.RescaleTransferFunction(2.0, 11.0)
    setup_colorbar(lut, view, "Velocidad |U| (m/s)")

    ext_base = pvs.ExtractBlock(Input=reader)
    ext_base.Selectors = ["/Root/boundary/base_canal"]
    d_base = pvs.Show(ext_base, view)
    d_base.Representation = "Surface"
    d_base.DiffuseColor = [0.60, 0.60, 0.62]

    ext_wall = pvs.ExtractBlock(Input=reader)
    ext_wall.Selectors = ["/Root/boundary/paredes_canal"]
    d_wall = pvs.Show(ext_wall, view)
    d_wall.Representation = "Surface"
    d_wall.DiffuseColor = [0.72, 0.78, 0.84]
    d_wall.Opacity = 0.35

    add_title(view, "Zona I-A: Entrada Dividida y Codo Superior 31 grados (X = 100-119 m) — Transito Integro 7.40 m3/s Sin Fuga")
    view.CameraPosition = [115.0, 14.0, 41.0]
    view.CameraFocalPoint = [109.5, 2.5, 31.0]
    view.CameraViewUp = [0.0, 0.0, 1.0]
    pvs.Render(view)
    pvs.SaveScreenshot(os.path.join(FIG_DIR, "pv_08_codo_superior_entrada_3d.png"), view, ImageResolution=[1920, 1080])
    print("[OK] pv_08_codo_superior_entrada_3d.png")


def render_09_parabola_pressure():
    clear_all()
    view = make_view()
    reader = pvs.OpenFOAMReader(FileName=CASE_FINA)
    reader.MeshRegions = ["patch/base_canal", "patch/paredes_canal"]
    reader.CellArrays = ["p", "alpha.water"]
    reader.UpdatePipeline(time=15.0)

    ext_base = pvs.ExtractBlock(Input=reader)
    ext_base.Selectors = ["/Root/boundary/base_canal"]
    calc = pvs.Calculator(Input=ext_base)
    calc.AttributeType = "Cell Data"
    calc.ResultArrayName = "p_kPa"
    calc.Function = "p/1000.0"

    d_base = pvs.Show(calc, view)
    d_base.Representation = "Surface"
    pvs.ColorBy(d_base, ("CELLS", "p_kPa"))
    lut = pvs.GetColorTransferFunction("p_kPa")
    apply_preset_safe(lut, ["Cool to Warm", "Blue to Red Rainbow"])
    lut.RescaleTransferFunction(-15.0, 15.0)
    setup_colorbar(lut, view, "Presion manometrica p (kPa)")

    ext_wall = pvs.ExtractBlock(Input=reader)
    ext_wall.Selectors = ["/Root/boundary/paredes_canal"]
    d_wall = pvs.Show(ext_wall, view)
    d_wall.Representation = "Surface"
    d_wall.DiffuseColor = [0.72, 0.78, 0.84]
    d_wall.Opacity = 0.22

    add_title(view, "Zona I-C y I-D: Curva Vertical Parabolica y Expansion — Descompresion Centrifuga No Hidrostatica")
    view.CameraPosition = [63.0, 46.0, 32.0]
    view.CameraFocalPoint = [48.5, 29.0, 10.5]
    view.CameraViewUp = [0.0, 0.0, 1.0]
    pvs.Render(view)
    pvs.SaveScreenshot(os.path.join(FIG_DIR, "pv_09_curva_parabolica_presion_3d.png"), view, ImageResolution=[1920, 1080])
    print("[OK] pv_09_curva_parabolica_presion_3d.png")


def render_10_secondary_flow_outlet_bend():
    clear_all()
    view = make_view()
    reader = pvs.OpenFOAMReader(FileName=CASE_FINA)
    reader.MeshRegions = ["internalMesh", "patch/base_canal", "patch/paredes_canal"]
    reader.CellArrays = ["alpha.water", "U"]
    reader.UpdatePipeline(time=15.0)

    ext_int = pvs.ExtractBlock(Input=reader)
    ext_int.Selectors = ["/Root/internalMesh"]

    # Orthogonal slice at s = 112.5 m (X_c = 14.824, Y_c = 42.443, tangent ~ (-0.985, -0.175, 0))
    sl = pvs.Slice(Input=ext_int)
    sl.SliceType = "Plane"
    sl.SliceType.Origin = [14.824, 42.443, 1.6]
    sl.SliceType.Normal = [-0.985, -0.175, 0.0]

    cl = pvs.Clip(Input=sl)
    cl.ClipType = "Box"
    cl.ClipType.Position = [12.0, 40.0, 0.5]
    cl.ClipType.Length = [6.0, 5.0, 2.5]

    d_sl = pvs.Show(cl, view)
    d_sl.Representation = "Surface"
    pvs.ColorBy(d_sl, ("CELLS", "alpha.water"))
    lut = pvs.GetColorTransferFunction("alpha.water")
    apply_preset_safe(lut, ["Cool to Warm", "Viridis (matplotlib)"])
    lut.RescaleTransferFunction(0.0, 1.0)
    setup_colorbar(lut, view, "Fraccion alpha.water (-)")

    # Project in-plane secondary velocity: U_inplane = U - (U . t)*t
    c2p = pvs.CellDatatoPointData(Input=cl)
    calc = pvs.Calculator(Input=c2p)
    calc.ResultArrayName = "U_sec_vec"
    calc.Function = "U - (-0.985*U_X - 0.175*U_Y)*(-0.985*iHat - 0.175*jHat)"

    gl = pvs.Glyph(Input=calc, GlyphType="Arrow")
    gl.OrientationArray = ["POINTS", "U_sec_vec"]
    gl.ScaleArray = ["POINTS", "U_sec_vec"]
    gl.ScaleFactor = 0.12
    gl.MaximumNumberOfSamplePoints = 350
    gl.GlyphMode = "Uniform Spatial Distribution (Bounds Based)"
    d_gl = pvs.Show(gl, view)
    d_gl.Representation = "Surface"
    d_gl.DiffuseColor = [0.08, 0.08, 0.08]

    ext_base = pvs.ExtractBlock(Input=reader)
    ext_base.Selectors = ["/Root/boundary/base_canal"]
    d_base = pvs.Show(ext_base, view)
    d_base.Representation = "Surface"
    d_base.DiffuseColor = [0.60, 0.60, 0.62]
    d_base.Opacity = 0.5

    add_title(view, "Zona III-C: Corte Transversal en Curva Salida (s = 112.5 m) — Vortice Secundario de Dean y Sobreelevacion")
    view.CameraPosition = [10.0, 41.5, 2.1]
    view.CameraFocalPoint = [14.8, 42.45, 1.55]
    view.CameraViewUp = [0.0, 0.0, 1.0]
    pvs.Render(view)
    pvs.SaveScreenshot(os.path.join(FIG_DIR, "pv_10_flujo_secundario_curva_salida.png"), view, ImageResolution=[1920, 1080])
    print("[OK] pv_10_flujo_secundario_curva_salida.png")


def render_11_turbulence_k_poza():
    clear_all()
    view = make_view()
    reader = pvs.OpenFOAMReader(FileName=CASE_FINA)
    reader.MeshRegions = ["internalMesh", "patch/base_canal"]
    reader.CellArrays = ["alpha.water", "k"]
    reader.UpdatePipeline(time=15.0)

    ext_int = pvs.ExtractBlock(Input=reader)
    ext_int.Selectors = ["/Root/internalMesh"]

    sl = pvs.Slice(Input=ext_int)
    sl.SliceType = "Plane"
    sl.SliceType.Origin = [33.0, 36.15, 3.5]
    sl.SliceType.Normal = [0.397, 0.918, 0.0]

    cl = pvs.Clip(Input=sl)
    cl.ClipType = "Box"
    cl.ClipType.Position = [23.0, 28.0, 2.5]
    cl.ClipType.Length = [21.0, 15.0, 8.5]

    d_sl = pvs.Show(cl, view)
    d_sl.Representation = "Surface"
    pvs.ColorBy(d_sl, ("CELLS", "k"))
    lut = pvs.GetColorTransferFunction("k")
    apply_preset_safe(lut, ["Plasma (matplotlib)", "Inferno (matplotlib)", "Turbo"])
    lut.RescaleTransferFunction(0.0, 10.0)
    setup_colorbar(lut, view, "Energia cinetica turbulenta k (m2/s2)")

    c2p = pvs.CellDatatoPointData(Input=cl)
    cnt = pvs.Contour(Input=c2p)
    cnt.ContourBy = ["POINTS", "alpha.water"]
    cnt.Isosurfaces = [0.5]
    d_cnt = pvs.Show(cnt, view)
    d_cnt.Representation = "Surface"
    d_cnt.DiffuseColor = [1.0, 1.0, 1.0]
    d_cnt.LineWidth = 3.0

    ext_base = pvs.ExtractBlock(Input=reader)
    ext_base.Selectors = ["/Root/boundary/base_canal"]
    d_base = pvs.Show(ext_base, view)
    d_base.Representation = "Surface"
    d_base.DiffuseColor = [0.62, 0.62, 0.64]
    d_base.Opacity = 0.40

    add_title(view, "Zona II: Energia Cinetica Turbulenta k (m2/s2) y Nucleo Disipativo del Rodillo en Poza USBR Tipo II")
    view.CameraPosition = [39.5, 51.0, 6.2]
    view.CameraFocalPoint = [33.0, 36.15, 4.2]
    view.CameraViewUp = [0.0, 0.0, 1.0]
    pvs.Render(view)
    pvs.SaveScreenshot(os.path.join(FIG_DIR, "pv_11_turbulencia_k_poza_3d.png"), view, ImageResolution=[1920, 1080])
    print("[OK] pv_11_turbulencia_k_poza_3d.png")


def render_12_wall_pressure_outlet_bend():
    clear_all()
    view = make_view()
    reader = pvs.OpenFOAMReader(FileName=CASE_FINA)
    reader.MeshRegions = ["patch/base_canal", "patch/paredes_canal"]
    reader.CellArrays = ["p", "alpha.water"]
    reader.UpdatePipeline(time=15.0)

    ext_wall = pvs.ExtractBlock(Input=reader)
    ext_wall.Selectors = ["/Root/boundary/paredes_canal"]
    calc = pvs.Calculator(Input=ext_wall)
    calc.AttributeType = "Cell Data"
    calc.ResultArrayName = "p_kPa"
    calc.Function = "p/1000.0"

    d_wall = pvs.Show(calc, view)
    d_wall.Representation = "Surface"
    pvs.ColorBy(d_wall, ("CELLS", "p_kPa"))
    lut = pvs.GetColorTransferFunction("p_kPa")
    apply_preset_safe(lut, ["Cool to Warm", "Blue to Red Rainbow"])
    lut.RescaleTransferFunction(-5.0, 25.0)
    setup_colorbar(lut, view, "Presion en muro p (kPa)")

    ext_base = pvs.ExtractBlock(Input=reader)
    ext_base.Selectors = ["/Root/boundary/base_canal"]
    d_base = pvs.Show(ext_base, view)
    d_base.Representation = "Surface"
    d_base.DiffuseColor = [0.62, 0.62, 0.64]

    add_title(view, "Zona III-C: Presion Dinamica Centrifuga sobre el Muro Exterior de la Curva de Salida (t = 15 s, Q = 7.40 m3/s)")
    view.CameraPosition = [24.0, 26.0, 12.5]
    view.CameraFocalPoint = [13.5, 40.5, 1.8]
    view.CameraViewUp = [0.0, 0.0, 1.0]
    pvs.Render(view)
    pvs.SaveScreenshot(os.path.join(FIG_DIR, "pv_12_presion_muros_curva_salida.png"), view, ImageResolution=[1920, 1080])
    print("[OK] pv_12_presion_muros_curva_salida.png")


if __name__ == "__main__":
    print("=== Step 4 (/goal v2): Rendering 5 Additional Full-Structure ParaView Views ===")
    render_08_codo_superior()
    render_09_parabola_pressure()
    render_10_secondary_flow_outlet_bend()
    render_11_turbulence_k_poza()
    render_12_wall_pressure_outlet_bend()
    print("=== All 5 Additional ParaView Renders Completed ===")
