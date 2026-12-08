#!/usr/bin/env pvpython
# -*- coding: utf-8 -*-
"""
05_render_paraview_3d.py
Genera 7 renderizados 3D de alta resolucion (1920x1080) usando ParaView 6.2.0
a partir de Malla Fina (t=10.0 s).

Uso:
  "C:\\Program Files\\ParaView 6.2.0\\bin\\pvpython.exe" --force-offscreen-rendering 05_render_paraview_3d.py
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


def render_01_overview():
    clear_all()
    view = make_view()
    reader = pvs.OpenFOAMReader(FileName=CASE_FINA)
    reader.MeshRegions = ["patch/base_canal", "patch/paredes_canal", "patch/entrada_agua", "patch/entrada_aire", "patch/salida_canal"]
    reader.CellArrays = ["alpha.water", "U", "p"]
    reader.UpdatePipeline(time=15.0)

    ext_base = pvs.ExtractBlock(Input=reader)
    ext_base.Selectors = ["/Root/boundary/base_canal"]
    calc = pvs.Calculator(Input=ext_base)
    calc.ResultArrayName = "Elevacion_Z"
    calc.Function = "coordsZ"

    d_base = pvs.Show(calc, view)
    d_base.Representation = "Surface With Edges"
    d_base.EdgeColor = [0.22, 0.22, 0.22]
    d_base.LineWidth = 0.5
    pvs.ColorBy(d_base, ("POINTS", "Elevacion_Z"))
    lut = pvs.GetColorTransferFunction("Elevacion_Z")
    apply_preset_safe(lut, ["Viridis (matplotlib)", "Cool to Warm"])
    lut.RescaleTransferFunction(0.0, 32.5)
    setup_colorbar(lut, view, "Cota Z local (m)")

    ext_wall = pvs.ExtractBlock(Input=reader)
    ext_wall.Selectors = ["/Root/boundary/paredes_canal"]
    d_wall = pvs.Show(ext_wall, view)
    d_wall.Representation = "Surface"
    d_wall.DiffuseColor = [0.65, 0.72, 0.78]
    d_wall.Opacity = 0.35

    add_title(view, "Dominio 3D Completo y Malla Fina v3 (1,874,394 celdas, Q = 7.40 m3/s) — Rapida y Poza USBR Tipo II")
    view.CameraPosition = [110.0, 140.0, 95.0]
    view.CameraFocalPoint = [58.0, 21.0, 15.0]
    view.CameraViewUp = [0.0, 0.0, 1.0]
    pvs.Render(view)
    pvs.SaveScreenshot(os.path.join(FIG_DIR, "pv_01_dominio_y_malla_general.png"), view, ImageResolution=[1920, 1080])
    print("[OK] pv_01_dominio_y_malla_general.png")


def render_02_mesh_zoom_poza():
    clear_all()
    view = make_view()
    reader = pvs.OpenFOAMReader(FileName=CASE_FINA)
    reader.MeshRegions = ["patch/base_canal", "patch/paredes_canal"]
    reader.CellArrays = ["alpha.water"]
    reader.UpdatePipeline(time=15.0)

    ext_base = pvs.ExtractBlock(Input=reader)
    ext_base.Selectors = ["/Root/boundary/base_canal"]
    calc = pvs.Calculator(Input=ext_base)
    calc.ResultArrayName = "Elevacion_Z"
    calc.Function = "coordsZ"

    d_base = pvs.Show(calc, view)
    d_base.Representation = "Surface With Edges"
    d_base.EdgeColor = [0.08, 0.08, 0.08]
    d_base.LineWidth = 0.8
    pvs.ColorBy(d_base, ("POINTS", "Elevacion_Z"))
    lut = pvs.GetColorTransferFunction("Elevacion_Z")
    apply_preset_safe(lut, ["Cool to Warm", "Viridis (matplotlib)"])
    lut.RescaleTransferFunction(3.0, 5.5)
    setup_colorbar(lut, view, "Cota Z (m)")

    ext_wall = pvs.ExtractBlock(Input=reader)
    ext_wall.Selectors = ["/Root/boundary/paredes_canal"]
    d_wall = pvs.Show(ext_wall, view)
    d_wall.Representation = "Surface"
    d_wall.DiffuseColor = [0.70, 0.75, 0.80]
    d_wall.Opacity = 0.22

    add_title(view, "Detalle de Malla Fina (Nivel 4 = 3.12 cm) en 12 Bloques Detalle 'B' y Umbral Dentado Detalle 'A'")
    view.CameraPosition = [39.0, 48.0, 11.0]
    view.CameraFocalPoint = [32.5, 36.2, 3.5]
    view.CameraViewUp = [0.0, 0.0, 1.0]
    pvs.Render(view)
    pvs.SaveScreenshot(os.path.join(FIG_DIR, "pv_02_malla_zoom_poza_dados.png"), view, ImageResolution=[1920, 1080])
    print("[OK] pv_02_malla_zoom_poza_dados.png")


def render_03_free_surface_poza():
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

    d_iso = pvs.Show(iso, view)
    d_iso.Representation = "Surface"
    pvs.ColorBy(d_iso, ("POINTS", "U", "Magnitude"))
    lut = pvs.GetColorTransferFunction("U")
    apply_preset_safe(lut, ["Turbo", "Jet", "Cool to Warm"])
    lut.RescaleTransferFunction(0.0, 20.0)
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
    d_wall.Opacity = 0.25

    add_title(view, "Superficie Libre 3D (alpha.water = 0.5) en la Poza USBR Tipo II — Resalto Parcial (t = 15 s, Q = 7.40 m3/s)")
    view.CameraPosition = [41.5, 52.5, 13.0]
    view.CameraFocalPoint = [32.0, 36.2, 5.2]
    view.CameraViewUp = [0.0, 0.0, 1.0]
    pvs.Render(view)
    pvs.SaveScreenshot(os.path.join(FIG_DIR, "pv_03_superficie_libre_alpha_3d.png"), view, ImageResolution=[1920, 1080])
    print("[OK] pv_03_superficie_libre_alpha_3d.png")


def render_04_slice_longitudinal():
    clear_all()
    view = make_view()
    reader = pvs.OpenFOAMReader(FileName=CASE_FINA)
    reader.MeshRegions = ["internalMesh", "patch/base_canal"]
    reader.CellArrays = ["alpha.water", "U"]
    reader.UpdatePipeline(time=15.0)

    ext_int = pvs.ExtractBlock(Input=reader)
    ext_int.Selectors = ["/Root/internalMesh"]

    sl = pvs.Slice(Input=ext_int)
    sl.SliceType = "Plane"
    sl.SliceType.Origin = [33.0, 36.15, 3.5]
    sl.SliceType.Normal = [0.397, 0.918, 0.0]

    cl1 = pvs.Clip(Input=sl)
    cl1.ClipType = "Box"
    cl1.ClipType.Position = [23.0, 28.0, 2.5]
    cl1.ClipType.Length = [21.0, 15.0, 8.5]

    d_sl = pvs.Show(cl1, view)
    d_sl.Representation = "Surface"
    pvs.ColorBy(d_sl, ("CELLS", "U", "Magnitude"))
    lut = pvs.GetColorTransferFunction("U")
    apply_preset_safe(lut, ["Turbo", "Jet", "Cool to Warm"])
    lut.RescaleTransferFunction(0.0, 22.0)
    setup_colorbar(lut, view, "Velocidad |U| (m/s)")

    c2p = pvs.CellDatatoPointData(Input=cl1)
    cnt = pvs.Contour(Input=c2p)
    cnt.ContourBy = ["POINTS", "alpha.water"]
    cnt.Isosurfaces = [0.5]
    d_cnt = pvs.Show(cnt, view)
    d_cnt.Representation = "Surface"
    d_cnt.DiffuseColor = [1.0, 1.0, 1.0]
    d_cnt.LineWidth = 3.5

    ext_base = pvs.ExtractBlock(Input=reader)
    ext_base.Selectors = ["/Root/boundary/base_canal"]
    d_base = pvs.Show(ext_base, view)
    d_base.Representation = "Surface"
    d_base.DiffuseColor = [0.62, 0.62, 0.64]
    d_base.Opacity = 0.40

    add_title(view, "Corte Longitudinal por el Eje de la Poza USBR Tipo II: Velocidad |U| y Linea alpha.water = 0.5")
    view.CameraPosition = [39.5, 51.0, 6.2]
    view.CameraFocalPoint = [33.0, 36.15, 4.2]
    view.CameraViewUp = [0.0, 0.0, 1.0]
    pvs.Render(view)
    pvs.SaveScreenshot(os.path.join(FIG_DIR, "pv_04_corte_longitudinal_poza_U_alpha.png"), view, ImageResolution=[1920, 1080])
    print("[OK] pv_04_corte_longitudinal_poza_U_alpha.png")


def render_05_pressure_poza():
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
    lut.RescaleTransferFunction(-25.0, 50.0)
    setup_colorbar(lut, view, "Presion manometrica p (kPa)")

    ext_wall = pvs.ExtractBlock(Input=reader)
    ext_wall.Selectors = ["/Root/boundary/paredes_canal"]
    d_wall = pvs.Show(ext_wall, view)
    d_wall.Representation = "Surface"
    d_wall.DiffuseColor = [0.72, 0.78, 0.84]
    d_wall.Opacity = 0.18

    add_title(view, "Presion Dinamica No Hidrostatica sobre Bloques Detalle 'B' y Umbral Detalle 'A' (t = 15 s, Q = 7.40 m3/s)")
    view.CameraPosition = [39.8, 45.2, 8.8]
    view.CameraFocalPoint = [33.5, 35.8, 3.2]
    view.CameraViewUp = [0.0, 0.0, 1.0]
    pvs.Render(view)
    pvs.SaveScreenshot(os.path.join(FIG_DIR, "pv_05_campo_presion_poza_dados.png"), view, ImageResolution=[1920, 1080])
    print("[OK] pv_05_campo_presion_poza_dados.png")


def render_06_streamlines_poza():
    clear_all()
    view = make_view()
    reader = pvs.OpenFOAMReader(FileName=CASE_FINA)
    reader.MeshRegions = ["internalMesh", "patch/base_canal", "patch/paredes_canal"]
    reader.CellArrays = ["U", "alpha.water"]
    reader.UpdatePipeline(time=15.0)

    ext_int = pvs.ExtractBlock(Input=reader)
    ext_int.Selectors = ["/Root/internalMesh"]
    c2p = pvs.CellDatatoPointData(Input=ext_int)

    st1 = pvs.StreamTracer(Input=c2p, SeedType="Line")
    st1.Vectors = ["POINTS", "U"]
    st1.IntegrationDirection = "BOTH"
    st1.MaximumStreamlineLength = 25.0
    st1.SeedType.Point1 = [38.2, 32.6, 3.25]
    st1.SeedType.Point2 = [37.0, 35.4, 3.45]
    st1.SeedType.Resolution = 35

    st2 = pvs.StreamTracer(Input=c2p, SeedType="Line")
    st2.Vectors = ["POINTS", "U"]
    st2.IntegrationDirection = "BOTH"
    st2.MaximumStreamlineLength = 22.0
    st2.SeedType.Point1 = [32.0, 35.0, 3.30]
    st2.SeedType.Point2 = [31.0, 37.8, 3.90]
    st2.SeedType.Resolution = 30

    for st, show_bar in [(st1, True), (st2, False)]:
        tube = pvs.Tube(Input=st)
        tube.Radius = 0.035
        d_st = pvs.Show(tube, view)
        d_st.Representation = "Surface"
        pvs.ColorBy(d_st, ("POINTS", "U", "Magnitude"))
        lut = pvs.GetColorTransferFunction("U")
        apply_preset_safe(lut, ["Turbo", "Jet", "Cool to Warm"])
        lut.RescaleTransferFunction(0.0, 20.0)
        if show_bar:
            setup_colorbar(lut, view, "Velocidad |U| (m/s)")

    ext_base = pvs.ExtractBlock(Input=reader)
    ext_base.Selectors = ["/Root/boundary/base_canal"]
    d_base = pvs.Show(ext_base, view)
    d_base.Representation = "Surface"
    d_base.DiffuseColor = [0.60, 0.60, 0.62]
    d_base.Opacity = 0.85

    ext_wall = pvs.ExtractBlock(Input=reader)
    ext_wall.Selectors = ["/Root/boundary/paredes_canal"]
    d_wall = pvs.Show(ext_wall, view)
    d_wall.Representation = "Surface"
    d_wall.DiffuseColor = [0.72, 0.78, 0.84]
    d_wall.Opacity = 0.18

    add_title(view, "Trayectorias y Vortices 3D en la Poza USBR Tipo II — Separacion en Dados y Rodillo Recirculante")
    view.CameraPosition = [39.5, 48.0, 10.2]
    view.CameraFocalPoint = [32.5, 36.2, 3.6]
    view.CameraViewUp = [0.0, 0.0, 1.0]
    pvs.Render(view)
    pvs.SaveScreenshot(os.path.join(FIG_DIR, "pv_06_lineas_corriente_vortices_poza.png"), view, ImageResolution=[1920, 1080])
    print("[OK] pv_06_lineas_corriente_vortices_poza.png")


def render_07_outlet_curve_overtopping():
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

    d_iso = pvs.Show(iso, view)
    d_iso.Representation = "Surface"
    pvs.ColorBy(d_iso, ("POINTS", "U", "Magnitude"))
    lut = pvs.GetColorTransferFunction("U")
    apply_preset_safe(lut, ["Turbo", "Jet", "Cool to Warm"])
    lut.RescaleTransferFunction(0.0, 14.0)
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
    d_wall.DiffuseColor = [0.70, 0.76, 0.82]
    d_wall.Opacity = 0.35

    add_title(view, "Curva Horizontal de Salida (X = 10-25 m): Sobreelevacion Centrifuga y Flujo Contenido en v3 (Q = 7.40 m3/s)")
    view.CameraPosition = [24.0, 27.0, 12.0]
    view.CameraFocalPoint = [13.5, 40.5, 1.5]
    view.CameraViewUp = [0.0, 0.0, 1.0]
    pvs.Render(view)
    pvs.SaveScreenshot(os.path.join(FIG_DIR, "pv_07_curva_salida_desborde_3d.png"), view, ImageResolution=[1920, 1080])
    print("[OK] pv_07_curva_salida_desborde_3d.png")


if __name__ == "__main__":
    print("=== Step 6: Rendering 3D ParaView Visualizations (Polished) ===")
    render_01_overview()
    render_02_mesh_zoom_poza()
    render_03_free_surface_poza()
    render_04_slice_longitudinal()
    render_05_pressure_poza()
    render_06_streamlines_poza()
    render_07_outlet_curve_overtopping()
    print("=== All 7 ParaView 3D Renders Completed ===")
