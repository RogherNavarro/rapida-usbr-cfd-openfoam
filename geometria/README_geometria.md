# Geometría de Partida v3 (STL) — Rápida Hidráulica y Poza Disipadora USBR Tipo II

## Origen y Sistema de Coordenadas
* **Proyecto de referencia:** *Irrigación Millpo Tintay* — Plano Constructivo **OA-01** (`TRABAJO1/datos/canal_completo.dxf`).
* **Sistema de coordenadas locales OpenFOAM:** Traslación del sistema `Iber` (`Y_OF ≈ Y_Iber + 35.85 m`, `Z_OF = Z_Iber - 3628.178 m`), ubicando la solera de salida en $Z = 0.000\text{ m}$ y la solera de entrada en $Z = 32.053\text{ m}$ ($3{,}660.201\text{ m.s.n.m.}$ entrada / $3{,}631.203\text{ m.s.n.m.}$ poza USBR Tipo II).
* **Corrección geométrica v2/v3 respecto a la corrida inicial:** Se dividió `entrada_canal.stl` en **`entrada_agua.stl`** ($Z \in [32.0529, 32.9175]\text{ m}$, $y_0 = 0.8646\text{ m}$, $A = 1.7292\text{ m}^2$) y **`entrada_aire.stl`** ($Z \in [32.9175, 37.3529]\text{ m}$), eliminando el escape artificial del codo superior; además se elevaron `tapa_canal.stl`, `paredes_canal.stl` y `salida_canal.stl` **$+4.20\text{ m}$** ($+1.20\text{ m}$ en v2 y $+3.00\text{ m}$ en v3) para contener el resalto completo de $Q = 7.40\text{ m}^3/\text{s}$ manteniendo `tapa_canal` 100 % abierta a la atmósfera.

## Inventario de Superficies STL (`triSurface`)

| Archivo STL | Triángulos | Vértices | Tamaño (bytes) | Rango $X$ (m) | Rango $Y$ (m) | Rango $Z$ (m) | Parche OpenFOAM |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `base_canal.stl` | 1,549 | 1,152 | 77,534 | $[0.000, 118.590]$ | $[0.000, 43.640]$ | $[0.000, 32.053]$ | `base_canal` (`wall`) |
| `paredes_canal.stl` | 1,499 | 1,502 | 75,034 | $[-0.000, 118.590]$ | $[-0.000, 43.640]$ | $[0.000, 37.353]$ | `paredes_canal` (`wall`) |
| `tapa_canal.stl` | 744 | 746 | 37,284 | $[-0.000, 118.590]$ | $[0.000, 43.640]$ | $[5.000, 37.353]$ | `tapa_canal` (`patch`) |
| `entrada_agua.stl` | 2 | 4 | 184 | $[118.303, 118.590]$ | $[0.534, 2.513]$ | $[32.053, 32.917]$ | `entrada_agua` (`patch`) |
| `entrada_aire.stl` | 2 | 4 | 184 | $[118.303, 118.590]$ | $[0.534, 2.513]$ | $[32.917, 37.353]$ | `entrada_aire` (`patch`) |
| `salida_canal.stl` | 2 | 4 | 184 | $[-0.000, 0.939]$ | $[34.087, 35.852]$ | $[0.000, 5.000]$ | `salida_canal` (`patch`) |

* **Total de geometría superficial:** 3,798 triángulos formando una envolvente hermética verificada con VTK (`0` aristas abiertas / no-manifold) y `surfaceFeatureExtract` (`includedAngle 150°`).
