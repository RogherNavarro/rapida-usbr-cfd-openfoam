# Simulación 3D con OpenFOAM — Rápida y poza disipadora USBR tipo II (Irrigación Millpo Tintay)

Repositorio reproducible del análisis hidrodinámico tridimensional en **OpenFOAM ESI v2512** (`interFoam`, VOF/MULES, turbulencia RANS $k\text{–}\omega$ SST) de la rápida hidráulica de $128.67\text{ m}$ y estanque amortiguador USBR tipo II del proyecto *Irrigación Millpo Tintay* (Plano OA-01, $Q = 7.40\text{ m}^3/\text{s}$, $3{,}631.2\text{ m.s.n.m.}$).

**Autores:** Rogher Jesus Navarro Aliaga, Edison Palomino Huamani y Dayco Ñahui Atao  
**Institución:** Escuela de Posgrado, Universidad Nacional de San Cristóbal de Huamanga (UNSCH), Ayacucho, Perú  
**Curso:** Flujo en superficie libre — Docente: MSc. Ing. Iván Arturo Ayala Bizarro

## Estructura del repositorio

```text
rapida-usbr-cfd-openfoam/
├── caso/          # Diccionarios OpenFOAM v3 (0.orig/, constant/, system/, Allmesh, Allrun, mallas_refinamiento/)
├── geometria/     # 6 archivos STL herméticos (3,798 triángulos) + notas geométricas
├── codigo/        # Scripts Python / pvpython (01–10) para extracción, GCI, FFT, gráficas y renders 3D
├── resultados/    # Tablas consolidadas (.csv y .json) de checkMesh, balance de masa, 136 cortes y sondas
└── figuras/       # Figuras de verificación (V1–V4), análisis cuantitativo y vistas 3D ParaView
```

## Mallas verificadas (`v3`)

| Malla | Celdas | No ortogonalidad máx. | Asimetría máx. | Estado `checkMesh` | Tiempo físico |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Gruesa (`M3`) | 286,924 | $59.37^\circ$ | $3.4409$ | `Mesh OK` (0 fallos) | $0 \to 20\text{ s}$ |
| Media (`M2`) | 497,693 | $59.37^\circ$ | $3.4402$ | `Mesh OK` (0 fallos) | $0 \to 15\text{ s}$ |
| Fina (`M1`) | 1,874,394 | $59.37^\circ$ | $3.4403$ | `Mesh OK` (0 fallos) | $0 \to 15\text{ s}$ |

## Ejecución rápida (OpenFOAM ESI v2512)

```bash
cd caso/
./Allmesh
./Allrun
```

Los campos binarios 3D reconstruidos completos ($\sim 23\text{ GiB}$ en archivo `.tar.zst`) se almacenan por separado en Google Drive para mantener este repositorio ligero y reproducible.
