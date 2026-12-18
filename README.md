# Zona 3D — Sentinel-2 sobre relieve Copernicus

[![Abrir en Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Eliu0731/zona3D/blob/main/zona3d_colab.ipynb)

Cualquier lugar como **bloque 3D que se gira con el ratón**: la pasada de Sentinel-2 en color natural sobre el modelo de elevación Copernicus GLO-30, con pueblos, picos, montañas y ríos.

**Panel en Colab** (`zona3d_colab.ipynb`, sin GPU): eliges el recuadro escribiendo sus coordenadas o dibujándolo en el mapa, buscas las pasadas con su % de nubes dentro del recuadro, eliges capas y pulsas **Generar 3D** (`panel_zona3d.py`). El resultado es un HTML autónomo (`salidas_zona3d/…_3d.html`) que abre en cualquier navegador sin internet.

**En el visor:** arrastrar gira, la rueda acerca, clic derecho mueve. El cuadro «Ajustes» (se oculta con la ✕ o la tecla H y vuelve con «⚙ Ajustes») cambia la exageración del relieve, enciende o apaga pueblos, picos, montañas y ríos, gira solo, vuelve a la vista inicial y **guarda un JPG de la vista actual** (2,5× la resolución de la pantalla, con título, nombres, fecha y créditos).

```python
import zona3d
box = (-71.12, 18.93, -70.88, 19.11)                 # oeste, sur, este, norte
pasadas = zona3d.buscar_pasadas(box, dias=90)        # de la más reciente a la más vieja, con % de nubes
r = zona3d.generar(box, titulo="Pico Duarte", antetitulo="Cordillera Central / República Dominicana",
                   pasada=zona3d.mejor_pasada(pasadas), exageracion=1.5)
r["html"]
```

`mosaico=4` une las cuatro pasadas menos nubladas (mediana sin nubes por píxel), útil en la Cordillera Central.

## Fuentes
- **Sentinel-2 nivel 2A** (ESA), COG del bucket público `sentinel-cogs` (AWS Open Data). Las pasadas se listan por tesela MGRS; el % de nubes sale de la capa SCL (nube media, alta, cirros y sombra) dentro del recuadro.
- **Copernicus DEM GLO-30** (ESA / Airbus), bucket público `copernicus-dem-30m`. Modelo de superficie: incluye la vegetación.
- **Nombres:** GeoNames (RD y Haití) y OpenStreetMap (Overpass), con las correcciones de `correcciones_nombres.json`.

## Archivos
- `zona3d.py` — búsqueda de pasadas, lectura de imagen y relieve, nombres y armado del visor.
- `panel_zona3d.py` — panel de Colab (ipywidgets + mapa ipyleaflet para dibujar el recuadro).
- `visor_plantilla.html` — visor 3D (three.js).
- `visor3d_three.js` — three.js r160 empaquetado (licencia MIT, © three.js authors), incluido para que el visor funcione sin internet.
- `fuentes/` — Fira Sans (SIL Open Font License), reducida a los caracteres latinos.

## Límites
- Recuadro de 1 a 80 km de lado. Hasta 40 km la imagen va a 10 m; de 40 a 80 km, a 20 m.
- El relieve del visor se simplifica a ~640 puntos por lado (unos 40 m en un recuadro de 25 km).
- Los nombres dependen de GeoNames y OpenStreetMap: si no responden, el visor sale sin nombres. Cuando dos rótulos se enciman, el visor alarga la línea del pico o esconde el de menos prioridad (picos, luego pueblos, montañas y ríos); al girar vuelven a aparecer.

Créditos: @elisaurysuárez
