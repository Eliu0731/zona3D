# Zona 3D — Sentinel-2 sobre el relieve

[![Abrir en Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Eliu0731/zona3D/blob/main/zona3d_colab.ipynb)

Cualquier lugar como **bloque 3D que se gira con el ratón**: la pasada de Sentinel-2 en color natural sobre el **MDT de 15 m** (GEM-15) o Copernicus GLO-30, con pueblos, picos, montañas y ríos.

**Panel en Colab** (`zona3d_colab.ipynb`, sin GPU): eliges el recuadro escribiendo sus coordenadas o dibujándolo en el mapa, buscas las pasadas con su % de nubes dentro del recuadro, eliges capas y pulsas **Generar 3D** (`panel_zona3d.py`). El resultado es un HTML autónomo (`salidas_zona3d/…_3d.html`) que abre en cualquier navegador sin internet.

**En el visor:** arrastrar gira, la rueda acerca, clic derecho mueve.

En el panel también hay **Brillo de la imagen** y **Contraste** para ajustar la imagen sin volver a generarla.

**Efectos** (cada uno con su casilla en el panel del visor; los ajustes aparecen al encenderlo):
- **Sol según la hora:** deslizador de hora solar (5:30 a 18:30) que mueve el sol según la fecha de la imagen y la latitud del recuadro, con luz cálida al amanecer y al atardecer, y **sombras de las montañas**.
- **Niebla en los valles:** bruma que se mueve despacio en las partes bajas, con altura («Hasta») y densidad.
- **Mar de nubes:** tres capas de nubes que se desplazan, a la altura que elijas; las cumbres más altas asoman por encima.
- **Curvas de nivel:** del mismo relieve del bloque, cada 5 a 1000 m (se propone un intervalo según el desnivel), con curvas maestras cada cinco; oscuras o claras.
- **Agua corriendo en los ríos:** el agua fluye aguas abajo por los ríos de OpenStreetMap, con velocidad ajustable. Si el recuadro no trae trazos de ríos, la casilla queda apagada.
- **Vuelo automático:** la cámara da vueltas alrededor del bloque (una vuelta en 10 a 90 s). **Grabar video de una vuelta** guarda el vuelo con títulos, nombres y créditos, en MP4 si el navegador sabe (Chrome, Edge) o en WebM.

**Rutas de colores y su perfil:** en el panel de Colab, la sección «Rutas» lista las rutas de la carpeta `rutas/` que pasan por el recuadro y deja subir tus propios KML, KMZ, GPX o GeoJSON. Las marcadas van al 3D, y en el visor cada una tiene su casilla en «Rutas» para encenderla sobre el relieve con su color (rojo, amarillo y morado; si hay más, azul, naranja y blanco), con «Encender todas» y el grosor de la línea. **Perfil topográfico** abre una barra abajo con el gráfico de alturas contra distancia de la ruta escogida: largo, altura máxima y mínima, subida y bajada acumuladas (umbral de 5 m). Al pasar el ratón por el gráfico, un punto blanco marca ese lugar en el 3D. Las alturas del perfil salen del mismo modelo de elevación del bloque (no de las cotas del GPS), y si la ruta sale del recuadro se lee ese modelo en el tramo de afuera, así que el perfil es siempre de la ruta completa. La barra sale también en el JPG y en el video. La línea sigue el terreno y se esconde detrás de las montañas. Para verlas completas, usa el lugar «Pico Duarte y sus rutas» (49 × 29 km).

Los efectos y las rutas se ven también en «Guardar JPG de esta vista». El cuadro «Ajustes» (se oculta con la ✕ o la tecla H y vuelve con «⚙ Ajustes») cambia la exageración del relieve, enciende o apaga pueblos, picos, montañas y ríos, gira solo, vuelve a la vista inicial y **guarda un JPG de la vista actual** (2,5× la resolución de la pantalla, con título, nombres, fecha y créditos).

```python
import zona3d
box = (-71.12, 18.93, -70.88, 19.11)                 # oeste, sur, este, norte
pasadas = zona3d.buscar_pasadas(box, dias=90)        # de la más reciente a la más vieja, con % de nubes
r = zona3d.generar(box, titulo="Pico Duarte", antetitulo="Cordillera Central / República Dominicana",
                   pasada=zona3d.mejor_pasada(pasadas), exageracion=1.5,
                   rutas=zona3d.rutas_incluidas(box))          # o una lista de archivos: rutas=["mi_ruta.kml"]
r["html"]
```

**Fuente de la imagen** (en el panel, «Fuente»; en Python, `imagen=`):
- `sentinel2` (por defecto): eliges la pasada y su fecha, a 10 m.
- `esri`: **Esri World Imagery**, mosaico de alta resolución de varias fechas, casi siempre sin nubes. Se bajan sus teselas al nivel que llega a la resolución pedida («Resolución»: automática, 2,5, 5 o 10 m por píxel; la automática deja la imagen en unos 6000 píxeles por lado) y se pasan a la malla del bloque. El pie del visor dice «Imagen: Esri World Imagery (Esri, Maxar, Earthstar Geographics y la comunidad de usuarios de SIG)».
- `xyz`: otra fuente de teselas con permiso de uso (una ortofoto propia o un servicio con tu clave): `url_imagen="https://…/{z}/{x}/{y}.jpg"` y `credito_imagen="…"`, que va al pie.

Bing y Google no dejan bajar sus teselas sin una clave de su servicio, por eso no vienen como opción fija.

`mosaico=4` une las cuatro pasadas menos nubladas (mediana sin nubes por píxel), útil en la Cordillera Central.

**Relieve** (en el panel, «Relieve»; en Python, `relieve=`):
- `gem15` (por defecto): MDT de 15 m GEM-15 de Google, leído del bucket público (`gem15.py`). Es terreno sin vegetación.
- `drive`: tu `GEM15_DTM_15m_RD.tif` en Google Drive (el panel monta Drive y lo busca; `ruta_drive=` para dar la ruta).
- `cop30`: Copernicus GLO-30 de 30 m (modelo de superficie, con la vegetación).

Con el MDT de 15 m, lo que quede sin dato o fuera de sus celdas se rellena con Copernicus de 30 m, y el pie del visor dice qué parte salió de cada uno. «Detalle 3D» (`detalle=`) fija cuántos puntos por lado lleva el bloque: 640, 1024 (por defecto) o 1600.

## Fuentes
- **Sentinel-2 nivel 2A** (ESA), COG del bucket público `sentinel-cogs` (AWS Open Data). Las pasadas se listan por tesela MGRS; el % de nubes sale de la capa SCL (nube media, alta, cirros y sombra) dentro del recuadro. El color se ajusta solo con la tierra despejada (sin nubes, agua ni sombras) y se aclara hasta un brillo medio natural, con un hombro suave para que pueblos y nubes no se quemen.
- **MDT GEM-15** de 15 m (Google Research, CC BY 4.0), bucket público `climate-and-sustainability/gem-15`. Alturas ortométricas EGM96.
- **Copernicus DEM GLO-30** (ESA / Airbus), bucket público `copernicus-dem-30m`. Modelo de superficie: incluye la vegetación.
- **Nombres:** GeoNames (RD y Haití) y OpenStreetMap (Overpass), con las correcciones de `correcciones_nombres.json`. De ahí salen solo el nombre y el punto: la altura de cada pico se lee del relieve elegido (el punto más alto a menos de 500 m), nunca de GeoNames, de OpenStreetMap ni de la `cota` escrita en las correcciones.

- **Rutas al Pico Duarte** (`rutas/pico_duarte_rutas.geojson`), de Wikiloc: La Ciénaga – Pico Duarte – Sabaneta (juanfrias), Mata Grande – Pico Duarte – Ciénaga de Manabao (David Pineda) y Presa de Sabaneta – Pico Duarte – Mata Grande (Cristom). Simplificadas a unos 2,5 m.

## Archivos
- `gem15.py` — lectura de las celdas del MDT GEM-15 (el mismo de mapas_hojas_pergamino).
- `zona3d.py` — búsqueda de pasadas, lectura de imagen y relieve, nombres y armado del visor.
- `panel_zona3d.py` — panel de Colab (ipywidgets + mapa ipyleaflet para dibujar el recuadro).
- `visor_plantilla.html` — visor 3D (three.js).
- `visor3d_three.js` — three.js r160 empaquetado (licencia MIT, © three.js authors), incluido para que el visor funcione sin internet.
- `rutas/` — rutas que el panel ofrece cuando pasan por el recuadro (KML, KMZ, GPX o GeoJSON; basta con copiar otro archivo ahí).
- `fuentes/` — Fira Sans (SIL Open Font License), reducida a los caracteres latinos.

## Límites
- Recuadro de 1 a 80 km de lado. Hasta 40 km la imagen va a 10 m; de 40 a 80 km, a 20 m.
- El relieve del visor se simplifica a los puntos por lado de «Detalle 3D» (con 1024, unos 25 m en un recuadro de 25 km).
- Los nombres dependen de GeoNames y OpenStreetMap: si no responden, el visor sale sin nombres. Cuando dos rótulos se enciman, el visor alarga la línea del pico o esconde el de menos prioridad (picos, luego pueblos, montañas y ríos); al girar vuelven a aparecer.

Créditos: @elisaurysuárez
