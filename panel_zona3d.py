"""Panel interactivo (ipywidgets) para Colab: eliges un recuadro (coordenadas o dibujándolo en el mapa), buscas las
pasadas de Sentinel-2 con su % de nubes, eliges capas de nombres y generas el bloque 3D que se gira con el ratón.

    import panel_zona3d as pz
    pz.mostrar()
"""
import glob, html, math, os, threading, traceback

# Lugares de ejemplo: (oeste, sur, este, norte). Se pueden cambiar a mano en el panel.
LUGARES = [
    ("Pico Duarte", "Cordillera Central / República Dominicana", (-71.12, 18.93, -70.88, 19.11)),
    ("Pico Duarte y sus rutas", "Cordillera Central / República Dominicana", (-71.31, 18.965, -70.845, 19.225)),
    ("Valle de Constanza", "Cordillera Central / República Dominicana", (-70.86, 18.84, -70.64, 19.00)),
    ("Jarabacoa", "Cordillera Central / República Dominicana", (-70.76, 19.05, -70.54, 19.21)),
    ("Valle Nuevo", "Cordillera Central / República Dominicana", (-70.72, 18.63, -70.50, 18.80)),
    ("Loma del Toro", "Sierra de Bahoruco / República Dominicana", (-71.84, 18.20, -71.60, 18.38)),
    ("Lago Enriquillo", "Hoya de Enriquillo / República Dominicana", (-71.86, 18.40, -71.46, 18.62)),
    ("Pico Diego de Ocampo", "Cordillera Septentrional / República Dominicana", (-70.90, 19.52, -70.68, 19.68)),
]
OTRO = "Otro lugar (coordenadas o dibujo)"
PUERTO = 8765


def _servir(carpeta):
    """Sirve la carpeta de salidas por HTTP dentro de Colab para ver el visor en un marco o en otra pestaña.
    El servidor se guarda en `sys` para que sobreviva a importlib.reload y a volver a correr la celda; si el puerto
    está ocupado (p. ej. por un servidor de una versión anterior), usa el siguiente libre."""
    import functools, http.server, socketserver, sys
    carpeta = os.path.abspath(carpeta)
    reg = getattr(sys, "_zona3d_servidor", None)
    if reg and reg.get("carpeta") == carpeta: return reg["puerto"]
    if reg:
        try: reg["srv"].shutdown(); reg["srv"].server_close()
        except Exception: pass

    class Manejador(http.server.SimpleHTTPRequestHandler):
        def log_message(self, *a, **k): pass

    class Servidor(socketserver.ThreadingTCPServer):
        allow_reuse_address = True
        daemon_threads = True

    h = functools.partial(Manejador, directory=carpeta)
    srv = None
    for p in [PUERTO] + list(range(PUERTO + 1, PUERTO + 30)) + [0]:
        try: srv = Servidor(("", p), h); break
        except OSError: continue
    if srv is None: raise OSError("No encontré un puerto libre para el visor")
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    sys._zona3d_servidor = dict(srv=srv, carpeta=carpeta, puerto=srv.server_address[1])
    return srv.server_address[1]


def _en_colab():
    try:
        import google.colab  # noqa: F401
        return True
    except ImportError:
        return False


def mostrar(carpeta="salidas_zona3d"):
    import importlib
    import ipywidgets as W
    from IPython.display import display, HTML
    import zona3d
    importlib.reload(zona3d)                                        # usa la versión recién descargada
    colab = _en_colab()
    if colab:
        try:
            from google.colab import output
            output.enable_custom_widget_manager()                   # para el mapa (ipyleaflet)
        except Exception: pass
    est = {"description_width": "120px"}
    lay = W.Layout(width="440px")

    # ---------------- lugar
    lugar = W.Dropdown(options=[l[0] for l in LUGARES] + [OTRO], value=LUGARES[0][0], description="Lugar", style=est, layout=lay)
    oeste = W.FloatText(description="Oeste (lon)", style=est, layout=W.Layout(width="215px"), step=0.01)
    este = W.FloatText(description="Este (lon)", style=est, layout=W.Layout(width="215px"), step=0.01)
    sur = W.FloatText(description="Sur (lat)", style=est, layout=W.Layout(width="215px"), step=0.01)
    norte = W.FloatText(description="Norte (lat)", style=est, layout=W.Layout(width="215px"), step=0.01)
    tam = W.HTML()
    titulo = W.Text(description="Título", style=est, layout=lay)
    ante = W.Text(description="Antetítulo", style=est, layout=lay)
    ayuda_box = W.HTML("<small>Recuadro en grados decimales (oeste y sur negativos en RD). Máximo 80 km de lado. "
                       "También puedes dibujarlo en el mapa con el botón del cuadrado.</small>")

    # ---------------- mapa para dibujar el recuadro
    mapa, rect, dibujo = None, None, None
    try:
        import ipyleaflet as L
        mapa = L.Map(center=(19.0, -70.7), zoom=8, scroll_wheel_zoom=True, layout=W.Layout(width="100%", height="420px"))
        try:
            mapa.add(L.basemap_to_tiles(L.basemaps.Esri.WorldImagery)); mapa.add(L.basemap_to_tiles(L.basemaps.OpenTopoMap))
            mapa.add(L.LayersControl(position="topright"))
        except Exception: pass
        rect = L.Rectangle(bounds=((18.93, -71.12), (19.11, -70.88)), color="#ffcc00", fill_opacity=0.08, weight=2)
        mapa.add(rect)
        dibujo = L.DrawControl(rectangle={"shapeOptions": {"color": "#ffcc00", "fillOpacity": 0.08}}, polygon={}, polyline={}, circlemarker={}, circle={}, marker={})
        mapa.add(dibujo)
    except Exception as e:
        mapa = W.HTML(f"<small>(Sin mapa para dibujar: {html.escape(type(e).__name__)}. Escribe las coordenadas.)</small>")

    bloqueo = {"si": False}

    def km():
        lat = (sur.value + norte.value) / 2
        return (este.value - oeste.value) * 111.32 * math.cos(math.radians(lat)), (norte.value - sur.value) * 110.57

    def al_cambiar_box(_=None):
        a, b = km()
        ok = 1 <= min(a, b) and max(a, b) <= zona3d.MAX_LADO_KM and este.value > oeste.value and norte.value > sur.value
        tam.value = f"<b>{a:.1f} × {b:.1f} km</b>" + ("" if ok else " <span style='color:#c0392b'>· revisa el recuadro (1 a 80 km de lado)</span>")
        if rect is not None and not bloqueo["si"]:
            rect.bounds = ((sur.value, oeste.value), (norte.value, este.value))
        pas.options = []; pas_txt.value = "<small>Pulsa «Buscar pasadas» para este recuadro.</small>"
        if ok: poner_rutas()

    def poner_box(b, mover=True):
        bloqueo["si"] = True
        oeste.value, sur.value, este.value, norte.value = [round(v, 5) for v in b]
        bloqueo["si"] = False
        al_cambiar_box()
        if mover and hasattr(mapa, "fit_bounds"):
            try: mapa.fit_bounds(((b[1], b[0]), (b[3], b[2])))
            except Exception: pass

    def al_lugar(_=None):
        for nom, an, b in LUGARES:
            if nom == lugar.value:
                titulo.value, ante.value = nom, an; poner_box(b); return

    if dibujo is not None:
        def al_dibujar(target, action, geo_json):
            if action != "created": return
            c = geo_json["geometry"]["coordinates"][0]
            lo = [p[0] for p in c]; la = [p[1] for p in c]
            dibujo.clear()
            bloqueo["si"] = True; lugar.value = OTRO; bloqueo["si"] = False
            if not titulo.value or titulo.value in [l[0] for l in LUGARES]: titulo.value = ""
            poner_box((min(lo), min(la), max(lo), max(la)), mover=False)
        dibujo.on_draw(al_dibujar)

    for w in (oeste, este, sur, norte): w.observe(al_cambiar_box, names="value")
    lugar.observe(lambda ch: None if bloqueo["si"] else al_lugar(), names="value")

    # ---------------- imagen
    fuente = W.Dropdown(options=[("Sentinel-2 · eliges la pasada y la fecha (10 m)", "sentinel2"),
                                 ("Esri World Imagery · alta resolución, sin nubes", "esri"),
                                 ("Otra fuente de teselas (URL XYZ)", "xyz")], value="sentinel2", description="Fuente", style=est, layout=W.Layout(width="560px"))
    url_xyz = W.Text(description="URL de teselas", placeholder="https://…/{z}/{x}/{y}.jpg", style=est, layout=W.Layout(width="560px"))
    cred_xyz = W.Text(description="Crédito", placeholder="p. ej. Ortofoto 2023 de …", style=est, layout=W.Layout(width="560px"))
    res_tes = W.Dropdown(options=[("automática (según el tamaño del recuadro)", 0), ("2,5 m por píxel", 2.5), ("5 m por píxel", 5), ("10 m por píxel", 10)],
                         value=0, description="Resolución", style=est, layout=lay)
    fuente_txt = W.HTML()
    dias = W.IntSlider(value=90, min=15, max=365, step=15, description="Buscar atrás", style=est, layout=lay, readout_format="d")
    dias_txt = W.HTML("<small>días</small>")
    b_buscar = W.Button(description="Buscar pasadas", icon="search", layout=W.Layout(width="200px"))
    pas = W.Dropdown(options=[], description="Pasada", style=est, layout=W.Layout(width="560px"))
    pas_txt = W.HTML("<small>Pulsa «Buscar pasadas» para este recuadro.</small>")
    modo = W.ToggleButtons(options=[("Una pasada", "una"), ("Mosaico sin nubes", "mosaico")], value="una", description="Imagen", style=est)
    n_mos = W.IntSlider(value=4, min=2, max=8, description="Pasadas a unir", style=est, layout=lay)
    estado_busqueda = {"pasadas": None}
    caja_s2 = W.VBox()
    caja_tes = W.VBox()

    def al_fuente(_=None):
        s2 = fuente.value == "sentinel2"
        caja_s2.layout.display = "" if s2 else "none"
        caja_tes.layout.display = "none" if s2 else ""
        url_xyz.layout.display = cred_xyz.layout.display = "" if fuente.value == "xyz" else "none"
        fuente_txt.value = ("" if s2 else
            "<small>Esri World Imagery es un mosaico de imágenes de alta resolución de varias fechas, casi siempre sin nubes; "
            "el crédito va en el pie del visor. Bing y Google no dejan bajar sus teselas sin una clave de su servicio: "
            "si tienes una URL con permiso (o una ortofoto propia), ponla en «Otra fuente de teselas».</small>")
    fuente.observe(al_fuente, names="value")

    def buscar(_=None):
        b_buscar.disabled = True; pas.options = []; barra.value = 0; barra.bar_style = "info"
        try:
            box = (oeste.value, sur.value, este.value, norte.value)
            ps = zona3d.buscar_pasadas(box, dias=dias.value, progreso=lambda f, t: _prog(f, t))
            estado_busqueda["pasadas"] = ps
            if not ps:
                pas_txt.value = "<span style='color:#c0392b'>No hay pasadas en esas fechas. Sube «Buscar atrás».</span>"; return
            m = zona3d.mejor_pasada(ps)
            pas.options = [(("★ " if p is m else "") + zona3d.texto_pasada(p), i) for i, p in enumerate(ps)]
            pas.value = ps.index(m)
            limpias = [p for p in ps if p["nubes"] <= 1 and p["datos"] >= 98]
            pas_txt.value = (f"<small>{len(ps)} pasadas; ★ = la más reciente sin nubes.</small>" if limpias else
                             f"<small>{len(ps)} pasadas y ninguna sin nubes en todo el recuadro; ★ = la menos nublada. "
                             "Prueba «Mosaico sin nubes».</small>")
            _prog(1, "pasadas listas"); barra.bar_style = "success"
        except Exception as e:
            barra.bar_style = "danger"; pas_txt.value = f"<span style='color:#c0392b'>Error al buscar: {html.escape(repr(e)[:200])}</span>"
        finally:
            b_buscar.disabled = False
    b_buscar.on_click(buscar)

    # ---------------- relieve, nombres y color
    relieve = W.Dropdown(options=[("MDT 15 m · GEM-15 de Google (automático)", "gem15"),
                                  ("MDT 15 m · mi archivo en Drive (GEM15_DTM_15m_RD.tif)", "drive"),
                                  ("Copernicus GLO-30 (30 m)", "cop30")], value="gem15", description="Relieve", style=est, layout=lay)
    relieve_txt = W.HTML("<small>Con el MDT de 15 m, lo que quede fuera de su cobertura se rellena con Copernicus de 30 m.</small>")
    detalle = W.Dropdown(options=[("normal · 640 puntos por lado (más liviano)", 640), ("alto · 1024 puntos por lado", 1024),
                                  ("máximo · 1600 puntos por lado (pesado)", 1600)], value=1024, description="Detalle 3D", style=est, layout=lay)
    exag = W.FloatSlider(value=1.5, min=1.0, max=4.0, step=0.1, description="Exageración", style=est, layout=lay, readout_format=".1f")
    capas = {k: W.Checkbox(value=True, description=t, indent=False, layout=W.Layout(width="110px"))
             for k, t in (("pueblos", "Pueblos"), ("picos", "Picos"), ("montanas", "Montañas"), ("rios", "Ríos"))}
    max_nom = W.IntSlider(value=10, min=3, max=30, description="Nombres por capa", style=est, layout=lay)
    gamma = W.FloatSlider(value=0.85, min=0.5, max=1.3, step=0.05, description="Brillo (gamma)", style=est, layout=lay)
    satur = W.FloatSlider(value=1.0, min=0.6, max=1.6, step=0.05, description="Saturación", style=est, layout=lay)
    color_box = W.Accordion(children=[W.VBox([gamma, satur, W.HTML("<small>Gamma menor = más claro.</small>")])])
    color_box.set_title(0, "Color de la imagen (avanzado)"); color_box.selected_index = None

    # ---------------- rutas (las del repositorio que pasan por el recuadro y las que subas)
    caja_rutas = W.VBox()
    subidas = {}                                                       # nombre de archivo -> lista de rutas
    sube = W.FileUpload(accept=".kml,.kmz,.gpx,.geojson,.json", multiple=True, description="Subir KML / GPX")
    rutas_txt = W.HTML()
    marcas = {}

    def poner_rutas():
        box = (oeste.value, sur.value, este.value, norte.value)
        try: inc = zona3d.rutas_incluidas(box)
        except Exception: inc = []
        lista = [(r, "") for r in inc] + [(r, f) for f, rs in subidas.items() for r in rs
                                          if any(box[0] <= lo <= box[2] and box[1] <= la <= box[3] for p in r["partes"] for lo, la in p)]
        viejas = {k: c.value for k, c in marcas.items()}
        marcas.clear(); filas = []
        for r, f in lista:
            k = (r["nombre"], f)
            c = W.Checkbox(value=viejas.get(k, True), description=r["nombre"] + (f"  ({f})" if f else ""), indent=False, layout=W.Layout(width="560px"))
            c._ruta = r; marcas[k] = c; filas.append(c)
        caja_rutas.children = filas
        fuera = [f for f, rs in subidas.items() if not any(m._ruta in rs for m in marcas.values())]
        rutas_txt.value = ("<small>Las rutas marcadas van en el 3D; ahí las enciendes en rojo desde «Rutas» en el panel de ajustes.</small>"
                           if filas else "<small>Ninguna ruta pasa por este recuadro. Puedes subir un KML o GPX.</small>") + \
                          (f"<br><small style='color:#c0392b'>Fuera del recuadro: {html.escape(', '.join(fuera))}</small>" if fuera else "")

    def al_subir(ch):
        v = sube.value
        archivos = [(n, d["content"]) for n, d in v.items()] if isinstance(v, dict) else [(d["name"], d["content"]) for d in v]
        for n, contenido in archivos:
            try: subidas[n] = zona3d.leer_rutas(bytes(contenido), nombre=n)
            except Exception as e: rutas_txt.value = f"<span style='color:#c0392b'>No pude leer {html.escape(n)}: {html.escape(str(e)[:150])}</span>"; continue
        poner_rutas()
    sube.observe(al_subir, names="value")

    # ---------------- generar
    b_gen = W.Button(description="Generar 3D", button_style="primary", icon="cube", layout=W.Layout(width="200px", height="38px"))
    barra = W.FloatProgress(value=0, min=0, max=1, layout=W.Layout(width="440px"))
    txt = W.HTML()
    salida = W.Output()

    def _prog(f, t):
        barra.value = max(0.0, min(1.0, f)); txt.value = f"<small>{html.escape(t)}</small>"

    def generar(_=None):
        b_gen.disabled = True; barra.value = 0; barra.bar_style = "info"; salida.clear_output()
        try:
            box = (oeste.value, sur.value, este.value, norte.value)
            ps = estado_busqueda["pasadas"]
            pasada = ps[pas.value] if ps and pas.value is not None else None
            r = zona3d.generar(box, titulo=titulo.value.strip(), antetitulo=ante.value.strip(), pasada=pasada, pasadas=ps,
                               mosaico=n_mos.value if modo.value == "mosaico" else 0, dias=dias.value, exageracion=exag.value,
                               relieve=relieve.value, detalle=detalle.value,
                               capas=[k for k, c in capas.items() if c.value], max_nombres=max_nom.value,
                               gamma=gamma.value, saturacion=satur.value, carpeta=carpeta, progreso=_prog,
                               rutas=[c._ruta for c in marcas.values() if c.value],
                               imagen=fuente.value, url_imagen=url_xyz.value, credito_imagen=cred_xyz.value, res_imagen=res_tes.value or None)
            barra.bar_style = "success"
            usadas = r["pasadas_usadas"]
            if r.get("imagen"):
                im = r["imagen"]
                pas_txt.value = (f"<small>Imagen de teselas a {im['res_z']:.1f} m por píxel ({im['teselas']} teselas"
                                 + (f", faltaron {im['faltan']}" if im["faltan"] else "") + ").</small>")
            elif usadas and not ps:                                           # se buscó dentro de generar
                pas_txt.value = "<small>Usé " + html.escape(zona3d.texto_pasada(usadas[0])) + "</small>"
            n = os.path.basename(r["html"])
            rinfo = r.get("relieve") or {}
            if relieve.value != "cop30" and rinfo.get("pct_15m", 0) < 99.5:
                txt.value = (f"<small>listo · el MDT de 15 m cubre el {rinfo.get('pct_15m', 0):.0f} % del recuadro; "
                             "el resto salió de Copernicus de 30 m</small>")
            with salida:
                _ver(r["html"], carpeta, colab)
                nombres = r["escena"]["etiquetas"]
                if capas["rios"].value and not r["escena"].get("rios"):
                    display(HTML("<small style='color:#c0392b'>OpenStreetMap no dio los trazos de los ríos (no respondió o no hay ríos con nombre aquí), "
                                 "así que salen solo sus nombres. Pulsa otra vez «Generar 3D» para intentarlo de nuevo.</small>"))
                if [k for k, c in capas.items() if c.value] and not nombres:
                    display(HTML("<small>No encontré nombres en este recuadro (o GeoNames y OpenStreetMap no respondieron).</small>"))
                b_html = W.Button(description="Descargar el visor (HTML)", icon="download", layout=W.Layout(width="260px"))
                def bajar(_):
                    if colab:
                        from google.colab import files; files.download(r["html"])
                b_html.on_click(bajar)
                display(W.HBox([b_html]),
                        HTML(f"<small>El archivo <code>{html.escape(n)}</code> abre en cualquier navegador, sin internet. "
                             "Gíralo y pulsa «Guardar JPG de esta vista» para sacar la imagen.</small>"))
        except Exception as e:
            barra.bar_style = "danger"; txt.value = f"<span style='color:#c0392b'>{html.escape(str(e)[:300])}</span>"
            with salida: traceback.print_exc()
        finally:
            b_gen.disabled = False
    b_gen.on_click(generar)

    caja_s2.children = [W.HBox([dias, dias_txt]), b_buscar, pas, modo, n_mos]
    caja_tes.children = [url_xyz, cred_xyz, res_tes]
    al_fuente()
    al_lugar()
    caja_box = W.VBox([lugar, W.HBox([oeste, este]), W.HBox([sur, norte]), tam, ayuda_box, titulo, ante])
    ui = W.VBox([
        W.HTML("<h3 style='margin:4px 0'>Zona 3D · Sentinel-2 sobre el relieve (MDT 15 m o Copernicus 30 m)</h3>"),
        W.HBox([caja_box, W.Box([mapa], layout=W.Layout(flex="1", min_width="380px"))] if hasattr(mapa, "center") else [caja_box, mapa]),
        W.HTML("<b>Imagen</b>"), fuente, fuente_txt, caja_s2, caja_tes, pas_txt,
        W.HTML("<b>Relieve y nombres</b>"), relieve, relieve_txt, detalle, exag, W.HBox(list(capas.values())), max_nom, color_box,
        W.HTML("<b>Rutas (se encienden en rojo en el 3D)</b>"), caja_rutas, sube, rutas_txt,
        b_gen, barra, txt, salida,
    ])
    display(ui)


def _ver(ruta, carpeta, colab, alto=720):
    """Muestra el visor en un marco y da el enlace para abrirlo en otra pestaña."""
    from IPython.display import display, HTML, IFrame
    n = os.path.basename(ruta)
    if colab:
        from google.colab import output
        p = _servir(carpeta)
        try:
            url = output.eval_js(f"google.colab.kernel.proxyPort({p})")
            display(HTML(f"<a href='{html.escape(url + n)}' target='_blank' style='font-size:15px'>↗ Abrir el 3D en una pestaña nueva</a>"
                         " <small>(pantalla completa; ahí funciona siempre «Guardar JPG»)</small>"))
        except Exception: pass
        output.serve_kernel_port_as_iframe(p, path=f"/{n}", height=alto, width="100%")
    else:
        display(IFrame(os.path.relpath(ruta), width="100%", height=alto))
