"""Zona 3D: cualquier recuadro (lon0, lat0, lon1, lat1) como bloque 3D que se puede girar, con la imagen Sentinel-2
en color natural sobre el modelo de elevación Copernicus GLO-30.

    import zona3d
    pasadas = zona3d.buscar_pasadas((-71.12, 18.93, -70.88, 19.11), dias=90)
    r = zona3d.generar((-71.12, 18.93, -70.88, 19.11), titulo="Pico Duarte", pasada=pasadas[0])
    r["html"]   # visor 3D (abre en cualquier navegador, sin internet)

Fuentes, todas públicas y sin cuenta:
- Sentinel-2 nivel 2A en COG (bucket sentinel-cogs de AWS Open Data, Element 84 / ESA).
- Relieve: MDT GEM-15 de 15 m (Google, CC BY 4.0; gem15.py) por defecto, o Copernicus DEM GLO-30 (bucket copernicus-dem-30m
  de AWS Open Data, ESA / Airbus). Lo que el MDT de 15 m no cubre se rellena con Copernicus.
- Nombres: GeoNames (DO, HT) y OpenStreetMap (Overpass).
"""
import base64, csv, glob, io, json, math, os, re, zipfile
from datetime import date, timedelta

import numpy as np

S2 = "https://sentinel-cogs.s3.us-west-2.amazonaws.com/"
DEM = "https://copernicus-dem-30m.s3.amazonaws.com/"
OVERPASS = ["https://overpass-api.de/api/interpreter", "https://maps.mail.ru/osm/tools/overpass/api/interpreter",
            "https://overpass.kumi.systems/api/interpreter", "https://overpass.private.coffee/api/interpreter"]
AQUI = os.path.dirname(os.path.abspath(__file__))
AUTOR = "@elisaurysuárez"
NUBES = (3, 8, 9, 10)                      # SCL: sombra de nube, nube media, nube alta, cirros
MESES = "ene feb mar abr may jun jul ago sep oct nov dic".split()
SAT = {"S2A": "Sentinel-2A", "S2B": "Sentinel-2B", "S2C": "Sentinel-2C", "S2D": "Sentinel-2D"}
MAX_LADO_KM = 80


def _aviso(*a):
    print(*a, flush=True)


# ------------------------------------------------------------------ recuadro y malla
def _env():
    import rasterio
    return rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", GDAL_HTTP_MAX_RETRY="3", GDAL_HTTP_RETRY_DELAY="1",
                        CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif")


def epsg_utm(lon, lat):
    return (32600 if lat >= 0 else 32700) + int((lon + 180) // 6) + 1


def comprobar_recuadro(box):
    lon0, lat0, lon1, lat1 = map(float, box)
    if lon0 > lon1: lon0, lon1 = lon1, lon0
    if lat0 > lat1: lat0, lat1 = lat1, lat0
    if not (-180 <= lon0 < lon1 <= 180 and -84 <= lat0 < lat1 <= 84):
        raise ValueError("Coordenadas fuera de rango: usa lon0, lat0, lon1, lat1 en grados (oeste y sur negativos)")
    ancho = (lon1 - lon0) * 111.32 * math.cos(math.radians((lat0 + lat1) / 2)); alto = (lat1 - lat0) * 110.57
    if max(ancho, alto) > MAX_LADO_KM:
        raise ValueError(f"El recuadro mide {ancho:.0f} × {alto:.0f} km; el máximo es {MAX_LADO_KM} km de lado")
    if min(ancho, alto) < 1:
        raise ValueError("El recuadro es demasiado pequeño (menos de 1 km de lado)")
    return lon0, lat0, lon1, lat1


def malla(box, res):
    """Malla UTM que cubre el recuadro: dict(epsg, transform, ancho, alto, x0, y1, res)."""
    from pyproj import Transformer
    from rasterio.transform import from_origin
    lon0, lat0, lon1, lat1 = box
    epsg = epsg_utm((lon0 + lon1) / 2, (lat0 + lat1) / 2)
    t = Transformer.from_crs(4326, epsg, always_xy=True)
    xs, ys = t.transform([lon0, lon1, lon0, lon1, (lon0 + lon1) / 2, (lon0 + lon1) / 2], [lat0, lat0, lat1, lat1, lat0, lat1])
    x0, x1, y0, y1 = min(xs), max(xs), min(ys), max(ys)
    x0 = math.floor(x0 / res) * res; y1 = math.ceil(y1 / res) * res
    w = int(math.ceil((x1 - x0) / res)); h = int(math.ceil((y1 - y0) / res))
    return dict(epsg=epsg, transform=from_origin(x0, y1, res, res), ancho=w, alto=h, x0=x0, y1=y1, res=res)


def _leer_en_malla(url, g, dst, resampling, res_lectura=None):
    """Lee el pedazo de `url` (COG remoto) que cae en la malla `g` y lo pinta en `dst` donde aún vale 0."""
    import rasterio
    from rasterio.warp import reproject, transform_bounds
    from rasterio.windows import from_bounds
    from rasterio.transform import Affine
    x1 = g["x0"] + g["ancho"] * g["res"]; y0 = g["y1"] - g["alto"] * g["res"]
    with _env(), rasterio.open(url) as src:
        b = transform_bounds(f"EPSG:{g['epsg']}", src.crs, g["x0"], y0, x1, g["y1"], densify_pts=21)
        sb = src.bounds
        b = (max(b[0], sb.left), max(b[1], sb.bottom), min(b[2], sb.right), min(b[3], sb.top))
        if b[0] >= b[2] or b[1] >= b[3]: return dst
        win = from_bounds(*b, src.transform).round_offsets().round_lengths()
        if win.width < 1 or win.height < 1: return dst
        rl = res_lectura or g["res"]
        fx = max(1.0, rl / abs(src.transform.a))
        oh, ow = max(1, int(win.height / fx)), max(1, int(win.width / fx))
        a = src.read(1, window=win, out_shape=(oh, ow), resampling=resampling)
        wt = src.window_transform(win) * Affine.scale(win.width / ow, win.height / oh)
        tmp = np.zeros_like(dst)
        reproject(a, tmp, src_transform=wt, src_crs=src.crs, src_nodata=src.nodata if src.nodata is not None else 0,
                  dst_transform=g["transform"], dst_crs=f"EPSG:{g['epsg']}", dst_nodata=0, resampling=resampling)
    vacio = (dst == 0) & (tmp != 0)
    dst[vacio] = tmp[vacio]
    return dst


# ------------------------------------------------------------------ Sentinel-2: buscar pasadas
def _id_mgrs(zona, e, n):
    """Cuadro de 100 km del MGRS (dos letras) para un punto en UTM de la `zona` dada."""
    cols = ("ABCDEFGH", "JKLMNPQR", "STUVWXYZ")[(zona - 1) % 3]
    filas = "ABCDEFGHJKLMNPQRSTUV"
    k = int(e // 100000) - 1
    if not 0 <= k < 8: return None
    return cols[k] + filas[(int(n // 100000) + (5 if zona % 2 == 0 else 0)) % 20]


def _teselas_mgrs(box):
    """Teselas de Sentinel-2 que tocan el recuadro, también las de la zona UTM vecina cuando el recuadro
    está cerca del borde de zona (ahí las pasadas pueden venir solo en las teselas de la otra zona)."""
    from pyproj import Transformer
    lon0, lat0, lon1, lat1 = box; s = set(); n = 12
    bandas = "CDEFGHJKLMNPQRSTUVWX"
    for i in range(n + 1):
        for j in range(n + 1):
            lo = lon0 + (lon1 - lon0) * i / n; la = lat0 + (lat1 - lat0) * j / n
            z = int((lo + 180) // 6) + 1; banda = bandas[min(19, int((la + 80) // 8))]
            for zona in {z, z - 1, z + 1}:
                if zona < 1 or zona > 60: continue
                centro = -183 + 6 * zona
                if abs(lo - centro) > 3.9: continue                 # fuera del alcance de las teselas de esa zona
                e, nn = Transformer.from_crs(4326, (32600 if la >= 0 else 32700) + zona, always_xy=True).transform(lo, la)
                cid = _id_mgrs(zona, e, nn)
                if cid: s.add((zona, banda, cid))
    return sorted(s)


def _listar(prefijo):
    import httpx
    r = httpx.get(S2, params={"list-type": "2", "prefix": prefijo, "delimiter": "/"}, timeout=60)
    r.raise_for_status()
    return re.findall(r"<Prefix>([^<]+)</Prefix>", r.text)[1:]


def _meses(d0, d1):
    y, m = d0.year, d0.month
    while (y, m) <= (d1.year, d1.month):
        yield y, m
        m += 1
        if m > 12: y, m = y + 1, 1


def buscar_pasadas(box, dias=90, hasta=None, progreso=None):
    """Pasadas de Sentinel-2 sobre el recuadro en los últimos `dias`, de la más reciente a la más vieja, cada una con
    el % de nubes (y sombras) dentro del recuadro según la capa SCL. Devuelve una lista de dicts:
    fecha (date), sat, nubes (%), datos (% del recuadro con imagen), escenas (rutas en el bucket)."""
    box = comprobar_recuadro(box)
    d1 = hasta or date.today(); d0 = d1 - timedelta(days=int(dias))
    grupos = {}
    for zona, banda, cuad in _teselas_mgrs(box):
        for y, m in _meses(d0, d1):
            try: prefs = _listar(f"sentinel-s2-l2a-cogs/{zona}/{banda}/{cuad}/{y}/{m}/")
            except Exception as e: _aviso("  no pude listar", zona, banda, cuad, y, m, repr(e)[:60]); continue
            for p in prefs:
                mm = re.search(r"/(S2[A-D])_\w+?_(\d{8})_(\d+)_L2A/$", p)
                if not mm: continue
                f = date(int(mm.group(2)[:4]), int(mm.group(2)[4:6]), int(mm.group(2)[6:]))
                if d0 <= f <= d1: grupos.setdefault((f, mm.group(1)), []).append(p)
    g = malla(box, 120)
    pasadas = []
    claves = sorted(grupos, reverse=True)
    for k, (f, sat) in enumerate(claves):
        if progreso: progreso(k / max(1, len(claves)), f"revisando nubes del {fecha_txt(f)}")
        scl = np.zeros((g["alto"], g["ancho"]), np.uint8)
        from rasterio.enums import Resampling
        dentro = _mascara_recuadro(box, g)
        for p in _ordenar(grupos[(f, sat)]):
            try: _leer_en_malla(S2 + p + "SCL.tif", g, scl, Resampling.nearest, res_lectura=120)
            except Exception as e: _aviso("  SCL ilegible", p.split("/")[-2], repr(e)[:60])
            if (scl[dentro] > 0).all(): break                        # ya cubre todo el recuadro
        val = scl[dentro]; hay = val > 0
        datos = 100 * hay.mean() if val.size else 0
        nubes = 100 * np.isin(val[hay], NUBES).mean() if hay.any() else 100
        if datos < 1: continue
        pasadas.append(dict(fecha=f, sat=sat, nubes=round(float(nubes), 1), datos=round(float(datos), 1), escenas=grupos[(f, sat)]))
    if progreso: progreso(1, f"{len(pasadas)} pasadas")
    return pasadas


def _ordenar(escenas):
    """Escenas de una misma pasada: la versión de proceso más nueva primero (_1 antes que _0)."""
    return sorted(escenas, key=lambda q: -int(re.search(r"_(\d+)_L2A/$", q).group(1)))


def _mascara_recuadro(box, g):
    """Píxeles de la malla UTM que caen dentro del recuadro en grados."""
    from pyproj import Transformer
    t = Transformer.from_crs(g["epsg"], 4326, always_xy=True)
    xs = g["x0"] + (np.arange(g["ancho"]) + 0.5) * g["res"]; ys = g["y1"] - (np.arange(g["alto"]) + 0.5) * g["res"]
    X, Y = np.meshgrid(xs, ys); lo, la = t.transform(X, Y)
    return (lo >= box[0]) & (lo <= box[2]) & (la >= box[1]) & (la <= box[3])


def mejor_pasada(pasadas, max_nubes=1.0):
    """La más reciente con nubes <= max_nubes y casi todo el recuadro con imagen; si no hay, la menos nublada."""
    buenas = [p for p in pasadas if p["nubes"] <= max_nubes and p["datos"] >= 98]
    if buenas: return buenas[0]
    return min(pasadas, key=lambda p: (p["nubes"] + (100 - p["datos"]), -p["fecha"].toordinal())) if pasadas else None


def fecha_txt(f, larga=False):
    return f"{f.day} de {['enero', 'febrero', 'marzo', 'abril', 'mayo', 'junio', 'julio', 'agosto', 'septiembre', 'octubre', 'noviembre', 'diciembre'][f.month - 1]} de {f.year}" if larga \
        else f"{f.day} {MESES[f.month - 1]} {f.year}"


def texto_pasada(p):
    return f"{fecha_txt(p['fecha'])} · {SAT.get(p['sat'], p['sat'])} · nubes {p['nubes']:.0f} %" + ("" if p["datos"] >= 98 else f" · cubre {p['datos']:.0f} %")


# ------------------------------------------------------------------ Sentinel-2: color natural
CLARO = (4, 5, 7)                          # SCL: vegetación, suelo desnudo, sin clasificar (sin nube, agua ni sombra)


def leer_color(pasadas, g, progreso=None, con_mascara=False, relleno=()):
    """RGB (alto, ancho, 3) en reflectancia cruda. Con una pasada: esa imagen. Con varias: mosaico; en cada píxel la
    mediana de las fechas sin nube (SCL), y si en todas hay nube, la de la primera.
    Con con_mascara=True devuelve también la máscara de tierra despejada (para ajustar el color sin que las nubes manden)."""
    from rasterio.enums import Resampling
    if isinstance(pasadas, dict): pasadas = [pasadas]
    pilas, mascaras = [], []
    for k, p in enumerate(pasadas):
        rgb = np.zeros((g["alto"], g["ancho"], 3), np.uint16)
        orden = _ordenar(p["escenas"])
        for i, banda in enumerate(("B04", "B03", "B02")):
            if progreso: progreso((k + i / 3) / len(pasadas), f"imagen del {fecha_txt(p['fecha'])}: banda {banda}")
            capa = np.zeros((g["alto"], g["ancho"]), np.uint16)
            for e in orden:
                try: _leer_en_malla(S2 + e + banda + ".tif", g, capa, Resampling.bilinear)
                except Exception as ex: _aviso("  banda ilegible", e.split("/")[-2], banda, repr(ex)[:60])
                if (capa > 0).all(): break
            rgb[..., i] = capa
        pilas.append(rgb)
        scl = np.zeros((g["alto"], g["ancho"]), np.uint8)
        for e in orden:
            try: _leer_en_malla(S2 + e + "SCL.tif", g, scl, Resampling.nearest)
            except Exception: pass
            if (scl > 0).all(): break
        mascaras.append((scl > 0) & ~np.isin(scl, NUBES) & (rgb.min(-1) > 0))
        if k == 0: claro = np.isin(scl, CLARO) & (rgb.min(-1) > 0)
    if len(pilas) == 1:
        rgb = pilas[0]
        leidas = []
        for p in relleno:                                            # lo que la pasada no cubre se toma de otras pasadas
            if (rgb.min(-1) == 0).mean() < 0.002: break
            if progreso: progreso(0.95, f"relleno con la pasada del {fecha_txt(p['fecha'])}")
            extra = np.zeros_like(rgb); scl2 = np.zeros(rgb.shape[:2], np.uint8)
            for e in _ordenar(p["escenas"]):
                for i, banda in enumerate(("B04", "B03", "B02")):
                    try: _leer_en_malla(S2 + e + banda + ".tif", g, extra[..., i], Resampling.bilinear)
                    except Exception: pass
                try: _leer_en_malla(S2 + e + "SCL.tif", g, scl2, Resampling.nearest)
                except Exception: pass
            leidas.append((extra, scl2))
            pon = (rgb.min(-1) == 0) & (extra.min(-1) > 0) & ~np.isin(scl2, NUBES)   # primero, solo lo que está sin nube
            rgb[pon] = extra[pon]; claro = claro | (pon & np.isin(scl2, CLARO))
        for extra, scl2 in leidas:                                   # si aún queda hueco, mejor con nube que vacío
            pon = (rgb.min(-1) == 0) & (extra.min(-1) > 0)
            rgb[pon] = extra[pon]
        return (rgb.astype(np.float32), claro) if con_mascara else rgb.astype(np.float32)
    P = np.stack(pilas).astype(np.float32); M = np.stack(mascaras)
    P[~M] = np.nan
    with np.errstate(all="ignore"):
        med = np.nanmedian(P, axis=0)
    hueco = np.isnan(med).any(-1)
    med[hueco] = pilas[0][hueco]
    return (med, ~hueco & (med.min(-1) > 0)) if con_mascara else med


def color_natural(rgb, gamma=0.85, saturacion=1.0, brillo=1.0, claro=None, auto=True, objetivo=0.24):
    """Estira la reflectancia con los mismos límites en las tres bandas (no tiñe), gamma y saturación. uint8.
    Los límites salen solo de la tierra despejada (`claro`): las nubes, el agua y las sombras no oscurecen el resto.
    Con `auto`, aclara la imagen hasta que la tierra quede con un brillo medio natural (`objetivo`, de 0 a 1)."""
    validos = rgb.min(-1) > 0
    base = validos & claro if claro is not None and (validos & claro).sum() > 1000 else validos
    v = rgb[base]
    if v.size == 0: return np.zeros(rgb.shape, np.uint8)
    lo = float(np.percentile(v, 0.5)); hi = float(np.percentile(v, 99.8))
    esc = (rgb - lo) / max(1.0, hi - lo)
    if auto:
        med = float(np.median(np.clip(esc[base], 0, 1).mean(-1)))
        if med > 0: brillo *= float(np.clip((objetivo ** (1 / gamma)) / med, 1.0, 2.5))
    x = np.maximum(esc * brillo, 0)
    x = np.where(x <= 0.75, x, 0.75 + 0.25 * (1 - np.exp(-(x - 0.75) / 0.25)))    # hombro suave: pueblos y nubes no se queman
    img = np.clip(x, 0, 1) ** gamma
    gris = img.mean(-1, keepdims=True); img = np.clip(gris + (img - gris) * saturacion, 0, 1)
    img[rgb.min(-1) == 0] = 0.12
    return (img * 255).astype(np.uint8)


# ------------------------------------------------------------------ relieve
RELIEVES = {
    "gem15": "MDT 15 m · GEM-15 de Google",
    "drive": "MDT 15 m · mi archivo GEM-15 en Drive",
    "cop30": "Copernicus GLO-30 (30 m)",
}


def _leer_float(src_path, g, dst):
    """Lee un raster de alturas (local o COG remoto) en la malla `g`, bilineal, y lo pone donde `dst` aún es NaN."""
    import rasterio
    from rasterio.warp import reproject, Resampling, transform_bounds
    from rasterio.windows import from_bounds
    x1 = g["x0"] + g["ancho"] * g["res"]; y0 = g["y1"] - g["alto"] * g["res"]
    ruta = ("/vsicurl/" + src_path) if str(src_path).startswith("http") else src_path
    with _env(), rasterio.open(ruta) as src:
        b = transform_bounds(f"EPSG:{g['epsg']}", src.crs, g["x0"], y0, x1, g["y1"], densify_pts=21)
        sb = src.bounds; m = 4 * abs(src.transform.a)
        b = (max(b[0] - m, sb.left), max(b[1] - m, sb.bottom), min(b[2] + m, sb.right), min(b[3] + m, sb.top))
        if b[0] >= b[2] or b[1] >= b[3]: return dst
        win = from_bounds(*b, src.transform).round_offsets().round_lengths()
        a = src.read(1, window=win, masked=True).astype(np.float32).filled(np.nan)
        if src.nodata is not None and not np.isnan(src.nodata): a[a == src.nodata] = np.nan
        a[a < -1000] = np.nan
        tmp = np.full(dst.shape, np.nan, np.float32)
        reproject(a, tmp, src_transform=src.window_transform(win), src_crs=src.crs, src_nodata=np.nan,
                  dst_transform=g["transform"], dst_crs=f"EPSG:{g['epsg']}", dst_nodata=np.nan, resampling=Resampling.bilinear)
    hueco = np.isnan(dst) & ~np.isnan(tmp)
    dst[hueco] = tmp[hueco]
    return dst


def _copernicus(box, g, dst):
    import rasterio
    from rasterio.merge import merge
    from rasterio.warp import reproject, Resampling
    lon0, lat0, lon1, lat1 = box
    srcs = []
    with _env():
        for la in range(math.floor(lat0 - 0.05), math.floor(lat1 + 0.05) + 1):
            for lo in range(math.floor(lon0 - 0.05), math.floor(lon1 + 0.05) + 1):
                ns = f"{'N' if la >= 0 else 'S'}{abs(la):02d}"; ew = f"{'E' if lo >= 0 else 'W'}{abs(lo):03d}"
                n = f"Copernicus_DSM_COG_10_{ns}_00_{ew}_00_DEM"
                try: srcs.append(rasterio.open(f"{DEM}{n}/{n}.tif"))
                except Exception: pass                                   # celda de mar: no existe
        if not srcs: return dst
        mos, mtr = merge(srcs, bounds=(lon0 - 0.03, lat0 - 0.03, lon1 + 0.03, lat1 + 0.03), nodata=-32767)
        for s_ in srcs: s_.close()
    a = mos[0].astype(np.float32); a[a < -1000] = np.nan
    tmp = np.full(dst.shape, np.nan, np.float32)
    reproject(a, tmp, src_transform=mtr, src_crs="EPSG:4326", src_nodata=np.nan, dst_transform=g["transform"],
              dst_crs=f"EPSG:{g['epsg']}", dst_nodata=np.nan, resampling=Resampling.bilinear)
    hueco = np.isnan(dst) & ~np.isnan(tmp)
    dst[hueco] = tmp[hueco]
    return dst


def dem_drive(ruta=""):
    """Tu GEM15_DTM_15m_RD.tif en Google Drive (la ruta escrita o la que encuentre); monta Drive. None si no está."""
    import glob, shutil
    try:
        from google.colab import drive
        if not os.path.isdir("/content/drive"): drive.mount("/content/drive")
    except ImportError:
        return ruta if ruta and os.path.exists(ruta) else None
    dem = ruta if ruta and os.path.exists(ruta) else None
    if not dem:
        for patron in ("/content/drive/MyDrive/**/GEM15_DTM_15m_RD.tif", "/content/drive/Shareddrives/**/GEM15_DTM_15m_RD.tif"):
            h = glob.glob(patron, recursive=True)
            if h: dem = h[0]; break
    if not dem: return None
    if not os.path.exists("dem15_local.tif"): shutil.copy(dem, "dem15_local.tif")
    return "dem15_local.tif"


def leer_dem(box, g, fuente="gem15", ruta_drive="", progreso=None):
    """Alturas (m) en la malla `g`. `fuente`: gem15 (MDT 15 m de Google, lectura remota), drive (tu GEM15_DTM_15m_RD.tif)
    o cop30 (Copernicus GLO-30). Con el MDT de 15 m, lo que no cubre (fuera de sus celdas o sin dato) se rellena con
    Copernicus. Devuelve (dem, info) con info = dict(fuente, pct_15m)."""
    dem = np.full((g["alto"], g["ancho"]), np.nan, np.float32)
    usado = None
    if fuente == "drive":
        r = dem_drive(ruta_drive)
        if r:
            if progreso: progreso(0, "relieve: tu MDT de 15 m en Drive")
            try: _leer_float(r, g, dem); usado = "drive"
            except Exception as e: _aviso("  no pude leer tu MDT de Drive:", repr(e)[:80])
        else: _aviso("  no encontré GEM15_DTM_15m_RD.tif en tu Drive: uso el MDT de 15 m remoto")
        if usado is None: fuente = "gem15"
    if fuente == "gem15":
        import gem15
        urls = gem15.fuentes(box)
        if progreso: progreso(0, f"relieve: MDT de 15 m (GEM-15), {len(urls)} celda(s)")
        for u in urls:
            try: _leer_float(u, g, dem); usado = "gem15"
            except Exception as e: _aviso("  celda GEM-15 no disponible:", u.split("/gem-15/")[-1].split("/dtm")[0], repr(e)[:60])
    pct = 100 * float((~np.isnan(dem)).mean()) if usado else 0.0
    if pct < 100:
        if progreso: progreso(0.5, "relieve: Copernicus GLO-30" + (" para lo que falta" if usado else ""))
        _copernicus(box, g, dem)
    dem = np.maximum(np.nan_to_num(dem, nan=0.0), 0)
    return dem, dict(fuente=usado or "cop30", pct_15m=round(pct, 1))


# ------------------------------------------------------------------ nombres
_FC_PICO = {"MT", "PK", "HLL", "HLLS", "KNLL", "PKS", "MTS_"}
_FC_SIERRA = {"MTS", "RDGE", "UPLD", "PLAT", "MESA", "ESCT", "VAL", "VALS"}
_FC_RIO = {"STM", "STMI", "STMM", "STMX", "STMH"}


def _geonames(trabajo, paises=("DO", "HT")):
    import httpx
    filas = []
    for pais in paises:
        f = os.path.join(trabajo, f"{pais}.txt")
        if not os.path.exists(f):
            try:
                z = zipfile.ZipFile(io.BytesIO(httpx.get(f"https://download.geonames.org/export/dump/{pais}.zip", timeout=120, follow_redirects=True).content))
                open(f, "wb").write(z.read(f"{pais}.txt"))
            except Exception as e:
                _aviso(f"  sin GeoNames {pais}:", repr(e)[:70]); continue
        filas += [r for r in csv.reader(open(f, encoding="utf-8"), delimiter="\t", quoting=csv.QUOTE_NONE) if len(r) > 14]
    return filas


def _overpass(q, nombre):
    """Una consulta a Overpass, probando los espejos y dos rondas; None si ninguno la completó."""
    import httpx, time
    for ronda in range(2):
        for url in OVERPASS:
            try:
                r = httpx.post(url, data={"data": q}, timeout=200, headers={"User-Agent": "zona3d/1.0"}); r.raise_for_status(); d = r.json()
                nota = str(d.get("remark", ""))
                if "elements" in d and not re.search(r"error|timeout|out of memory", nota, re.I): return d
                _aviso(f"  (Overpass {url.split('/')[2]}, {nombre}: respuesta incompleta)")
            except Exception as e: _aviso(f"  (Overpass {url.split('/')[2]}, {nombre}: {type(e).__name__})")
        time.sleep(5)
    return None


def _osm(box, cache):
    """Lugares, picos, sierras y ríos (con su trazo) de OpenStreetMap. Los ríos van en una consulta aparte para que,
    si esa falla, no se pierda el resto; solo se guarda en caché una respuesta completa."""
    if os.path.exists(cache):
        d = json.load(open(cache, encoding="utf-8"))
        if d.get("_completo"): return d
    bb = f"{box[1]:.5f},{box[0]:.5f},{box[3]:.5f},{box[2]:.5f}"
    q1 = ('[out:json][timeout:150];(node["place"~"^(city|town|village|hamlet)$"]["name"](%s);'
          'node["natural"~"^(peak|volcano|hill)$"]["name"](%s);'
          'way["natural"~"^(ridge|mountain_range|valley)$"]["name"](%s);relation["natural"="mountain_range"]["name"](%s););out geom tags;' % ((bb,) * 4))
    q2 = '[out:json][timeout:180];way["waterway"~"^(river|stream)$"]["name"](%s);out geom tags;' % bb
    d1, d2 = _overpass(q1, "lugares"), _overpass(q2, "ríos")
    d = {"elements": (d1 or {}).get("elements", []) + (d2 or {}).get("elements", []), "_completo": bool(d1 and d2), "_rios": d2 is not None}
    if d["_completo"]: json.dump(d, open(cache, "w", encoding="utf-8"))
    if d2 is None: _aviso("  OpenStreetMap no dio los trazos de los ríos: salen solo los nombres de GeoNames")
    if d1 is None: _aviso("  OpenStreetMap no dio lugares ni picos: solo GeoNames")
    return d

def _norm(t):
    import unicodedata
    return " ".join("".join(c for c in unicodedata.normalize("NFD", t.lower()) if unicodedata.category(c) != "Mn").split())


_ARTICULOS = {"de", "del", "la", "el", "los", "las"}
_GENERICOS = {"pico", "loma", "cerro", "monte", "montana", "alto", "cima", "cumbre", "picacho", "mogote",
              "morne", "mont", "montagne", "piton", "pic", "sommet", "mon", "mòn"}          # francés y criollo haitiano


def _clave(t):
    """Nombre para comparar duplicados: sin tildes ni artículos («Pico del Yaque» = «Pico Yaque»)."""
    ws = [w for w in _norm(t).replace("-", " ").split() if w not in _ARTICULOS]
    while len(ws) > 1 and ws[0] in _GENERICOS: ws = ws[1:]                # «Pico X», «Loma X» y «Cerro X» son la misma X
    return " ".join(ws)


def _correcciones(items, box):
    """Aplica correcciones_nombres.json (nombres revisados por la autora): cambia el nombre y lo pone en su cima.
    Aquí solo se usan el nombre y el punto; la altura se lee del DEM (se ignora `cota`)."""
    f = os.path.join(AQUI, "correcciones_nombres.json")
    if not os.path.exists(f): return items
    fam = {"cumbre": "pico", "pueblo": "pueblo"}
    for c in json.load(open(f, encoding="utf-8")):
        lo, la = float(c["lon"]), float(c["lat"]); clase = fam.get(c.get("clase", "cumbre"), "pico")
        if not (box[0] <= lo <= box[2] and box[1] <= la <= box[3]): continue
        viejos = {_norm(n) for n in c.get("de", [])} | {_norm(c["a"])}
        hit = [it for it in items if it["clase"] == clase and _norm(it["nombre"]) in viejos
               and math.hypot((it["lon"] - lo) * 105, (it["lat"] - la) * 110.6) < 5]
        items = [it for it in items if it not in hit]
        items.insert(0, dict(nombre=c["a"], lon=lo, lat=la, clase=clase, pop=max([h.get("pop", 0) for h in hit] or [0]), fuente="corr"))
    return items


def reunir_nombres(box, trabajo, capas=("pueblos", "picos", "montanas", "rios")):
    """Lista de dicts: nombre, lon, lat, clase (pueblo, pico, montana, rio), pop y, en los ríos, trazos [[(lon, lat), …], …]."""
    os.makedirs(trabajo, exist_ok=True)
    lon0, lat0, lon1, lat1 = box
    dentro = lambda lo, la: lon0 <= lo <= lon1 and lat0 <= la <= lat1
    items = []
    for r in _geonames(trabajo):
        try: lo, la = float(r[5]), float(r[4])
        except ValueError: continue
        if not dentro(lo, la): continue
        nom, fc, fcode = r[1].strip(), r[6], r[7]
        if not nom or "(" in nom: continue
        pop = int(r[14] or 0); cl = None
        if fc == "P": cl = "pueblo"
        elif fc == "T": cl = "pico" if fcode in _FC_PICO else "montana" if fcode in _FC_SIERRA else None
        elif fc == "H" and fcode in _FC_RIO: cl = "rio"
        if cl: items.append(dict(nombre=nom, lon=lo, lat=la, clase=cl, pop=pop + (100000 if fcode.startswith("PPLA") or fcode == "PPLC" else 0), fuente="gn"))
    d = _osm(box, os.path.join(trabajo, f"osm_{lon0:.3f}_{lat0:.3f}_{lon1:.3f}_{lat1:.3f}.json"))
    for e in d.get("elements", []):
        t = e.get("tags", {}); nom = (t.get("name") or "").strip()
        if not nom: continue
        pl, na, ww = t.get("place"), t.get("natural"), t.get("waterway")
        trazos = None
        if e["type"] == "node":
            lo, la = e["lon"], e["lat"]
        else:
            if e["type"] == "relation":
                partes = [[(q["lon"], q["lat"]) for q in m.get("geometry") or []] for m in e.get("members", []) if m.get("type") == "way"]
            else:
                partes = [[(q["lon"], q["lat"]) for q in e.get("geometry") or []]]
            partes = [p for p in partes if p]
            den = [q for p in partes for q in p if dentro(*q)]
            if not den: continue
            lo, la = den[len(den) // 2]; trazos = partes
        if not dentro(lo, la): continue
        cl = ("pueblo" if pl else "pico" if na in ("peak", "volcano", "hill") else "montana" if na in ("ridge", "mountain_range", "valley")
              else "rio" if ww else None)
        pop = {"city": 50000, "town": 10000, "village": 1000, "hamlet": 100}.get(pl, 0)
        try: pop = max(pop, int(t.get("population", 0)))
        except ValueError: pass
        if cl: items.append(dict(nombre=nom, lon=lo, lat=la, clase=cl, pop=pop, trazos=trazos, rio_mayor=(ww == "river"), fuente="osm"))
    items = _correcciones(items, box)
    fin = []                                                         # duplicados: mismo nombre y clase a < 2,5 km (ríos: se juntan sus trazos)
    for it in items:
        k = _clave(it["nombre"])
        dup = next((o for o in fin if o["clase"] == it["clase"] and _clave(o["nombre"]) == k and
                    (it["clase"] == "rio" or math.hypot((o["lon"] - it["lon"]) * 105, (o["lat"] - it["lat"]) * 110.6) < 2.5)), None)
        if dup:
            dup["pop"] = max(dup.get("pop", 0), it.get("pop", 0))
            if it.get("trazos"):
                dup["trazos"] = (dup.get("trazos") or []) + it["trazos"]
                if not dup.get("_osm"): dup["lon"], dup["lat"], dup["_osm"] = it["lon"], it["lat"], True
            dup["rio_mayor"] = dup.get("rio_mayor") or it.get("rio_mayor")
            if it["clase"] == "pico" and it.get("fuente") == "osm" and dup.get("fuente") == "gn":   # la cima de OSM suele estar en la cumbre;
                dup["lon"], dup["lat"], dup["fuente"] = it["lon"], it["lat"], "osm"                # la de GeoNames a veces cae lejos
            continue
        if it.get("trazos"): it["_osm"] = True
        fin.append(it)
    quiero = {"pueblos": "pueblo", "picos": "pico", "montanas": "montana", "montañas": "montana", "rios": "rio", "ríos": "rio"}
    clases = {quiero[c] for c in capas if c in quiero}
    return [it for it in fin if it["clase"] in clases]


# ------------------------------------------------------------------ escena
def _b64(a):
    return base64.b64encode(a).decode("ascii")


# ------------------------------------------------------------------ imagen de alta resolución de un servicio de teselas (Esri u otro XYZ)
IMAGENES = {
    "esri": dict(nombre="Esri World Imagery",
                 url="https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/{z}/{y}/{x}",
                 credito="Imagen: Esri World Imagery (Esri, Maxar, Earthstar Geographics y la comunidad de usuarios de SIG), mosaico de varias fechas.",
                 zmax=18),
}


def _res_merc(z, lat):
    return 156543.03392804097 * math.cos(math.radians(lat)) / 2 ** z


def leer_teselas(box, res, url, zmax=18, progreso=None, hilos=16):
    """Une las teselas XYZ (Web Mercator, 256 px) que cubren el recuadro al nivel cuya resolución llega a `res` (m)
    y las pasa a la malla UTM del recuadro. Devuelve (rgb uint8, g, info{z, teselas, faltan})."""
    import httpx
    from concurrent.futures import ThreadPoolExecutor
    from PIL import Image
    from rasterio.transform import from_origin
    from rasterio.warp import reproject, Resampling
    pr = progreso or (lambda f, t: None)
    lat = (box[1] + box[3]) / 2
    z = next((z for z in range(1, zmax + 1) if _res_merc(z, lat) <= res * 1.3), zmax)
    n = 2 ** z
    def tx(lon): return (lon + 180) / 360 * n
    def ty(la):
        r = math.radians(la); return (1 - math.log(math.tan(r) + 1 / math.cos(r)) / math.pi) / 2 * n
    x0, x1 = int(math.floor(tx(box[0]))), int(math.floor(tx(box[2])))
    y0, y1 = int(math.floor(ty(box[3]))), int(math.floor(ty(box[1])))
    cols, filas = x1 - x0 + 1, y1 - y0 + 1
    if cols * filas > 6000: raise RuntimeError(f"Demasiadas teselas ({cols * filas}); baja la resolución de la imagen")
    mosaico = np.zeros((filas * 256, cols * 256, 3), np.uint8)
    ok = np.zeros((filas, cols), bool)
    trabajos = [(x, y) for y in range(y0, y1 + 1) for x in range(x0, x1 + 1)]
    hechos = [0]
    cli = httpx.Client(timeout=30, headers={"User-Agent": "zona3d/1.0"}, follow_redirects=True)
    def una(xy):
        x, y = xy
        u = url.replace("{z}", str(z)).replace("{x}", str(x)).replace("{y}", str(y))
        for intento in range(3):
            try:
                r = cli.get(u)
                if r.status_code == 404: break
                r.raise_for_status()
                im = np.asarray(Image.open(io.BytesIO(r.content)).convert("RGB").resize((256, 256)))
                mosaico[(y - y0) * 256:(y - y0 + 1) * 256, (x - x0) * 256:(x - x0 + 1) * 256] = im
                ok[y - y0, x - x0] = True
                break
            except Exception:
                if intento == 2: break
        hechos[0] += 1
        if hechos[0] % 25 == 0: pr(hechos[0] / len(trabajos), f"imagen: {hechos[0]} de {len(trabajos)} teselas")
    try:
        with ThreadPoolExecutor(hilos) as ex: list(ex.map(una, trabajos))
    finally:
        cli.close()
    if not ok.any(): raise RuntimeError("El servicio de imagen no devolvió ninguna tesela")
    R = 6378137.0; tam = 2 * math.pi * R / n
    src_t = from_origin(-math.pi * R + x0 * tam, math.pi * R - y0 * tam, tam / 256, tam / 256)
    g = malla(box, res)
    out = np.zeros((3, g["alto"], g["ancho"]), np.uint8)
    for b in range(3):
        reproject(mosaico[:, :, b], out[b], src_transform=src_t, src_crs="EPSG:3857", dst_transform=g["transform"],
                  dst_crs=f"EPSG:{g['epsg']}", resampling=Resampling.lanczos)
    pr(1, "imagen lista")
    return np.moveaxis(out, 0, -1), g, dict(z=z, teselas=len(trabajos), faltan=int((~ok).sum()), res_z=_res_merc(z, lat))


def _jpeg_b64(img, calidad=90):
    from PIL import Image
    b = io.BytesIO(); Image.fromarray(img).save(b, "JPEG", quality=calidad, optimize=True)
    return base64.b64encode(b.getvalue()).decode("ascii")


def _fuente_b64(nombre):
    for d in (os.path.join(AQUI, "fuentes"), AQUI):
        f = os.path.join(d, nombre)
        if os.path.exists(f): return base64.b64encode(open(f, "rb").read()).decode("ascii")
    return ""


# ------------------------------------------------------------------ rutas (KML, GPX o GeoJSON) que se encienden en rojo en el visor
RUTAS_DIR = os.path.join(AQUI, "rutas")
_GENERICAS_RUTA = {"", "path", "track", "line", "linea", "ruta", "trazado", "tracks", "trails", "untitled"}


def _simplificar(xy, tol):
    """Douglas-Peucker sobre una lista de (x, y) en unidades métricas; devuelve los índices que quedan."""
    n = len(xy)
    if n < 3: return list(range(n))
    a = np.asarray(xy, float); keep = np.zeros(n, bool); keep[0] = keep[-1] = True
    pila = [(0, n - 1)]
    while pila:
        i, j = pila.pop()
        if j <= i + 1: continue
        p, q = a[i], a[j]; d = q - p; L = math.hypot(*d)
        seg = a[i + 1:j] - p
        dist = np.abs(seg[:, 0] * d[1] - seg[:, 1] * d[0]) / L if L > 0 else np.hypot(seg[:, 0], seg[:, 1])
        k = int(dist.argmax())
        if dist[k] > tol:
            keep[i + 1 + k] = True; pila += [(i, i + 1 + k), (i + 1 + k, j)]
    return list(np.nonzero(keep)[0])


def leer_rutas(fuente, nombre=None):
    """Lee las líneas de un archivo KML, GPX o GeoJSON (ruta o bytes con `nombre`).
    Devuelve una lista de dict(nombre, partes=[[(lon, lat), ...], ...], autor, url)."""
    import xml.etree.ElementTree as ET
    if isinstance(fuente, (bytes, bytearray)):
        datos, nom = bytes(fuente), nombre or "ruta"
    else:
        datos, nom = open(fuente, "rb").read(), nombre or os.path.basename(fuente)
    base = re.sub(r"\.(kml|kmz|gpx|geojson|json)$", "", os.path.basename(nom), flags=re.I)
    ext = os.path.splitext(nom)[1].lower()
    if ext == ".kmz":
        with zipfile.ZipFile(io.BytesIO(datos)) as z:
            datos = z.read(next(n for n in z.namelist() if n.lower().endswith(".kml"))); ext = ".kml"
    rutas = []
    if ext in (".geojson", ".json"):
        gj = json.loads(datos.decode("utf-8"))
        feats = gj.get("features") or [gj]
        for f in feats:
            geo = f.get("geometry") or {}; pr = f.get("properties") or {}
            cs = [geo["coordinates"]] if geo.get("type") == "LineString" else geo.get("coordinates") if geo.get("type") == "MultiLineString" else []
            partes = [[(float(c[0]), float(c[1])) for c in p] for p in cs if len(p) > 1]
            if partes:
                rutas.append(dict(nombre=pr.get("nombre") or pr.get("name") or base, partes=partes, autor=pr.get("autor", ""), url=pr.get("url", ""), fuente=pr.get("fuente", "")))
        return rutas
    raiz = ET.fromstring(datos)
    for el in raiz.iter():                                           # sin espacios de nombres
        if isinstance(el.tag, str) and "}" in el.tag: el.tag = el.tag.split("}", 1)[1]
    def txt(el, tag):
        x = el.find(tag); return (x.text or "").strip() if x is not None and x.text else ""
    if ext == ".gpx":
        doc = txt(raiz.find("metadata") if raiz.find("metadata") is not None else raiz, "name") or base
        for trk in list(raiz.iter("trk")) + list(raiz.iter("rte")):
            partes = []
            for seg in (trk.findall("trkseg") or [trk]):
                p = [(float(q.get("lon")), float(q.get("lat"))) for q in list(seg.iter("trkpt")) + list(seg.iter("rtept"))]
                if len(p) > 1: partes.append(p)
            if partes: rutas.append(dict(nombre=txt(trk, "name") or doc, partes=partes, autor="", url="", fuente=""))
        return rutas
    doc = raiz.find("Document")
    doc_nom = txt(doc, "name") if doc is not None else ""
    fuente = "Wikiloc" if "wikiloc" in doc_nom.lower() else ""
    doc_nom = re.sub(r"\s*:\s*wikiloc\.com\s*$", "", re.sub(r"^Track\s+", "", doc_nom)).strip() or base
    for pm in raiz.iter("Placemark"):
        partes = []
        for ls in pm.iter("LineString"):
            p = [tuple(map(float, c.split(",")[:2])) for c in (txt(ls, "coordinates")).split()]
            if len(p) > 1: partes.append(p)
        for tr in pm.iter("Track"):                                  # gx:Track
            p = [tuple(map(float, (c.text or "").split()[:2])) for c in tr.iter("coord")]
            if len(p) > 1: partes.append(p)
        if not partes: continue
        n = txt(pm, "name")
        rutas.append(dict(nombre=doc_nom if _norm(n) in _GENERICAS_RUTA else n, partes=partes, autor="", url="", fuente=fuente))
    return rutas


def _muestrear(dem, g, xs, ys):
    """Altura bilineal del `dem` (malla `g`) en coordenadas UTM; NaN fuera."""
    h, w = dem.shape
    c = (np.asarray(xs) - g["x0"]) / g["res"] - 0.5; r = (g["y1"] - np.asarray(ys)) / g["res"] - 0.5
    ok = (c >= 0) & (r >= 0) & (c <= w - 1) & (r <= h - 1)
    c0 = np.clip(np.floor(c).astype(int), 0, w - 2); r0 = np.clip(np.floor(r).astype(int), 0, h - 2)
    a = np.clip(c - c0, 0, 1); b = np.clip(r - r0, 0, 1)
    z = (dem[r0, c0] * (1 - a) + dem[r0, c0 + 1] * a) * (1 - b) + (dem[r0 + 1, c0] * (1 - a) + dem[r0 + 1, c0 + 1] * a) * b
    return np.where(ok, z, np.nan)


def perfiles_rutas(rutas, box, g, dem, relieve="gem15", ruta_drive="", progreso=None):
    """Perfil topográfico (altura contra distancia) de cada ruta COMPLETA, con las alturas del DEM (nunca las del GPS).
    Si una ruta sale del recuadro, se lee el mismo DEM en el recuadro de las rutas. Devuelve por ruta
    dict(d=[km], z=[m], x=[km locales o None], y=[...], largo, zmin, zmax, sube, baja)."""
    from pyproj import Transformer
    if not rutas: return []
    t = Transformer.from_crs(4326, g["epsg"], always_xy=True)
    todas = [(lo, la) for r in rutas for p in r["partes"] for lo, la in p]
    m = 0.0005
    fuera = any(not (box[0] - m <= lo <= box[2] + m and box[1] - m <= la <= box[3] + m) for lo, la in todas)
    fuentes = [(g, dem)]
    if fuera:
        bx = (min(a for a, _ in todas) - 0.005, min(b for _, b in todas) - 0.005, max(a for a, _ in todas) + 0.005, max(b for _, b in todas) + 0.005)
        g2 = malla_en(bx, g["res"], g["epsg"])
        d2, _ = leer_dem(bx, g2, fuente=relieve, ruta_drive=ruta_drive, progreso=progreso)
        fuentes.insert(0, (g2, d2))
    ancho_km = g["ancho"] * g["res"] / 1000; alto_km = g["alto"] * g["res"] / 1000
    salida = []
    for r in rutas:
        D, Z, LX, LY = [], [], [], []
        base = 0.0
        for p in r["partes"]:
            xs, ys = t.transform([q[0] for q in p], [q[1] for q in p])
            xs, ys = np.asarray(xs, float), np.asarray(ys, float)
            seg = np.hypot(np.diff(xs), np.diff(ys)); acum = np.concatenate([[0], np.cumsum(seg)])
            L = acum[-1]
            if L <= 0: continue
            paso = max(g["res"], L / 2000)                             # hasta ~2000 puntos por ruta
            dd = np.linspace(0, L, int(L // paso) + 2)
            px, py = np.interp(dd, acum, xs), np.interp(dd, acum, ys)
            z = np.full(dd.shape, np.nan)
            for gg, dm in fuentes:
                falta = np.isnan(z)
                if falta.any(): z[falta] = _muestrear(dm, gg, px[falta], py[falta])
            lx = (px - g["x0"]) / 1000; ly = (g["y1"] - py) / 1000
            dentro = (lx >= 0) & (ly >= 0) & (lx <= ancho_km) & (ly <= alto_km)
            D += list(np.round((dd + base) / 1000, 3)); Z += [None if np.isnan(v) else int(round(v)) for v in z]
            LX += [round(float(a), 3) if k else None for a, k in zip(lx, dentro)]
            LY += [round(float(b), 3) if k else None for b, k in zip(ly, dentro)]
            base += L
        zz = [v for v in Z if v is not None]
        if not zz: salida.append(None); continue
        sube = baja = 0.0; ref = zz[0]                                  # desnivel acumulado con umbral de 5 m (quita el ruido)
        for v in zz:
            if v - ref >= 5: sube += v - ref; ref = v
            elif ref - v >= 5: baja += ref - v; ref = v
        salida.append(dict(d=D, z=Z, x=LX, y=LY, largo=round(float(base) / 1000, 2), zmin=min(zz), zmax=max(zz), sube=int(round(sube)), baja=int(round(baja))))
    return salida


def malla_en(box, res, epsg):
    """Como malla(), pero en una proyección dada (para que dos mallas casen)."""
    from pyproj import Transformer
    from rasterio.transform import from_origin
    lon0, lat0, lon1, lat1 = box
    t = Transformer.from_crs(4326, epsg, always_xy=True)
    xs, ys = t.transform([lon0, lon1, lon0, lon1, (lon0 + lon1) / 2, (lon0 + lon1) / 2], [lat0, lat0, lat1, lat1, lat0, lat1])
    x0, x1, y0, y1 = min(xs), max(xs), min(ys), max(ys)
    x0 = math.floor(x0 / res) * res; y1 = math.ceil(y1 / res) * res
    w = int(math.ceil((x1 - x0) / res)); h = int(math.ceil((y1 - y0) / res))
    return dict(epsg=epsg, transform=from_origin(x0, y1, res, res), ancho=w, alto=h, x0=x0, y1=y1, res=res)


def rutas_incluidas(box=None):
    """Rutas que vienen con el repositorio (carpeta rutas/); con `box`, solo las que pasan por el recuadro."""
    salida = []
    for f in sorted(glob.glob(os.path.join(RUTAS_DIR, "*"))):
        if not re.search(r"\.(kml|kmz|gpx|geojson|json)$", f, re.I): continue
        try: rs = leer_rutas(f)
        except Exception as e:
            _aviso(f"  aviso: no pude leer {os.path.basename(f)}: {e}"); continue
        for r in rs:
            if box is not None and not any(box[0] <= lo <= box[2] and box[1] <= la <= box[3] for p in r["partes"] for lo, la in p): continue
            salida.append(r)
    return salida


def armar_escena(dem, img, g, box, nombres=(), titulo="", antetitulo="", subtitulo="", fecha="", exageracion=1.5,
                 max_nombres=dict(pueblo=12, pico=8, montana=6, rio=10), paso_max=1024, dem_cotas=None,
                 elevacion="Elevación: Copernicus DEM GLO-30 (ESA / Airbus), que incluye la vegetación.", fecha_iso=None, rutas=(), perfiles=(), credito_imagen="Imagen: Copernicus Sentinel-2 nivel 2A (ESA)."):
    """Datos para el visor (dict JSON-able): alturas cuantizadas, textura JPEG, nombres en km locales y textos."""
    from pyproj import Transformer
    h, w = dem.shape
    paso = max(1, int(math.ceil(max(h, w) / paso_max)))
    from scipy.ndimage import zoom
    if paso > 1:
        dem_v = zoom(dem, (math.ceil(h / paso) / h, math.ceil(w / paso) / w), order=1)
    else:
        dem_v = dem
    hv, wv = dem_v.shape
    zmin, zmax = float(dem_v.min()), float(dem_v.max())
    q = np.round((dem_v - zmin) / max(1e-6, zmax - zmin) * 65535).astype("<u2")
    ancho_km = w * g["res"] / 1000; alto_km = h * g["res"] / 1000
    t = Transformer.from_crs(4326, g["epsg"], always_xy=True)
    # alturas de los picos: SIEMPRE del DEM elegido (nunca de GeoNames, OSM ni de una cota escrita): el máximo a <500 m del punto
    rad = max(1, int(round(500 / g["res"])))                     # la cima se busca a menos de 500 m del punto
    dc = dem if dem_cotas is None else dem_cotas
    def local(lo, la):
        x, y = t.transform(lo, la)
        return (x - g["x0"]) / 1000, (g["y1"] - y) / 1000           # km desde el borde oeste y desde el borde norte
    etiquetas, rios = [], []
    por_clase = {}
    for it in nombres:
        por_clase.setdefault(it["clase"], []).append(it)
    for cl, lst in por_clase.items():
        if cl == "pico":
            for it in lst:
                x, y = local(it["lon"], it["lat"]); c = int(np.clip(x * 1000 / g["res"], 0, w - 1)); r = int(np.clip(y * 1000 / g["res"], 0, h - 1))
                win = dc[max(0, r - rad):r + rad + 1, max(0, c - rad):c + rad + 1]
                rr, cc = np.unravel_index(win.argmax(), win.shape)
                r2, c2 = max(0, r - rad) + rr, max(0, c - rad) + cc
                it["_z"] = float(dc[r2, c2]); it["_xy"] = ((c2 + 0.5) * g["res"] / 1000, (r2 + 0.5) * g["res"] / 1000)
            lst.sort(key=lambda i: -i["_z"])
            unicos = []                                              # dos nombres en la misma cima (p. ej. GeoNames y OSM): uno solo
            for it in lst:
                if not any(math.hypot(it["_xy"][0] - u["_xy"][0], it["_xy"][1] - u["_xy"][1]) < 0.25 for u in unicos): unicos.append(it)
            lst[:] = unicos
        elif cl == "pueblo": lst.sort(key=lambda i: -i.get("pop", 0))
        elif cl == "rio": lst.sort(key=lambda i: (not i.get("rio_mayor"), -sum(len(p) for p in i.get("trazos") or [])))
        for it in lst[:max_nombres.get(cl, 10)]:
            x, y = it.get("_xy") or local(it["lon"], it["lat"])
            if not (0 <= x <= ancho_km and 0 <= y <= alto_km): continue
            e = dict(n=it["nombre"], c=cl, x=round(x, 4), y=round(y, 4))
            if cl == "pico": e["z"] = round(it["_z"])
            etiquetas.append(e)
    # trazos de TODOS los ríos con trazo (no solo los rotulados), para dibujarlos y para el agua corriendo
    total = 0
    for it in por_clase.get("rio", []):
        for p in it.get("trazos") or []:
            xy = [local(lo, la) for lo, la in p]
            xy = [(round(a, 3), round(b, 3)) for a, b in xy if -0.1 <= a <= ancho_km + 0.1 and -0.1 <= b <= alto_km + 0.1]
            if len(xy) > 1 and total < 120000:
                rios.append(dict(p=xy, m=1 if it.get("rio_mayor") else 0)); total += len(xy)
    # rutas: en km locales, cortadas al recuadro y simplificadas a ~la mitad de la celda del DEM
    rutas_esc = []
    for r in rutas or ():
        trozos = []
        for p in r["partes"]:
            xy = [local(lo, la) for lo, la in p]
            cur = []
            for a, b in xy:
                if -0.05 <= a <= ancho_km + 0.05 and -0.05 <= b <= alto_km + 0.05: cur.append((a, b))
                else:
                    if len(cur) > 1: trozos.append(cur)
                    cur = []
            if len(cur) > 1: trozos.append(cur)
        trozos = [[(round(t[k][0], 4), round(t[k][1], 4)) for k in _simplificar([(a * 1000, b * 1000) for a, b in t], g["res"] * 0.4)] for t in trozos]
        if trozos:
            e = dict(n=r["nombre"], p=trozos)
            k = list(rutas).index(r)
            if perfiles and k < len(perfiles) and perfiles[k]: e["perfil"] = perfiles[k]
            rutas_esc.append(e)
    lon_c, lat_c = (box[0] + box[2]) / 2, (box[1] + box[3]) / 2
    return dict(ancho=wv, alto=hv, lat=round(lat_c, 4), lon=round(lon_c, 4), fecha_iso=fecha_iso, ancho_km=round(ancho_km, 4), alto_km=round(alto_km, 4), zmin=zmin, zmax=zmax,
                alturas=_b64(q.tobytes()), textura=_jpeg_b64(img), exageracion=float(exageracion),
                etiquetas=etiquetas, rios=rios, rutas=rutas_esc, titulo=titulo, antetitulo=antetitulo, subtitulo=subtitulo, fecha=fecha,
                extension=f"{ancho_km:.0f} × {alto_km:.0f} km", autor=AUTOR,
                pie=f"{credito_imagen} {elevacion} Alturas de los picos tomadas del modelo de elevación. Nombres: GeoNames y OpenStreetMap."
                    + (" Rutas: " + ", ".join(sorted({r.get("fuente") or "archivo KML/GPX" for r in rutas})) + "." if rutas_esc else ""),
                recuadro=[round(v, 5) for v in box])


def _completar(box, img, g30, titulo, antetitulo, exageracion, relieve, ruta_drive, detalle, capas, max_nombres,
               carpeta, trabajo, pr, tramo, rutas, sub, fecha, fecha_iso, credito):
    """Relieve, nombres, rutas y visor: lo común a todas las fuentes de imagen."""
    pr(0.72, "relieve")
    dem, info = leer_dem(box, g30, fuente=relieve, ruta_drive=ruta_drive, progreso=tramo(0.72, 0.8))
    if dem.max() <= 0: _aviso("  aviso: el recuadro no tiene relieve (¿todo mar?)")
    from scipy.ndimage import gaussian_filter
    dem_crudo = dem; dem = gaussian_filter(dem, 0.6)                  # la forma va suavizada; las cotas, del DEM tal cual
    pr(0.8, "nombres (GeoNames y OpenStreetMap)")
    nombres = reunir_nombres(box, trabajo, capas) if capas else []
    quince = info["fuente"] in ("gem15", "drive")
    if quince and info["pct_15m"] >= 99.5:
        sobre = "el modelo del terreno de 15 m (GEM-15)"
        elev = "Elevación: MDT GEM-15 de 15 m © Google (CC BY 4.0), terreno sin vegetación."
    elif quince:
        sobre = "el modelo del terreno de 15 m (GEM-15) y Copernicus (30 m)"
        elev = (f"Elevación: MDT GEM-15 de 15 m © Google (CC BY 4.0) en el {info['pct_15m']:.0f} % del recuadro; "
                "el resto, Copernicus DEM GLO-30 (ESA / Airbus).")
    else:
        sobre = "el modelo de elevación Copernicus (30 m)"
        elev = "Elevación: Copernicus DEM GLO-30 (ESA / Airbus), que incluye la vegetación."
    lista_rutas = []
    for r in rutas or ():
        lista_rutas += leer_rutas(r) if isinstance(r, str) else [r]
    perfiles = []
    if lista_rutas:
        pr(0.86, "perfiles de las rutas (alturas del modelo de elevación)")
        try: perfiles = perfiles_rutas(lista_rutas, box, g30, dem_crudo, relieve=relieve, ruta_drive=ruta_drive)
        except Exception as e: _aviso(f"  aviso: no pude calcular los perfiles de las rutas: {e}")
    pr(0.9, "armando el visor 3D")
    esc = armar_escena(dem, img, g30, box, nombres, titulo=titulo, antetitulo=antetitulo, subtitulo=sub(sobre), fecha=fecha,
                       exageracion=exageracion, dem_cotas=dem_crudo, paso_max=int(detalle), elevacion=elev,
                       fecha_iso=fecha_iso, rutas=lista_rutas, perfiles=perfiles, credito_imagen=credito,
                       **({"max_nombres": max_nombres} if max_nombres else {}))
    slug = re.sub(r"[^a-z0-9]+", "_", _norm(titulo or "zona")).strip("_") or "zona"
    f = os.path.join(carpeta, f"{slug}_3d.html")
    open(f, "w", encoding="utf-8").write(visor_html(esc))
    pr(1, "listo")
    return f, esc, info


def _generar_teselas(box, lado_km, titulo, antetitulo, exageracion, relieve, ruta_drive, detalle, capas, max_nombres,
                     carpeta, trabajo, pr, tramo, rutas, imagen, url_imagen, credito_imagen, res_imagen):
    """generar() con una imagen de un servicio de teselas (Esri World Imagery u otro XYZ) en lugar de Sentinel-2."""
    if imagen in IMAGENES:
        fu = IMAGENES[imagen]; url, nombre, credito, zmax = fu["url"], fu["nombre"], fu["credito"], fu["zmax"]
    else:
        if not url_imagen or "{z}" not in url_imagen: raise ValueError("Falta la URL de teselas con {z}, {x} y {y}")
        url, nombre, zmax = url_imagen.strip(), "imagen de teselas", 19
        credito = "Imagen: " + (credito_imagen.strip().rstrip(".") if credito_imagen.strip() else "servicio de teselas indicado por el autor") + "."
    res = float(res_imagen) if res_imagen else max(2.5, round(lado_km * 1000 / 6000, 1))   # textura de hasta ~6000 px
    pr(0.02, f"imagen: {nombre}")
    img, gi, inf = leer_teselas(box, res, url, zmax=zmax, progreso=tramo(0.02, 0.7))
    if inf["faltan"]: _aviso(f"  aviso: faltaron {inf['faltan']} de {inf['teselas']} teselas de la imagen")
    g30 = malla(box, 30 if relieve == "cop30" else 15)
    corto = nombre if imagen in IMAGENES else (credito_imagen.strip() or "imagen de teselas")
    f, esc, info = _completar(box, img, g30, titulo, antetitulo, exageracion, relieve, ruta_drive, detalle, capas, max_nombres,
                              carpeta, trabajo, pr, tramo, rutas,
                              lambda sobre: f"Imagen de alta resolución ({corto}, " + f"{inf['res_z']:.1f}".replace(".", ",") + f" m por píxel) sobre {sobre}",
                              corto.upper() + ("  ·  MOSAICO DE VARIAS FECHAS" if imagen in IMAGENES else ""), date.today().isoformat(), credito)
    return dict(html=f, pasadas_usadas=[], escena=esc, relieve=info, imagen=dict(fuente=imagen, **inf))


def visor_html(escena):
    """HTML autónomo (three.js incluido, sin internet) con el bloque 3D que se gira con el ratón."""
    plantilla = open(os.path.join(AQUI, "visor_plantilla.html"), encoding="utf-8").read()
    three = open(os.path.join(AQUI, "visor3d_three.js"), encoding="utf-8").read()
    fuentes = ""
    for fam, peso, archivo in (("Fira Sans", 300, "FiraSans-Light.ttf"), ("Fira Sans", 400, "FiraSans-Regular.ttf"), ("Fira Sans", 500, "FiraSans-Medium.ttf")):
        b = _fuente_b64(archivo)
        if b: fuentes += f"@font-face{{font-family:'{fam}';font-weight:{peso};src:url(data:font/ttf;base64,{b}) format('truetype');}}\n"
    datos = json.dumps(escena, ensure_ascii=False).replace("</", "<\\/")
    return (plantilla.replace("/*__FUENTES__*/", fuentes).replace("/*__THREE__*/", three.replace("</script", "<\\/script"))
            .replace("/*__ESCENA__*/null", datos).replace("__TITULO__", escena.get("titulo") or "Zona 3D"))


# ------------------------------------------------------------------ todo junto
def generar(box, titulo="", antetitulo="", pasada=None, pasadas=None, mosaico=0, dias=90, exageracion=1.5, relieve="gem15", ruta_drive="",
            detalle=1024,
            capas=("pueblos", "picos", "montanas", "rios"), max_nombres=None, gamma=0.85, saturacion=1.0,
            carpeta="salidas_zona3d", trabajo="trabajo_zona3d", progreso=None, rutas=None,
            imagen="sentinel2", url_imagen="", credito_imagen="", res_imagen=None):
    """Genera el visor 3D del recuadro.
    `imagen`: "sentinel2" (por defecto), "esri" (Esri World Imagery, alta resolución sin nubes) o "xyz" (otro servicio de
    teselas: `url_imagen` con {z}/{x}/{y} y `credito_imagen`). `res_imagen`: metros por píxel de esa imagen (si no, automático). `pasada`: una de buscar_pasadas (si no, la más reciente despejada).
    `mosaico`=N combina las N pasadas menos nubladas (mediana sin nubes).
    `rutas`: lista de rutas (de leer_rutas o rutas_incluidas) o de archivos KML/GPX/GeoJSON; se encienden en rojo en el visor.
    Devuelve dict(html, pasadas_usadas, escena)."""
    box = comprobar_recuadro(box)
    if isinstance(max_nombres, int): max_nombres = {c: max_nombres for c in ("pueblo", "pico", "montana", "rio")}
    os.makedirs(carpeta, exist_ok=True); os.makedirs(trabajo, exist_ok=True)
    pr = progreso or (lambda f, t: _aviso(f"[{f * 100:3.0f} %] {t}"))
    tramo = lambda a, b: (lambda f, t: pr(a + (b - a) * f, t))
    lado_km = max((box[2] - box[0]) * 111.32 * math.cos(math.radians(box[1])), (box[3] - box[1]) * 110.57)
    if imagen != "sentinel2":
        return _generar_teselas(box, lado_km, titulo, antetitulo, exageracion, relieve, ruta_drive, detalle, capas, max_nombres,
                                carpeta, trabajo, pr, tramo, rutas, imagen, url_imagen, credito_imagen, res_imagen)
    if pasada is None:
        pasadas = pasadas or buscar_pasadas(box, dias=dias, progreso=tramo(0, 0.25))
        if not pasadas: raise RuntimeError("No hay pasadas de Sentinel-2 en esas fechas para este recuadro")
        pasada = mejor_pasada(pasadas)
    usadas = [pasada]
    if mosaico and mosaico > 1 and pasadas:
        usadas = sorted([p for p in pasadas if p["datos"] >= 50], key=lambda p: (p["nubes"], -p["fecha"].toordinal()))[:int(mosaico)]
    res_img = 10 if lado_km <= 40 else 20 if lado_km <= 80 else 40               # textura de hasta ~4000 px
    g10 = malla(box, res_img)
    g30 = malla(box, 30 if relieve == "cop30" else 15)
    relleno = []
    if len(usadas) == 1 and usadas[0]["datos"] < 99.5 and pasadas:
        u = usadas[0]                                                # otras órbitas: las que no cubren lo mismo que la elegida
        otras = [p for p in pasadas if p is not u and p["nubes"] <= 70 and abs(p["datos"] - u["datos"]) >= 0.5]
        relleno = sorted(otras, key=lambda p: (p["nubes"], -p["fecha"].toordinal()))[:4]
    rgb, claro = leer_color(usadas, g10, progreso=tramo(0.25, 0.7), con_mascara=True, relleno=relleno)
    img = color_natural(rgb, gamma=gamma, saturacion=saturacion, claro=claro)
    if len(usadas) == 1:
        p = usadas[0]; fecha = f"{fecha_txt(p['fecha']).upper()}  ·  {SAT.get(p['sat'], p['sat']).upper()}"
        sub = lambda sobre: f"Color natural de Sentinel-2 sobre {sobre}"
    else:
        fs = sorted(p["fecha"] for p in usadas)
        fecha = f"MOSAICO DE {len(usadas)} PASADAS  ·  {fecha_txt(fs[0]).upper()} A {fecha_txt(fs[-1]).upper()}"
        sub = lambda sobre: f"Mosaico sin nubes de Sentinel-2 sobre {sobre}"
    f, esc, info = _completar(box, img, g30, titulo, antetitulo, exageracion, relieve, ruta_drive, detalle, capas, max_nombres,
                              carpeta, trabajo, pr, tramo, rutas, sub, fecha, min(p["fecha"] for p in usadas).isoformat(),
                              "Imagen: Copernicus Sentinel-2 nivel 2A (ESA).")
    return dict(html=f, pasadas_usadas=usadas, escena=esc, relieve=info)
