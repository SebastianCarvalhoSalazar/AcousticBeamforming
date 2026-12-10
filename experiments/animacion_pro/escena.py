"""Escena 3D (PyVista/VTK, render sin pantalla por EGL).

Geometría del PC68-4 (ficha técnica oficial de Dayton Audio, enlace y SHA-256 en
AcousticSourceModeling/data/external/catalogo_2a4.csv): marco cuadrado de 68,0 mm, 4 agujeros Ø4,2 mm en un
círculo de Ø73,5 mm, bobina de 0,75". Sd = 21,2 cm² (radio del pistón del modelo, a = 25,98 mm).
Los diámetros del domo, del cono y de la suspensión NO están acotados en la ficha: los valores de DIBUJO_FICHA
se midieron sobre el dibujo de la ficha suponiendo que está a escala (provisionales; ver README).

El campo se dibuja sin iluminación (color = mapa de color exacto); la iluminación, la oclusión ambiental y el
antialiasing solo afectan a los objetos (altavoces, pantalla, receptores).
"""

from __future__ import annotations

import numpy as np
import pyvista as pv
from matplotlib.colors import to_rgb

from datos import L_Z

MM = 1e-3
MARCO_LADO = 68.0 * MM
AGUJEROS_R = 73.5 / 2 * MM
# Provisionales (medidos sobre el dibujo de la ficha, no acotados): ver README
DIBUJO_FICHA = {"domo_d": 21.5 * MM, "cono_d": 38.9 * MM, "suspension_d": 57.9 * MM, "aro_d": 63.4 * MM}
PROF_CONO = 6.0 * MM  # ilustrativo (no acotado)


def _revolve(r, y, res=96):
    """Superficie de revolución alrededor del eje y a partir del perfil (r, y)."""
    th = np.linspace(0, 2 * np.pi, res)
    R, T = np.meshgrid(r, th)
    Y = np.broadcast_to(y, R.shape)
    g = pv.StructuredGrid(R * np.cos(T), Y, R * np.sin(T))
    return g.extract_surface().compute_normals(auto_orient_normals=False, consistent_normals=True)


def _marco():
    """Marco cuadrado al ras de la pantalla, con el agujero circular del aro."""
    th = np.linspace(0, 2 * np.pi, 241)
    ri = DIBUJO_FICHA["aro_d"] / 2
    h = MARCO_LADO / 2
    c, s = np.cos(th), np.sin(th)
    k = h / np.maximum(np.abs(c), np.abs(s))
    rr = np.linspace(0, 1, 6)
    X = (ri + (k[None] - ri) * rr[:, None]) * c[None]
    Z = (ri + (k[None] - ri) * rr[:, None]) * s[None]
    return pv.StructuredGrid(X, np.full_like(X, 0.0004), Z).extract_surface()


class Altavoz:
    """Un PC68-4: partes fijas y parte móvil (cono + domo) con suspensión que se deforma."""

    def __init__(self, x0: float):
        self.x0 = x0
        rd, rc, rs, ra = (DIBUJO_FICHA[k] / 2 for k in ("domo_d", "cono_d", "suspension_d", "aro_d"))
        # aro (ligeramente elevado), fijo
        u = np.linspace(0, np.pi, 24)
        ar_r = (rs + ra) / 2 + (ra - rs) / 2 * np.cos(u)
        ar_y = 0.0004 + 0.0012 * np.sin(u)
        self.aro = _revolve(ar_r, ar_y)
        # suspensión: medio toroide de rc a rs, convexo hacia +y, base en y = −2 mm
        u = np.linspace(np.pi, 0, 28)
        self.sus_r = (rc + rs) / 2 + (rs - rc) / 2 * np.cos(u)
        self.sus_y = -0.002 + (rs - rc) / 2 * 0.8 * np.sin(u)
        self.sus = _revolve(self.sus_r, self.sus_y)
        self.sus_w = (rs - self.sus_r) / (rs - rc)  # 1 en el borde del cono, 0 en el aro
        self.sus_base = self.sus.points.copy()
        rr = np.sqrt(self.sus_base[:, 0] ** 2 + self.sus_base[:, 2] ** 2)
        self.sus_wp = np.clip((rs - rr) / (rs - rc), 0, 1)
        # cono + domo, móviles
        r = np.linspace(rc, rd, 16)
        cy = -0.002 - PROF_CONO * (rc - r) / (rc - rd)
        self.cono = _revolve(r, cy)
        u = np.linspace(0, np.pi / 2, 14)
        self.domo = _revolve(rd * np.cos(u), cy[-1] + 0.0035 * np.sin(u))
        self.marco = _marco()
        self.tornillos = [pv.Cylinder(center=(sx * AGUJEROS_R / np.sqrt(2), 0.0009, sz * AGUJEROS_R / np.sqrt(2)),
                                      direction=(0, 1, 0), radius=3.0 * MM, height=0.001, resolution=24)
                          for sx in (-1, 1) for sz in (-1, 1)]
        for m in [self.aro, self.sus, self.cono, self.domo, self.marco, *self.tornillos]:
            m.translate((x0, 0, 0), inplace=True)
        self.sus_base = self.sus.points.copy()
        self.cono_base = self.cono.points.copy()
        self.domo_base = self.domo.points.copy()

    def mover(self, dy: float):
        self.cono.points = self.cono_base + np.array([0, dy, 0])
        self.domo.points = self.domo_base + np.array([0, dy, 0])
        p = self.sus_base.copy()
        p[:, 1] += dy * self.sus_wp
        self.sus.points = p


def _pantalla(xs, tema, ancho=13.0, alto=6.0):
    """Pantalla mate en y = 0 con huecos cuadrados de 68 mm; el color se funde con el fondo hacia los bordes."""
    h = MARCO_LADO / 2
    bx = np.sort(np.concatenate([np.linspace(-ancho / 2, ancho / 2, 521), xs - h, xs + h]))
    bz = np.sort(np.concatenate([np.linspace(-alto / 2, alto / 2, 241), [-h, h]]))
    X, Z = np.meshgrid(bx, bz)
    g = pv.StructuredGrid(X, np.zeros_like(X), Z).extract_surface()
    cen = g.cell_centers().points
    hueco = np.zeros(g.n_cells, bool)
    for x0 in xs:
        hueco |= (np.abs(cen[:, 0] - x0) < h) & (np.abs(cen[:, 2]) < h)
    g = g.extract_cells(np.flatnonzero(~hueco)).extract_surface(algorithm="dataset_surface")
    p = g.points
    d = np.sqrt((p[:, 0] / (ancho * 0.42)) ** 2 + (p[:, 2] / (alto * 0.40)) ** 2)
    t = np.clip((d - 0.35) / 0.65, 0, 1)
    t = t * t * (3 - 2 * t)
    c0, c1 = np.array(to_rgb(tema["pantalla"])), np.array(to_rgb(tema["fondo"]))
    g["rgb"] = (((1 - t)[:, None] * c0 + t[:, None] * c1) * 255).astype(np.uint8)
    return g


def _quad(p00, p10, p01, p11):
    """Cuadrilátero con coordenadas de textura (u a lo largo de p00→p10, v a lo largo de p00→p01)."""
    pts = np.array([p00, p10, p11, p01], float)
    m = pv.PolyData(pts, faces=[4, 0, 1, 2, 3])
    m.active_texture_coordinates = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float)
    return m


def rgba_campo(Z, tema, lim, alfa=1.0, alfa_cercano=0.55):
    """Imagen RGBA del campo (fila 0 = v = 0). NaN → región fuera de la validez del modelo: gris neutro
    semitransparente (deja ver los altavoces, sin sugerir ningún valor de presión)."""
    cm = tema["cmap"]
    v = np.clip((np.nan_to_num(Z) + lim) / (2 * lim), 0, 1)
    img = cm(v)
    nan = np.isnan(Z)
    img[..., 3] = alfa
    if nan.any():
        img[nan] = np.array(to_rgb(tema["cercano"]) + (alfa_cercano * alfa,))
    return (img * 255).astype(np.uint8)


class Escena:
    def __init__(self, r: dict, tema: dict, size=(1920, 1080), ssao=True, aa=True):
        geo = r["geo"]
        self.r, self.tema, self.geo = r, tema, geo
        pv.global_theme.allow_empty_mesh = True
        self.pl = pv.Plotter(off_screen=True, window_size=size, lighting="none")
        pl = self.pl
        pl.set_background(tema["fondo"])
        xs = geo.sources[:, 0]
        self.altavoces = [Altavoz(x) for x in xs]
        mat = dict(pbr=False, smooth_shading=True, specular=0.25, specular_power=30, diffuse=0.85, ambient=0.15)
        pl.add_mesh(_pantalla(xs, tema), scalars="rgb", rgb=True, lighting=False)  # mate, sin brillo: se funde con el fondo
        for a in self.altavoces:
            pl.add_mesh(a.marco, color=tema["marco"], **mat)
            pl.add_mesh(a.aro, color=tema["suspension"], **mat)
            pl.add_mesh(a.sus, color=tema["suspension"], **{**mat, "specular": 0.4})
            pl.add_mesh(a.cono, color=tema["cono"], **mat)
            pl.add_mesh(a.domo, color=tema["domo"], **{**mat, "specular": 0.5})
            for t in a.tornillos:
                pl.add_mesh(t, color=tema["tornillo"], **{**mat, "specular": 0.8})
        # receptores: discos pequeños; los de la zona brillante en ámbar
        for p, b in zip(geo.receivers, geo.bright):
            d = pv.Cylinder(center=(p[0], p[1], 0.006), direction=(0, 0, 1), radius=0.022 if b else 0.014,
                            height=0.012, resolution=32)
            pl.add_mesh(d, color=tema["acento"] if b else tema["receptor"], **mat)
        th = np.deg2rad(np.linspace(0, 180, 361))
        arco = pv.Spline(np.column_stack([3 * np.cos(th), 3 * np.sin(th), np.full(th.size, 0.002)]), 361)
        pl.add_mesh(arco, color=tema["receptor"], opacity=0.35, line_width=1.2, lighting=False)
        tb = np.degrees(np.arctan2(geo.receivers[geo.bright, 1], geo.receivers[geo.bright, 0]))
        th = np.deg2rad(np.linspace(tb.min() - 2.5, tb.max() + 2.5, 60))
        zb = pv.Spline(np.column_stack([3 * np.cos(th), 3 * np.sin(th), np.full(th.size, 0.003)]), 60)
        pl.add_mesh(zb.tube(radius=0.012), color=tema["acento"], lighting=False)
        # eje del haz (discontinuo)
        ub = np.array([np.cos(np.deg2rad(115)), np.sin(np.deg2rad(115)), 0])
        for k in range(0, 34, 2):
            seg = pv.Line(ub * (0.3 + 0.1 * k) + [0, 0, 0.003], ub * (0.3 + 0.1 * (k + 1)) + [0, 0, 0.003])
            pl.add_mesh(seg, color=tema["tinta_2"], line_width=1.6, lighting=False, opacity=0.8)
        # planos del campo (sin iluminación: el color es el del mapa)
        self.plano_h = _quad((-3.5, 0, 0), (3.5, 0, 0), (-3.5, 3.5, 0), (3.5, 3.5, 0))
        ub2 = ub * 3.5
        self.plano_v = _quad((0, 0, 0), (ub2[0], ub2[1], 0), (0, 0, L_Z), (ub2[0], ub2[1], L_Z))
        dummy = np.zeros((4, 4, 4), np.uint8)
        self.tex_h, self.tex_v = pv.Texture(dummy), pv.Texture(dummy)
        for t in (self.tex_h, self.tex_v):
            t.interpolate = True
        self.act_h = pl.add_mesh(self.plano_h, texture=self.tex_h, lighting=False)
        self.act_v = pl.add_mesh(self.plano_v, texture=self.tex_v, lighting=False, opacity=0.999)
        # luces: llave cálida suave, relleno frío, contraluz
        for pos, col, it in (((4, 8, 6), "#fff4e6", 0.9), ((-6, 5, 2), "#e6f0ff", 0.45), ((0, -3, 5), "#ffffff", 0.3)):
            lt = pv.Light(position=pos, focal_point=(0, 0, 0), color=col, intensity=it, light_type="scene light")
            pl.add_light(lt)
        if ssao:
            pl.enable_ssao(radius=0.03, bias=0.002, kernel_size=64, blur=True)
        if aa:
            pl.enable_anti_aliasing("ssaa")

    def campo(self, Zh, Zv, lim, alfa_v=0.42):
        self.tex_h.SetInputDataObject(_img(rgba_campo(Zh, self.tema, lim)))
        self.tex_v.SetInputDataObject(_img(rgba_campo(Zv, self.tema, lim, alfa=alfa_v)))

    def excursion(self, dys):
        for a, dy in zip(self.altavoces, dys):
            a.mover(dy)

    def camara(self, pos, foco, ang=30.0):
        c = self.pl.camera
        c.position, c.focal_point, c.up = pos, foco, (0, 0, 1)
        c.view_angle = ang
        self.pl.renderer.ResetCameraClippingRange()

    def encuadrar(self, direccion, ang, puntos, caja, iters=40):
        """Cámara en la dirección dada (vector desde el foco) que encaja los puntos 3D en la caja de píxeles
        (x0, y0, x1, y1), con el mayor tamaño posible."""
        d = np.asarray(direccion, float)
        d /= np.linalg.norm(d)
        pts = np.atleast_2d(puntos)
        foco = pts.mean(axis=0)
        dist = 10.0
        x0, y0, x1, y1 = caja
        for _ in range(iters):
            self.camara(foco + dist * d, foco, ang)
            p = self.a_pantalla(pts)
            bw, bh = np.ptp(p[:, 0]), np.ptp(p[:, 1])
            s = max(bw / (x1 - x0), bh / (y1 - y0))
            cx, cy = (p[:, 0].min() + p[:, 0].max()) / 2, (p[:, 1].min() + p[:, 1].max()) / 2
            c = self.pl.camera
            fwd = -d
            right = np.cross(fwd, (0, 0, 1))
            right /= np.linalg.norm(right)
            up = np.cross(right, fwd)
            px_m = 2 * dist * np.tan(np.deg2rad(ang) / 2) / self.pl.window_size[1]
            foco = foco + right * (cx - (x0 + x1) / 2) * px_m - up * (cy - (y0 + y1) / 2) * px_m
            dist *= s ** 0.8
        self.camara(foco + dist * d, foco, ang)
        return foco + dist * d, foco

    def a_pantalla(self, pts):
        """Coordenadas de pantalla (px, origen arriba a la izquierda) de puntos 3D."""
        ren = self.pl.renderer
        out = []
        h = self.pl.window_size[1]
        for p in np.atleast_2d(pts):
            ren.SetWorldPoint(*p, 1.0)
            ren.WorldToDisplay()
            x, y, _ = ren.GetDisplayPoint()
            out.append((x, h - y))
        return np.array(out)

    def imagen(self):
        self.pl.render()
        return self.pl.screenshot(return_img=True)


def _img(rgba: np.ndarray):
    """vtkImageData desde RGBA [ny, nx, 4] con la fila 0 en v = 0."""
    from vtkmodules.util.numpy_support import numpy_to_vtk
    from vtkmodules.vtkCommonDataModel import vtkImageData
    ny, nx, _ = rgba.shape
    im = vtkImageData()
    im.SetDimensions(nx, ny, 1)
    arr = numpy_to_vtk(rgba.reshape(-1, 4), deep=True)
    arr.SetName("rgba")
    im.GetPointData().SetScalars(arr)
    return im
