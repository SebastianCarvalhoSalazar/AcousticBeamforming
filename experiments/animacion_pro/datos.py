"""Datos de la animación profesional: todo sale del modelo y de los resultados del repositorio.

Las etapas, sus cifras y los FIR se calculan con las mismas funciones que la animación anterior
(``experiments/animacion_campo.py``), que a su vez leen los bancos de fuentes, los diseños publicados
(``results/diseno_pc68*``), el oráculo de Tikhonov (``results/robustez_oraculo.json``) y la
configuración de los FIR (``examples/fir_pc68.json``). Aquí solo se añade:

- el campo complejo en mallas finas (4 mm) para el render, con el mismo ``propagation.baffled_piston``;
- la excursión pico de cada cono, con la convención del repositorio (``design.py``): x = √2·|g·q|/(ω·Sd);
- el campo del pulso en el tiempo, por síntesis de Fourier de los bins del diseño FIR.

Ningún número se escribe a mano: el texto en pantalla se arma desde este módulo.
"""

from __future__ import annotations

import hashlib
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import animacion_campo as ac  # noqa: E402
from acoustic_beamforming.propagation import baffled_piston  # noqa: E402

CACHE = ROOT / "results" / "animacion_pro" / "_cache"
L_X, L_Y, L_Z = 3.5, 3.5, 1.2  # dominio: x ∈ [−3,5; 3,5], y ∈ [0; 3,5]; plano vertical z ∈ [0; 1,2]
DX_ARM = 0.004  # m, malla del campo armónico (λ = 34 cm a 1 kHz → 86 puntos por λ)
DX_PULSO = 0.008  # m, malla del pulso (λ = 12 cm en el bin más alto que se conserva → 15 puntos por λ)
PULSO_ENERGIA = 1 - 1e-6  # fracción de la energía del pulso de entrada que conservan los bins usados


def cargar() -> dict:
    r = ac.compute()
    r["fir"] = ac.compute_fir(r)
    ac.add_time_stages(r, r["fir"])
    return r


def malla_h(dx: float):
    x = np.arange(-L_X, L_X + 1e-9, dx)
    y = np.arange(0.0, L_Y + 1e-9, dx)
    X, Y = np.meshgrid(x, y)  # [ny, nx]
    return x, y, np.column_stack([X.ravel(), Y.ravel(), np.zeros(X.size)])


def malla_v(dx: float, beam_deg: float = ac.BEAM_DEG):
    """Plano vertical que contiene el eje del haz (115°), de la pantalla al borde del dominio."""
    s = np.arange(0.0, L_Y + 1e-9, dx)
    z = np.arange(0.0, L_Z + 1e-9, dx)
    S, Z = np.meshgrid(s, z)  # [nz, ns]
    u = np.array([np.cos(np.deg2rad(beam_deg)), np.sin(np.deg2rad(beam_deg))])
    return s, z, np.column_stack([S.ravel() * u[0], S.ravel() * u[1], Z.ravel()])


def r_cercano(a: float, f: float, c: float) -> float:
    """Radio fuera de la validez del modelo: 10·max(a, k·a²/2) (criterio de la documentación)."""
    k = 2 * np.pi * f / c
    return 10 * max(a, k * a**2 / 2)


def _cerca(pts, src, rmin):
    out = np.zeros(pts.shape[0], bool)
    for s in src:
        out |= np.sum((pts - s) ** 2, axis=1) < rmin**2
    return out


def _campo(src, pts, f, a, c, rho, qa, chunk=200_000):
    out = np.empty(pts.shape[0], complex)
    for i in range(0, pts.shape[0], chunk):
        out[i:i + chunk] = baffled_piston(src, pts[i:i + chunk], f, a, c=c, rho=rho) @ qa
    return out


def _cache_key(*parts) -> str:
    h = hashlib.sha256()
    for p in parts:
        h.update(np.ascontiguousarray(p).tobytes() if isinstance(p, np.ndarray) else repr(p).encode())
    return h.hexdigest()[:16]


def campo_armonico(r: dict, st: dict, dx: float = DX_ARM) -> dict:
    """Amplitud compleja P en los dos planos, normalizada al nivel RMS de la zona brillante del arreglo mostrado.

    Se anima Re{P·e^{jωt}}. NaN marca la región a menos de 10·max(a, ka²/2) de una fuente.
    """
    geo, a, c, rho = r["geo"], r["a"], r["c"], r["rho"]
    f = st["f_Hz"]
    qa = st["g"] * st["q"]
    key = _cache_key("arm", f, qa, dx, a, c, rho, L_X, L_Y, L_Z)
    fn = CACHE / f"arm_{st['key']}_{key}.npz"
    if fn.exists():
        d = np.load(fn)
        return {k: d[k] for k in d.files} | {"f": f}
    ref = ac._bright_rms(baffled_piston(geo.sources, geo.receivers, f, a, c=c, rho=rho) @ qa, geo.bright)
    rmin = r_cercano(a, f, c)
    x, y, ph = malla_h(dx)
    s, z, pv = malla_v(dx)
    Ph = _campo(geo.sources, ph, f, a, c, rho, qa) / ref
    Pv = _campo(geo.sources, pv, f, a, c, rho, qa) / ref
    Ph[_cerca(ph, geo.sources, rmin)] = np.nan
    Pv[_cerca(pv, geo.sources, rmin)] = np.nan
    out = {"h": Ph.reshape(y.size, x.size).astype(np.complex64), "v": Pv.reshape(z.size, s.size).astype(np.complex64),
           "x": x, "y": y, "s": s, "z": z, "rmin": np.float64(rmin), "ref_pa": np.float64(ref)}
    CACHE.mkdir(parents=True, exist_ok=True)
    np.savez(fn, **out)
    return out | {"f": f}


def excursion(r: dict, st: dict) -> dict:
    """Excursión pico compleja de cada cono [m], convención de design.py: x = √2·g·q/(jω·Sd).

    Etapas de diseño: el filtro tal como se diseñó (objetivo 1 Pa RMS). Etapa 1 (señal uniforme, sin nivel de
    diseño): escalada para 1 Pa RMS en la zona brillante del arreglo mostrado.
    """
    geo, a, c, rho = r["geo"], r["a"], r["c"], r["rho"]
    f = st["f_Hz"]
    w = 2 * np.pi * f
    sd = np.pi * a**2
    qa = st["g"] * st["q"]
    nivel = ac._bright_rms(baffled_piston(geo.sources, geo.receivers, f, a, c=c, rho=rho) @ qa, geo.bright)
    k = 1.0 / nivel if st["key"] == "normal" else 1.0
    X = np.sqrt(2) * k * qa / (1j * w * sd)
    return {"X": X, "peak_max_m": float(np.abs(X).max()), "nivel_pa": float(k * nivel),
            "escalado_a_1pa": st["key"] == "normal"}


def espectro_pulso(r: dict, key: str):
    """Datos espectrales del pulso con el FIR ``key`` en el arreglo mostrado: (f, fs, n_fft, kb, w, S, qa, keep).

    S: espectro del pulso de entrada en los bins kb; qa [n_f, 16]: velocidad de volumen de cada altavoz por Pa de
    entrada (FIR · transductor nominal · ganancia real del arreglo mostrado); keep: bins que guardan PULSO_ENERGIA.
    """
    from acoustic_beamforming.fir import fir_response
    from acoustic_beamforming.sources import load_source_bank

    fr = r["fir"]
    cfg = __import__("json").loads(ac.FIR_CONFIG.read_text(encoding="utf-8"))
    bank = load_source_bank(ac.FIR_CONFIG.parent / cfg["bank"])
    f, fs, n_fft, kb, w = fr["f"], fr["fs"], fr["n_fft"], fr["kb"], fr["w"]
    t = np.arange(n_fft) / fs
    S = np.fft.rfft(ac._ricker(t))[kb]
    e = w * np.abs(S) ** 2
    order = np.argsort(e)[::-1]
    keep = np.sort(order[:np.searchsorted(np.cumsum(e[order]) / e.sum(), PULSO_ENERGIA) + 1])
    V = fir_response(fr["designs"][key]["h"], f, fs)
    Q = V * bank.u_nominal[:, None] / bank.vg
    G = bank.gains[ac.EVAL][r["k_rep"] - ac.EVAL.start]  # [16, n_f]
    return f, fs, n_fft, kb, w, S, Q * G.T, keep


def campo_pulso(r: dict, key: str, dx: float = DX_PULSO) -> dict:
    """Espectro del campo del pulso en los dos planos, solo en los bins que guardan PULSO_ENERGIA del pulso.

    p(x, t) = (1/N)·Σ_k w_k·Re{P_k(x)·e^{j2πk·fs·t/N}}, igual que ``animacion_campo.snapshots``; P_k incluye el
    espectro del pulso de entrada, la respuesta del FIR (con su latencia), la ganancia de cada altavoz del arreglo
    mostrado y la propagación del modelo. Unidades: Pa por Pa de entrada.
    """
    fr = r["fir"]
    geo, a, c, rho = r["geo"], r["a"], r["c"], r["rho"]
    f, fs, n_fft, kb, w, S, qa, keep = espectro_pulso(r, key)
    fk = _cache_key("pulso", key, f[keep], qa[keep], S[keep], dx, a, c, rho, L_X, L_Y, L_Z)
    fn = CACHE / f"pulso_{key}_{fk}.npz"
    rmin = r_cercano(a, float(f[keep].max()), c)
    x, y, ph = malla_h(dx)
    s, z, pv = malla_v(dx)
    pts = np.vstack([ph, pv])
    if fn.exists():
        P = np.load(fn)["P"]
    else:
        P = np.empty((keep.size, pts.shape[0]), np.complex64)
        for j, i in enumerate(keep):
            P[j] = _campo(geo.sources, pts, f[i], a, c, rho, qa[i]) * S[i]
        CACHE.mkdir(parents=True, exist_ok=True)
        np.savez(fn, P=P)
    near = _cerca(pts, geo.sources, rmin)
    e = w * np.abs(S) ** 2
    return {"P": P, "kb": kb[keep], "w": w[keep], "fs": fs, "n_fft": n_fft, "near": near, "nh": ph.shape[0],
            "shape_h": (y.size, x.size), "shape_v": (z.size, s.size), "x": x, "y": y, "s": s, "z": z,
            "rmin": rmin, "f_max": float(f[keep].max()), "energia": float(e[keep].sum() / e.sum()),
            "n_bins": int(keep.size), "pts": pts}


def pulso_en(cp: dict, t: float) -> tuple[np.ndarray, np.ndarray]:
    """Presión del pulso [Pa por Pa de entrada] en los dos planos en el instante t [s]."""
    E = np.exp(2j * np.pi * cp["kb"] * cp["fs"] * t / cp["n_fft"]) * cp["w"]
    v = np.real(cp["P"].T @ E.astype(np.complex64)) / cp["n_fft"]
    v[cp["near"]] = np.nan
    nh = cp["nh"]
    return v[:nh].reshape(cp["shape_h"]), v[nh:].reshape(cp["shape_v"])
