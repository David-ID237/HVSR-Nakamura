"""Cálculo del H/V: ventaneo, taper, suavizado, cociente espectral y picos."""
import numpy as np
from scipy import fft as sp_fft
from scipy import signal

VENTANAS = ['tukey', 'hann', 'hamming', 'blackman', 'bartlett', 'cosine', 'rectangular']
SUAVIZADOS = ['konno-ohmachi', 'lineal', 'triangular', 'logaritmico', 'ninguno']
SUAV_DEFECTO = {'konno-ohmachi': 40.0, 'lineal': 0.5, 'triangular': 0.5, 'logaritmico': 0.33, 'ninguno': 0.0}
SUAV_UNIDAD = {'konno-ohmachi': 'b', 'lineal': 'Hz (ancho total)', 'triangular': 'Hz (semiancho)',
               'logaritmico': 'octavas (ancho total)', 'ninguno': ''}
SEP_PICOS_OCT = 0.05  # separación mínima entre picos (octavas)


def ventanas_validas(n, fs, intervalos, longitud, traslape):
    tam = int(round(longitud * fs))
    paso = max(1, int(round(tam * (1 - traslape))))
    if tam < 8 or tam > n:
        raise ValueError('Duración de ventana inválida para los datos.')
    ini = np.arange(0, n - tam + 1, paso)
    a, b = ini / fs, (ini + tam) / fs
    mala = np.zeros(len(ini), dtype=bool)
    for c, d in intervalos:
        mala |= (a < d) & (b > c)
    return [(int(i), int(i + tam)) for i in ini[~mala]]


def taper(tipo, n, alpha):
    """Ventana de ponderación temporal aplicada a cada ventana de datos."""
    if tipo == 'tukey':
        return signal.windows.tukey(n, alpha)
    if tipo == 'rectangular':
        return np.ones(n)
    return signal.windows.get_window(tipo, n, fftbins=False)


def _pesos(tipo, centros, f, p):
    """Matriz de pesos (len(centros), len(f)); f y centros > 0."""
    if tipo == 'konno-ohmachi':
        x = p * np.log10(f[None, :] / centros[:, None])
        w = np.ones_like(x)
        nz = np.abs(x) > 1e-12
        w[nz] = (np.sin(x[nz]) / x[nz]) ** 4
        return w
    if tipo == 'lineal':
        return (np.abs(f[None, :] - centros[:, None]) <= p / 2).astype(float)
    if tipo == 'triangular':
        return np.clip(1 - np.abs(f[None, :] - centros[:, None]) / p, 0, None)
    if tipo == 'logaritmico':
        return (np.abs(np.log2(f[None, :] / centros[:, None])) <= p / 2).astype(float)
    raise ValueError(tipo)


def suavizar_lote(tipo, p, fpos, S2, banda, bloque=128):
    """Suaviza TODOS los espectros a la vez.

    S2: (k, npos) espectros de amplitud en frecuencias positivas `fpos`.
    banda: máscara booleana sobre fpos (centros donde se evalúa).
    Devuelve (k, banda.sum()). El espectro completo se usa como entrada, así la
    banda de análisis no sufre efecto de borde.
    """
    if tipo == 'ninguno':
        return S2[:, banda]
    centros = fpos[banda]
    out = np.empty((S2.shape[0], len(centros)))
    for i in range(0, len(centros), bloque):
        w = _pesos(tipo, centros[i:i + bloque], fpos, p)
        out[:, i:i + bloque] = ((w @ S2.T) / np.maximum(w.sum(axis=1), 1e-30)[:, None]).T
    return out


def calcular(datos, fs, ventanas, fmin, fmax, tipo_ventana, alpha, tipo_suav, p_suav):
    """ventanas: lista de (i0, i1) de igual longitud. Todo vectorizado por lotes."""
    tam = ventanas[0][1] - ventanas[0][0]
    f = np.fft.rfftfreq(tam, 1 / fs)
    pos = f > 0
    fpos = np.ascontiguousarray(f[pos])
    banda = (fpos >= fmin) & (fpos <= fmax)
    if not banda.any():
        raise ValueError('No hay frecuencias positivas dentro de la banda seleccionada.')
    w = taper(tipo_ventana, tam, alpha)
    lote = max(1, int(1.5e7 // (3 * tam)))  # limita memoria
    curvas = []
    for i in range(0, len(ventanas), lote):
        sub = ventanas[i:i + lote]
        X = np.stack([datos[:, a:z] for a, z in sub])               # (nb, 3, tam)
        X = signal.detrend(X, axis=-1, type='linear')
        X *= w
        S = np.abs(sp_fft.rfft(X, axis=-1, workers=-1))[:, :, pos]  # (nb, 3, npos)
        nb = len(sub)
        sm = suavizar_lote(tipo_suav, p_suav, fpos, np.ascontiguousarray(S.reshape(nb * 3, -1)), banda)
        sm = sm.reshape(nb, 3, -1)
        h = np.sqrt((sm[:, 0] ** 2 + sm[:, 1] ** 2) / 2)
        curvas.append(h / np.maximum(sm[:, 2], np.finfo(float).tiny))
    curvas = np.vstack(curvas)
    log = np.log(np.maximum(curvas, np.finfo(float).tiny))
    media = np.exp(log.mean(axis=0))
    sigma = log.std(axis=0, ddof=1) if len(curvas) > 1 else np.zeros_like(media)
    return fpos[banda], curvas, media, sigma


def buscar_picos(f, media, prominencia=.2, sep_oct=SEP_PICOS_OCT):
    """Índices de los picos de mayor a menor amplitud, separados al menos `sep_oct` octavas.

    La separación es logarítmica: una distancia fija en Hz ocultaría picos vecinos a baja frecuencia.
    """
    elegidos = []
    for i in sorted(signal.find_peaks(media, prominence=prominencia)[0], key=lambda i: media[i], reverse=True):
        if all(abs(np.log2(f[i] / f[j])) >= sep_oct for j in elegidos):
            elegidos.append(int(i))
    return elegidos
