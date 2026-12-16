"""Figuras de resultados y utilidades de dibujo."""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter, NullFormatter


def decimar_minmax(t, x, nmax=20000):
    """Decimación visual que conserva picos (mín/máx por bloque) en vez de saltar muestras."""
    n = len(x)
    if n <= nmax:
        return t, x
    k = int(np.ceil(n / (nmax // 2)))
    m = (n // k) * k
    xb = x[:m].reshape(-1, k)
    base = np.arange(0, m, k)
    imin, imax = xb.argmin(axis=1), xb.argmax(axis=1)
    ii = np.empty(2 * len(base), dtype=int)
    ii[0::2] = base + np.minimum(imin, imax)
    ii[1::2] = base + np.maximum(imin, imax)
    return t[ii], x[ii]


def etiquetas_hz(ax, lo, hi):
    """Eje X logarítmico con números planos en Hz (0.5, 1, 2, 5, 10...)."""
    ax.set_xlim(lo, hi)
    ticks = []
    for mult in ((1, 2, 5), (1, 2, 3, 4, 5, 6, 7, 8, 9)):
        pot = np.arange(np.floor(np.log10(lo)) - 1, np.ceil(np.log10(hi)) + 1)
        ticks = [m * 10.0 ** p for p in pot for m in mult]
        ticks = [t for t in ticks if lo * (1 - 1e-9) <= t <= hi * (1 + 1e-9)]
        if len(ticks) >= 5:
            break
    ax.set_xticks(ticks)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
    ax.xaxis.set_minor_formatter(NullFormatter())


def guardar_trazas_ventanas(ruta, vis, fs, elegidas, intervalos):
    """Imagen estática con las 3 trazas, ventanas finales (coloreadas y numeradas) y exclusiones."""
    cmap = plt.get_cmap('tab20')
    fig, axes = plt.subplots(3, 1, sharex=True, figsize=(14, 7.5))
    for ax, (tt, xx), nombre in zip(axes, vis, 'NEZ'):
        ax.plot(tt, xx, lw=.5, color='black')
        ax.set_ylabel(nombre)
        for a, b in intervalos:
            ax.axvspan(a, b, color='tab:red', alpha=.25)
        for num, a, z in elegidas:
            ax.axvspan(a / fs, z / fs, color=cmap((num - 1) % 20), alpha=.28, lw=0)
    for j, (num, a, z) in enumerate(elegidas):
        axes[0].text((a + z) / 2 / fs, 1.02 + .08 * (j % 2), str(num), color=cmap((num - 1) % 20),
                     transform=axes[0].get_xaxis_transform(), ha='center', va='bottom',
                     fontsize=8, fontweight='bold', clip_on=False)
    axes[-1].set_xlabel('Tiempo desde el inicio común (s)')
    fig.suptitle(f'{len(elegidas)} ventanas usadas (color y número); exclusiones en rojo')
    fig.tight_layout()
    fig.savefig(ruta, dpi=180)
    plt.close(fig)


def graficar_hvsr(ruta, f, curvas, media, sigma, picos, gfmin, gfmax, hvmax=None):
    """Curva H/V media con su dispersión, las curvas por ventana y los picos. Guarda y deja la figura abierta."""
    vis_f = (f >= gfmin) & (f <= gfmax)
    fig, ax = plt.subplots(figsize=(10, 6))
    for curva in curvas:
        ax.semilogx(f, curva, lw=.6, alpha=.22, color='gray')
    ax.semilogx(f, media, lw=2, color='black', label='Media geométrica H/V')
    ax.fill_between(f, media * np.exp(-sigma), media * np.exp(sigma), alpha=.2, label='±1 σ logarítmica')
    for i in [i for i in picos if vis_f[i]][:8]:
        ax.plot(f[i], media[i], 'o', ms=4)
        ax.annotate(f'{f[i]:.2f} Hz', (f[i], media[i]), xytext=(4, 5), textcoords='offset points', fontsize=8)
    etiquetas_hz(ax, gfmin, gfmax)
    if vis_f.any():
        ax.set_ylim(0, hvmax or 1.15 * np.max(media[vis_f] * np.exp(sigma[vis_f])))
    ax.set(xlabel='Frecuencia (Hz)', ylabel='H/V', title='Cociente espectral HVSR')
    ax.grid(True, which='both', alpha=.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(ruta, dpi=180)
