"""Ventanas interactivas: exclusión de tramos y elección de ventanas."""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle
from matplotlib.widgets import SpanSelector

# matplotlib usa 'c' como «vista anterior»; aquí significa «limpiar»
plt.rcParams['keymap.back'] = [k for k in plt.rcParams['keymap.back'] if k != 'c']


def elegir_exclusiones(vis, fs, n):
    """Arrastrar en CUALQUIERA de las 3 trazas. u: deshacer. c: limpiar."""
    tmax = (n - 1) / fs
    fig, axes = plt.subplots(3, 1, sharex=True, figsize=(12, 7))
    for ax, (tt, xx), nombre in zip(axes, vis, 'NEZ'):
        ax.plot(tt, xx, lw=.5, color='black')
        ax.set_ylabel(nombre)
    axes[-1].set_xlabel('Tiempo desde el inicio común (s)')
    fig.suptitle('Arrastra en cualquier traza para EXCLUIR. u: deshacer, c: limpiar. Cierra para continuar.')
    intervalos, spans = [], []

    def redibujar():
        for grupo in spans:
            for s in grupo:
                s.remove()
        spans.clear()
        for a, b in intervalos:
            spans.append([ax.axvspan(a, b, color='tab:red', alpha=.25) for ax in axes])
        fig.canvas.draw_idle()

    def seleccionar(a, b):
        a, b = max(0.0, float(a)), min(tmax, float(b))
        if b > a:  # falso también si se arrastró completamente fuera del registro
            intervalos.append((a, b))
            redibujar()

    def tecla(event):
        if event.key == 'u' and intervalos:
            intervalos.pop()
            redibujar()
        elif event.key == 'c' and intervalos:
            intervalos.clear()
            redibujar()

    # un selector por eje (todos comparten la misma función)
    fig._selectores = [SpanSelector(ax, seleccionar, 'horizontal', useblit=True,
                                    props=dict(alpha=.2, facecolor='red'), interactive=False)
                       for ax in axes]
    fig.canvas.mpl_connect('key_press_event', tecla)
    fig.tight_layout()
    plt.show()
    return intervalos


def asignar_filas(candidatas):
    """Fila para cada ventana de modo que las de una misma fila no se traslapen."""
    fines, filas = [], []
    for a, z in candidatas:
        for r, fin in enumerate(fines):
            if fin <= a:
                fines[r] = z
                filas.append(r)
                break
        else:
            fines.append(z)
            filas.append(len(fines) - 1)
    return filas, len(fines)


def seleccionar_ventanas(vis, fs, candidatas, intervalos, activa_ini):
    """Todas las ventanas válidas se muestran numeradas; clic para descartar/restaurar."""
    n = len(candidatas)
    activa = np.array(activa_ini, dtype=bool)
    filas, nf = asignar_filas(candidatas)
    cmap = plt.get_cmap('tab20')

    fig = plt.figure(figsize=(14, 9))
    gs = fig.add_gridspec(4, 1, height_ratios=[1, 1, 1, .6 + .35 * nf], hspace=.08)
    trz = [fig.add_subplot(gs[0])]
    trz += [fig.add_subplot(gs[i], sharex=trz[0]) for i in (1, 2)]
    asel = fig.add_subplot(gs[3], sharex=trz[0])
    for ax, (tt, xx), nombre in zip(trz, vis, 'NEZ'):
        ax.plot(tt, xx, lw=.5, color='black')
        ax.set_ylabel(nombre)
        ax.tick_params(labelbottom=False)
    for ax in trz + [asel]:
        for a, b in intervalos:
            ax.axvspan(a, b, color='tab:red', alpha=.25)

    spans = [[ax.axvspan(a / fs, z / fs, color=cmap(k % 20), alpha=.25, lw=0) for ax in trz]
             for k, (a, z) in enumerate(candidatas)]
    rects, textos = [], []
    for k, ((a, z), r) in enumerate(zip(candidatas, filas)):
        rect = Rectangle((a / fs, r - .4), (z - a) / fs, .8, edgecolor='black', lw=.6)
        asel.add_patch(rect)
        rects.append(rect)
        textos.append(asel.text((a + z) / 2 / fs, r, str(k + 1), ha='center', va='center', fontsize=7))
    asel.set_ylim(-.6, nf - .4)
    asel.set_yticks([])
    asel.set_ylabel('Ventanas')
    asel.set_xlabel('Tiempo desde el inicio común (s)')

    def actualizar():
        for k in range(n):
            on = bool(activa[k])
            rects[k].set_facecolor(cmap(k % 20) if on else '0.85')
            rects[k].set_alpha(.75 if on else .5)
            rects[k].set_hatch('' if on else 'xxx')
            textos[k].set_alpha(1 if on else .35)
            for s in spans[k]:
                s.set_visible(on)
        fig.suptitle(f'Clic en una ventana (panel inferior) para DESCARTAR/RESTAURAR · a: todas · n: ninguna · '
                     f'i: invertir · cierra para continuar   →   activas: {int(activa.sum())}/{n}')
        fig.canvas.draw_idle()

    def clic(event):
        if event.inaxes is not asel or event.button != 1 or event.xdata is None:
            return
        tb = getattr(fig.canvas, 'toolbar', None)
        if tb is not None and getattr(tb, 'mode', ''):  # zoom/pan activo: no interferir
            return
        fila = int(round(event.ydata))
        for k, (a, z) in enumerate(candidatas):
            if filas[k] == fila and a / fs <= event.xdata <= z / fs:
                activa[k] = not activa[k]
                actualizar()
                return

    def tecla(event):
        if event.key == 'a':
            activa[:] = True
        elif event.key == 'n':
            activa[:] = False
        elif event.key == 'i':
            activa[:] = ~activa
        else:
            return
        actualizar()

    fig.canvas.mpl_connect('button_press_event', clic)
    fig.canvas.mpl_connect('key_press_event', tecla)
    actualizar()
    fig.subplots_adjust(left=.06, right=.99, top=.94, bottom=.07)
    plt.show()
    return [(k + 1, *candidatas[k]) for k in range(n) if activa[k]]
