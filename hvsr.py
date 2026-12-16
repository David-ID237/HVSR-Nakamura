#!/usr/bin/env python3
"""HVSR interactivo (técnica de Nakamura) para conocer la frecuencia fundamental del sitio.

Flujo: 1) excluir intervalos (arrastrar en cualquier traza)
       2) elegir ventanas (clic en el panel inferior para descartar/restaurar)
       3) cálculo H/V y resultados.

Ejemplos:
  python hvsr.py -N n.mseed -E e.mseed -Z z.mseed --ventana hann --suavizado lineal --suav-param 0.4
  python hvsr.py --saf registro.saf

Módulos: entrada (lectura), seleccion (ventanas interactivas), procesamiento (cálculo), graficos (figuras).
Este archivo contiene las opciones, el orden del flujo y el guardado de resultados.
"""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from entrada import cargar, cargar_saf, validar_datos
from graficos import decimar_minmax, graficar_hvsr, guardar_trazas_ventanas
from procesamiento import (SUAV_DEFECTO, SUAV_UNIDAD, SUAVIZADOS, VENTANAS, buscar_picos, calcular,
                           ventanas_validas)
from seleccion import elegir_exclusiones, seleccionar_ventanas


def leer_argumentos():
    """Define las opciones y valida las que no dependen de los datos. Devuelve (parser, args)."""
    p = argparse.ArgumentParser(description='HVSR interactivo (técnica de Nakamura) para conocer '
                                            'la frecuencia fundamental del sitio.',
                                formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    g = p.add_argument_group('trazas')
    g.add_argument('--saf', type=Path, default=None,
                   help='Archivo SESAME ASCII (.saf) con las 3 componentes (alternativa a -N -E -Z)')
    g.add_argument('-N', '--N', type=Path, help='Archivo componente N')
    g.add_argument('-E', '--E', type=Path, help='Archivo componente E')
    g.add_argument('-Z', '--Z', type=Path, help='Archivo componente Z')

    g = p.add_argument_group('ventaneo')
    g.add_argument('--ventanas', type=int, default=0,
                   help='Preselección inicial: N ventanas repartidas uniformemente (0 = todas). '
                        'Siempre puedes cambiarla a mano en la ventana interactiva.')
    g.add_argument('--duracion', type=float, default=60, help='Duración de ventana (s)')
    g.add_argument('--traslape', type=float, default=0.5, help='Fracción de traslape [0,1)')
    g.add_argument('--ventana', choices=VENTANAS, default='tukey', help='Taper aplicado a cada ventana')
    g.add_argument('--alpha-tukey', type=float, default=0.05, help='Fracción total cosenoidal de Tukey [0,1]')

    g = p.add_argument_group('suavizado')
    g.add_argument('--suavizado', choices=SUAVIZADOS, default='konno-ohmachi')
    g.add_argument('--suav-param', type=float, default=None,
                   help='b (konno-ohmachi, def. 40); Hz (lineal/triangular, def. 0.5); octavas (logaritmico, def. 0.33)')

    g = p.add_argument_group('bandas y gráfico')
    g.add_argument('--fmin', type=float, default=.2, help='Límite inferior de análisis (Hz)')
    g.add_argument('--fmax', type=float, default=20., help='Límite superior de análisis (Hz)')
    g.add_argument('--graf-fmin', type=float, default=None, help='Límite inferior del gráfico H/V (Hz); def. --fmin')
    g.add_argument('--graf-fmax', type=float, default=None, help='Límite superior del gráfico H/V (Hz); def. --fmax')
    g.add_argument('--graf-hvmax', type=float, default=None, help='Máximo del eje H/V; def. automático')
    p.add_argument('--salida', type=Path, default=Path('resultados_hvsr'))
    args = p.parse_args()

    if args.saf is None and not (args.N and args.E and args.Z):
        p.error('Indica --saf archivo.saf, o bien las tres componentes -N -E -Z.')
    if args.saf is not None and (args.N or args.E or args.Z):
        p.error('Usa --saf o -N/-E/-Z, no ambos.')
    if args.ventanas < 0 or args.duracion <= 0 or not 0 <= args.traslape < 1:
        p.error('Parámetros de ventaneo inválidos.')
    if not 0 <= args.alpha_tukey <= 1:
        p.error('--alpha-tukey debe estar en [0,1].')
    if args.fmin < 0 or args.fmax <= args.fmin:
        p.error('Banda de análisis inválida.')
    if args.suav_param is None:
        args.suav_param = SUAV_DEFECTO[args.suavizado]
    if args.suavizado != 'ninguno' and args.suav_param <= 0:
        p.error('--suav-param debe ser > 0.')
    return p, args


def ajustar_a_datos(p, args, fs, n):
    """Valida las opciones contra el registro, antes de la selección manual. Devuelve (fmax, gfmin, gfmax)."""
    fmax = min(args.fmax, fs / 2)
    if fmax < args.fmax:
        print(f'AVISO: --fmax={args.fmax:g} Hz supera Nyquist; se usa {fmax:g} Hz.')
    if args.fmin >= fmax:
        p.error(f'--fmin={args.fmin:g} Hz debe ser menor que la frecuencia máxima disponible ({fmax:g} Hz).')
    if not 8 <= int(round(args.duracion * fs)) <= n:
        p.error(f'--duracion={args.duracion:g} s no es válida para un registro de {n / fs:.1f} s.')
    gfmin = args.graf_fmin if args.graf_fmin is not None else args.fmin
    gfmax = args.graf_fmax if args.graf_fmax is not None else fmax
    if gfmin <= 0 or gfmax <= gfmin:
        p.error('Límites de gráfico inválidos (graf-fmin debe ser > 0 para eje logarítmico).')
    return fmax, gfmin, gfmax


def guardar_resultados(args, archivos, inicio, fs, fmax, gfmin, gfmax, intervalos, elegidas, descartadas,
                       f, curvas, media, sigma, picos):
    """Escribe curvas.csv y resumen.json."""
    cab = ['frecuencia_hz', 'media_hvsr', 'sigma_log', *[f'ventana_{num}' for num, _, _ in elegidas]]
    np.savetxt(args.salida / 'curvas.csv', np.column_stack([f, media, sigma, curvas.T]),
               delimiter=',', header=','.join(cab), comments='', fmt='%.8g')

    resumen = dict(archivos=[str(a) for a in archivos], inicio=inicio, fs=fs,
                   duracion_ventana=args.duracion, traslape=args.traslape,
                   taper=args.ventana, alpha_tukey=args.alpha_tukey if args.ventana == 'tukey' else None,
                   suavizado=args.suavizado, suavizado_param=args.suav_param,
                   ventanas_usadas=[dict(num=num, inicio_s=a / fs, fin_s=z / fs) for num, a, z in elegidas],
                   ventanas_descartadas=descartadas, exclusiones=intervalos,
                   banda_hz=[args.fmin, fmax], grafico_hz=[gfmin, gfmax],
                   picos_candidatos=[{'frecuencia_hz': float(f[i]), 'amplitud': float(media[i])} for i in picos])
    (args.salida / 'resumen.json').write_text(json.dumps(resumen, indent=2), encoding='utf-8')


def main():
    p, args = leer_argumentos()
    archivos = [args.saf] if args.saf else [args.N, args.E, args.Z]
    try:
        datos, fs, inicio = cargar_saf(args.saf) if args.saf else cargar(archivos)
        validar_datos(datos)
    except (OSError, TypeError, ValueError) as e:  # TypeError: formato desconocido para obspy
        raise SystemExit(f'ERROR al leer los datos: {e}') from e
    n = datos.shape[1]
    fmax, gfmin, gfmax = ajustar_a_datos(p, args, fs, n)

    print(f'Inicio común: {inicio}; fs={fs:g} Hz; duración={n/fs:.1f} s')
    print(f'Taper: {args.ventana}' + (f' (alpha={args.alpha_tukey})' if args.ventana == 'tukey' else '')
          + f'; suavizado: {args.suavizado}'
          + (f' ({args.suav_param:g} {SUAV_UNIDAD[args.suavizado]})' if args.suavizado != 'ninguno' else ''))
    args.salida.mkdir(parents=True, exist_ok=True)

    t = np.arange(n) / fs
    vis = [decimar_minmax(t, x) for x in datos]  # decimación visual calculada una sola vez

    intervalos = elegir_exclusiones(vis, fs, n)
    candidatas = ventanas_validas(n, fs, intervalos, args.duracion, args.traslape)
    if not candidatas:
        raise SystemExit('No quedan ventanas válidas.')
    activa_ini = np.ones(len(candidatas), dtype=bool)
    if 0 < args.ventanas < len(candidatas):
        activa_ini[:] = False
        activa_ini[np.unique(np.linspace(0, len(candidatas) - 1, args.ventanas).astype(int))] = True
    print(f'Ventanas válidas (fuera de exclusiones): {len(candidatas)}')

    elegidas = seleccionar_ventanas(vis, fs, candidatas, intervalos, activa_ini)
    if not elegidas:
        raise SystemExit('No se dejó ninguna ventana activa.')
    nums = {e[0] for e in elegidas}
    descartadas = [k + 1 for k in range(len(candidatas)) if (k + 1) not in nums]
    print(f'Usadas: {len(elegidas)}; descartadas por ti: {descartadas if descartadas else "ninguna"}')
    guardar_trazas_ventanas(args.salida / 'trazas_ventanas.png', vis, fs, elegidas, intervalos)

    f, curvas, media, sigma = calcular(datos, fs, [(a, z) for _, a, z in elegidas], args.fmin, fmax,
                                       args.ventana, args.alpha_tukey, args.suavizado, args.suav_param)
    picos = buscar_picos(f, media)

    graficar_hvsr(args.salida / 'hvsr.png', f, curvas, media, sigma, picos, gfmin, gfmax, args.graf_hvmax)
    guardar_resultados(args, archivos, inicio, fs, fmax, gfmin, gfmax, intervalos, elegidas, descartadas,
                       f, curvas, media, sigma, picos)

    print('\nPicos candidatos (NO equivalen automáticamente a modos):')
    for i in picos[:12]:
        print(f'  {f[i]:8.3f} Hz  H/V={media[i]:.3f}')
    print(f'Archivos guardados en: {args.salida}')
    plt.show()


if __name__ == '__main__':
    main()
