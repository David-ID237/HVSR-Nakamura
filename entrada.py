"""Lectura y validación de los registros de tres componentes (N, E, Z)."""
import numpy as np
from obspy import Stream, UTCDateTime, read

ALIAS_CANAL = {'N': 'N', 'NS': 'N', 'E': 'E', 'EW': 'E', 'Z': 'Z', 'V': 'Z', 'UD': 'Z'}


def cargar_saf(ruta):
    """Lee un archivo SESAME ASCII (.saf): cabecera 'clave = valor', línea '####' y una columna por canal.

    Los canales se identifican por CHn_ID (V/Z, N, E). Devuelve (datos[3, n] en orden N, E, Z), fs, inicio.
    """
    cab, nlin_cab = {}, 0
    with open(ruta, 'r', encoding='latin-1') as fh:
        for linea in fh:
            nlin_cab += 1
            if linea.startswith('####'):
                break
            if '=' in linea:
                k, v = linea.split('=', 1)
                cab[k.strip().upper()] = v.strip()
        else:
            raise ValueError(f'{ruta}: no se encontró la línea de fin de cabecera (####).')
    if 'SAMP_FREQ' not in cab:
        raise ValueError(f'{ruta}: falta SAMP_FREQ en la cabecera.')
    fs = float(cab['SAMP_FREQ'])

    ids, i = [], 0
    while f'CH{i}_ID' in cab:
        ids.append(cab[f'CH{i}_ID'].strip().upper())
        i += 1
    columnas = {ALIAS_CANAL[c]: j for j, c in enumerate(ids) if c in ALIAS_CANAL}
    if set(columnas) != {'N', 'E', 'Z'}:
        raise ValueError(f'{ruta}: no pude identificar N, E y Z a partir de los canales {ids}.')

    raw = np.loadtxt(ruta, skiprows=nlin_cab, ndmin=2)
    if raw.shape[1] < len(ids):
        raise ValueError(f'{ruta}: {raw.shape[1]} columnas de datos, pero la cabecera declara {len(ids)} canales.')
    if 'NDAT' in cab and int(float(cab['NDAT'])) != raw.shape[0]:
        print(f'AVISO: NDAT={cab["NDAT"]} pero el archivo tiene {raw.shape[0]} muestras; se usan las leídas.')

    inicio = UTCDateTime(0)
    if 'START_TIME' in cab:
        anio, mes, dia, hora, minuto, seg = cab['START_TIME'].split()[:6]
        anio = int(anio)
        if anio < 100:  # '026' -> 2026 (el registrador escribe el año abreviado)
            anio += 2000
        inicio = UTCDateTime(anio, int(mes), int(dia), int(hora), int(minuto), 0) + float(seg)
    datos = np.vstack([raw[:, columnas[c]] for c in 'NEZ']).astype(float)
    return datos, fs, str(inicio)


def cargar(rutas):
    """Lee las 3 trazas y las recorta al intervalo común con obspy (Stream.trim)."""
    trazas = []
    for ruta in rutas:
        st = read(str(ruta))
        if len(st) != 1:
            raise ValueError(f'{ruta}: contiene {len(st)} trazas (¿huecos?); se requiere una por archivo.')
        trazas.append(st[0])
    fs = trazas[0].stats.sampling_rate
    if any(not np.isclose(t.stats.sampling_rate, fs) for t in trazas):
        raise ValueError('Las frecuencias de muestreo no coinciden. No se remuestrea automáticamente.')
    inicio = max(t.stats.starttime for t in trazas)
    fin = min(t.stats.endtime for t in trazas)
    if fin <= inicio:
        raise ValueError('Las tres componentes no tienen un intervalo temporal común.')
    st = Stream(trazas)
    st.trim(starttime=inicio, endtime=fin, nearest_sample=True)
    n = min(tr.stats.npts for tr in st)
    datos = np.vstack([np.asarray(tr.data[:n], dtype=float) for tr in st])
    return datos, fs, str(inicio)


def validar_datos(datos):
    """Rechaza NaN/inf y canales sin señal, que darían un H/V sin sentido."""
    for nombre, x in zip('NEZ', datos):
        if not np.isfinite(x).all():
            raise ValueError(f'La componente {nombre} contiene valores NaN o infinitos.')
        if np.ptp(x) == 0:
            raise ValueError(f'La componente {nombre} es constante (canal sin señal).')
