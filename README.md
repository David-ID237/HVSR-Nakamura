# HVSR interactivo (técnica de Nakamura)

Programa para conocer la **frecuencia fundamental del sitio** mediante el cociente espectral H/V (HVSR),
conocido como **técnica de Nakamura**. Parte de un registro de tres componentes (N, E, Z) y permite elegir
a mano los tramos y las ventanas que entran en el cálculo.

## Instalación

```bash
python -m venv .venv
source .venv/bin/activate      # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

Necesita una interfaz gráfica de matplotlib (por ejemplo, Tk; en Debian/Ubuntu: `sudo apt install python3-tk`).

## Uso

```bash
# un archivo por componente (cualquier formato que lea obspy)
python hvsr.py -N n.mseed -E e.mseed -Z z.mseed

# un solo archivo SESAME ASCII
python hvsr.py --saf registro.saf

# otro taper y otro suavizado
python hvsr.py --saf registro.saf --ventana hann --suavizado lineal --suav-param 0.4
```

`python hvsr.py --help` muestra todas las opciones.

1. **Excluir tramos:** arrastra sobre cualquier traza. `u` deshace, `c` limpia. Cierra la figura para seguir.
2. **Elegir ventanas:** clic en el panel inferior para descartar o restaurar. `a` todas, `n` ninguna,
   `i` invertir. Cierra la figura para calcular.

## Método

Para cada ventana: se quita la tendencia lineal, se aplica el taper, se calcula el espectro de amplitud y
se suaviza cada componente. Las horizontales se combinan con la media cuadrática:

    H/V = sqrt((N² + E²) / 2) / Z

La curva final es la media geométrica de las ventanas, con ±1 desviación estándar logarítmica.
Los picos tienen prominencia ≥ 0.2 y una separación mínima de 0.05 octavas. Son candidatos: no equivalen
automáticamente a la frecuencia fundamental.

## Resultados

En `resultados_hvsr/` (se cambia con `--salida`; los archivos existentes se sobrescriben):

| Archivo | Contenido |
|---|---|
| `hvsr.png` | Curva H/V media, dispersión y picos |
| `trazas_ventanas.png` | Trazas con ventanas usadas y exclusiones |
| `curvas.csv` | Media, sigma y curva de cada ventana |
| `resumen.json` | Parámetros, ventanas, exclusiones y picos |

## Referencia

Nakamura, Y. (1989). A method for dynamic characteristics estimation of subsurface using microtremor on the
ground surface. *Quarterly Report of the Railway Technical Research Institute*, 30(1), 25–33.

El suavizado, el ventaneo y la combinación de horizontales son decisiones de esta implementación, no parte
del artículo original.

## Organización del código

| Archivo | Contenido |
|---|---|
| `hvsr.py` | Programa principal: opciones, orden del flujo y guardado de resultados |
| `entrada.py` | Lectura de miniSEED y SAF, y validación de los datos |
| `seleccion.py` | Ventanas interactivas: excluir tramos y elegir ventanas |
| `procesamiento.py` | Ventaneo, taper, suavizado, cálculo H/V y búsqueda de picos |
| `graficos.py` | Figuras de resultados |
| `test_hvsr.py` | Pruebas automáticas |

Todos los archivos van en la misma carpeta.
