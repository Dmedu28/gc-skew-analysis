import matplotlib.pyplot as plt

# Import del módulo SeqIO de Biopython para leer documentos FASTA
# Importamos numpy para cálculos numéricos
import numpy as np
from Bio import SeqIO


# --- NUEVA FUNCIÓN 1: Calcular GC Skew ---
def calcular_gc_skew(segmento_adn):
    """Calcula el GC Skew de una secuencia de ADN."""
    # Conversión a string y a mayúsculas (solo por si acaso)
    s = str(segmento_adn).upper()
    g = s.count("G")
    c = s.count("C")

    total_gc = g + c

    if total_gc == 0:
        # Si no hay G ni C, el skew es 0
        return 0.0
    else:
        # Fórmula: (G - C) / (G + C)
        skew = (g - c) / total_gc
        return skew


# odio las formulas :b


# --- NUEVA FUNCIÓN 2: Calcular Contenido GC ---
def calcular_gc_content(segmento_adn):
    """Calcula el contenido GC (porcentaje) de una secuencia de ADN."""
    s = str(segmento_adn).upper()

    if len(s) == 0:
        # Evitar división por cero si el segmento está vacío
        return 0.0

    g = s.count("G")
    c = s.count("C")

    gc_content = (g + c) / len(s) * 100
    return gc_content


# --- Carga del Genoma ---
archivo_fasta = "NC_000913.3.fasta"
print(f"Abriendo el archivo: {archivo_fasta}...")

try:
    genoma_record = next(SeqIO.parse(archivo_fasta, "fasta"))
    secuencia_adn = genoma_record.seq

    print(f"¡Éxito! Se cargó el genoma.")
    print(f"ID del genoma: {genoma_record.id}")
    print(f"Longitud total: {len(secuencia_adn)} pares de bases")
    print(f"Primeros 100 pb: {secuencia_adn[:100]}...")

    # --- PRUEBA RÁPIDA ---
    # Vamos a probar nuestras funciones con los primeros 1000 nucleótidos
    print("\n--- Prueba de funciones (primeros 1000 pb) ---")

    primer_tramo = secuencia_adn[:1000]

    gc_skew_prueba = calcular_gc_skew(primer_tramo)
    gc_content_prueba = calcular_gc_content(primer_tramo)

    # :.2f significa "formatear con 2 decimales"
    # :.4f significa "formatear con 4 decimales"
    print(f"Contenido GC: {gc_content_prueba:.2f}%")
    print(f"GC Skew: {gc_skew_prueba:.4f}")

    # --- PASO 4: Ventana Deslizante (Sliding Window) ---
    print("\n--- Iniciando análisis de Ventana Deslizante ---")

    # Parámetros:
    tamano_ventana = 10000  # Analizar en bloques de 10,000 pb
    paso = 1000  # Moverse de 1,000 en 1,000 pb

    # Listas para guardar los resultados
    posiciones = []
    valores_gc_skew = []
    valores_gc_content = []

    longitud_total = len(secuencia_adn)

    print(f"Longitud del genoma: {longitud_total} pb")
    print(f"Tamaño de ventana: {tamano_ventana} pb, Paso: {paso} pb")
    print("Procesando... (esto puede tomar unos segundos)")

    # El bucle de la ventana deslizante
    # range(inicio, fin, salto)
    for i in range(0, longitud_total - tamano_ventana, paso):
        # Definimos el inicio y el fin de la ventana actual
        inicio = i
        fin = i + tamano_ventana

        # Se guarda la posición central de la ventana para el eje X del gráfico
        posiciones.append(inicio + tamano_ventana // 2)

        # Extracción de el segmento de ADN de esta ventana
        segmento = secuencia_adn[inicio:fin]

        # Se calcula y guardan los valores
        valores_gc_skew.append(calcular_gc_skew(segmento))
        valores_gc_content.append(calcular_gc_content(segmento))

    print("¡Análisis de ventana completado!")

    # Se imprimen los primeros 5 resultados como prueba
    print("\n--- Primeros 5 resultados del análisis ---")
    print("Posición | GC Skew | GC Content")
    for j in range(5):
        print(
            f"{posiciones[j]:<8} | {valores_gc_skew[j]:<8.4f} | {valores_gc_content[j]:<8.2f}%"
        )

        # --- PASO 5: GRAFICAR LOS RESULTADOS ---
    print("\nCreando el gráfico...")

    # Crear una figura y un eje
    # figsize=(12, 6) define el tamaño en pulgadas (ancho, alto)
    fig, ax = plt.subplots(figsize=(12, 6))

    # Graficación de los datos: eje X = posiciones, eje Y = valores_gc_skew
    ax.plot(posiciones, valores_gc_skew, label="GC Skew", color="blue", linewidth=1)

    # --- BONUS: Añadir una línea en y=0 ---
    # Esto ayuda a ver dónde el skew cambia de positivo a negativo
    ax.axhline(0, color="black", linestyle="--", linewidth=0.5)

    # --- Añadir títulos y etiquetas ---
    ax.set_title(f"Análisis de GC Skew en {genoma_record.id}")
    ax.set_xlabel("Posición en el Genoma (pb)")
    ax.set_ylabel("Valor de GC Skew (G-C)/(G+C)")

    # --- Formatear los ejes ---
    # Para que los números grandes (millones) sean fáciles de leer
    ax.ticklabel_format(style="plain", axis="x")

    # --- Mostrar la leyenda y la cuadrícula ---
    ax.legend()
    ax.grid(True, linestyle=":", alpha=0.6)

    # --- Guardar y Mostrar el gráfico ---
    nombre_archivo_plot = "gc_skew_plot.png"
    plt.savefig(nombre_archivo_plot, dpi=300)  # dpi=300 para alta resolución
    print(f"¡Gráfico guardado como '{nombre_archivo_plot}'!")

    # plt.show() abrirá una ventana emergente con el gráfico
    plt.show()

except FileNotFoundError:
    print(f"ERROR: No se encontró el archivo '{archivo_fasta}'.")
    print("Asegúrate de que el archivo esté en la misma carpeta que el script.")
except Exception as e:
    print(f"Ocurrió un error: {e}")

# Azael easter egg (¿alguien revisará esto?)
