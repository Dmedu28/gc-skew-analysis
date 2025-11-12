# 📈 Análisis de GC Skew en E. coli K-12

Este es un proyecto de bioinformática que analiza el genoma
completo de *Escherichia coli* K-12 (Accession: `NC_000913.3`) para calcular y visualizar el **GC Skew**.

El GC Skew es una medida de la asimetría de Guaninas (G) y Citosinas (C) en una hebra de ADN. 
Es una herramienta clásica en genómica bacteriana para ayudar a identificar 
el **origen (oriC)** y el **término (terC)** de la replicación del ADN.

## 📊 Resultados

El análisis se realizó utilizando un método de **ventana deslizante** (tamaño de ventana: 10,000 pb, paso: 1,000 pb). 
El gráfico resultante muestra claramente la forma de "V" característica, 
donde el skew cambia de positivo a negativo, cruzando el cero cerca del origen de replicación.

![Resultado del Análisis de GC Skew](gc_skew_plot.png)

## ⚙️ Tecnologías Utilizadas

* **Python 3:** Como lenguaje principal de programación.
* **Biopython:** Para leer el archivo del genoma en formato FASTA (`.fasta`).
* **Matplotlib:** Para la visualización de los datos y la creación del gráfico.

## 💻 Cómo ejecutar este proyecto

1.  Clona este repositorio en tu máquina local:
    ```bash
    git clone [https://github.com/Dmedu28/gc-skew-analysis.git](https://github.com/Dmedu28/gc-skew-analysis.git)
    ```
2.  Navega a la carpeta del proyecto:
    ```bash
    cd gc-skew-analysis
    ```
3.  Asegúrate de tener las librerías necesarias:
    ```bash
    pip install biopython matplotlib numpy
    ```
4.  Ejecuta el script de análisis:
    ```bash
    python analisis_genoma.py
    ```

El script procesará el archivo `.fasta`, e imprimirá los primeros 5 resultados en la terminal, generando el gráfico
`gc_skew_plot.png` y mostrandolo en una ventana emergente.


