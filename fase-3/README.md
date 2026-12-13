# Fase 3: entregable final

**Estado:** informe generado (`entregables/informe/informe.pdf`).

## Entregable

**Trabajo de Investigación Formativa 3ra Fase**: informe extenso en PDF con la verificación de la versión base, los tres sistemas en los que la FrFT es el propagador exacto (osciladores 2D y 3D, oscilador en campo uniforme), los dos contraejemplos (pozo infinito y oscilador anarmónico), la explicación física y matemática y la clasificación final. Su carátula es la de la Fase 2, cambiando «2DA FASE» por «3RA FASE».

## Cómo regenerar el informe

Desde la raíz del repositorio:

```bash
pip install -r requirements.txt
python fase-2/simulaciones/run_all.py               # resultados (unos 90 s)
python fase-3/entregables/informe/generar_tablas.py # tablas LaTeX desde los resultados
cd fase-3/entregables/informe && latexmk -pdf informe.tex
```

Todas las cifras del informe se leen de `fase-2/resultados/`; ninguna se copia a mano.

| Archivo | Contenido |
|---|---|
| `entregables/informe/informe.tex` | Fuente LaTeX del informe. |
| `entregables/informe/generar_tablas.py` | Genera `tablas/*.tex` a partir de los resultados. |
| `entregables/informe/escudo_unsa.png` | Escudo de la carátula, extraído del PDF de la Fase 2. |
| `entregables/informe/informe.pdf` | Informe compilado. |
| `entregables/articulo/` | Versión artículo a dos columnas (`articulo.tex`, `articulo.pdf`). |
| `entregables/latex/` | Otra versión del documento de la Fase 3, organizada por secciones (`main.tex`, `sections/`, `references.bib`), preparada aparte. |
