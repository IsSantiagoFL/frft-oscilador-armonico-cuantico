# Fuente LaTeX — Fase 3

Esta carpeta contiene la **versión maestra editable** del entregable de la Fase 3.

## Regla principal

La versión entregada en Fase 2 se conserva como registro histórico. La Fase 3 debe construirse como una nueva versión ampliada; no se sobrescribe el entregable anterior.

## Estructura

- `main.tex`: documento maestro.
- `sections/`: capítulos y secciones.
- `figures/`: figuras generadas por las simulaciones.
- `references.bib`: bibliografía BibLaTeX/Biber.

## Compilación

```bash
pdflatex main.tex
biber main
pdflatex main.tex
pdflatex main.tex
```

## Estado actual

La estructura, introducción, marco teórico y metodología ya están creados.

La sección de resultados contiene marcadores explícitos porque la versión exacta del documento de Fase 2 todavía debe migrarse desde su fuente original. No debe reconstruirse de memoria.

## Próximos pasos

1. incorporar de forma fiel el contenido del documento entregado en Fase 2;
2. implementar las simulaciones de los cinco casos adicionales;
3. generar figuras y tablas automáticamente;
4. completar resultados y discusión;
5. actualizar conclusiones;
6. compilar y revisar el PDF final.
