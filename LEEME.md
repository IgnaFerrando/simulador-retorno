# Simulador de retorno al sitio de lanzamiento

Sitio estático (HTML + JS). Incluye su propia copia de Pyodide 0.26.4 con numpy y pyERFA
(carpeta `pyodide/`), así que el modelo IAU 2006/2000A funciona aunque no haya internet.

## Opción 1: publicarlo en la web (link para abrir en cualquier navegador)

**Netlify Drop (sin cuenta de git, ~1 minuto)**
1. Entrá a https://app.netlify.com/drop
2. Arrastrá la carpeta `simulador-retorno` entera.
3. Te da un link `https://<nombre>.netlify.app`. Con una cuenta gratis podés cambiarle el nombre.

**GitHub Pages**
1. Creá un repositorio público (por ejemplo `simulador-retorno`) y subí todo el contenido de esta carpeta.
2. Settings → Pages → Source: "Deploy from a branch", rama `main`, carpeta `/ (root)`.
3. Queda en `https://<usuario>.github.io/simulador-retorno/`.

## Opción 2: sin internet, desde la compu (plan B para la presentación)

Hace falta Python 3 (no se puede abrir `index.html` con doble clic: el navegador bloquea
la carga de archivos locales).

- Windows: doble clic en `iniciar.bat`
- macOS / Linux: doble clic en `iniciar.command` (o `./iniciar.command` en la terminal)

Abre http://localhost:8765 en el navegador. Para cerrarlo, cerrá la ventana de la terminal.

## Datos
- `eop.json`: EOP diarios de IERS finals2000A (MJD 60676–61735: de enero de 2025 a fines de noviembre de 2027).
- `frames.py`: el mismo código Python que corre en el navegador (pyERFA), para validarlo aparte.
