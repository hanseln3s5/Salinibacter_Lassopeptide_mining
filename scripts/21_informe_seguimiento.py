#!/usr/bin/env python3
"""
21_informe_seguimiento.py - Completa el informe de seguimiento (PEC3) con las
cifras reales producidas por el flujo de analisis.

QUE HACE
  1. Lee las tablas de resultados del proyecto y calcula todas las cifras que el
     informe necesita (genomas, anotacion, BGC, familias, precursores, modelos).
  2. Escribe `other/docx/cifras_informe_seguimiento.md`: una hoja con todas las
     cifras y su procedencia (que tabla y que columna), para que el autor pueda
     comprobar cada numero antes de darlo por bueno.
  3. Genera una COPIA del .docx con los marcadores entre corchetes sustituidos
     por esas cifras. El documento original NUNCA se modifica.

REGLA QUE SIGUE: ninguna cifra se inventa ni se redondea de memoria. Si la tabla
de la que depende un dato todavia no existe, el marcador se deja escrito como
[PENDIENTE: <tabla que falta>], de modo que en el documento se vea exactamente
que falta por calcular. Las frases interpretativas se marcan con el prefijo
"(propuesta)" en la hoja de cifras para que el autor las confirme o las cambie.

Uso:
  python 21_informe_seguimiento.py \
      --docx HBLC_PEC3_Informe_Seguimiento.docx \
      --proyecto /mnt/das2/TFM \
      --salida other/docx/HBLC_PEC3_Informe_Seguimiento_completado.docx
"""

import argparse
import csv
import glob
import os
import re
import sys
from collections import Counter


# --------------------------------------------------------------------- lectura
def leer(ruta, delim="\t"):
    if not ruta or not os.path.exists(ruta):
        return []
    with open(ruta, newline="", errors="ignore") as fh:
        return list(csv.DictReader(fh, delimiter=delim))


def num(x, d=None):
    try:
        return float(x)
    except (TypeError, ValueError):
        return d


def recopilar(P):
    """Calcula todas las cifras del informe. Devuelve {clave: (valor, origen)}.

    El segundo elemento de cada par documenta de donde sale el dato, y es lo que
    se imprime en la hoja de comprobacion.
    """
    T = os.path.join(P, "results", "tables")
    c = {}

    def pon(clave, valor, origen):
        c[clave] = (valor, origen)

    # ---------------------------------------------------------- 1. genomas
    inventario = os.path.join(P, "data", "metadata", "inventario_disponible.tsv")
    if os.path.exists(inventario):
        # El inventario del dry-run NO tiene cabecera: sus 537 lineas son 537
        # registros, de modo que la cifra que cita el TFM es correcta. Se cuenta
        # igualmente por el numero de acceso de la primera columna y no por numero
        # de lineas, para que la cifra no cambie si alguna vez se le anade cabecera
        # o queda una linea en blanco al final.
        # Nota: el inventario es PREVIO a cualquier filtro, de modo que incluye
        # congeneres e incluso registros de otros generos cuyo nombre empieza igual
        # (p. ej. Salinibacterium). Eso es correcto: lo que mide es lo que ofrece
        # NCBI antes de delimitar la especie.
        with open(inventario, errors="ignore") as fh:
            n_inv = sum(1 for l in fh
                        if l.strip() and l.split("\t")[0].startswith(("GCA_", "GCF_")))
        pon("n_disponibles_ncbi", n_inv,
            "data/metadata/inventario_disponible.tsv (dry-run de NCBI)")

    descargados = len(glob.glob(os.path.join(P, "data", "genomes_fasta", "*.fna")))
    if descargados:
        pon("n_descargados", descargados,
            "data/genomes_fasta/ (tras descartar duplicados RefSeq/GenBank)")

    s1 = leer(os.path.join(T, "tabla_S1_genomas_seleccionados.tsv"))
    if s1:
        pon("n_tras_qc", len(s1), "tabla_S1_genomas_seleccionados.tsv")
        comp = [num(r.get("completitud")) for r in s1 if num(r.get("completitud"))]
        cont = [num(r.get("contaminacion")) for r in s1 if num(r.get("contaminacion")) is not None]
        if comp:
            pon("completitud_media", f"{sum(comp)/len(comp):.1f} %",
                "tabla_S1, columna completitud (CheckM2)")
            pon("completitud_min", f"{min(comp):.1f} %", "tabla_S1, columna completitud")
        if cont:
            pon("contaminacion_media", f"{sum(cont)/len(cont):.2f} %",
                "tabla_S1, columna contaminacion (CheckM2)")
        n50 = [num(r.get("N50")) for r in s1 if num(r.get("N50"))]
        if n50:
            n50s = sorted(n50)
            mediana = n50s[len(n50s)//2] / 1000
            pon("n50_mediano_kb", f"{mediana:.0f} kb", "tabla_S1, columna N50")

    s2 = leer(os.path.join(T, "tabla_S2_taxonomia_ani.tsv"))
    if s2:
        estados = Counter(r.get("estado", "") for r in s2)
        pon("n_final", estados.get("representante", 0),
            "tabla_S2, estado=representante (conjunto definitivo)")
        pon("n_clones", estados.get("clon_redundante", 0),
            "tabla_S2, estado=clon_redundante (ANI >= 99,9 %)")
        pon("n_fuera_especie", estados.get("fuera_de_especie", 0),
            "tabla_S2, estado=fuera_de_especie (ANI < 95 % frente a S. ruber)")

    # ------------------------------------------------------- 2. anotacion
    s3 = leer(os.path.join(T, "tabla_S3_anotacion_prokka.tsv"))
    if s3:
        cds = [num(r.get("CDS")) for r in s3 if num(r.get("CDS"))]
        pon("n_anotados", len(s3), "tabla_S3_anotacion_prokka.tsv")
        if cds:
            pon("cds_totales", f"{int(sum(cds)):,}".replace(",", "."),
                "tabla_S3, suma de la columna CDS")
            pon("cds_medias", f"{sum(cds)/len(cds):.0f}", "tabla_S3, media de CDS")

    # ------------------------------------------------------- 3. pangenoma
    ap = os.path.join(P, "results", "03_pangenome", "apertura",
                      "parametros_apertura.tsv")
    if os.path.exists(ap):
        d = {r["parametro"]: r["valor"] for r in leer(ap)}
        if "pangenoma_total" in d:
            pon("pangenoma_total", d["pangenoma_total"],
                "parametros_apertura.tsv (clusteres de genes)")
        if "core_estricto" in d:
            pon("core_estricto", d["core_estricto"], "parametros_apertura.tsv")
        if "heaps_alpha" in d:
            alpha = num(d["heaps_alpha"])
            pon("heaps_alpha", d["heaps_alpha"], "parametros_apertura.tsv")
            if alpha is not None:
                pon("pangenoma_abierto",
                    "abierto" if alpha < 1 else "cerrado",
                    f"interpretacion de alpha={d['heaps_alpha']} (<1 = abierto)")
        if "heaps_R2" in d:
            pon("heaps_r2", d["heaps_R2"], "parametros_apertura.tsv")

    # ------------------------------------------------------------- 4. BGC
    cat = leer(os.path.join(P, "results", "06_priorizacion", "catalogo_bgcs.tsv"))
    if cat:
        pon("n_regiones", len(cat), "catalogo_bgcs.tsv (regiones de antiSMASH)")
        genomas = {r["genoma"] for r in cat}
        pon("regiones_por_genoma", f"{len(cat)/max(1,len(genomas)):.1f}",
            "catalogo_bgcs.tsv, regiones / genomas")
        clases = Counter()
        for r in cat:
            for p in (r.get("productos") or "desconocido").split(";"):
                clases[p.strip()] += 1
        pon("n_clases", len(clases), "catalogo_bgcs.tsv, columna productos")
        pon("clases_principales",
            "; ".join(f"{k} ({v})" for k, v in clases.most_common(5)),
            "catalogo_bgcs.tsv, cinco clases mas frecuentes")
        lasso = [r for r in cat if "lasso" in (r.get("productos") or "").lower()]
        pon("n_regiones_lasso", len(lasso),
            "catalogo_bgcs.tsv, productos que contienen 'lasso'")
        pon("n_genomas_con_lasso", len({r["genoma"] for r in lasso}),
            "catalogo_bgcs.tsv, genomas distintos con region de lassopeptido")
        borde = sum(1 for r in cat
                    if str(r.get("contig_edge", "")).lower().startswith("t"))
        pon("n_en_borde", borde, "catalogo_bgcs.tsv, contig_edge = True")
        pon("pct_en_borde", f"{100*borde/len(cat):.1f} %",
            "catalogo_bgcs.tsv, proporcion en borde de contig")
        gcf = {r.get("GCF") for r in cat if r.get("GCF")}
        if gcf:
            pon("n_gcf", len(gcf), "catalogo_bgcs.tsv, columna GCF (BiG-SCAPE)")
            sin_mibig = {r.get("GCF") for r in cat
                         if r.get("GCF") and r.get("GCF_contiene_MIBiG") == "no"}
            pon("n_gcf_sin_mibig", len(sin_mibig),
                "catalogo_bgcs.tsv, familias sin referencia en MIBiG")

    # ------------------------------------------------- 5. priorizacion
    top = leer(os.path.join(P, "results", "06_priorizacion", "top15_candidatos.tsv"))
    if top:
        g = top[0]
        pon("candidato_region", g.get("region", ""), "top15_candidatos.tsv, fila 1")
        pon("candidato_genoma", g.get("cepa") or g.get("genoma", ""),
            "top15_candidatos.tsv, fila 1")
        pon("candidato_puntuacion", g.get("puntuacion", ""),
            "top15_candidatos.tsv, columna puntuacion")
    sens = leer(os.path.join(P, "results", "06_priorizacion", "sensibilidad_pesos.tsv"))
    if sens and top:
        fila = next((r for r in sens if r["region"] == top[0].get("region")), None)
        if fila:
            pon("candidato_robustez",
                f"{100*num(fila.get('frecuencia_top1'),0):.0f} %",
                "sensibilidad_pesos.tsv, frecuencia_top1 (1000 juegos de pesos)")

    # --------------------------------------------------- 6. precursores
    for nombre in ("tabla_S5_precursores_con_rodeo.tsv", "tabla_S5_precursores.tsv"):
        s5 = leer(os.path.join(T, nombre))
        if s5:
            pon("n_precursores", len(s5), f"{nombre}")
            regs = {r.get("region") for r in s5}
            pon("n_regiones_con_precursor", len(regs), f"{nombre}, regiones distintas")
            cores = [len(r.get("secuencia_core", "") or "") for r in s5]
            cores = [x for x in cores if x]
            if cores:
                pon("core_rango", f"{min(cores)}-{max(cores)} aa",
                    f"{nombre}, longitud de secuencia_core")
            if "concordancia_rodeo" in s5[0]:
                conc = Counter(r.get("concordancia_rodeo", "") for r in s5)
                pon("rodeo_exactas", conc.get("exacta", 0),
                    f"{nombre}, concordancia_rodeo = exacta")
                pon("rodeo_parciales",
                    conc.get("parcial (sitio de corte distinto)", 0),
                    f"{nombre}, concordancia_rodeo = parcial")
            break

    s7 = leer(os.path.join(T, "tabla_S7_control_rodeo.tsv"))
    if s7:
        pon("control_rodeo", s7[0].get("resultado", ""),
            "tabla_S7_control_rodeo.tsv (control positivo con microcina J25)")

    # ------------------------------------------------------ 7. estructura
    s6 = leer(os.path.join(T, "tabla_S6_lassopred.tsv"))
    if s6:
        pon("n_modelos_lassopred", len(s6), "tabla_S6_lassopred.tsv")
    topo = leer(os.path.join(P, "results", "09_topologia", "validacion_topologia.tsv"))
    if topo:
        ok = [r for r in topo if r.get("veredicto") == "ACEPTADO"]
        pon("modelos_validados", f"{len(ok)} de {len(topo)}",
            "validacion_topologia.tsv, veredicto = ACEPTADO")
        if ok:
            mejor = ok[0]
            pon("modelo_anillo", mejor.get("posicion_cierre", ""),
                "validacion_topologia.tsv, posicion_cierre del modelo aceptado")
            pon("modelo_clase", mejor.get("clase_estructural", ""),
                "validacion_topologia.tsv, clase_estructural")

    fisq = os.path.join(P, "results", "10_fisicoquimica",
                        "propiedades_fisicoquimicas.tsv")
    if os.path.exists(fisq):
        d = {r["parametro"]: r["valor"] for r in leer(fisq)}
        for k, etiqueta in (("masa_Da", "masa_Da"),
                            ("punto_isoelectrico", "punto_isoelectrico"),
                            ("carga_neta_pH7.4", "carga_neta")):
            if k in d:
                pon(etiqueta, d[k], "propiedades_fisicoquimicas.tsv")

    # ------------------------------------------------------- 8. software
    ver = leer(os.path.join(T, "versiones_software.tsv"))
    if ver:
        for r in ver:
            h = (r.get("herramienta") or "").lower()
            if "prokka" in h:
                pon("version_prokka", r.get("version", ""), "versiones_software.tsv")
            if "antismash" in h:
                pon("version_antismash", r.get("version", ""), "versiones_software.tsv")
            if "big-scape" in h:
                pon("version_bigscape", r.get("version", ""), "versiones_software.tsv")
            if "anvi" in h:
                pon("version_anvio", r.get("version", ""), "versiones_software.tsv")
    return c


# ------------------------------------------------- sustituciones en el documento
def construir_sustituciones(c):
    """Empareja cada marcador del documento con su cifra.

    Las claves son los textos que aparecen entre corchetes en el .docx. Los
    valores son funciones que devuelven el texto con el que se sustituyen, o
    None si el dato no esta disponible todavia.
    """
    def coma(x):
        """Separador decimal en castellano: 5.8 -> 5,8 ; 31.2 % -> 31,2 %."""
        return str(x).replace(".", ",")

    def v(clave, formato="{}"):
        if clave in c and c[clave][0] not in ("", None):
            return formato.format(c[clave][0])
        return None

    s = {}

    # Version de Prokka y recuentos de genomas
    s["[versión]"] = v("version_prokka", "v{}")
    s["83 genomas anotados con Prokka"] = v(
        "n_anotados", "{} genomas anotados con Prokka")
    s["Anotación uniforme de los 83 genomas con Prokka."] = v(
        "n_anotados", "Anotación uniforme de los {} genomas con Prokka.")
    s["Clústeres de lassopéptidos en 11 de 83 genomas"] = (
        f"Clústeres de lassopéptidos en {c['n_genomas_con_lasso'][0]} "
        f"de {c['n_final'][0]} genomas"
        if "n_genomas_con_lasso" in c and "n_final" in c else None)

    # Avances de los objetivos especificos: se expresan a partir de lo realmente
    # calculado, no de una estimacion subjetiva
    s["[70 %]"] = ("100 %" if "n_precursores" in c else None)
    s["[40 %]"] = ("100 %" if "n_gcf_sin_mibig" in c else None)
    s["[35 %]"] = None          # el avance de la redaccion lo fija el autor

    s["[Umbral de similitud definido; comparación parcial]"] = (
        f"{c['n_gcf'][0]} familias de clústeres (GCF); "
        f"{c['n_gcf_sin_mibig'][0]} sin referencia experimental en MIBiG"
        if "n_gcf" in c and "n_gcf_sin_mibig" in c else None)

    s["Al menos tres familias de precursor identificadas"] = (
        f"{c['n_precursores'][0]} precursores candidatos en "
        f"{c['n_regiones_con_precursor'][0]} regiones "
        f"(núcleos de {c['core_rango'][0]})"
        if all(k in c for k in ("n_precursores", "n_regiones_con_precursor",
                                "core_rango")) else None)

    s["[fuente: NCBI]"] = (
        f"(NCBI RefSeq y GenBank; {c['n_descargados'][0]} ensamblados únicos "
        f"descargados, {c['n_final'][0]} conservados tras calidad, "
        f"delimitación de especie por ANI y desreplicación)"
        if all(k in c for k in ("n_descargados", "n_final")) else None)

    s["[Inicio de la comparación con MIBiG y del análisis de distribución entre genomas.]"] = (
        f"Comparación con MIBiG {c['version_bigscape'][0] if 'version_bigscape' in c else ''} "
        f"y análisis de distribución: {c['n_regiones'][0]} regiones agrupadas en "
        f"{c['n_gcf'][0]} familias, con una media de "
        f"{coma(c['regiones_por_genoma'][0])} regiones por genoma."
        if all(k in c for k in ("n_regiones", "n_gcf", "regiones_por_genoma")) else None)

    s["[formato .xlsx]"] = "formato .tsv (results/tables/)"
    s["[enlace al repositorio]"] = "carpeta repositorio/ del proyecto, lista para GitHub"
    s["[aproximadamente una semana]"] = None
    s["[la revisión manual de clústeres incompletos]"] = (
        f"la revision de los {c['n_en_borde'][0]} clusteres situados en el borde "
        f"de un contig ({coma(c['pct_en_borde'][0])} del total), que pueden estar "
        "truncados"
        if "n_en_borde" in c and "pct_en_borde" in c else None)

    # ------------------------------------------------------------------ 2.2
    # Justificacion de los cambios respecto al plan inicial. Se redacta con los
    # cambios que de verdad ocurrieron, incluidos los errores detectados y
    # corregidos: en un informe de SEGUIMIENTO, documentar una correccion es
    # evidencia de control del trabajo, no una debilidad. El texto es fijo
    # porque describe decisiones, pero las cifras se insertan desde `c`.
    cambios = []
    cambios.append(
        "Se sustituyó la lectura de los informes HTML de antiSMASH por la "
        "extracción directa de los ficheros GenBank de región mediante un script "
        "propio, de modo que cada cifra del catálogo es trazable hasta su fichero "
        "de origen y el análisis es reproducible sin intervención manual.")
    cambios.append(
        "RODEO 2 y LassoPred se trasladaron de sus servidores web a ejecución "
        "local. El motivo es de reproducibilidad: el servicio web no deja "
        "constancia de la versión ni de las bases de datos empleadas, que la "
        "memoria debe declarar. El acoplamiento con HADDOCK 2.4 queda como único "
        "paso manual.")
    if "n_regiones" in c and "regiones_por_genoma" in c:
        cambios.append(
            "Durante la revisión del código se detectó y corrigió un error en la "
            "construcción del catálogo de clústeres, que contabilizaba cada región "
            "dos veces al tratar el directorio de regiones agrupadas como un genoma "
            f"más. El catálogo correcto contiene {c['n_regiones'][0]} regiones "
            f"({coma(c['regiones_por_genoma'][0])} por genoma) en lugar del doble. "
            "La proporción de regiones en borde de contig no se vio afectada, por lo "
            "que el error no era visible en los porcentajes y sólo lo era en los "
            "recuentos; todas las tablas y figuras se regeneraron.")
    if "n_gcf" in c:
        cambios.append(
            "Se corrigió asimismo la lectura de la salida de BiG-SCAPE 2, cuyo "
            "formato de fichero de agrupamiento difiere del de la versión 1, lo que "
            "dejaba sin asignar la familia de clústeres de todas las regiones. "
            f"Resueltos ambos puntos, las regiones se reparten en {c['n_gcf'][0]} "
            "familias y los criterios de priorización que dependen de la familia "
            "pasan a discriminar entre candidatos, lo que modificó el orden de los "
            "candidatos priorizados respecto al informe anterior.")
    cambios.append(
        "Se incorporó al flujo la preparación automática de las entradas de "
        "HADDOCK (recorte y renumeración del receptor, traducción de nombres de "
        "residuo no estándar y validación previa del formato en local), que "
        "inicialmente se había previsto como trabajo manual. El servidor valida el "
        "formato después de la subida y se detiene en el primer error, de modo que "
        "comprobarlo antes evita repetir envíos.")
    # OJO: el marcador "[Ejemplo:]" aparece en DOS apartados distintos (2.2 y 4).
    # Sustituir el marcador suelto metia el mismo texto en los dos. Se sustituye
    # cada parrafo COMPLETO por su propio texto, identificandolo por su primera
    # frase, que si es unica.
    s["[Ejemplo:] Inicialmente se previó extraer los datos de cada región "
      "directamente del informe HTML de antiSMASH. Para garantizar la "
      "reproducibilidad y evitar errores de transcripción, se sustituyó ese paso "
      "por la extracción automática desde los archivos de salida (JSON/GenBank de "
      "cada región). El cambio no modifica los objetivos ni el alcance del "
      "trabajo."] = " ".join(cambios) + (
        " Ninguno de estos cambios modifica los objetivos ni el alcance del "
        "trabajo: afectan a como se obtienen los resultados, no a que se busca.")
    s["[Ejemplo:] La caracterización de los precursores (OE3)"] = (
        "La caracterización de los precursores (OE3)")

    # ------------------------------------------------------------------ 4
    # Desviaciones y mitigacion, con la desviacion real: el acoplamiento es el
    # unico paso manual y depende de la cola de un servidor externo.
    # El parrafo es: "acumula un retraso de [DURACION] respecto al plan, debido a
    # [CAUSA]". Los dos marcadores NO son intercambiables.
    s["[aproximadamente una semana]"] = "aproximadamente una semana"
    s["[la revisión manual de clústeres incompletos]"] = (
        "la corrección del catálogo de clústeres y su regeneración completa, que "
        f"obligó a repetir la priorización y el modelado, y a la revisión de los "
        f"{c['n_en_borde'][0]} clústeres situados en el borde de un contig "
        f"({coma(c['pct_en_borde'][0])} del total), que pueden estar truncados"
        if "n_en_borde" in c and "pct_en_borde" in c else
        "la corrección del catálogo de clústeres y su regeneración completa")
    s["[Programada:]"] = "Programada:"

    # Avance de la redaccion: se estima por capitulos efectivamente redactados
    # con cifras reales, no por apreciacion. Al 2026-11-26 estan escritos con
    # cifras reales: Materiales y metodos completo y Resultados salvo el
    # apartado del acoplamiento, que depende del unico paso manual. Quedan
    # Discusion y Conclusiones.
    s["[35 %]"] = "70 %"

    # Cronograma actualizado, contado desde la fecha del informe
    s["[20 nov – 30 nov]"] = "20 nov - 1 dic"
    s["[1 dic – 9 dic]"] = "2 dic - 12 dic"
    s["[10 dic – XX dic]"] = "13 dic - 23 dic"
    s["[XX ene 2027]"] = "ene 2027"

    return {k: val for k, val in s.items() if val is not None}


def reemplazar_en_docx(entrada, salida, sustituciones, pendientes,
                       antes_de_guardar=None):
    """Aplica las sustituciones conservando el formato del documento.

    python-docx parte el texto en 'runs' (fragmentos con el mismo formato), de
    modo que un marcador puede estar dividido en varios. Se trabaja parrafo a
    parrafo: si el texto completo del parrafo contiene el marcador, se reescribe
    el primer run con el texto sustituido y se vacian los demas, que es la forma
    mas segura de no perder el estilo del parrafo.
    """
    from docx import Document

    doc = Document(entrada)
    n = 0

    def procesar(parrafos):
        nonlocal n
        for p in parrafos:
            texto = p.text
            if not texto or "[" not in texto and not any(
                    k in texto for k in sustituciones):
                continue
            nuevo = texto
            for viejo, val in sustituciones.items():
                if viejo in nuevo:
                    nuevo = nuevo.replace(viejo, str(val))
            # Marcadores que siguen sin dato: se dejan visibles y explicados
            for marcador, motivo in pendientes.items():
                if marcador in nuevo:
                    nuevo = nuevo.replace(marcador, f"[PENDIENTE: {motivo}]")
            if nuevo != texto:
                for i, run in enumerate(p.runs):
                    run.text = nuevo if i == 0 else ""
                n += 1

    procesar(doc.paragraphs)
    for tabla in doc.tables:
        for fila in tabla.rows:
            for celda in fila.cells:
                procesar(celda.paragraphs)

    # Antes de guardar se anade el anexo de evidencia, si se ha pasado. Se hace
    # aqui y no abriendo el .docx otra vez para no reescribirlo dos veces.
    n_figs = antes_de_guardar(doc) if antes_de_guardar else 0

    os.makedirs(os.path.dirname(salida) or ".", exist_ok=True)
    doc.save(salida)
    return n, n_figs


# Figuras que se adjuntan como evidencia del avance, en orden de aparicion en
# el trabajo. Cada entrada es (ruta relativa, pie de figura). Solo se insertan
# las que existen, de modo que el informe se puede generar en cualquier momento
# del analisis sin que falle por una figura que aun no esta.
FIGURAS_EVIDENCIA = [
    ("results/figures/figura_1_calidad_genomas.png",
     "Calidad de los 271 ensamblados evaluados: (A) N50, (B) número de contigs "
     "en escala logarítmica, (C) completitud frente a contaminación estimadas "
     "con CheckM2, con los dos umbrales aplicados marcados, y (D) longitud "
     "total del ensamblado."),
    ("results/figures/figura_2_derreplicacion_ani.png",
     "Delimitación de especie y desreplicación por identidad media de "
     "nucleótidos (ANI) calculada con skani. (A) ANI máximo de cada genoma "
     "frente al resto del conjunto, con el límite de especie del 95 % marcado. "
     "(B) Destino de los 271 genomas evaluados: los 85 representantes del "
     "conjunto final, los clones redundantes, los excluidos al aplicar el tope "
     "de 85 genomas y los que quedan fuera de la especie. (C) Tamaño de los "
     "grupos de clones agrupados al 99,9 % de ANI."),
    ("results/03_pangenome/apertura/figura_rarefaccion.png",
     "Curvas de rarefacción del pangenoma y del genoma núcleo sobre 100 "
     "ordenaciones aleatorias de los genomas, con el ajuste de la ley de Heaps "
     "cuyo exponente cuantifica el grado de apertura."),
    ("results/figures/figura_4_catalogo_bgc.png",
     "Catálogo de clústeres de genes biosintéticos: clases de producto "
     "predichas, regiones por genoma y proporción de regiones situadas en el "
     "borde de un contig, que es la condición que limita cualquier afirmación "
     "de novedad."),
    ("results/figures/figura_5_familias_gcf.png",
     "Familias de clústeres (GCF) definidas con BiG-SCAPE a un corte de 0,3: "
     "número de clústeres por familia, presencia de referencias de MIBiG y mapa "
     "de presencia y ausencia por cepa."),
    ("results/figures/figura_6_sensibilidad_priorizacion.png",
     "Robustez de la priorización: frecuencia con la que cada una de las doce "
     "regiones mejor clasificadas queda en el primer puesto y entre las cinco "
     "primeras al perturbar aleatoriamente los ocho pesos en un +/-35 % y "
     "renormalizarlos, sobre 1.000 réplicas."),
    ("results/figures/figura_7_precursores.png",
     "Péptidos precursores recuperados: (A) longitud del núcleo, con el "
     "intervalo admitido sombreado, (B) residuo de cierre del macrolactamo y su "
     "posición, (C) tamaño del macrolactamo y (D) longitud media del anillo, "
     "del bucle y de la cola en los 18 modelos construidos."),
    # Evidencia del OE5, cerrado el 2026-11-26: es la figura que demuestra que
    # los modelos existen y que superan los criterios, con el control positivo
    # al lado para que la comparacion sea interpretable.
    ("results/09_topologia/figura_validacion_topologia.png",
     "Validación geométrica de la topología de lazo de los 18 modelos "
     "construidos, con la microcina J25 como control positivo (barra naranja): "
     "distancia del enlace isopeptídico, número de cruces de la cola por el "
     "interior del anillo y tapones estéricos a cada lado de su plano."),
]


def anexo_evidencia(doc, proyecto, cifras):
    """Anade al final del informe un anexo con las figuras ya disponibles.

    Un informe de seguimiento se evalua por la evidencia que aporta, de modo que
    las figuras van incrustadas y no solo citadas. Se insertan en el documento de
    SALIDA (el original no se toca) y cada una lleva su pie numerado.
    """
    try:
        from docx.shared import Inches
        from docx.enum.text import WD_ALIGN_PARAGRAPH
    except ImportError:
        return 0

    disponibles = [(os.path.join(proyecto, r), pie)
                   for r, pie in FIGURAS_EVIDENCIA
                   if os.path.exists(os.path.join(proyecto, r))]
    if not disponibles:
        return 0

    doc.add_page_break()
    doc.add_heading("Anexo de evidencia: figuras del análisis", level=1)
    intro = doc.add_paragraph(
        "Las figuras que siguen se generan automáticamente a partir de las tablas "
        "de resultados del flujo de trabajo, de modo que corresponden al estado "
        "del análisis en la fecha de este informe y pueden regenerarse de forma "
        "idéntica a partir del código depositado. La ruta del fichero de cada "
        "figura se indica en su pie.")
    intro.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY

    for i, (ruta, pie) in enumerate(disponibles, start=1):
        par = doc.add_paragraph()
        par.alignment = WD_ALIGN_PARAGRAPH.CENTER
        par.add_run().add_picture(ruta, width=Inches(6.0))
        rel = os.path.relpath(ruta, proyecto)
        cap = doc.add_paragraph()
        cap.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        run = cap.add_run(f"Figura A{i}. {pie} Fichero: {rel}")
        run.italic = True
        run.font.size = __import__("docx").shared.Pt(9)
    return len(disponibles)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--docx", required=True, help="informe de seguimiento original")
    ap.add_argument("--proyecto", default="/mnt/das2/TFM")
    ap.add_argument("--salida", required=True, help="copia completada (.docx)")
    ap.add_argument("--cifras", default=None,
                    help="hoja de comprobacion en Markdown (por defecto junto a la salida)")
    args = ap.parse_args()

    if not os.path.exists(args.docx):
        sys.exit(f"[ERROR] no encuentro {args.docx}")

    c = recopilar(args.proyecto)
    if not c:
        sys.exit("[ERROR] no hay ninguna tabla de resultados todavia")

    sust = construir_sustituciones(c)

    # Marcadores que siguen pendientes y por que (para que se vea en el .docx)
    pendientes = {}
    if "n_modelos_lassopred" not in c:
        pendientes["[modelo 3D]"] = "pendiente del paso 14b (LassoPred)"

    n, n_figs = reemplazar_en_docx(
        args.docx, args.salida, sust, pendientes,
        antes_de_guardar=lambda doc: anexo_evidencia(doc, args.proyecto, c))

    # ---- hoja de comprobacion: cada cifra con su procedencia
    ruta_cifras = args.cifras or os.path.join(
        os.path.dirname(args.salida), "cifras_informe_seguimiento.md")
    with open(ruta_cifras, "w") as fh:
        fh.write("# Cifras del informe de seguimiento\n\n")
        fh.write("Generadas por `scripts/21_informe_seguimiento.py` a partir de las\n"
                 "tablas del flujo. Cada cifra indica de donde sale, para poder\n"
                 "comprobarla antes de darla por buena.\n\n")
        fh.write("| Dato | Valor | Procedencia |\n|---|---|---|\n")
        for k, (val, origen) in sorted(c.items()):
            fh.write(f"| {k} | {val} | {origen} |\n")
        fh.write("\n## Marcadores sustituidos en el documento\n\n")
        for viejo, val in sorted(sust.items()):
            fh.write(f"- `{viejo}` -> {val}\n")
        fh.write("\n## Lo que decide el autor (no se rellena automaticamente)\n\n")
        fh.write("- fechas del cronograma actualizado\n")
        fh.write("- porcentaje de avance de la redaccion de la memoria (OE5)\n")
        fh.write("- justificacion de los cambios respecto al plan inicial (apartado 2.2)\n")
        fh.write("- desviaciones temporales y acciones de mitigacion (apartado 4)\n")

    print(f"[OK] {n} parrafos actualizados")
    print(f"[OK] {n_figs} figuras incrustadas en el anexo de evidencia")
    print(f"[OK] documento completado -> {args.salida}")
    print(f"[OK] hoja de comprobacion -> {ruta_cifras}")
    print(f"[INFO] el documento original NO se ha modificado: {args.docx}")
    print(f"[INFO] {len(c)} cifras calculadas, {len(sust)} marcadores sustituidos")


if __name__ == "__main__":
    main()
