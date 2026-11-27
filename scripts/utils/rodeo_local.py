#!/usr/bin/env python2
# -*- coding: utf-8 -*-
"""
rodeo_local.py - Ejecuta RODEO 2 COMPLETAMENTE OFFLINE sobre un GenBank local.

PROBLEMA: aunque el README de RODEO 2 menciona el uso de ficheros .gbk locales,
la funcion que obtiene los datos (entrez_utils.get_gb_handles) solo resuelve
accesiones de proteina consultando NCBI por Entrez. Ejecutar asi el analisis
tiene tres inconvenientes para un trabajo reproducible:
  (i)   depende de la disponibilidad del servicio y de la red,
  (ii)  obliga a que cada gen tenga accesion publica, cosa que no ocurre con
        nuestra reanotacion homogenea con Prokka, y
  (iii) los resultados pueden cambiar si NCBI actualiza el registro.

SOLUCION (sin modificar el codigo de RODEO): este envoltorio sustituye en
memoria la funcion de descarga por una que abre el fichero GenBank local, y
despues invoca el programa principal con normalidad. RODEO localiza el gen de
referencia por su locus_tag, de modo que basta pasarle el locus_tag de un gen
del cluster. El resto del analisis (busqueda de ORF cortos, hmmscan frente a
Pfam-A, heuristicas y clasificador de lassopeptidos) es exactamente el original.

Uso (dentro del entorno de RODEO, Python 2.7, y desde el directorio de RODEO):
    python rodeo_local.py --gbk /ruta/region.gbk --locus PROKKA_00123 \
        -- -out /ruta/salida -pt lasso -min 20 -max 120 -ft cds -fn 8 -ex -print
Todo lo que vaya despues de `--` se pasa tal cual a RODEO.
"""

import argparse
import os
import sys


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gbk", required=True, help="GenBank local de la region")
    ap.add_argument("--locus", required=True,
                    help="locus_tag (o protein_id) del gen de referencia del cluster")
    ap.add_argument("resto", nargs=argparse.REMAINDER,
                    help="argumentos que se pasan a RODEO despues de --")
    args = ap.parse_args()

    gbk = os.path.abspath(args.gbk)
    if not os.path.exists(gbk):
        sys.exit("[ERROR] no existe %s" % gbk)

    # El codigo de RODEO espera ejecutarse desde su propio directorio (usa rutas
    # relativas para confs/ y hmm_dir/), de modo que se anade al path de import.
    rodeo_dir = os.environ.get("RODEO_DIR", os.getcwd())
    sys.path.insert(0, rodeo_dir)

    import record_processing

    # ---- sustitucion de la descarga por la lectura del fichero local.
    # Se devuelve una lista con un unico descriptor abierto, que es justo lo que
    # el codigo original espera recibir de Entrez.
    def get_gb_handles_local(query):
        return [open(gbk)]

    record_processing.get_gb_handles = get_gb_handles_local

    # Algunos modulos importan la funcion directamente; se parchea tambien ahi
    try:
        import entrez_utils
        entrez_utils.get_gb_handles = get_gb_handles_local
    except ImportError:
        pass

    # ---- se construye la linea de ordenes de RODEO: la "query" es el locus_tag
    extra = args.resto
    if extra and extra[0] == "--":
        extra = extra[1:]
    sys.argv = ["rodeo_main.py", args.locus] + list(extra)

    import rodeo_main
    print("[rodeo_local] GenBank: %s" % gbk)
    print("[rodeo_local] gen de referencia (locus_tag): %s" % args.locus)
    print("[rodeo_local] argumentos RODEO: %s" % " ".join(extra))
    rodeo_main.__main__()


if __name__ == "__main__":
    main()
