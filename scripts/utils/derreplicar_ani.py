#!/usr/bin/env python3
"""
derreplicar_ani.py - Verificacion de especie y desreplicacion por ANI.

Entrada admitida (lo que haya disponible):
  --matriz  matriz completa de skani triangle --full-matrix
  --pares   salida de fastANI (consulta, referencia, ANI, fragmentos...)
  --gtdbtk  resumen de GTDB-Tk (opcional, solo informativo en la tabla)
  --calidad tabla S1 del paso 02 (para elegir el mejor representante de cada grupo)

Logica:
 1. Grafo de genomas unidos por aristas con ANI >= --ani-especie. La componente
    conexa que contiene el genoma de referencia (cepa tipo) define la especie;
    cualquier genoma fuera de ella se marca como "fuera_de_especie" y se excluye.
 2. Dentro de la especie, se agrupan los genomas con ANI >= --ani-clon
    (clones/replicas) y se conserva un unico representante por grupo: el de
    mayor completitud, menor contaminacion, mayor N50 y menos contigs.
 3. Se enlazan los representantes en --outdir y se escribe la tabla final.
"""

import argparse
import csv
import os
import shutil


def nombre(ruta):
    """Normaliza una ruta de FASTA a su identificador de genoma."""
    b = os.path.basename(ruta)
    for ext in (".fna.gz", ".fna", ".fasta", ".fa"):
        if b.endswith(ext):
            return b[: -len(ext)]
    return b


def cargar_pares_skani(ruta):
    """Lee la matriz completa de skani (formato PHYLIP-like) y devuelve
    {(a,b): ani}. La primera linea es el numero de genomas; despues, una fila
    por genoma con su nombre y los valores de identidad."""
    pares, etiquetas, filas = {}, [], []
    if not ruta or not os.path.exists(ruta):
        return pares
    with open(ruta) as fh:
        lineas = [l.rstrip("\n") for l in fh if l.strip()]
    if not lineas:
        return pares
    cuerpo = lineas[1:] if lineas[0].strip().isdigit() else lineas
    for linea in cuerpo:
        campos = linea.split("\t") if "\t" in linea else linea.split()
        etiquetas.append(nombre(campos[0]))
        filas.append(campos[1:])
    for i, a in enumerate(etiquetas):
        for j, b in enumerate(etiquetas):
            if i >= j or j >= len(filas[i]):
                continue
            try:
                v = float(filas[i][j])
            except ValueError:
                continue
            pares[(a, b)] = pares[(b, a)] = v
    return pares


def cargar_pares_fastani(ruta):
    """Lee la salida de fastANI: col1 consulta, col2 referencia, col3 ANI."""
    pares = {}
    if not ruta or not os.path.exists(ruta):
        return pares
    with open(ruta) as fh:
        for linea in fh:
            c = linea.split()
            if len(c) < 3:
                continue
            a, b, v = nombre(c[0]), nombre(c[1]), float(c[2])
            if a == b:
                continue
            # Con pares reciprocos asimetricos se toma el maximo (criterio
            # conservador al declarar clones).
            pares[(a, b)] = max(v, pares.get((a, b), 0.0))
            pares[(b, a)] = pares[(a, b)]
    return pares


def componentes(nodos, pares, umbral):
    """Componentes conexas del grafo de genomas con ANI >= umbral (union-find
    sencillo por busqueda en anchura)."""
    vecinos = {n: set() for n in nodos}
    for (a, b), v in pares.items():
        if v >= umbral and a in vecinos and b in vecinos:
            vecinos[a].add(b)
            vecinos[b].add(a)
    vistos, grupos = set(), []
    for n in nodos:
        if n in vistos:
            continue
        pila, grupo = [n], []
        vistos.add(n)
        while pila:
            x = pila.pop()
            grupo.append(x)
            for y in vecinos[x]:
                if y not in vistos:
                    vistos.add(y)
                    pila.append(y)
        grupos.append(sorted(grupo))
    return grupos


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--matriz", default=None)
    ap.add_argument("--pares", default=None)
    ap.add_argument("--gtdbtk", default=None)
    ap.add_argument("--calidad", required=True)
    ap.add_argument("--genomes", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--tabla", required=True)
    ap.add_argument("--grupos", required=True)
    ap.add_argument("--ani-especie", type=float, default=95.0)
    ap.add_argument("--ani-clon", type=float, default=99.9)
    ap.add_argument("--referencia", default="")
    ap.add_argument("--n-objetivo", type=int, default=0,
                    help="numero maximo de genomas en el conjunto final "
                         "(0 = sin tope). Se aplica DESPUES de delimitar la "
                         "especie y desreplicar, conservando los de mas calidad")
    args = ap.parse_args()

    genomas = sorted(nombre(f) for f in os.listdir(args.genomes) if f.endswith(".fna"))
    if not genomas:
        raise SystemExit(f"[ERROR] sin genomas en {args.genomes}")

    pares = cargar_pares_skani(args.matriz) or cargar_pares_fastani(args.pares)
    if not pares:
        print("[AVISO] sin datos de ANI: se conservan todos los genomas sin desreplicar")

    # Calidad por genoma (para elegir representantes)
    cal = {}
    with open(args.calidad, newline="") as fh:
        for fila in csv.DictReader(fh, delimiter="\t"):
            cal[fila["genoma"]] = fila

    # Taxonomia GTDB (solo anotacion informativa en la tabla final)
    gtdb = {}
    if args.gtdbtk and os.path.exists(args.gtdbtk):
        with open(args.gtdbtk, newline="") as fh:
            for fila in csv.DictReader(fh, delimiter="\t"):
                gtdb[fila.get("user_genome", "")] = fila.get("classification", "")

    def clave_calidad(g):
        """Clave de ordenacion: mas completitud, menos contaminacion, mas N50,
        menos contigs. Se usa para quedarse con el mejor clon de cada grupo."""
        c = cal.get(g, {})
        f = lambda k, d: float(c.get(k) or d)
        return (-f("completitud", 100), f("contaminacion", 0), -f("N50", 0), f("n_contigs", 1e9))

    # ---- 1. delimitacion de especie
    grupos_especie = componentes(genomas, pares, args.ani_especie)
    if args.referencia:
        principal = next((g for g in grupos_especie
                          if any(x.startswith(args.referencia) for x in g)), None)
    else:
        principal = None
    if principal is None:  # sin referencia identificada: la componente mayor
        principal = max(grupos_especie, key=len) if grupos_especie else genomas
    fuera = [g for g in genomas if g not in set(principal)]

    # ---- 2. desreplicacion de clones dentro de la especie
    grupos_clon = componentes(principal, pares, args.ani_clon)
    representantes, asignacion = [], {}
    for i, grupo in enumerate(grupos_clon, start=1):
        rep = sorted(grupo, key=clave_calidad)[0]
        representantes.append(rep)
        for g in grupo:
            asignacion[g] = (f"grupo_{i:03d}", rep, len(grupo))

    # ---- 2b. recorte al tamano objetivo, ya dentro de la especie
    # Se ordenan los representantes por calidad y se conservan los mejores. La
    # cepa tipo se mantiene siempre, por ser el ancla de comparacion.
    excluidos_por_tope = []
    if args.n_objetivo and len(representantes) > args.n_objetivo:
        orden = sorted(representantes, key=clave_calidad)
        if args.referencia:
            ref = [g for g in orden if g.startswith(args.referencia)]
            resto = [g for g in orden if not g.startswith(args.referencia)]
            orden = ref + resto
        excluidos_por_tope = orden[args.n_objetivo:]
        representantes = orden[:args.n_objetivo]
        print(f"[INFO] recorte al objetivo: {len(representantes)} conservados, "
              f"{len(excluidos_por_tope)} excluidos por calidad relativa")

    # ---- 3. conjunto final en disco
    os.makedirs(args.outdir, exist_ok=True)
    # Primero se retiran los genomas de una seleccion anterior que ya no son
    # representantes: el directorio debe coincidir con la tabla, de lo contrario
    # los pasos siguientes analizarian genomas que el informe no declara.
    conjunto = set(representantes)
    retirados = 0
    for f in os.listdir(args.outdir):
        if f.endswith(".fna") and f[:-4] not in conjunto:
            os.remove(os.path.join(args.outdir, f))
            retirados += 1
    if retirados:
        print(f"[INFO] retirados {retirados} genomas de una seleccion anterior")

    for g in representantes:
        origen = os.path.join(args.genomes, g + ".fna")
        destino = os.path.join(args.outdir, g + ".fna")
        if os.path.exists(destino):
            continue
        try:
            os.link(origen, destino)
        except OSError:
            shutil.copy2(origen, destino)

    # ---- 4. tablas
    cols = ["genoma", "accession", "cepa", "clasificacion_gtdb", "ani_max_vs_resto",
            "grupo_clones", "representante", "n_en_grupo", "estado"]
    with open(args.tabla, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for g in genomas:
            c = cal.get(g, {})
            anis = [v for (a, b), v in pares.items() if a == g]
            grupo, rep, n = asignacion.get(g, ("", "", ""))
            estado = ("fuera_de_especie" if g in fuera else
                      "representante" if g in representantes else
                      "excluido_por_tope" if g in excluidos_por_tope else
                      "clon_redundante")
            w.writerow({
                "genoma": g,
                "accession": c.get("accession", ""),
                "cepa": c.get("cepa", ""),
                "clasificacion_gtdb": gtdb.get(g, ""),
                "ani_max_vs_resto": round(max(anis), 3) if anis else "",
                "grupo_clones": grupo, "representante": rep, "n_en_grupo": n,
                "estado": estado,
            })

    with open(args.grupos, "w") as fh:
        fh.write("grupo\trepresentante\tn_genomas\tmiembros\n")
        for i, grupo in enumerate(grupos_clon, start=1):
            rep = sorted(grupo, key=clave_calidad)[0]
            fh.write(f"grupo_{i:03d}\t{rep}\t{len(grupo)}\t{','.join(grupo)}\n")

    print(f"[OK] entrada: {len(genomas)} | fuera de especie: {len(fuera)} | "
          f"grupos de clones: {len(grupos_clon)} | conjunto final: {len(representantes)}")
    print(f"     {args.tabla}\n     {args.grupos}\n     {args.outdir}")


if __name__ == "__main__":
    main()
