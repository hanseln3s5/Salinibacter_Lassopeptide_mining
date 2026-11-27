#!/usr/bin/env python3
# =============================================================================
# validar_entradas_haddock.py - Comprueba en local todo lo que HADDOCK 2.4
#                               rechazaria tras subirlo
#
# POR QUE EXISTE
# El acoplamiento es el UNICO paso manual del flujo: hay que subir a mano trece
# ejecuciones (control positivo + candidatos + controles negativos), cada una con
# su receptor, su ligando, su lista de residuos activos y su fichero de
# restricciones. El webserver valida el formato DESPUES de la subida y aborta en
# el primer error que encuentra, de uno en uno, sin decir si hay mas.
#
# Eso ya costo una iteracion perdida: los modelos de cand03 traian el residuo
# 'HIE' (la histidina con el proton en epsilon, como la nombra el campo de
# fuerzas de Amber) y el formulario contesto "your PDB contains an unknown
# residue HIE that should be using Hetatm record". El nombre se corrige en
# preparar_ligandos_haddock.py; este script existe para que el SIGUIENTE error
# de formato, cualquiera que sea, se vea aqui y no en el navegador.
#
# QUE COMPRUEBA
#   PDB (receptor, ligandos y controles)
#     - residuos que la topologia de HADDOCK no conoce en un registro ATOM
#     - columna de cadena vacia (HADDOCK necesita distinguir las moleculas)
#     - numeracion solapada entre cadenas, que es el otro rechazo clasico
#     - atomos repetidos, confimeros alternativos (altLoc) y codigos de insercion
#     - columna de elemento ausente y columnas de coordenadas desalineadas
#     - iones en registro ATOM en lugar de HETATM
#     - hidrogenos de entrada, que HADDOCK regenera con su propio campo
#   Restricciones .tbl
#     - que cada atomo que cita exista de verdad en el PDB del ligando, con la
#       misma cadena (segid): una restriccion a un atomo inexistente no da error
#       de subida, se ignora en silencio y el anillo se abre durante la
#       refinacion, que es el fallo que NO se ve hasta analizar las poses
#   Residuos activos y pasivos
#     - que cada numero exista en el receptor y que su residuo sea el esperado,
#       de modo que un desfase de la renumeracion se detecte antes de acoplar
#
# Devuelve codigo 1 si hay algun ERROR, de modo que el paso 17 puede pararse.
# Los AVISOS no detienen nada: son cosas que HADDOCK tolera pero conviene saber.
#
# USO
#   python validar_entradas_haddock.py
#   python validar_entradas_haddock.py --docking <dir> --estricto
# =============================================================================
import argparse
import csv
import glob
import os
import sys

PROJ = os.environ.get(
    "PROJ", os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
)

# Los unicos nombres que la topologia de HADDOCK 2.4 acepta en un registro ATOM.
ESTANDAR = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS",
            "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP",
            "TYR", "VAL"}

# Nombres de Amber que delatan un estado de protonacion sin traducir. Se listan
# aparte para poder dar un mensaje que diga QUE hay que hacer con ellos.
AMBER = {"HIE": "HIS", "HID": "HIS", "HIP": "HIS", "CYX": "CYS", "CYM": "CYS",
         "ASH": "ASP", "GLH": "GLU", "LYN": "LYS", "TYM": "TYR", "ARN": "ARG",
         "GLX": "GLU", "ASX": "ASP", "ANX": "ASN", "HISE": "HIS", "HISD": "HIS"}

# Nucleotidos y aguas: no son un error, pero en este protocolo el receptor se
# recorta a las subunidades de la interfaz y no deberia quedar ninguno.
NO_PROTEICOS = {"HOH", "WAT", "DA", "DC", "DG", "DT", "DU", "A", "C", "G", "U"}


class Pdb:
    """Los registros de un PDB, ya troceados por columnas."""

    def __init__(self, ruta):
        self.ruta = ruta
        self.atomos = []          # dicts con los campos que nos importan
        self.mal_formadas = []    # (nº de linea, motivo)
        self.tiene_end = False
        self.n_lineas = 0

        for i, l in enumerate(open(ruta), 1):
            self.n_lineas = i
            if l.startswith("END"):
                self.tiene_end = True
            if not l.startswith(("ATOM", "HETATM")):
                continue
            # Las coordenadas son el sitio donde se nota una columna corrida.
            try:
                x, y, z = float(l[30:38]), float(l[38:46]), float(l[46:54])
            except ValueError:
                self.mal_formadas.append((i, "coordenadas ilegibles (columnas 31-54)"))
                continue
            self.atomos.append({
                "linea": i,
                "hetatm": l.startswith("HETATM"),
                "serie": l[6:11].strip(),
                "atomo": l[12:16].strip(),
                "altloc": l[16:17].strip(),
                "resn": l[17:20].strip(),
                "cadena": l[21:22].strip(),
                "num": l[22:26].strip(),
                "insercion": l[26:27].strip(),
                "xyz": (x, y, z),
                "elemento": l[76:78].strip(),
            })

    def residuos(self):
        """{(cadena, num): resn} en orden de aparicion."""
        r = {}
        for a in self.atomos:
            r.setdefault((a["cadena"], a["num"]), a["resn"])
        return r

    def tiene_atomo(self, cadena, num, nombre):
        return any(a["cadena"] == cadena and a["num"] == str(num)
                   and a["atomo"] == nombre for a in self.atomos)


def revisar_pdb(ruta, papel):
    """Devuelve (errores, avisos) de un PDB de entrada de HADDOCK."""
    errores, avisos = [], []
    if not os.path.exists(ruta):
        return [f"no existe {ruta}"], []
    p = Pdb(ruta)

    if not p.atomos:
        return [f"{os.path.basename(ruta)}: no tiene ningun registro ATOM/HETATM"], []

    for n, motivo in p.mal_formadas:
        errores.append(f"linea {n}: {motivo}")

    # --- residuos desconocidos en registros ATOM (el fallo de 'HIE')
    desconocidos = {}
    for a in p.atomos:
        if a["hetatm"]:
            continue
        if a["resn"] in ESTANDAR:
            continue
        desconocidos.setdefault(a["resn"], a)
    for resn, a in sorted(desconocidos.items()):
        if resn in AMBER:
            errores.append(
                f"residuo '{resn}' en el residuo {a['num']} (linea {a['linea']}): es un "
                f"nombre de Amber que HADDOCK no conoce; hay que escribirlo "
                f"'{AMBER[resn]}' (RENOMBRAR en preparar_ligandos_haddock.py)")
        elif resn in NO_PROTEICOS:
            errores.append(
                f"residuo '{resn}' en el residuo {a['num']} (linea {a['linea']}): "
                f"no es proteico y esta en un registro ATOM; sobra o va en HETATM")
        else:
            errores.append(
                f"residuo '{resn}' en el residuo {a['num']} (linea {a['linea']}): "
                f"la topologia de HADDOCK no lo conoce; traducelo o pasalo a HETATM")

    # --- iones en ATOM. HADDOCK los quiere en HETATM, con la carga en el nombre.
    for a in p.atomos:
        if not a["hetatm"] and len(a["resn"]) <= 2 and a["resn"] not in ESTANDAR:
            errores.append(
                f"'{a['resn']}' (residuo {a['num']}, linea {a['linea']}) parece un ion "
                f"en un registro ATOM: HADDOCK lo exige en HETATM")
            break

    # --- columna de cadena
    sin_cadena = [a for a in p.atomos if not a["cadena"]]
    if sin_cadena:
        errores.append(
            f"{len(sin_cadena)} atomos sin identificador de cadena (columna 22); "
            f"HADDOCK necesita distinguir las moleculas")

    # --- numeracion solapada entre cadenas (el otro rechazo clasico)
    por_cadena = {}
    for a in p.atomos:
        try:
            por_cadena.setdefault(a["cadena"], set()).add(int(a["num"]))
        except ValueError:
            errores.append(f"numero de residuo no numerico '{a['num']}' "
                           f"(linea {a['linea']})")
    cadenas = sorted(por_cadena)
    for i, c1 in enumerate(cadenas):
        for c2 in cadenas[i + 1:]:
            comun = por_cadena[c1] & por_cadena[c2]
            if comun:
                errores.append(
                    f"las cadenas {c1} y {c2} comparten {len(comun)} numeros de "
                    f"residuo (p. ej. {sorted(comun)[0]}): HADDOCK rechaza la "
                    f"numeracion solapada")

    # --- atomos repetidos, altLoc y codigos de insercion
    vistos, repetidos = set(), []
    for a in p.atomos:
        clave = (a["cadena"], a["num"], a["atomo"], a["altloc"])
        if clave in vistos:
            repetidos.append(a)
        vistos.add(clave)
    if repetidos:
        a = repetidos[0]
        errores.append(
            f"{len(repetidos)} atomos repetidos (p. ej. {a['atomo']} del residuo "
            f"{a['num']}, linea {a['linea']})")
    altloc = {a["altloc"] for a in p.atomos if a["altloc"]}
    if altloc:
        errores.append(
            f"hay confimeros alternativos (altLoc {'/'.join(sorted(altloc))}): "
            f"hay que quedarse con uno solo")
    insercion = [a for a in p.atomos if a["insercion"]]
    if insercion:
        errores.append(
            f"{len(insercion)} residuos con codigo de insercion (p. ej. "
            f"{insercion[0]['num']}{insercion[0]['insercion']}): HADDOCK los "
            f"confunde con el residuo sin codigo")

    # --- avisos: cosas que HADDOCK tolera
    sin_elemento = [a for a in p.atomos if not a["elemento"]]
    if sin_elemento:
        avisos.append(f"{len(sin_elemento)} atomos sin columna de elemento (77-78)")
    hidrogenos = [a for a in p.atomos
                  if a["elemento"] == "H" or (not a["elemento"]
                                              and a["atomo"].startswith("H"))]
    if hidrogenos:
        avisos.append(f"{len(hidrogenos)} hidrogenos de entrada; HADDOCK los "
                      f"regenera con su propio campo de fuerzas")
    if not p.tiene_end:
        avisos.append("no termina en END")

    etiqueta = f"{papel}: {os.path.basename(ruta)}"
    return [f"{etiqueta}: {e}" for e in errores], [f"{etiqueta}: {a}" for a in avisos]


def revisar_tbl(ruta_tbl, pdb_ligando):
    """Comprueba que la restriccion cita atomos que existen en el ligando."""
    errores = []
    if not os.path.exists(ruta_tbl):
        return [f"no existe {ruta_tbl}"]
    p = Pdb(pdb_ligando)
    n_assign = 0
    for i, l in enumerate(open(ruta_tbl), 1):
        if "assign" not in l.lower():
            continue
        n_assign += 1
        # assign (segid B and resid 1 and name N) (segid B and resid 8 and name CD) ...
        import re
        sel = re.findall(
            r"segid\s+(\S+)\s+and\s+resid\s+(\d+)\s+and\s+name\s+(\S+?)\s*\)",
            l, re.I)
        if len(sel) < 2:
            errores.append(f"{os.path.basename(ruta_tbl)} linea {i}: no entiendo "
                           f"las dos selecciones de la restriccion")
            continue
        for segid, num, nombre in sel:
            if not p.tiene_atomo(segid, num, nombre):
                errores.append(
                    f"{os.path.basename(ruta_tbl)} linea {i}: el atomo "
                    f"{nombre} del residuo {num} (segid {segid}) NO existe en "
                    f"{os.path.basename(pdb_ligando)}; la restriccion se "
                    f"ignoraria en silencio y el anillo podria abrirse")
    if not n_assign:
        errores.append(f"{os.path.basename(ruta_tbl)}: no contiene ninguna "
                       f"restriccion 'assign'")
    return errores


def revisar_activos(tabla, pdb_receptor):
    """Comprueba que los residuos activos existen en el receptor renumerado."""
    errores, avisos = [], []
    if not os.path.exists(tabla):
        return [f"no existe {tabla}"], []
    p = Pdb(pdb_receptor)
    residuos = p.residuos()
    n_act = n_pas = 0
    with open(tabla) as fh:
        for f in csv.DictReader(fh, delimiter="\t"):
            cadena, num, resn = f["cadena"], f["num_residuo"], f["residuo"]
            if f.get("clase") == "activo":
                n_act += 1
            else:
                n_pas += 1
            real = residuos.get((cadena, num))
            # Los iones se renombran a proposito al preparar el receptor: HADDOCK
            # exige la carga en el nombre ('MG' pasa a residuo 'MG2' con atomo
            # 'MG+2'), mientras que la tabla de interfaz conserva el nombre del
            # PDB original. No es un desfase de numeracion.
            if (real and resn not in ESTANDAR and real.startswith(resn)):
                real = resn
            if real is None:
                errores.append(
                    f"el residuo activo {cadena}{num} ({resn}) no existe en "
                    f"{os.path.basename(pdb_receptor)}: la renumeracion no cuadra")
            elif real != resn:
                errores.append(
                    f"desfase de numeracion: {cadena}{num} es {real} en el "
                    f"receptor pero la tabla dice {resn}")
    if n_act == 0:
        errores.append(f"{os.path.basename(tabla)}: no hay ningun residuo activo")
    elif n_act > 50:
        avisos.append(f"{n_act} residuos activos: HADDOCK recomienda acotar la "
                      f"interfaz; demasiados diluyen el sesgo")
    return errores, avisos


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--docking", default=f"{PROJ}/results/11_docking")
    ap.add_argument("--estricto", action="store_true",
                    help="trata los avisos como errores")
    args = ap.parse_args()

    D = args.docking
    errores, avisos = [], []

    # ------------------------------------------------------------------ receptor
    receptor = os.path.join(D, "receptor", "receptor_haddock.pdb")
    e, a = revisar_pdb(receptor, "receptor")
    errores += e
    avisos += a

    tabla_act = os.path.join(D, "receptor", "residuos_activos_haddock.tsv")
    if os.path.exists(receptor):
        e, a = revisar_activos(tabla_act, receptor)
        errores += e
        avisos += a

    # ------------------------------------------------------- ligandos y controles
    pdbs = sorted(glob.glob(os.path.join(D, "ligandos", "*_haddock.pdb")))
    pdbs += sorted(glob.glob(os.path.join(D, "control_positivo", "*_haddock.pdb")))
    pdbs += sorted(glob.glob(os.path.join(D, "control_negativo", "*_haddock.pdb")))
    pdbs += sorted(glob.glob(os.path.join(D, "controles_negativos", "*_haddock.pdb")))

    for pdb in pdbs:
        papel = os.path.basename(os.path.dirname(pdb))
        e, a = revisar_pdb(pdb, papel)
        errores += e
        avisos += a
        tbl = pdb.replace("_haddock.pdb", "_isopeptidico.tbl")
        if os.path.exists(tbl):
            errores += revisar_tbl(tbl, pdb)
        elif "control_negativo" not in pdb and "controles_negativos" not in pdb:
            avisos.append(f"{os.path.basename(pdb)}: sin fichero de restricciones "
                          f"del macrolactama")

    # ------------------------------------------------------------------- informe
    print(f"[*] receptor + {len(pdbs)} ligandos/controles revisados\n")
    if errores:
        print(f"[ERROR] {len(errores)} problemas que HADDOCK rechazaria:")
        for x in errores:
            print(f"  - {x}")
        print()
    if avisos:
        print(f"[AVISO] {len(avisos)} cosas que HADDOCK tolera:")
        for x in avisos:
            print(f"  - {x}")
        print()
    if not errores and not avisos:
        print("[OK] todas las entradas pasan las comprobaciones de formato.")
    elif not errores:
        print("[OK] ningun error de formato; solo avisos.")

    if errores or (args.estricto and avisos):
        sys.exit(1)


if __name__ == "__main__":
    main()
