#!/usr/bin/env python3
# =============================================================================
# preparar_receptor_haddock.py - Receptor valido para el webserver de HADDOCK
#
# POR QUE EXISTE
# El receptor que sale del PDB es el complejo completo de transcripcion: en el
# caso de 6N60, la holoenzima de la ARN polimerasa (dos subunidades alfa, beta,
# beta prima, omega, sigma) mas las dos hebras de ADN. Son ocho cadenas, y cada
# una tiene su propia numeracion empezando por su primer residuo resuelto, de
# modo que los rangos se solapan (A: 5-235, B: 6-237, C: 3-1342, D: 16-1503...).
#
# HADDOCK 2.4 rechaza ese fichero:
#   "Error in PDB file. Your PDB contains multiple chains with overlapping
#    numbering. Consider selecting a chain or splitting your PDB."
#
# Dos problemas distintos, y este script resuelve los dos:
#
#   1. CADENAS QUE NO HACEN FALTA. Se conservan solo las que participan de
#      verdad en la interfaz, y eso no se decide por intuicion: se mide que
#      cadenas tienen algun atomo a menos de UMBRAL angstroms del ligando de
#      referencia en el cristal. En 6N60 salen C (beta) y D (beta prima); las
#      subunidades alfa, omega, sigma y el ADN no aportan ni un residuo.
#
#   2. NUMERACION SOLAPADA. A las cadenas conservadas se les aplica un
#      desplazamiento para que la numeracion sea unica, y se funden en una sola
#      cadena. Lo segundo es deliberado: con un unico identificador de cadena
#      HADDOCK trata el receptor como UN cuerpo rigido, y beta y beta prima no
#      pueden separarse durante el acoplamiento, que es lo que queremos de una
#      enzima cuya arquitectura es la que forma el canal.
#
#      La primera cadena conserva su numeracion original, de modo que la mayoria
#      de los residuos de la interfaz mantienen el numero que tienen en el PDB
#      publicado. Las siguientes se desplazan en multiplos de PASO. Se escribe
#      una tabla de equivalencias para poder traducir cualquier resultado del
#      acoplamiento a la numeracion original, que es la que hay que citar.
#
# Tambien se reescribe la tabla de residuos activos del receptor en la nueva
# numeracion, que es la que pide el formulario.
#
# USO
#   python preparar_receptor_haddock.py
#   python preparar_receptor_haddock.py --umbral 5.0 --paso 2000
# =============================================================================
import argparse
import csv
import math
import os
import sys

PROJ = os.environ.get(
    "PROJ", os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
)


# Iones monoatomicos y su carga. HADDOCK los admite, pero exige que la carga
# este en los nombres: el residuo lleva la carga ABSOLUTA ('MG2') y el atomo la
# carga EXACTA ('MG+2'), en un registro HETATM. Un 'MG' a secas lo rechaza, y en
# HADDOCK3 llego a tratarse en silencio como un atomo neutro.
CARGA_ION = {"MG": 2, "ZN": 2, "CA": 2, "MN": 2, "NI": 2, "CU": 2, "CO": 2,
             "CD": 2, "FE": 3, "AL": 3, "NA": 1, "K": 1, "LI": 1, "AG": 1,
             "CL": -1, "BR": -1, "F": -1, "I": -1}


def nombres_ion(elemento):
    """('MG+2', 'MG2') a partir de 'MG'. None si no se conoce su carga."""
    carga = CARGA_ION.get(elemento)
    if carga is None:
        return None
    signo = "+" if carga > 0 else "-"
    return f"{elemento}{signo}{abs(carga)}", f"{elemento}{abs(carga)}"


def leer_atomos(ruta):
    """Devuelve los registros ATOM/HETATM con su cadena, numero y coordenadas."""
    filas = []
    for linea in open(ruta):
        if not linea.startswith(("ATOM", "HETATM")):
            continue
        try:
            xyz = (float(linea[30:38]), float(linea[38:46]), float(linea[46:54]))
        except ValueError:
            continue
        filas.append({"linea": linea.rstrip("\n"), "cadena": linea[21],
                      "num": linea[22:27].strip(), "resn": linea[17:20].strip(),
                      "hetatm": linea.startswith("HETATM"),
                      "nombre": linea[12:16].strip(), "xyz": xyz})
    return filas


def cadenas_en_contacto(atomos, ligando, umbral):
    """Cadenas con al menos un atomo a <= umbral del ligando, y su numero de
    residuos en contacto (que es lo que justifica conservarlas)."""
    u2 = umbral ** 2
    contacto = {}
    for a in atomos:
        if a["cadena"] == ligando:
            continue
        for l in [x for x in atomos if x["cadena"] == ligando]:
            dx = a["xyz"][0] - l["xyz"][0]
            if dx * dx > u2:
                continue
            dy = a["xyz"][1] - l["xyz"][1]
            dz = a["xyz"][2] - l["xyz"][2]
            if dx * dx + dy * dy + dz * dz <= u2:
                contacto.setdefault(a["cadena"], set()).add(a["num"])
                break
    return contacto


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--complejo", default=None,
                    help="PDB del complejo completo (por defecto, el del PDB_DIANA)")
    ap.add_argument("--ligando-ref", default=os.environ.get("CONTROL_TOPO_CADENA", "M"),
                    help="cadena del ligando de referencia en el cristal")
    ap.add_argument("--umbral", type=float, default=5.0,
                    help="distancia maxima para considerar una cadena en la interfaz")
    ap.add_argument("--paso", type=int, default=2000,
                    help="desplazamiento entre cadenas conservadas")
    ap.add_argument("--cadena-salida", default="A",
                    help="identificador unico de la cadena fundida")
    ap.add_argument("--cadenas", default=None,
                    help="lista explicita separada por comas; si se da, no se mide")
    ap.add_argument("--umbral-iones", type=float, default=10.0,
                    help="solo se conservan los iones a menos de esta distancia "
                         "del ligando de referencia; el resto sobra y se descarta")
    ap.add_argument("--activos", default=f"{PROJ}/results/11_docking/residuos_activos.tsv")
    ap.add_argument("--outdir", default=f"{PROJ}/results/11_docking/receptor")
    args = ap.parse_args()

    diana = os.environ.get("PDB_DIANA", "6N60")
    complejo = args.complejo or f"{PROJ}/data/reference/{diana}.pdb"
    if not os.path.exists(complejo):
        sys.exit(f"[ERROR] no existe el complejo {complejo}")

    atomos = leer_atomos(complejo)
    presentes = sorted({a["cadena"] for a in atomos})
    print(f"[*] {complejo}: cadenas {' '.join(presentes)}")

    if args.cadenas:
        conservar = [c.strip() for c in args.cadenas.split(",") if c.strip()]
        print(f"[*] cadenas indicadas a mano: {' '.join(conservar)}")
    else:
        if args.ligando_ref not in presentes:
            sys.exit(f"[ERROR] el complejo no tiene la cadena {args.ligando_ref}; "
                     f"indica las cadenas con --cadenas")
        contacto = cadenas_en_contacto(atomos, args.ligando_ref, args.umbral)
        for c in presentes:
            if c == args.ligando_ref:
                continue
            n = len(contacto.get(c, ()))
            print(f"      cadena {c}: {n:>3} residuos a menos de {args.umbral} A")
        conservar = sorted(contacto, key=lambda c: -len(contacto[c]))
        if not conservar:
            sys.exit("[ERROR] ninguna cadena esta en contacto con el ligando")
        print(f"[*] se conservan: {' '.join(conservar)}")

    # Desplazamientos: la primera cadena mantiene su numeracion.
    desplaz = {}
    for i, c in enumerate(conservar):
        desplaz[c] = 0 if i == 0 else args.paso * i

    # Comprobacion explicita: con el desplazamiento elegido, ningun numero puede
    # repetirse entre cadenas. Si el paso es pequeno y las cadenas son largas, se
    # avisa en vez de escribir un fichero que HADDOCK volveria a rechazar.
    rangos = {}
    for c in conservar:
        nums = [int(a["num"]) for a in atomos if a["cadena"] == c and a["num"].isdigit()]
        rangos[c] = (min(nums) + desplaz[c], max(nums) + desplaz[c])
    ordenadas = sorted(conservar, key=lambda c: rangos[c][0])
    for anterior, siguiente in zip(ordenadas, ordenadas[1:]):
        if rangos[anterior][1] >= rangos[siguiente][0]:
            sys.exit(f"[ERROR] la numeracion de {anterior} {rangos[anterior]} y "
                     f"{siguiente} {rangos[siguiente]} sigue solapando; "
                     f"aumenta --paso")

    os.makedirs(args.outdir, exist_ok=True)
    salida_pdb = os.path.join(args.outdir, "receptor_haddock.pdb")
    salida_map = os.path.join(args.outdir, "equivalencia_numeracion.tsv")

    # Iones: se conservan solo los que estan en el entorno de la interfaz. Los
    # demas son estructurales de dominios lejanos y solo anaden masa y motivos de
    # rechazo. La decision se MIDE sobre el cristal, no se supone.
    lig = [a["xyz"] for a in atomos if a["cadena"] == args.ligando_ref]
    iones_fuera, iones_dentro, iones_sin_carga = [], {}, []
    for a in atomos:
        if a["cadena"] not in desplaz or not a["hetatm"]:
            continue
        if a["resn"] not in CARGA_ION and len(a["resn"]) <= 2:
            iones_sin_carga.append(a["resn"])
            continue
        if a["resn"] not in CARGA_ION:
            continue                            # no es un ion monoatomico
        d = min((math.dist(a["xyz"], x) for x in lig), default=float("inf"))
        clave = (a["cadena"], a["num"])
        if d <= args.umbral_iones:
            iones_dentro[clave] = (a["resn"], d)
        else:
            iones_fuera.append((a["resn"], a["cadena"], a["num"], d))
    if iones_dentro or iones_fuera:
        print("\n[*] iones del cristal:")
        for (c, n), (resn, d) in sorted(iones_dentro.items()):
            nuevo_at, nuevo_res = nombres_ion(resn)
            print(f"      {resn} {c}{n}: {d:5.1f} A -> se conserva "
                  f"como atomo '{nuevo_at}' / residuo '{nuevo_res}'")
        for resn, c, n, d in sorted(iones_fuera, key=lambda t: t[3]):
            print(f"      {resn} {c}{n}: {d:5.1f} A -> se descarta "
                  f"(fuera de {args.umbral_iones} A de la interfaz)")
    if iones_sin_carga:
        print(f"[AVISO] heteroatomos de carga desconocida, se descartan: "
              f"{', '.join(sorted(set(iones_sin_carga)))}", file=sys.stderr)

    n_at = 0
    with open(salida_pdb, "w") as fh, open(salida_map, "w", newline="") as fm:
        w = csv.writer(fm, delimiter="\t")
        w.writerow(["cadena_original", "num_original", "residuo",
                    "cadena_haddock", "num_haddock"])
        vistos = set()
        for a in atomos:
            if a["cadena"] not in desplaz:
                continue
            if not a["num"].lstrip("-").isdigit():
                continue                       # inserciones: no se tocan
            clave_ion = (a["cadena"], a["num"])
            if a["hetatm"]:
                if clave_ion not in iones_dentro:
                    continue                   # ion lejano o heteroatomo raro
                nuevo_at, nuevo_res = nombres_ion(a["resn"])
                # Nombre de atomo de cuatro caracteres: columnas 13-16, como en
                # el ejemplo de la propia documentacion de HADDOCK.
                a["linea"] = (a["linea"][:12] + f"{nuevo_at:<4}" + a["linea"][16:17]
                              + f"{nuevo_res:<3}" + a["linea"][20:])
            nuevo = int(a["num"]) + desplaz[a["cadena"]]
            linea = (a["linea"][:21] + args.cadena_salida
                     + f"{nuevo:>4}" + a["linea"][26:])
            fh.write(linea + "\n")
            n_at += 1
            clave = (a["cadena"], a["num"])
            if clave not in vistos:
                vistos.add(clave)
                w.writerow([a["cadena"], a["num"], a["resn"],
                            args.cadena_salida, nuevo])
        fh.write("END\n")

    print(f"\n[OK] receptor -> {salida_pdb}")
    print(f"     {n_at} atomos, {len(vistos)} residuos, una sola cadena "
          f"'{args.cadena_salida}'")
    for c in conservar:
        print(f"     cadena {c}: residuos {rangos[c][0]}-{rangos[c][1]} "
              f"(desplazamiento {desplaz[c]:+d})")
    print(f"[OK] equivalencias -> {salida_map}")

    # Residuos activos en la numeracion nueva.
    if os.path.exists(args.activos):
        salida_act = os.path.join(args.outdir, "residuos_activos_haddock.tsv")
        nuevos = []
        with open(args.activos) as fh:
            for f in csv.DictReader(fh, delimiter="\t"):
                c = f["cadena"]
                if c not in desplaz:
                    continue
                f["cadena_original"] = c
                f["num_original"] = f["num_residuo"]
                f["num_residuo"] = str(int(f["num_residuo"]) + desplaz[c])
                f["cadena"] = args.cadena_salida
                nuevos.append(f)
        if nuevos:
            with open(salida_act, "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(nuevos[0]), delimiter="\t")
                w.writeheader()
                w.writerows(nuevos)
            activos = [f["num_residuo"] for f in nuevos if f.get("clase") == "activo"]
            print(f"[OK] residuos activos -> {salida_act}")
            print(f"\n     Activos del receptor para el formulario ({len(activos)}):")
            print("     " + ",".join(activos))
    else:
        print(f"[AVISO] no existe {args.activos}; no se traducen los activos")


if __name__ == "__main__":
    main()
