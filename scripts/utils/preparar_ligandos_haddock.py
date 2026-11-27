#!/usr/bin/env python3
# =============================================================================
# preparar_ligandos_haddock.py - Ligandos validos para el webserver de HADDOCK
#
# POR QUE EXISTE
# Los PDB que salen de LassoPred y de la minimizacion de Amber tienen tres cosas
# que el webserver de HADDOCK 2.4 no acepta tal cual:
#
#   1. SIN IDENTIFICADOR DE CADENA. cpptraj deja la columna 22 en blanco y
#      HADDOCK necesita distinguir las moleculas. Se les pone una cadena.
#
#   2. EL RESIDUO 'GLX'. Es el nombre que LassoPred da al glutamico que forma el
#      macrolactama, con su propio campo de fuerzas. Sus atomos son los de un
#      GLU al que le FALTA OE2, porque ese oxigeno es el que se sustituye por el
#      nitrogeno del residuo 1 al cerrar el anillo. HADDOCK no conoce 'GLX', asi
#      que se renombra a 'GLU'.
#
#   3. HIDROGENOS DE AMBER. HADDOCK genera los suyos segun su propio campo de
#      fuerzas, de modo que los de entrada sobran y pueden darle problemas.
#
# LA LIMITACION QUE NO SE PUEDE ARREGLAR AQUI, Y HAY QUE DECLARAR
# El protocolo de ciclacion de HADDOCK 2.4 solo admite enlace peptidico
# cabeza-cola y puentes disulfuro. Un macrolactama entre el nitrogeno del
# residuo 1 y el CD de una cadena lateral NO se puede definir como enlace
# covalente en el webserver; haria falta la version local con una topologia
# propia. Consecuencia: en la topologia de HADDOCK el peptido entra como una
# cadena lineal que casualmente tiene la conformacion de lazo.
#
# Lo que se hace para que el anillo no se abra, sin tocar la quimica:
#   - Se genera un fichero de restricciones INEQUIVOCAS (.tbl) que fija la
#     distancia N(residuo 1) - CD(residuo de cierre) al valor medido en el
#     modelo minimizado. Es el mismo recurso que usa el protocolo publicado de
#     peptidos ciclicos: primero restricciones, luego topologia.
#   - Se recomienda no declarar segmentos flexibles en el ligando, de modo que
#     la conformacion de lazo no pueda deshacerse durante la refinacion.
#   - Al renombrar GLX a GLU, HADDOCK reconstruira el OE2 que falta. Queda cerca
#     del nitrogeno del residuo 1, que es donde estaria el enlace. Hay que
#     COMPROBAR en las poses de salida que el anillo sigue cerrado: el paso 18
#     mide esa distancia. Si se abre, el resultado no es interpretable y habria
#     que recurrir a HADDOCK local.
#
# USO
#   python preparar_ligandos_haddock.py
#   python preparar_ligandos_haddock.py --cadena B --tabla <residuos_activos_ligandos.tsv>
# =============================================================================
import argparse
import csv
import math
import os
import sys

PROJ = os.environ.get(
    "PROJ", os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
)

# Nombres no estandar -> nombre que entiende HADDOCK. GLX es el glutamico del
# macrolactama de LassoPred; ASX seria el aspartico equivalente.
#
# NO esta cubierto ANX, que es el nombre que LassoPred da a la asparagina de
# cierre (su iso_res == 'N'). Hoy no tiene efecto porque 14b_lassopred.sh solo
# admite candidatos con Asp o Glu en las posiciones 7-9 del nucleo, de modo que
# ningun modelo llega aqui con ANX. Si ese filtro se relaja, hay que anadir
# "ANX": "ASN" aqui y "ASN"/"N" a ATOMO_CIERRE (el atomo de cierre de la
# asparagina es CG, como en el aspartico); de lo contrario el residuo llegaria
# al webserver con un nombre que HADDOCK no conoce y la restriccion se quedaria
# sin escribir, con el aviso "no se reconoce el residuo de cierre".
RENOMBRAR = {"GLX": "GLU", "ASX": "ASP"}

# Estados de protonacion de Amber. El campo de fuerzas de Amber no escribe
# 'HIS': segun donde este el proton del imidazol escribe HIE (epsilon), HID
# (delta) o HIP (ambos, histidina cargada); lo mismo con la cisteina de un
# puente disulfuro (CYX) y con los acidos/bases neutralizados (ASH, GLH, LYN).
# HADDOCK 2.4 no conoce ninguno de esos nombres y aborta con
# "your PDB contains an unknown residue ... that should be using Hetatm record".
# Se traducen al nombre estandar: HADDOCK reconstruye los hidrogenos con SU
# propio campo de fuerzas (OPLS), de modo que el estado de protonacion de Amber
# se pierde de todas formas al subir el fichero. Lo que SI hay que conservar es
# el registro de cual era, porque el formulario de HADDOCK permite declararlo a
# mano y porque es un dato de metodos: se escribe en protonacion_amber.tsv.
PROTONACION_AMBER = {
    "HIE": ("HIS", "imidazol protonado en NE2 (neutra)"),
    "HID": ("HIS", "imidazol protonado en ND1 (neutra)"),
    "HIP": ("HIS", "imidazol doblemente protonado (carga +1)"),
    "CYX": ("CYS", "cisteina en puente disulfuro"),
    "CYM": ("CYS", "tiolato (carga -1)"),
    "ASH": ("ASP", "aspartico neutro (protonado)"),
    "GLH": ("GLU", "glutamico neutro (protonado)"),
    "LYN": ("LYS", "lisina neutra (desprotonada)"),
    "TYM": ("TYR", "tirosinato (carga -1)"),
    "ARN": ("ARG", "arginina neutra"),
}
RENOMBRAR.update({k: v[0] for k, v in PROTONACION_AMBER.items()})

# Los 20 residuos estandar, los unicos que la topologia de HADDOCK 2.4 acepta en
# un registro ATOM. Cualquier otro nombre que llegue al fichero final hace que
# el webserver rechace la subida, asi que se comprueba ANTES de escribirlo: es
# preferible un error aqui, con el nombre del residuo y su fichero, que un
# mensaje del formulario tras subir trece ficheros a mano.
ESTANDAR = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS",
            "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP",
            "TYR", "VAL"}

# Atomo de la cadena lateral por el que se cierra el anillo. La tabla del paso
# 14 escribe el residuo de cierre en codigo de UNA letra, de modo que se aceptan
# las dos nomenclaturas: con solo las de tres letras, un aspartico caia en el
# valor por defecto y se buscaba un CD que no existe.
ATOMO_CIERRE = {"GLU": "CD", "E": "CD", "ASP": "CG", "D": "CG"}


def preparar(entrada, salida, cadena):
    """Escribe el PDB listo para HADDOCK y devuelve (n_atomos, renombrados).

    Si queda algun residuo que la topologia de HADDOCK no conoce, NO escribe el
    fichero: aborta indicando el residuo y su posicion, que es el mismo dato que
    daria el webserver pero sin tener que subirlo.
    """
    lineas, renombrados, desconocidos = [], {}, {}
    protonacion = {}   # (resn de Amber, nº de residuo) -> descripcion
    for l in open(entrada):
        if not l.startswith(("ATOM", "HETATM")):
            continue
        elemento = l[76:78].strip()
        nombre = l[12:16].strip()
        # Se descartan los hidrogenos, por elemento y, si la columna no viene,
        # por el nombre del atomo.
        if elemento == "H" or (not elemento and nombre.startswith("H")):
            continue
        resn = l[17:20].strip()
        if resn in RENOMBRAR:
            renombrados[resn] = RENOMBRAR[resn]
            if resn in PROTONACION_AMBER:
                protonacion[(resn, l[22:27].strip())] = PROTONACION_AMBER[resn][1]
            l = l[:17] + f"{RENOMBRAR[resn]:>3}" + l[20:]
        resn_final = l[17:20].strip()
        if resn_final not in ESTANDAR:
            desconocidos.setdefault(resn_final, l[22:27].strip())
        l = l[:21] + cadena + l[22:]
        lineas.append(l.rstrip("\n"))

    if desconocidos:
        detalle = ", ".join(f"{r} (residuo {n})" for r, n in sorted(desconocidos.items()))
        sys.exit(f"[ERROR] {os.path.basename(entrada)}: la topologia de HADDOCK no "
                 f"conoce {detalle}. Anade su traduccion a RENOMBRAR en "
                 f"{os.path.basename(__file__)} antes de continuar.")
    if not lineas:
        return 0, {}, {}
    with open(salida, "w") as fh:
        fh.write("\n".join(lineas) + "\nEND\n")
    return len(lineas), renombrados, protonacion


def coord(ruta, num, nombre):
    for l in open(ruta):
        if l.startswith(("ATOM", "HETATM")) and l[22:26].strip() == str(num) \
                and l[12:16].strip() == nombre:
            return (float(l[30:38]), float(l[38:46]), float(l[46:54]))
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tabla",
                    default=f"{PROJ}/results/11_docking/residuos_activos_ligandos.tsv",
                    help="tabla de modelos aceptados con sus residuos activos")
    ap.add_argument("--candidatos",
                    default=f"{PROJ}/results/08_modelos_3d/candidatos_para_modelar.tsv")
    ap.add_argument("--modelos", default=f"{PROJ}/results/08_modelos_3d/modelos_pdb")
    ap.add_argument("--outdir", default=f"{PROJ}/results/11_docking/ligandos")
    ap.add_argument("--cadena", default="B",
                    help="identificador de cadena del ligando (el receptor usa A)")
    ap.add_argument("--tolerancia", type=float, default=0.1,
                    help="margen de la restriccion del enlace isopeptidico, en A")
    # El control positivo es la microcina J25, que TAMBIEN es un lazopeptido: su
    # macrolactama tampoco se puede declarar como enlace en HADDOCK. Si el
    # control fuera sin restriccion y los candidatos con ella, no serian el mismo
    # protocolo y la validacion no valdria. Se le da el mismo tratamiento.
    ap.add_argument("--control",
                    default=f"{PROJ}/results/11_docking/control_positivo/"
                            f"ligando_referencia.pdb")
    ap.add_argument("--control-cierre", default=os.environ.get("CONTROL_TOPO_CIERRE", "8"),
                    help="posicion del residuo de cierre del control")
    args = ap.parse_args()

    if not os.path.exists(args.tabla):
        sys.exit(f"[ERROR] falta {args.tabla}; ejecuta antes "
                 f"scripts/utils/residuos_activos_ligandos.py")

    # Posicion de cierre de cada candidato, de la tabla del paso 14.
    cierre = {}
    with open(args.candidatos) as fh:
        for f in csv.DictReader(fh, delimiter="\t"):
            cierre[f["candidato"]] = (f["posicion_cierre"], f["residuo_cierre"])

    os.makedirs(args.outdir, exist_ok=True)

    # Los ligandos de una ejecucion anterior se APARTAN antes de escribir los
    # nuevos. Motivo (fallo detectado el 2026-11-26): los ficheros se nombran por
    # candidato, de modo que cuando la priorizacion cambia de candidatos los PDB
    # viejos no se sobreescriben y se quedan en la carpeta junto a los nuevos.
    # Quien va a subirlos a HADDOCK a mano no tiene forma de distinguirlos, y
    # acoplar un ligando obsoleto no da ningun error: da un resultado.
    # No se borran (trazabilidad): se mueven a obsoletos_<fecha>/.
    previos = [f for f in sorted(os.listdir(args.outdir))
               if f.endswith(("_haddock.pdb", "_isopeptidico.tbl"))
               or f in ("ligandos_haddock.tsv", "protonacion_amber.tsv")]
    if previos:
        import datetime
        import shutil
        destino_viejo = os.path.join(
            args.outdir, "obsoletos_" + datetime.datetime.now().strftime("%Y%m%d_%H%M%S"))
        os.makedirs(destino_viejo, exist_ok=True)
        for f in previos:
            shutil.move(os.path.join(args.outdir, f), os.path.join(destino_viejo, f))
        print(f"[*] {len(previos)} ficheros de una ejecucion anterior -> "
              f"{os.path.basename(destino_viejo)}/ (no usar)\n")

    with open(args.tabla) as fh:
        modelos = list(csv.DictReader(fh, delimiter="\t"))

    print(f"[*] {len(modelos)} modelos aceptados\n")
    resumen = []
    # Registro de los estados de protonacion que traia Amber y que se pierden al
    # pasar a la topologia de HADDOCK. Es un dato de Materiales y metodos.
    protonacion_filas = []

    # Control positivo primero: mismo tratamiento que los candidatos (misma
    # cadena, sin hidrogenos, misma restriccion del macrolactama).
    if args.control and os.path.exists(args.control):
        dest_ctrl = os.path.join(
            os.path.dirname(args.control),
            os.path.basename(args.control).replace(".pdb", "_haddock.pdb"))
        n_at, renom, proton = preparar(args.control, dest_ctrl, args.cadena)
        pos = str(args.control_cierre)
        a = coord(dest_ctrl, 1, "N")
        atomo = None
        for cand_atomo in ("CD", "CG"):
            if coord(dest_ctrl, pos, cand_atomo):
                atomo = cand_atomo
                break
        b = coord(dest_ctrl, pos, atomo) if atomo else None
        dist = math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b))) if a and b else None
        tbl = None
        if dist:
            tbl = dest_ctrl.replace("_haddock.pdb", "_isopeptidico.tbl")
            with open(tbl, "w") as fh:
                fh.write(
                    "! Control positivo: la microcina J25 es tambien un lazopeptido\n"
                    "! y su macrolactama tampoco se puede declarar como enlace en\n"
                    "! HADDOCK 2.4. Se restringe igual que los candidatos para que el\n"
                    "! control valide EL MISMO protocolo que se les aplica.\n"
                    f"! Distancia en el cristal: {dist:.3f} A\n"
                    f"assign (segid {args.cadena} and resid 1 and name N) "
                    f"(segid {args.cadena} and resid {pos} and name {atomo}) "
                    f"{dist:.2f} {args.tolerancia:.2f} {args.tolerancia:.2f}\n")
        resumen.append({"modelo": "CONTROL_mccJ25", "pdb": dest_ctrl, "n_atomos": n_at,
                        "renombrados": ",".join(f"{k}->{v}" for k, v in renom.items()),
                        "cierre": f"N1-{atomo}{pos}" if atomo else "",
                        "dist_A": f"{dist:.3f}" if dist else "", "tbl": tbl or ""})
        for (resn, num), desc in sorted(proton.items(), key=lambda t: int(t[0][1])):
            protonacion_filas.append(["CONTROL_mccJ25", num, resn,
                                      RENOMBRAR[resn], desc])
        print(f"  OK  CONTROL microcina J25")
        print(f"      pdb : {dest_ctrl} ({n_at} atomos pesados, cadena {args.cadena})")
        if tbl:
            print(f"      tbl : {tbl}  (N1-{atomo}{pos} = {dist:.3f} A)")

    for m in modelos:
        nombre = m["modelo"]
        origen = os.path.join(args.modelos, nombre)
        if not os.path.exists(origen):
            print(f"[AVISO] no existe {origen}", file=sys.stderr)
            continue
        etiqueta = nombre[:-4] if nombre.endswith(".pdb") else nombre
        destino = os.path.join(args.outdir, f"{etiqueta}_haddock.pdb")
        n_at, renom, proton = preparar(origen, destino, args.cadena)

        pos, res = cierre.get(m["candidato"], (None, None))
        tbl = None
        dist = None
        if pos:
            atomo = ATOMO_CIERRE.get(RENOMBRAR.get(res, res))
            if not atomo:
                print(f"[AVISO] no se reconoce el residuo de cierre '{res}' de "
                      f"{m['candidato']}; sin restriccion", file=sys.stderr)
            a = coord(destino, 1, "N")
            b = coord(destino, pos, atomo) if atomo else None
            if a and b:
                dist = math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))
                tbl = os.path.join(args.outdir, f"{etiqueta}_isopeptidico.tbl")
                with open(tbl, "w") as fh:
                    fh.write(
                        "! Restriccion inequivoca del enlace isopeptidico del\n"
                        "! macrolactama. HADDOCK 2.4 no puede declararlo como enlace\n"
                        "! covalente (su ciclacion solo cubre cabeza-cola y disulfuros),\n"
                        "! de modo que se mantiene el anillo cerrado por restriccion.\n"
                        f"! Distancia medida en el modelo minimizado: {dist:.3f} A\n"
                        f"assign (segid {args.cadena} and resid 1 and name N) "
                        f"(segid {args.cadena} and resid {pos} and name {atomo}) "
                        f"{dist:.2f} {args.tolerancia:.2f} {args.tolerancia:.2f}\n")

        resumen.append({"modelo": etiqueta, "pdb": destino, "n_atomos": n_at,
                        "renombrados": ",".join(f"{k}->{v}" for k, v in renom.items()),
                        "cierre": f"N1-{atomo}{pos}" if pos else "",
                        "dist_A": f"{dist:.3f}" if dist else "", "tbl": tbl or ""})
        for (resn, num), desc in sorted(proton.items(), key=lambda t: int(t[0][1])):
            protonacion_filas.append([etiqueta, num, resn, RENOMBRAR[resn], desc])
        print(f"  OK  {etiqueta}")
        print(f"      pdb : {destino} ({n_at} atomos pesados, cadena {args.cadena})")
        if renom:
            print(f"      renombrado: {', '.join(f'{k} -> {v}' for k, v in renom.items())}")
        if tbl:
            print(f"      tbl : {tbl}  (N1-{atomo}{pos} = {dist:.3f} A)")

    if not resumen:
        sys.exit("[ERROR] no se preparo ningun ligando")

    indice = os.path.join(args.outdir, "ligandos_haddock.tsv")
    with open(indice, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(resumen[0]), delimiter="\t")
        w.writeheader()
        w.writerows(resumen)
    print(f"\n[OK] indice -> {indice}")

    # Estados de protonacion de Amber que no sobreviven a la topologia de HADDOCK
    if protonacion_filas:
        ruta_prot = os.path.join(args.outdir, "protonacion_amber.tsv")
        with open(ruta_prot, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["modelo", "residuo", "nombre_amber", "nombre_haddock",
                        "estado_de_protonacion"])
            w.writerows(protonacion_filas)
        print(f"[OK] protonacion -> {ruta_prot}")
        print(f"     {len(protonacion_filas)} residuos venian con un estado de")
        print("     protonacion explicito de Amber. HADDOCK reconstruye los")
        print("     hidrogenos con OPLS: si importa el estado de alguna histidina,")
        print("     hay que declararlo en el formulario.")
    print("     En el formulario: el .tbl va en 'unambiguous restraints' y el")
    print("     ligando NO debe llevar segmentos flexibles, para que la")
    print("     conformacion de lazo no se deshaga en la refinacion.")


if __name__ == "__main__":
    main()
