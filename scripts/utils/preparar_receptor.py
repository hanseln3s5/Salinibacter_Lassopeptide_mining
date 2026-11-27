#!/usr/bin/env python3
"""
preparar_receptor.py - Separa el receptor y el ligando de referencia de un
complejo experimental, y deja los ficheros listos para HADDOCK.

Que hace y por que:
  * Lista todas las cadenas del PDB con su longitud y tipo (proteina/ADN/ARN):
    en un complejo de ARN polimerasa hay muchas cadenas (alfa, alfa', beta,
    beta', omega, sigma, ADN molde, ARN naciente, peptido), y hay que saber cual
    es cual antes de acoplar nada.
  * Identifica como ligando de referencia la cadena proteica mas corta
    (el lassopeptido: 20-25 residuos frente a cientos del enzima).
  * Escribe:
      receptor/receptor_arnpol.pdb       -> todas las cadenas del enzima
      control_positivo/ligando_referencia.pdb -> el peptido de la estructura
  * Elimina aguas, iones sueltos y ligandos cristalograficos no relevantes, que
    HADDOCK no admite, pero CONSERVA el Zn y el Mg catalitico si estan presentes,
    porque forman parte del sitio activo del enzima.
"""

import argparse
import os

# Heteroatomos que se conservan por ser estructural o cataliticamente relevantes
HETERO_CONSERVAR = {"ZN", "MG"}
# Residuos que se eliminan siempre
DESCARTAR = {"HOH", "DOD", "GOL", "EDO", "SO4", "PO4", "CL", "NA", "K", "ACT", "PEG"}

NUCLEOTIDOS = {"DA", "DT", "DG", "DC", "A", "U", "G", "C"}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pdb", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--tabla", required=True)
    ap.add_argument("--cadena-ligando", default="auto",
                    help="letra de la cadena del peptido, o 'auto' para deducirla")
    args = ap.parse_args()

    lineas = [l for l in open(args.pdb, errors="ignore")
              if l.startswith(("ATOM", "HETATM", "TER", "END"))]

    # --- inventario de cadenas: residuos unicos y tipo de polimero
    cadenas = {}
    for l in lineas:
        if not l.startswith(("ATOM", "HETATM")):
            continue
        cad = l[21]
        res = l[17:20].strip()
        num = l[22:27]
        if res in DESCARTAR:
            continue
        d = cadenas.setdefault(cad, {"residuos": set(), "tipo": set()})
        d["residuos"].add(num)
        d["tipo"].add("nucleico" if res in NUCLEOTIDOS else
                      ("hetero" if l.startswith("HETATM") and res not in HETERO_CONSERVAR
                       else "proteina"))

    with open(args.tabla, "w") as fh:
        fh.write("cadena\tn_residuos\ttipo\n")
        for cad, d in sorted(cadenas.items()):
            fh.write(f"{cad}\t{len(d['residuos'])}\t{'/'.join(sorted(d['tipo']))}\n")
    print(f"[OK] inventario de cadenas -> {args.tabla}")
    for cad, d in sorted(cadenas.items()):
        print(f"   cadena {cad}: {len(d['residuos']):4d} residuos ({'/'.join(sorted(d['tipo']))})")

    # --- cadena del ligando: la proteica mas corta (el peptido)
    if args.cadena_ligando != "auto":
        cad_lig = args.cadena_ligando
    else:
        proteicas = {c: len(d["residuos"]) for c, d in cadenas.items()
                     if "proteina" in d["tipo"] and "nucleico" not in d["tipo"]}
        cad_lig = min(proteicas, key=proteicas.get) if proteicas else None
    if cad_lig is None:
        raise SystemExit("[ERROR] no se ha podido identificar la cadena del peptido")
    print(f"[INFO] ligando de referencia: cadena {cad_lig} "
          f"({len(cadenas[cad_lig]['residuos'])} residuos)")

    os.makedirs(os.path.join(args.outdir, "receptor"), exist_ok=True)
    os.makedirs(os.path.join(args.outdir, "control_positivo"), exist_ok=True)
    rec = open(os.path.join(args.outdir, "receptor", "receptor_arnpol.pdb"), "w")
    lig = open(os.path.join(args.outdir, "control_positivo", "ligando_referencia.pdb"), "w")

    n_rec = n_lig = 0
    for l in lineas:
        if l.startswith(("TER", "END")):
            continue
        res = l[17:20].strip()
        if res in DESCARTAR:
            continue
        if l.startswith("HETATM") and res not in HETERO_CONSERVAR:
            continue
        if l[21] == cad_lig:
            lig.write(l); n_lig += 1
        else:
            rec.write(l); n_rec += 1
    for fh in (rec, lig):
        fh.write("END\n"); fh.close()

    print(f"[OK] receptor_arnpol.pdb       ({n_rec} atomos)")
    print(f"[OK] ligando_referencia.pdb    ({n_lig} atomos)")


if __name__ == "__main__":
    main()
