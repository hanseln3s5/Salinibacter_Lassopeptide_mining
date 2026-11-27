#!/usr/bin/env python3
"""
preparar_gbk_rodeo.py - Adapta los GenBank de region de antiSMASH para que RODEO
pueda analizarlos en local.

Dos ajustes, ambos necesarios y ninguno de ellos altera la biologia:

 1. Se elimina el calificador /inference de las CDS. RODEO lo usa para deducir
    la accesion de la proteina partiendo el texto por ':' y, con las cadenas que
    escribe Prokka, puede quedarse con un fragmento equivocado. Sin /inference,
    RODEO usa directamente el locus_tag, que es lo que queremos.

 2. Se elige, para cada region, el GEN DE REFERENCIA que se le pasa a RODEO como
    consulta: el programa centra en el su ventana de analisis de +/- n CDS. Se
    prefiere, en este orden, la ciclasa (el gen mas conservado y especifico del
    operon de lassopeptido), la peptidasa, el transportador y, si no se reconoce
    ninguno, la CDS central de la region. Elegir la ciclasa y no un gen
    cualquiera importa: garantiza que la ventana cubra el operon completo,
    incluido el precursor, que es lo que se quiere recuperar.

Salidas:
  <outdir>/<region>.gbk        copias adaptadas
  <tabla>                      region, gen de referencia, criterio y producto
"""

import argparse
import glob
import os
import re

# Orden de preferencia del gen de referencia y patrones con los que se reconoce
PREFERENCIAS = [
    ("ciclasa", r"asparagine synth|lasso.*cyclase|ATP-grasp|mcjC|lasC"),
    ("peptidasa", r"transglutaminase|peptidase.*C39|cysteine.*peptidase|mcjB|lasB"),
    ("RRE", r"RiPP recognition|PqqD|RRE"),
    ("transportador", r"ABC transporter|mcjD|lasD"),
]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--regiones", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--tabla", required=True)
    args = ap.parse_args()

    from Bio import SeqIO

    os.makedirs(args.outdir, exist_ok=True)
    patrones = [(n, re.compile(p, re.I)) for n, p in PREFERENCIAS]
    filas = []

    for gbk in sorted(glob.glob(os.path.join(args.regiones, "*.gbk"))):
        region = os.path.basename(gbk).replace(".gbk", "")
        registros = list(SeqIO.parse(gbk, "genbank"))
        if not registros:
            print(f"[AVISO] {region}: sin registros")
            continue

        candidatos = []          # (prioridad, locus_tag, producto, criterio)
        cds_total = []
        for rec in registros:
            for feat in rec.features:
                if feat.type != "CDS":
                    continue
                # 1. fuera /inference (ver explicacion en la cabecera)
                feat.qualifiers.pop("inference", None)
                lt = feat.qualifiers.get("locus_tag", [""])[0]
                if not lt:
                    continue
                prod = " ".join(feat.qualifiers.get("product", []) +
                                feat.qualifiers.get("gene", []) +
                                feat.qualifiers.get("gene_functions", []))
                cds_total.append((lt, prod))
                for i, (nombre, rx) in enumerate(patrones):
                    if rx.search(prod):
                        candidatos.append((i, lt, prod, nombre))
                        break

        # 2. gen de referencia segun el orden de preferencia
        if candidatos:
            candidatos.sort(key=lambda x: x[0])
            _, locus, producto, criterio = candidatos[0]
        elif cds_total:
            locus, producto = cds_total[len(cds_total) // 2]
            criterio = "CDS central (sin gen canonico reconocido)"
        else:
            print(f"[AVISO] {region}: sin CDS con locus_tag; se omite")
            continue

        SeqIO.write(registros, os.path.join(args.outdir, f"{region}.gbk"), "genbank")
        filas.append({"region": region, "locus_referencia": locus,
                      "criterio": criterio, "producto": producto,
                      "n_cds": len(cds_total)})
        print(f"[OK] {region}: referencia {locus} ({criterio})")

    with open(args.tabla, "w") as fh:
        fh.write("region\tlocus_referencia\tcriterio\tproducto\tn_cds\n")
        for r in filas:
            fh.write("\t".join(str(r[c]) for c in
                               ("region", "locus_referencia", "criterio",
                                "producto", "n_cds")) + "\n")
    print(f"\n[OK] {len(filas)} regiones preparadas -> {args.outdir}")
    print(f"[OK] tabla de genes de referencia -> {args.tabla}")


if __name__ == "__main__":
    main()
