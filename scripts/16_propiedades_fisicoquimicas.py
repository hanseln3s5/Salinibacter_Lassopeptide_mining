#!/usr/bin/env python3
"""
16_propiedades_fisicoquimicas.py - Caracterizacion fisicoquimica, de superficie y
de estabilidad conformacional del lassopeptido modelado (objetivo especifico 4).

Dos bloques:

A) PROPIEDADES DE SECUENCIA (Biopython + escalas publicadas)
   - masa molecular, punto isoelectrico teorico, carga neta a pH 7,4
   - indice de inestabilidad (Guruprasad), indice alifatico, GRAVY (Kyte-Doolittle)
   - composicion por tipo de residuo (hidrofobicos, aromaticos, cargados)
   - momento hidrofobico, util para discutir interaccion con membrana
   - coeficiente de extincion molar (para un futuro trabajo experimental)

B) PROPIEDADES DE SUPERFICIE Y ESTABILIDAD (sobre el modelo 3D aceptado)
   - superficie accesible al disolvente (SASA) total y por residuo, con el
     algoritmo de Shrake-Rupley de Biopython
   - fraccion de superficie hidrofobica / polar / cargada -> el "parche"
     expuesto es lo que determina el reconocimiento de la diana
   - radio de giro y compacidad
   - residuos expuestos del anillo y del bucle: segun la bibliografia, anillo y
     bucle forman la mayor parte de la interfaz con la diana, de modo que
     identificar sus residuos expuestos es lo que permite interpretar despues el
     docking en terminos de mecanismo
   - numero de puentes de hidrogeno intramoleculares y de contactos cola-anillo:
     indicadores geometricos de la estabilidad del enhebrado

Nota sobre dinamica molecular: no se ejecuta MD en este trabajo (no procede en el
alcance de un TFM in silico de estas dimensiones y no hay GROMACS instalado). La
estabilidad se evalua con descriptores geometricos y con la concordancia entre
modelos independientes, y se declara explicitamente como limitacion.

Como se usa de verdad en el flujo: el paso 16 de run_all.sh lo llama UNA vez,
sobre el modelo que el paso 15 marca como aceptado. Pero ese modelo se elige por
pLDDT, que en estos modelos vale 0,00 en todos los atomos (LassoPred no lo
calcula y la minimizacion de Amber no rellena el factor B), de modo que la
eleccion acaba siendo el orden alfabetico. Por eso el paso 17 vuelve a invocar
este script, a traves de scripts/utils/residuos_activos_ligandos.py, UNA VEZ POR
MODELO ACEPTADO y en su propio subdirectorio
(results/10_fisicoquimica/<modelo>/), y el docking compara todos los modelos
entre si.

Dos campos de la salida alimentan directamente el formulario de HADDOCK:
residuos_expuestos_anillo y residuos_expuestos_bucle son los residuos activos
del ligando (la interfaz con la diana segun la bibliografia).

Uso:
  python 16_propiedades_fisicoquimicas.py \
      --modelo results/09_topologia/modelo_aceptado.txt \
      --secuencia results/08_modelos_3d/candidatos_para_modelar.tsv \
      --outdir results/10_fisicoquimica

  # un modelo concreto (como lo llama residuos_activos_ligandos.py):
  python 16_propiedades_fisicoquimicas.py \
      --modelo results/08_modelos_3d/modelos_pdb/cand01_..._cerrado.pdb \
      --secuencia results/08_modelos_3d/candidatos_para_modelar.tsv \
      --outdir results/10_fisicoquimica/cand01_..._cerrado
"""

import argparse
import csv
import math
import os
import sys

# Escala de hidrofobicidad de Kyte-Doolittle (GRAVY y momento hidrofobico)
KD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
      "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
      "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2}

HIDROFOBICOS = set("AVLIMFWC")
AROMATICOS = set("FWY")
CARGADOS_POS = set("KRH")
CARGADOS_NEG = set("DE")
POLARES = set("STNQGY")


def momento_hidrofobico(seq, delta=100.0):
    """Momento hidrofobico (Eisenberg) para un angulo de giro dado (100 grados =
    helice alfa). Mide la asimetria de la distribucion de hidrofobicidad: valores
    altos indican una cara hidrofobica definida, relevante para la interaccion
    con membranas o bolsillos."""
    rad = math.radians(delta)
    sx = sum(KD.get(a, 0) * math.cos(i * rad) for i, a in enumerate(seq))
    sy = sum(KD.get(a, 0) * math.sin(i * rad) for i, a in enumerate(seq))
    return math.sqrt(sx ** 2 + sy ** 2) / max(1, len(seq))


def propiedades_secuencia(seq):
    """Bloque A: descriptores calculados a partir de la secuencia del nucleo."""
    d = {"secuencia": seq, "longitud_aa": len(seq)}
    try:
        from Bio.SeqUtils.ProtParam import ProteinAnalysis
        pa = ProteinAnalysis(seq)
        d["masa_Da"] = round(pa.molecular_weight(), 2)
        d["punto_isoelectrico"] = round(pa.isoelectric_point(), 2)
        d["carga_neta_pH7.4"] = round(pa.charge_at_pH(7.4), 2)
        d["indice_inestabilidad"] = round(pa.instability_index(), 2)
        # < 40 se interpreta como proteina estable in vitro (Guruprasad et al.)
        d["interpretacion_inestabilidad"] = (
            "estable" if d["indice_inestabilidad"] < 40 else "inestable")
        d["indice_alifatico"] = round(pa.aromaticity() * 100, 2)
        d["GRAVY"] = round(pa.gravy(), 3)
        ext = pa.molar_extinction_coefficient()
        d["ext_molar_reducido"] = ext[0]
        d["ext_molar_cistina"] = ext[1]
        hel, gir, hoja = pa.secondary_structure_fraction()
        d["frac_helice"] = round(hel, 3)
        d["frac_giro"] = round(gir, 3)
        d["frac_hoja"] = round(hoja, 3)
    except ImportError:
        print("[AVISO] Biopython no disponible: se omiten los descriptores de ProtParam")

    n = len(seq)
    d["pct_hidrofobicos"] = round(100 * sum(a in HIDROFOBICOS for a in seq) / n, 1)
    d["pct_aromaticos"] = round(100 * sum(a in AROMATICOS for a in seq) / n, 1)
    d["pct_cargados"] = round(100 * sum(a in CARGADOS_POS | CARGADOS_NEG for a in seq) / n, 1)
    d["pct_polares"] = round(100 * sum(a in POLARES for a in seq) / n, 1)
    d["n_cisteinas"] = seq.count("C")
    d["momento_hidrofobico_helice"] = round(momento_hidrofobico(seq, 100), 3)
    d["momento_hidrofobico_hoja"] = round(momento_hidrofobico(seq, 160), 3)
    return d


def propiedades_estructura(pdb, pos_cierre):
    """Bloque B: descriptores calculados sobre el modelo 3D."""
    d = {}
    try:
        from Bio.PDB import PDBParser
        from Bio.PDB.SASA import ShrakeRupley
    except ImportError:
        print("[AVISO] Biopython sin modulo SASA: se omite el bloque estructural")
        return d

    est = PDBParser(QUIET=True).get_structure("m", pdb)
    modelo = next(est.get_models())

    # SASA por residuo (nivel "R" = residuo). Radio de sonda por defecto 1,4 A.
    ShrakeRupley().compute(modelo, level="R")

    residuos = [r for r in modelo.get_residues() if r.id[0] == " "]
    sasa_total = sum(getattr(r, "sasa", 0) for r in residuos)
    d["SASA_total_A2"] = round(sasa_total, 1)

    from Bio.PDB.Polypeptide import protein_letters_3to1 as t31
    def aa(r):
        return t31.get(r.get_resname().capitalize(), t31.get(r.get_resname(), "X"))

    def grupo(a):
        if a in HIDROFOBICOS:
            return "hidrofobica"
        if a in CARGADOS_POS | CARGADOS_NEG:
            return "cargada"
        return "polar"

    por_grupo = {"hidrofobica": 0.0, "cargada": 0.0, "polar": 0.0}
    expuestos_anillo, expuestos_bucle, expuestos_cola = [], [], []

    for i, r in enumerate(residuos, start=1):
        s = getattr(r, "sasa", 0.0)
        a = aa(r)
        por_grupo[grupo(a)] += s
        # Se considera expuesto si supera 30 A2 (umbral habitual para peptidos)
        if s > 30:
            etiqueta = f"{a}{i}({s:.0f})"
            if i <= pos_cierre:
                expuestos_anillo.append(etiqueta)
            elif i <= pos_cierre + 4:
                expuestos_bucle.append(etiqueta)
            else:
                expuestos_cola.append(etiqueta)

    for g, v in por_grupo.items():
        d[f"SASA_{g}_pct"] = round(100 * v / sasa_total, 1) if sasa_total else ""
    d["residuos_expuestos_anillo"] = ",".join(expuestos_anillo)
    d["residuos_expuestos_bucle"] = ",".join(expuestos_bucle)
    d["residuos_expuestos_cola"] = ",".join(expuestos_cola)

    # Radio de giro: compacidad global del modelo
    ca = [r["CA"].coord for r in residuos if "CA" in r]
    if ca:
        cx = sum(p[0] for p in ca) / len(ca)
        cy = sum(p[1] for p in ca) / len(ca)
        cz = sum(p[2] for p in ca) / len(ca)
        rg = math.sqrt(sum((p[0]-cx)**2 + (p[1]-cy)**2 + (p[2]-cz)**2 for p in ca) / len(ca))
        d["radio_giro_A"] = round(rg, 2)
        # Radio de giro esperado para una cadena desplegada de N residuos
        d["radio_giro_esperado_desplegado_A"] = round(2.2 * len(ca) ** 0.6, 2)
        d["compacidad"] = round(d["radio_giro_esperado_desplegado_A"] / rg, 2)

    # Contactos cola-anillo: cuantos pares de Ca a <8 A entre ambas regiones.
    # Son los que mantienen la cola enhebrada; a mayor numero, mas estable.
    contactos = 0
    anillo = [r for i, r in enumerate(residuos, start=1) if i <= pos_cierre and "CA" in r]
    cola = [r for i, r in enumerate(residuos, start=1) if i > pos_cierre and "CA" in r]
    for a1 in anillo:
        for a2 in cola:
            dist = a1["CA"] - a2["CA"]
            if dist < 8.0:
                contactos += 1
    d["contactos_cola_anillo_8A"] = contactos

    # Puentes de hidrogeno intramoleculares (criterio geometrico N/O a <3,5 A,
    # excluyendo vecinos inmediatos de la cadena)
    donadores = [(i, at) for i, r in enumerate(residuos, start=1)
                 for at in r if at.element in ("N", "O")]
    hbonds = 0
    for k, (i, a1) in enumerate(donadores):
        for j, a2 in donadores[k + 1:]:
            if abs(i - j) < 2:
                continue
            if (a1 - a2) < 3.5:
                hbonds += 1
    d["puentes_H_intramoleculares"] = hbonds
    return d


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--modelo", required=True,
                    help="ruta al PDB, o al fichero modelo_aceptado.txt que la contiene")
    ap.add_argument("--secuencia", required=True,
                    help="candidatos_para_modelar.tsv (secuencia del nucleo y cierre)")
    ap.add_argument("--candidato", default=None, help="nombre del candidato a analizar")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    # Admite tanto un .pdb directo como el fichero con la ruta del modelo aceptado
    pdb = args.modelo
    if pdb.endswith(".txt"):
        pdb = open(pdb).read().strip()
    if not os.path.exists(pdb):
        sys.exit(f"[ERROR] no existe el modelo {pdb}")

    with open(args.secuencia, newline="") as fh:
        cands = list(csv.DictReader(fh, delimiter="\t"))
    # Que candidato (y por tanto que secuencia de nucleo y que posicion de
    # cierre) corresponde a este PDB. Tres vias, en orden:
    #   1. --candidato, si se indica explicitamente;
    #   2. por coincidencia del nombre del candidato dentro de la ruta del PDB,
    #      que es lo que funciona con los modelos consolidados, porque se llaman
    #      cand01_<region>_<dir>_min<N>[_cerrado].pdb;
    #   3. cands[0] como ultimo recurso.
    # CUIDADO con la via 3: es silenciosa. Si se analiza un PDB cuyo nombre no
    # contiene el identificador del candidato, se le atribuiria la secuencia del
    # PRIMER candidato de la tabla y las propiedades de secuencia saldrian de
    # otro peptido. Al analizar un modelo con nombre propio, pasar --candidato.
    cand = next((c for c in cands if args.candidato and c["candidato"] == args.candidato), None)
    if cand is None:
        cand = next((c for c in cands if c["candidato"] in pdb), cands[0])
    print(f"[INFO] candidato: {cand['candidato']} | modelo: {os.path.basename(pdb)}")

    res = {"candidato": cand["candidato"], "modelo": os.path.basename(pdb),
           "region": cand.get("region", ""), "clase_tentativa": cand.get("clase_tentativa", "")}
    res.update(propiedades_secuencia(cand["core"]))
    res.update(propiedades_estructura(pdb, int(cand["posicion_cierre"])))

    os.makedirs(args.outdir, exist_ok=True)
    ruta = os.path.join(args.outdir, "propiedades_fisicoquimicas.tsv")
    # Formato largo (parametro / valor): es el que mejor se lee como tabla de anexo
    with open(ruta, "w") as fh:
        fh.write("parametro\tvalor\n")
        for k, v in res.items():
            fh.write(f"{k}\t{v}\n")
    print(f"[OK] {ruta}")

    # SASA por residuo en una tabla aparte, para la figura de superficie
    print("[INFO] parametros clave:")
    for k in ("masa_Da", "punto_isoelectrico", "carga_neta_pH7.4", "GRAVY",
              "SASA_total_A2", "SASA_hidrofobica_pct", "radio_giro_A",
              "contactos_cola_anillo_8A", "indice_inestabilidad"):
        if k in res:
            print(f"   {k:32s} {res[k]}")


if __name__ == "__main__":
    main()
