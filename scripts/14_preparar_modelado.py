#!/usr/bin/env python3
"""
14_preparar_modelado.py - Preparacion de la prediccion estructural del
lassopeptido priorizado (los predictores se ejecutan en sus servidores web, que
el autor lanza manualmente; aqui se generan todas las entradas y el protocolo).

Por que hace falta preparar y no solo "pegar la secuencia":
  * Los predictores de estructura estan entrenados con proteinas plegadas y
    tienden a devolver el peptido LINEAL o en horquilla, sin enhebrar la cola a
    traves del macrolactama. Un modelo sin nudo no sirve: la actividad depende
    de la topologia (Maksimov et al., 2012; Hegemann, 2020).
  * Por eso se preparan varias estrategias en paralelo y se comparan, y se
    declara de antemano el criterio de aceptacion (paso 15): si ningun modelo
    pasa la validacion topologica, se dice en la memoria; no se "acepta" un
    modelo lineal.

Entradas generadas por candidato:
  1. FASTA del peptido nucleo (lo que se modela) y del precursor completo.
  2. JSON para el servidor de AlphaFold3 con el enlace isopeptidico declarado
     como restriccion de enlace covalente (bondedAtomPairs): es lo que permite
     que el predictor cierre el anillo en lugar de dejar el peptido abierto.
  3. Fichero de restricciones de distancia generico (formato tabular) por si se
     usa otro predictor o un refinado posterior.
  4. Plantillas homologas: lista de PDB de lassopeptidos resueltos de la misma
     clase, para modelado por homologia o para comparacion estructural (TM-align).
  5. Protocolo escrito con los pasos manuales y donde depositar los resultados.

Uso:
  python 14_preparar_modelado.py \
      --precursores results/tables/tabla_S5_precursores.tsv \
      --top results/06_priorizacion/top15_candidatos.tsv \
      --outdir results/08_modelos_3d --n 3
"""

import argparse
import csv
import json
import os

# Lassopeptidos con estructura experimental, por clase (Cheng y Hua, 2020).
# Sirven de plantilla y de referencia para el TM-score del paso 15.
PLANTILLAS = {
    "I": [("2LS1", "Sviceucina"), ("3NJW", "BI-32169")],
    "II": [("1Q71", "Microcina J25"), ("2LX6", "Caulosegnina I"), ("6N60", "MccJ25-ARNP")],
    "III": [("3NJW", "BI-32169")],
    "IV": [("5JPL", "LP2006")],
}


def clase_por_cisteinas(core):
    """Asigna la clase estructural tentativa segun el numero de cisteinas del
    nucleo: II no tiene puentes disulfuro; I, III y IV si (2, 2 y 2 Cys
    respectivamente en posiciones distintas). Es una asignacion tentativa que
    debe confirmarse con la geometria del modelo."""
    n = core.count("C")
    if n == 0:
        return "II"
    if n >= 4:
        return "I"
    if n in (2, 3):
        return "III/IV"
    return "indeterminada"


def json_alphafold3(nombre, core, pos_cierre):
    """Construye el JSON de entrada del servidor de AlphaFold3 declarando el
    enlace isopeptidico N-terminal -> cadena lateral de Asp/Glu.

    bondedAtomPairs usa [[cadena, nº de residuo, atomo], [...]]:
      - atomo N del residuo 1 (amino alfa del extremo N-terminal)
      - atomo CG (Asp) o CD (Glu) del residuo de cierre, que es el carbono
        carboxilico de la cadena lateral que forma la amida.
    """
    atomo_cierre = "CG" if core[pos_cierre - 1] == "D" else "CD"
    return {
        "name": nombre,
        "modelSeeds": [1, 2, 3, 4, 5],   # varias semillas: se queda el mejor modelo
        "sequences": [{"protein": {"id": "A", "sequence": core}}],
        "bondedAtomPairs": [[["A", 1, "N"], ["A", pos_cierre, atomo_cierre]]],
        "dialect": "alphafold3",
        "version": 1,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--precursores", required=True)
    ap.add_argument("--top", default=None, help="top de priorizacion (ordena los candidatos)")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--n", type=int, default=3, help="nº de candidatos a preparar")
    ap.add_argument("--uno-por-gcf", action="store_true",
                    help="exige que cada candidato venga de una familia de "
                         "clusteres (GCF) distinta, para no gastar ejecuciones "
                         "en replicas del mismo cluster")
    args = ap.parse_args()

    with open(args.precursores, newline="") as fh:
        filas = list(csv.DictReader(fh, delimiter="\t"))
    if not filas:
        raise SystemExit("[ERROR] tabla de precursores vacia")

    # Orden: si existe el top de priorizacion, se respeta; si no, por puntuacion
    orden_regiones = []
    gcf_de_region = {}
    if args.top and os.path.exists(args.top):
        with open(args.top, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                orden_regiones.append(r["region"])
                # La familia puede venir multiple ("FAM_1;FAM_2") en una region
                # hibrida que cae en varias clases de BiG-SCAPE; se usa la cadena
                # completa como clave, de modo que una region hibrida solo cuenta
                # como repetida si coincide en TODAS sus familias.
                gcf_de_region[r["region"]] = (r.get("GCF") or "").strip()

    def clave(r):
        try:
            idx = orden_regiones.index(r["region"])
        except ValueError:
            idx = 10_000
        return (idx, -float(r.get("puntuacion") or 0))

    # Un candidato por region, en orden de prioridad. Con --uno-por-gcf se exige
    # ademas que cada candidato venga de una familia de clusteres distinta.
    #
    # Por que: la puntuacion de la priorizacion premia la conservacion, de modo
    # que los miembros de una misma familia obtienen puntuaciones casi identicas
    # y copan los primeros puestos. Modelar y acoplar tres representantes de dos
    # familias gasta la mitad del esfuerzo en una replica del mismo cluster y
    # deja sin explorar el resto del espacio. Tomando el mejor de cada familia se
    # cubre mas diversidad con el mismo numero de ejecuciones, y la dispersion
    # entre familias es interpretable, mientras que la dispersion dentro de una
    # familia solo mide la incertidumbre del modelado.
    vistas, familias_vistas, seleccion, descartados = set(), set(), [], []
    for r in sorted(filas, key=clave):
        if r["region"] in vistas:
            continue
        vistas.add(r["region"])
        fam = gcf_de_region.get(r["region"], "")
        if args.uno_por_gcf and fam and fam in familias_vistas:
            descartados.append((r["region"], fam))
            continue
        if fam:
            familias_vistas.add(fam)
        seleccion.append(r)
        if len(seleccion) >= args.n:
            break

    if args.uno_por_gcf:
        print(f"[INFO] seleccion de un candidato por familia (GCF)")
        for reg, fam in descartados:
            print(f"       descartado {reg}: su familia {fam} ya esta representada")

    os.makedirs(args.outdir, exist_ok=True)
    resumen = []

    for i, r in enumerate(seleccion, start=1):
        core = r["secuencia_core"]
        pos = int(r["posicion_cierre"])
        nombre = f"cand{i:02d}_{r['region']}"
        d = os.path.join(args.outdir, nombre)
        os.makedirs(d, exist_ok=True)

        # 1. FASTA del nucleo y del precursor
        with open(os.path.join(d, "core.fasta"), "w") as fh:
            fh.write(f">{nombre}_core anillo={pos} cierre={r['residuo_cierre']}{pos}\n{core}\n")
        with open(os.path.join(d, "precursor.fasta"), "w") as fh:
            fh.write(f">{nombre}_precursor\n{r['precursor_completo']}\n")

        # 2. JSON de AlphaFold3 con el enlace isopeptidico declarado
        with open(os.path.join(d, "alphafold3_entrada.json"), "w") as fh:
            json.dump([json_alphafold3(nombre, core, pos)], fh, indent=2)

        # 3. Restricciones de distancia para cualquier otro predictor/refinado
        #    El enlace amida C-N mide ~1,33 A; se da un margen de +-0,1 A.
        with open(os.path.join(d, "restricciones.tsv"), "w") as fh:
            fh.write("tipo\tatomo_1\tatomo_2\tdistancia_A\ttolerancia_A\tcomentario\n")
            at = "CG" if core[pos - 1] == "D" else "CD"
            fh.write(f"enlace_covalente\tA:1:N\tA:{pos}:{at}\t1.33\t0.10\t"
                     "enlace isopeptidico del macrolactama\n")
            # Puentes disulfuro posibles entre cisteinas del nucleo (clases I,III,IV)
            cys = [j + 1 for j, a in enumerate(core) if a == "C"]
            for a, b in zip(cys[::2], cys[1::2]):
                fh.write(f"disulfuro\tA:{a}:SG\tA:{b}:SG\t2.05\t0.15\t"
                         "puente disulfuro tentativo (confirmar con la geometria)\n")

        clase = clase_por_cisteinas(core)
        plantillas = PLANTILLAS.get(clase.split("/")[0], PLANTILLAS["II"])
        with open(os.path.join(d, "plantillas_pdb.tsv"), "w") as fh:
            fh.write("pdb\tdescripcion\tuso\n")
            for pdb, desc in plantillas:
                fh.write(f"{pdb}\t{desc}\tplantilla / referencia TM-align\n")

        resumen.append({
            "candidato": nombre, "region": r["region"], "core": core,
            "longitud_core": len(core), "residuo_cierre": r["residuo_cierre"],
            "posicion_cierre": pos, "tamano_anillo": r["tamano_anillo"],
            "longitud_cola": r["longitud_cola"], "clase_tentativa": clase,
            "n_cisteinas": core.count("C"), "directorio": d,
        })
        print(f"[OK] {nombre}: core {len(core)} aa, anillo {pos}, clase {clase} -> {d}")

    # Tabla resumen de lo preparado
    with open(os.path.join(args.outdir, "candidatos_para_modelar.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(resumen[0]), delimiter="\t")
        w.writeheader(); w.writerows(resumen)

    # Protocolo del modelado: la via principal es automatica (paso 14b); lo que
    # queda aqui como opcional son vias independientes de confirmacion.
    with open(os.path.join(args.outdir, "PROTOCOLO_MODELADO.md"), "w") as fh:
        fh.write(f"""# Protocolo de modelado estructural

Preparado automaticamente por `scripts/14_preparar_modelado.py`.
Candidatos preparados: {len(resumen)}

## 1. LassoPred en local - VIA PRINCIPAL (automatica, paso 14b)
No hay nada que hacer a mano: lo ejecuta `scripts/14b_lassopred.sh` dentro del
flujo. Se eligio LassoPred (Ouyang et al., 2025, Nat Commun 16:5497) y no un
predictor general porque AlphaFold y ESMFold estan entrenados con proteinas
plegadas y devuelven el peptido lineal o en horquilla, sin enhebrar la cola a
traves del macrolactama: la topologia de lazo no la "aciertan", hay que
imponerla. LassoPred la impone por construccion (anota anillo/bucle/cola con
descriptores de ESM y ensambla el nudo con las restricciones geometricas del
rotaxano, minimizando despues en campo de fuerzas de Amber).

Salida por candidato: `min1.pdb`, `min2.pdb`, `min3.pdb` (hasta tres topologias
alternativas, ordenadas por longitud de bucle predicha) en
`results/08_modelos_3d/lassopred/` y los modelos aceptados en `modelos_pdb/`.

## 2. AlphaFold3 (servidor) - confirmacion independiente, OPCIONAL
Solo si se quiere un segundo metodo para la publicacion. Para cada carpeta
`cand*/`:
1. Entrar en el servidor de AlphaFold (https://alphafoldserver.com).
2. Subir `alphafold3_entrada.json`. **Importante**: ese JSON ya declara el
   enlace isopeptidico en `bondedAtomPairs`; sin esa restriccion el predictor
   devuelve el peptido abierto y el modelo no sirve.
3. Descargar los 5 modelos y guardarlos en `cand*/alphafold3/`.

Dos metodos independientes que coinciden en la topologia es un argumento mas
solido que un unico modelo, pero el flujo no depende de esto.

## 3. Modelado por homologia (control) - OPCIONAL
Usar las plantillas de `plantillas_pdb.tsv` (lassopeptidos resueltos de la misma
clase) y guardar en `cand*/homologia/`.

## 4. Validacion OBLIGATORIA antes de usar cualquier modelo
La ejecuta el paso 15 dentro del flujo; el comando equivalente a mano es:
```
micromamba run -n lassoml python scripts/15_validar_topologia.py \\
    --modelos results/08_modelos_3d --candidatos {args.outdir}/candidatos_para_modelar.tsv \\
    --outdir results/09_topologia
```
Criterio de aceptacion declarado de antemano: el modelo se acepta solo si
(i) el enlace isopeptidico esta a 1,2-1,5 A, (ii) la cola atraviesa el plano del
macrolactama (numero de cruces impar / vector que pasa por dentro del anillo), y
(iii) hay al menos un residuo voluminoso actuando de tapon esterico por encima
o por debajo del anillo. Si ningun modelo lo cumple, se reporta como limitacion.
""")
    print(f"\n[OK] protocolo -> {os.path.join(args.outdir, 'PROTOCOLO_MODELADO.md')}")


if __name__ == "__main__":
    main()
