#!/usr/bin/env python3
"""
ic_heaps.py - Intervalo de confianza del exponente alpha de la ley de Heaps.

El paso 06 ajusta la ley de Heaps sobre la MEDIANA de las permutaciones, lo que
da una estimacion puntual de alpha pero no su incertidumbre. Aqui se ajusta la
ley de Heaps a CADA permutacion del orden de los genomas por separado, de modo
que la dispersion entre permutaciones -la unica fuente de variacion del
remuestreo- se traduce en una distribucion de alpha de la que se toman la
mediana y los percentiles 2,5 y 97,5 como intervalo de confianza del 95 %.

Uso:
  python ic_heaps.py --resumen <gene_clusters_summary.txt[.gz]> \
                     --permutaciones 1000 --semilla 2026
"""
import argparse, gzip, math, random, sys
sys.path.insert(0, __file__.rsplit("/", 1)[0] + "/..")
from importlib.machinery import SourceFileLoader

# Se reutiliza tal cual la funcion de ajuste del paso 06 para que el estimador
# sea exactamente el mismo y los dos resultados sean comparables.
p06 = SourceFileLoader("p06", __file__.rsplit("/", 2)[0] + "/06_apertura_pangenoma.py").load_module()


def leer_presencia(ruta):
    """Devuelve {genoma: set(clusteres)} a partir del resumen de anvi'o."""
    ab = gzip.open(ruta, "rt") if ruta.endswith(".gz") else open(ruta)
    pres = {}
    with ab as fh:
        cab = fh.readline().rstrip("\n").split("\t")
        i = {c: k for k, c in enumerate(cab)}
        for linea in fh:
            p = linea.rstrip("\n").split("\t")
            pres.setdefault(p[i["genome_name"]], set()).add(p[i["gene_cluster_id"]])
    return pres


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--resumen", required=True)
    ap.add_argument("--permutaciones", type=int, default=1000)
    ap.add_argument("--semilla", type=int, default=2026)
    ap.add_argument("--salida", default="")
    a = ap.parse_args()

    pres = leer_presencia(a.resumen)
    genomas = sorted(pres)
    N = len(genomas)
    rng = random.Random(a.semilla)

    alphas, gammas, nucleos = [], [], []
    xs = list(range(2, N + 1))
    xs_pan = list(range(1, N + 1))
    for _ in range(a.permutaciones):
        orden = genomas[:]
        rng.shuffle(orden)
        union, inter = set(), None
        nuevos, pan = [], []
        for g in orden:
            antes = len(union)
            union |= pres[g]
            inter = set(pres[g]) if inter is None else (inter & pres[g])
            nuevos.append(len(union) - antes)
            pan.append(len(union))
        # nuevos[0] corresponde al primer genoma (todo es nuevo): se descarta,
        # igual que en el paso 06, que ajusta desde n = 2.
        _, b, _ = p06.ajuste_potencia(xs, nuevos[1:])
        alphas.append(-b)
        _, gamma, _ = p06.ajuste_potencia(xs_pan, pan)
        gammas.append(gamma)
        nucleos.append(len(inter))

    def resumir(nombre, v):
        v = sorted(v)
        q = lambda p: v[min(len(v) - 1, max(0, int(round(p * (len(v) - 1)))))]
        return (f"{nombre}\t{q(.5):.4f}\t{q(.025):.4f}\t{q(.975):.4f}\t"
                f"{sum(v)/len(v):.4f}\n")

    txt = ("parametro\tmediana\tic95_inf\tic95_sup\tmedia\n"
           + resumir("heaps_alpha", alphas)
           + resumir("pan_gamma", gammas)
           + resumir("core_estricto", [float(x) for x in nucleos]))
    sys.stdout.write(txt)
    if a.salida:
        open(a.salida, "w").write(txt)
        print(f"[OK] -> {a.salida}", file=sys.stderr)
    print(f"[INFO] {N} genomas | {a.permutaciones} permutaciones | semilla {a.semilla}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
