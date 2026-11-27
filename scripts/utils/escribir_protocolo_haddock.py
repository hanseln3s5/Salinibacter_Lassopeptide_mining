#!/usr/bin/env python3
# =============================================================================
# escribir_protocolo_haddock.py - Protocolo de docking generado a partir de los
#                                 ficheros que existen de verdad
#
# POR QUE EXISTE
# El protocolo lo escribia el paso 17 con un heredoc fijo que describia TRES
# ejecuciones: control positivo, "el lassopeptido" y "la version lineal". Dos
# problemas:
#
#   1. Hablaba de UN candidato (ligandos/lassopeptido.pdb), que era el modelo
#      marcado como aceptado por el paso 15. Ese paso elige por pLDDT, pero el
#      pLDDT no existe en estos modelos (LassoPred y la minimizacion de Amber
#      dejan la columna del factor B a 0,00), asi que el desempate acababa siendo
#      el orden alfabetico. Mientras tanto, la validacion topologica acepta
#      VARIOS modelos de VARIOS candidatos, y todos hay que acoplarlos y
#      comparar.
#   2. El numero de ejecuciones y los residuos activos de cada ligando estaban
#      escritos a mano en el texto, de modo que en cuanto se reejecutaba el
#      modelado el protocolo quedaba desfasado sin que nada avisara.
#
# Este script lo deriva de las tablas: si cambia el modelado, cambia el
# protocolo. No decide nada por su cuenta; solo enumera lo que hay.
#
# ENTRADAS
#   ligandos/ligandos_haddock.tsv      (preparar_ligandos_haddock.py)
#   residuos_activos_ligandos.tsv      (residuos_activos_ligandos.py)
#   residuos_activos.tsv               (residuos_interfaz.py, sobre 6N60)
#   control_negativo/controles_lineales.tsv  (generar_controles_lineales.sh)
#
# Ninguna entrada es obligatoria: lo que falta sale en el protocolo como
# [PENDIENTE: ...] con la orden que hay que ejecutar para obtenerlo, en lugar de
# quedar silenciosamente fuera. De los controles negativos solo se listan las
# filas con estado OK, de modo que un control que fallo no se anuncia como
# disponible.
#
# LO QUE EL PROTOCOLO AFIRMA Y HAY QUE PODER DEFENDER
#   - el control positivo es una PUERTA: si no reproduce la pose cristalografica
#     con RMSD de interfaz < 2,5 A, no se envia nada mas;
#   - los residuos activos del receptor NO se eligen a mano: son los que estan a
#     menos de 5 A de la microcina J25 en el cristal, es decir la interfaz
#     experimental;
#   - los parametros son identicos en todas las ejecuciones, porque si cambian
#     entre una y otra deja de ser una comparacion;
#   - el HADDOCK score no es una energia libre de union y no se reporta como
#     afinidad (el apartado de interpretacion del documento lo detalla).
#
# USO
#   python escribir_protocolo_haddock.py          # rutas por defecto
#   python escribir_protocolo_haddock.py --docking results/11_docking \
#       --referencia 6N60 --ruta-referencia data/reference/6N60.pdb
#
# Lo invoca el paso 17 al final. Conviene reejecutarlo a mano cada vez que
# cambien los modelos aceptados o terminen los controles negativos, para que el
# recuento de ejecuciones del documento vuelva a cuadrar.
# =============================================================================
import argparse
import csv
import os
from collections import defaultdict

PROJ = os.environ.get(
    "PROJ", os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
)


def leer(ruta):
    if not ruta or not os.path.exists(ruta):
        return []
    with open(ruta, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def rel(ruta, base):
    """Ruta relativa a results/11_docking, para que el protocolo sea legible."""
    if not ruta:
        return ""
    try:
        return os.path.relpath(ruta, base)
    except ValueError:
        return ruta


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--docking", default=f"{PROJ}/results/11_docking")
    ap.add_argument("--referencia", default="6N60")
    ap.add_argument("--ruta-referencia", default=f"{PROJ}/data/reference/6N60.pdb")
    ap.add_argument("--env-py", default=os.environ.get("ENV_PY", "lassoml"))
    ap.add_argument("--salida", default=None)
    args = ap.parse_args()

    D = args.docking
    salida = args.salida or os.path.join(D, "PROTOCOLO_HADDOCK.md")

    ligandos = leer(os.path.join(D, "ligandos", "ligandos_haddock.tsv"))
    activos_lig = {f["modelo"]: f for f in leer(os.path.join(D, "residuos_activos_ligandos.tsv"))}
    controles = [f for f in leer(os.path.join(D, "control_negativo", "controles_lineales.tsv"))
                 if f.get("estado") == "OK"]
    interfaz = leer(os.path.join(D, "residuos_activos.tsv"))

    # Residuos activos del receptor, agrupados por cadena y en el formato que
    # pide el formulario (lista de numeros separados por comas).
    por_cadena = defaultdict(list)
    for f in interfaz:
        if f.get("clase") == "activo":
            por_cadena[f["cadena"]].append(int(f["num_residuo"]))
    activos_receptor = {c: sorted(n) for c, n in sorted(por_cadena.items())}
    n_activos_receptor = sum(len(v) for v in activos_receptor.values())

    candidatos = [f for f in ligandos if not f["modelo"].startswith("CONTROL")]
    control_pos = next((f for f in ligandos if f["modelo"].startswith("CONTROL")), None)
    n_ejecuciones = len(candidatos) + len(controles) + (1 if control_pos else 0)

    L = []
    w = L.append

    w("# Docking HADDOCK 2.4 - protocolo (ejecucion manual en el webserver)")
    w("")
    w("Generado por `scripts/utils/escribir_protocolo_haddock.py` a partir de las")
    w("tablas del flujo: si se reejecuta el modelado, se regenera este fichero.")
    w("Todos los ficheros estan en `results/11_docking/`.")
    w("")
    w(f"**{n_ejecuciones} ejecuciones**: 1 control positivo + "
      f"{len(candidatos)} modelos de candidato + {len(controles)} controles negativos.")
    w("")

    # ------------------------------------------------------------- receptor
    w("## Receptor (el mismo en todas las ejecuciones)")
    w("")
    w("| Rol | Fichero |")
    w("|---|---|")
    w("| Receptor para HADDOCK (cadena A) | `receptor/receptor_haddock.pdb` |")
    w("| Receptor sin preparar | `receptor/receptor_arnpol.pdb` |")
    w("| Equivalencia de numeracion | `receptor/equivalencia_numeracion.tsv` |")
    w("")
    w(f"Residuos activos: **{n_activos_receptor}**, derivados de la interfaz real")
    w(f"del complejo {args.referencia} (los que estan a menos de 5 A de la microcina")
    w("J25). Tabla completa con distancias en `residuos_activos.tsv`; el detalle por")
    w("cadena del receptor preparado esta en `receptor/residuos_activos_haddock.tsv`.")
    w("")
    # LO QUE SE PEGA EN EL FORMULARIO va primero y en una sola lista, porque es
    # la numeracion del PDB que se sube. El receptor preparado fusiona las
    # cadenas del cristal en una sola cadena A y desplaza la numeracion (la C
    # pasa a 2000+ y 3000+), de modo que pegar los numeros del cristal
    # seleccionaria residuos distintos SIN dar ningun error. Ese era el riesgo
    # real de la version anterior de este fichero, que solo listaba la
    # numeracion cristalografica.
    activos_subidos = sorted(
        int(f["num_residuo"]) for f in leer(
            os.path.join(D, "receptor", "residuos_activos_haddock.tsv"))
        if f.get("clase") == "activo") if os.path.exists(
            os.path.join(D, "receptor", "residuos_activos_haddock.tsv")) else []
    if activos_subidos:
        w("**Lista para pegar en el formulario** (numeracion de")
        w("`receptor_haddock.pdb`, que es una unica cadena A):")
        w("")
        w("```")
        w(",".join(str(n) for n in activos_subidos))
        w("```")
        w("")
        w("> NO se pegan los numeros del cristal que aparecen abajo. El receptor")
        w("> preparado fusiona las cadenas en una sola (cadena A) y desplaza la")
        w("> numeracion, asi que los del cristal apuntarian a OTROS residuos y el")
        w("> servidor no daria ningun error: aceptaria el acoplamiento con la")
        w("> interfaz equivocada.")
        w("")
    w("Correspondencia con el cristal (solo para trazabilidad, no para pegar):")
    w("")
    for cadena, nums in activos_receptor.items():
        w(f"- Cadena {cadena} del cristal: `{','.join(str(n) for n in nums)}`")
    w("")
    w("> La equivalencia completa entre ambas numeraciones esta en")
    w("> `receptor/equivalencia_numeracion.tsv` y en")
    w("> `receptor/residuos_activos_haddock.tsv` (columnas `cadena_original` y")
    w("> `num_original`).")
    w("")

    # ---------------------------------------------------------- ejecuciones
    w("## Ejecuciones a enviar")
    w("")
    w("### 1. Control positivo (primero, y es una puerta)")
    w("")
    if control_pos:
        w(f"- Ligando: `{rel(control_pos['pdb'], D)}`")
        w(f"- Restriccion inequivoca: `{rel(control_pos['tbl'], D)}` "
          f"(cierre {control_pos['cierre']} = {control_pos['dist_A']} A)")
    else:
        w("- [PENDIENTE: falta el control positivo; ejecuta "
          "`scripts/utils/preparar_control_mccj25.sh`]")
    w("")
    w("Es la microcina J25 extraida del propio cristal y re-acoplada desde")
    w(f"estructuras separadas. **Criterio de parada**: la mejor pose del cluster 1")
    w("debe reproducir la pose cristalografica con RMSD de interfaz < 2,5 A. Si no")
    w("se cumple, no se envia nada mas: se revisan los residuos activos primero,")
    w("porque sin control positivo ninguna de las demas puntuaciones es")
    w("interpretable.")
    w("")

    w("### 2. Modelos de candidato")
    w("")
    w("Los modelos que superan la validacion topologica del paso 15. Se acoplan")
    w("TODOS y se comparan entre si: no hay ninguna medida de confianza que")
    w("permita elegir uno a priori (el pLDDT de estos modelos es 0,00 en todos los")
    w("atomos, porque LassoPred no lo calcula y la minimizacion de Amber no lo")
    w("rellena). Los modelos de un mismo candidato son replicas de minimizacion de")
    w("la misma secuencia: su dispersion es la medida de la incertidumbre del")
    w("modelado, y asi se reporta.")
    w("")
    w("| # | Ligando (cadena B) | Candidato | Secuencia del nucleo | Residuos activos del ligando | Restriccion |")
    w("|---|---|---|---|---|---|")
    for i, f in enumerate(candidatos, start=1):
        a = activos_lig.get(f["modelo"] + ".pdb", activos_lig.get(f["modelo"], {}))
        w(f"| {i} | `{rel(f['pdb'], D)}` | {a.get('candidato', '')} | "
          f"{a.get('secuencia', '')} ({a.get('longitud_aa', '?')} aa) | "
          f"`{a.get('activos_haddock', '')}` | `{rel(f['tbl'], D)}` |")
    w("")
    w("La columna de residuos activos se pega tal cual en el formulario: son los")
    w("residuos del anillo y del bucle expuestos al disolvente, calculados por")
    w("`residuos_activos_ligandos.py` (tabla completa, con metricas geometricas,")
    w("en `residuos_activos_ligandos.tsv`).")
    w("")

    w("### 3. Controles negativos (el mismo peptido sin la macrolactama)")
    w("")
    if controles:
        w("| # | Control (cadena B) | Candidato | Derivado de |")
        w("|---|---|---|---|")
        for i, f in enumerate(controles, start=1):
            pdb = f.get("control_lineal", "")
            hadd = pdb[:-4] + "_haddock.pdb" if pdb.endswith(".pdb") else pdb
            w(f"| {i} | `{rel(hadd, D)}` | {f.get('candidato', '')} | "
              f"`{f.get('modelo_cerrado', '')}` |")
        w("")
        w("Generados por `scripts/utils/generar_control_lineal.sh`: se parte de las")
        w("coordenadas del modelo aceptado, se renombra el residuo de cierre a su")
        w("equivalente estandar (con lo que tleap reconstruye el oxigeno que el")
        w("nitrogeno sustituye al ciclar, es decir, la cadena lateral hidrolizada),")
        w("se omite la declaracion del enlace isopeptidico y se aplica la MISMA")
        w("cadena de minimizaciones que a los candidatos. Lo unico que cambia entre")
        w("un candidato y su control es el enlace covalente.")
        w("")
        w("Estos controles **no llevan fichero `.tbl`**: su razon de ser es que el")
        w("anillo este abierto. Tampoco llevan segmentos flexibles, como los demas.")
        w("")
        # El aviso dejo de ser hipotetico: el paso 17 valida ahora los controles
        # con 15_validar_topologia.py y el resultado esta medido. Se escribe
        # aqui para que quien ejecute el docking no concluya de mas.
        topo_cn = os.path.join(D, "control_negativo", "topologia",
                               "validacion_topologia.tsv")
        filas_cn = leer(topo_cn) if os.path.exists(topo_cn) else []
        if filas_cn:
            enhebrados = [f for f in filas_cn if f.get("cola_enhebrada") == "si"]
            dmin = min(float(f["dist_isopeptidico_A"]) for f in filas_cn
                       if f.get("dist_isopeptidico_A"))
            dmax = max(float(f["dist_isopeptidico_A"]) for f in filas_cn
                       if f.get("dist_isopeptidico_A"))
            w(f"> **Medido** (`control_negativo/topologia/validacion_topologia.tsv`):")
            w(f"> el enlace se abre en los {len(filas_cn)} controles "
              f"({dmin:.2f}-{dmax:.2f} A, frente a ~1,34 A en los candidatos), pero")
            if len(enhebrados) == len(filas_cn):
                w("> **la cola sigue enhebrada en todos ellos**. Por tanto el control")
                w("> mide la perdida del ENLACE COVALENTE de la macrolactama, NO la")
                w("> perdida de la topologia de lazo. Si un candidato puntua mejor que")
                w("> su control, se demuestra que el cierre covalente contribuye a la")
                w("> union; NO se puede concluir que lo haga el nudo, porque el nudo")
                w("> sigue presente en los dos. Escribirlo de otra forma seria falso.")
            else:
                w(f"> la cola se desenhebra en {len(filas_cn) - len(enhebrados)} de")
                w(f"> {len(filas_cn)}. Reportar `cola_enhebrada` caso por caso y no")
                w("> generalizar lo que mide el control.")
        else:
            w("> Aviso al interpretar: abrir el enlace no desenhebra necesariamente la")
            w("> cola, porque la minimizacion es local. Pasar los controles por")
            w("> `15_validar_topologia.py` y reportar `cola_enhebrada`. Si siguen")
            w("> enhebrados, el control mide la perdida del enlace covalente, no la")
            w("> perdida completa de la topologia de lazo, y asi hay que declararlo.")
    else:
        w("[PENDIENTE: ejecuta `bash scripts/utils/generar_controles_lineales.sh`")
        w("(en screen: `screen -dmS tfm_controles bash scripts/utils/generar_controles_lineales.sh`).")
        w("Hasta que termine, el docking no tiene control negativo.]")
    w("")

    # ----------------------------------------------------------- parametros
    w("## Parametros (identicos en todas las ejecuciones)")
    w("")
    w("Si un parametro cambia entre ejecuciones, deja de ser una comparacion.")
    w("")
    w("- Tipo de ejecucion: *protein-protein* (el peptido entra como cadena proteica)")
    w("- Residuos activos del receptor: los de la seccion anterior")
    w("- Residuos activos del ligando: los de su fila en la tabla")
    w("- Pasivos: los genera HADDOCK alrededor de los activos")
    w("- `.tbl` del ligando: en *unambiguous restraints* (salvo los controles negativos)")
    w("- Segmentos flexibles del ligando: **ninguno**, para que la conformacion de")
    w("  lazo no se deshaga en la refinacion")
    w("- Estructuras: 1000 en it0, 200 en it1, 200 en water (valores por defecto)")
    w("- Semilla y numero de modelos: por defecto")
    w("")
    w("De cada envio se anota el identificador que devuelve el servidor, para la")
    w("trazabilidad de la publicacion.")
    w("")

    # ------------------------------------------------------------ al acabar
    w("## Al terminar")
    w("")
    w("Descomprimir cada ZIP en `results/11_docking/resultados/<nombre>/`, usando")
    w("como `<nombre>` la etiqueta del ligando (asi el analisis puede emparejar")
    w("cada ejecucion con su modelo), y ejecutar:")
    w("")
    w("```")
    w(f"micromamba run -n {args.env_py} python scripts/18_analizar_docking.py \\")
    w("    --resultados results/11_docking/resultados \\")
    w(f"    --referencia {args.ruta_referencia} \\")
    w("    --outdir results/11_docking/analisis")
    w("```")
    w("")
    w("## Como se interpreta (y como no)")
    w("")
    w("El HADDOCK score no es una energia libre de union y no se reporta como")
    w("afinidad. Se interpreta de forma comparativa, en estos terminos:")
    w("")
    w("1. **Validez del protocolo**: el control positivo reproduce la pose")
    w("   cristalografica (si no, no se interpreta nada mas).")
    w("2. **Candidato frente a su control negativo**: si un modelo y su version")
    w("   sin macrolactama puntuan igual, el resultado no se debe a la topologia")
    w("   de lazo, y eso es lo que hay que escribir.")
    w("3. **Dispersion entre modelos del mismo candidato**: mide la incertidumbre")
    w("   del modelado, no la afinidad.")
    w("4. **Contactos**: si se reproducen los descritos para la microcina J25 en el")
    w("   canal secundario.")
    w("5. **Cierre del anillo en las poses de salida**: HADDOCK no conoce el enlace")
    w("   isopeptidico (solo admite peptidico cabeza-cola y disulfuros), de modo que")
    w("   el anillo se mantiene solo por la restriccion. El paso 18 mide esa")
    w("   distancia en las poses; si se abre, el resultado no es interpretable y")
    w("   habria que recurrir a HADDOCK local con topologia propia.")
    w("")
    w("Las limitaciones se declaran explicitamente en la discusion.")
    w("")

    with open(salida, "w") as fh:
        fh.write("\n".join(L))

    print(f"[OK] {salida}")
    print(f"     {n_ejecuciones} ejecuciones: 1 control positivo + "
          f"{len(candidatos)} candidatos + {len(controles)} controles negativos")
    if not controles:
        print("     [AVISO] sin controles negativos: ejecuta "
              "scripts/utils/generar_controles_lineales.sh")


if __name__ == "__main__":
    main()
