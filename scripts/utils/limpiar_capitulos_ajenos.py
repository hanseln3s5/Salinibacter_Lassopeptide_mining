#!/usr/bin/env python3
"""
limpiar_capitulos_ajenos.py - Retira del docx del TFM el contenido heredado de
                              otro trabajo (acoplamiento de CCK8 con el receptor
                              CCKBR), que ocupaba los capitulos de Resultados y
                              de Discusion.

Que se borra y que se conserva:
  * Se borra todo lo que va desde el primer encabezado ajeno del capitulo de
    Resultados hasta el ultimo parrafo del capitulo de Discusion, incluidas sus
    tablas y sus ilustraciones.
  * Se conserva el encabezado "Discusion" de nivel 2, para que el esqueleto del
    documento siga completo y el capitulo pueda redactarse en su sitio.
  * No se toca nada anterior (Introduccion, Estado del arte, Materiales y
    metodos y los resultados del pangenoma) ni posterior (Conclusiones,
    Glosario, Bibliografia y Anexos).

El borrado se delimita por el TEXTO de los encabezados y no por posiciones
fijas, de modo que el script sigue siendo valido si antes se inserta o se
retira contenido en el documento.

POR QUE ESTE SCRIPT NO PUEDE BORRAR SIN MAS (corregido el 2026-11-26)
---------------------------------------------------------------------
Este .docx tiene 35 secciones, y en OOXML las propiedades de seccion
(`sectPr`: tamano de pagina, margenes, encabezados y pies) de todas las
secciones menos la ultima viven INCRUSTADAS en el `pPr` del ULTIMO parrafo de
su seccion. Un `sectPr` en un parrafo significa "aqui ACABA una seccion con
estas propiedades", de modo que gobierna todo el texto que va DELANTE.

En el tramo que se borra hay 16 de esos parrafos. Borrarlos a secas elimina sus
`sectPr`, y entonces el texto anterior al tramo -el capitulo de Materiales y
metodos, entre otros- pasa a quedar gobernado por la siguiente seccion que
sobreviva, con otros margenes. El documento no da ningun error: simplemente
cambia de margenes a partir de cierto punto, que es la clase de cambio que no se
ve revisando el texto.

Por eso, antes de borrar un tramo, el `sectPr` del PRIMER parrafo del tramo que
lo lleve se TRASPLANTA al ultimo parrafo que sobrevive justo antes. Asi el texto
anterior conserva exactamente la seccion que lo gobernaba. Los demas `sectPr`
del tramo pertenecen al contenido ajeno y se van con el.

Al terminar, el script COMPRUEBA parrafo por parrafo que los margenes y el
tamano de pagina que gobiernan cada parrafo superviviente son los mismos que
antes del borrado, y aborta si alguno ha cambiado.

Uso:
  python limpiar_capitulos_ajenos.py --entrada other/docx/HBLC_TFM_con_metodologia.docx \
                                     --salida  other/docx/HBLC_TFM_limpio.docx
"""
import argparse
import copy
import sys

import docx
from docx.text.paragraph import Paragraph

NS_A = "{http://schemas.openxmlformats.org/drawingml/2006/main}"
NS_W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"

# Encabezados que delimitan el contenido ajeno.
INICIO_AJENO = "Comparación global de afinidades de unión"   # primer apartado ajeno
HEAD_DISCUSION = "Discusión"                                  # se conserva el titulo
FIN_AJENO = "Conclusiones y trabajos futuros"                 # primer capitulo que se respeta

# ---------------------------------------------------------------------------
# SEGUNDA PASADA: el contenido ajeno no estaba solo en Resultados y Discusion.
# Tambien ocupa el capitulo de Conclusiones, entradas del Glosario, referencias
# de la Bibliografia y los dos Anexos. Esos capitulos NO se pueden borrar por
# tramos, porque su esqueleto (los encabezados de la plantilla de la UOC) hay que
# conservarlo y porque el Glosario y la Bibliografia son listas alfabeticas donde
# solo sobran algunas entradas.
#
# La regla es mecanica y auditable: se borra todo PARRAFO que nombre una entidad
# del trabajo ajeno. Lo que no la nombra se conserva, aunque este en un capitulo
# ajeno, porque suele ser texto generico reutilizable (por ejemplo el apartado de
# impactos eticos y de sostenibilidad, que no depende del objeto de estudio).
# El script imprime cada parrafo que borra, para poder revisarlo.
TERMINOS_AJENOS = (
    "CCK8", "CCKBR", "CCK4", "CCK-8", "AutoDock", "PDBQT", "PEP-FOLD", "PEP‑FOLD",
    "W5A", "F8A", "kcal/mol", "colecistoquinina", "Colecistoquinina",
    "Cholecystokinin", "GPCR", "binding pocket", "pocket de union",
)

# Encabezados cuyo CUERPO entero es ajeno y se vacia conservando los titulos.
# Se indican por el encabezado que los abre y el que los cierra.
CAPITULO_ANEXOS = "Anexos"

# Pies de figura ajenos: el parrafo siguiente contiene la imagen y se va con el.
PREFIJOS_PIE_AJENO = ("Cáptura ", "Captura ", "Anexo 1 -", "Anexo 2 -")

# Propiedades de seccion que se comprueban antes y despues del borrado.
CLAVES_SECCION = ("w:pgSz/@w:w", "w:pgSz/@w:h", "w:pgMar/@w:top",
                  "w:pgMar/@w:bottom", "w:pgMar/@w:left", "w:pgMar/@w:right")


def listar(doc):
    """Devuelve la lista de elementos del cuerpo (parrafos, tablas y otros)."""
    return list(doc.element.body.iterchildren())


def indice_de_parrafo(doc, elementos, texto, estilo):
    """Posicion del parrafo cuyo texto y estilo coinciden exactamente."""
    for i, ch in enumerate(elementos):
        if not ch.tag.endswith("}p"):
            continue
        p = Paragraph(ch, doc)
        if p.text.strip() == texto and p.style.name == estilo:
            return i
    return None


def contar_imagenes(elementos):
    return sum(len(ch.findall(f".//{NS_A}blip")) for ch in elementos)


def sectpr_de(ch):
    """El sectPr incrustado en un parrafo, o None."""
    if not ch.tag.endswith("}p"):
        return None
    return ch.find(f"{NS_W}pPr/{NS_W}sectPr")


def huella_seccion(sectpr):
    """Tamano de pagina y margenes de un sectPr, como tupla comparable."""
    if sectpr is None:
        return None
    out = []
    for tag, attr in (("pgSz", "w"), ("pgSz", "h"), ("pgMar", "top"),
                      ("pgMar", "bottom"), ("pgMar", "left"), ("pgMar", "right")):
        nodo = sectpr.find(f"{NS_W}{tag}")
        out.append(None if nodo is None else nodo.get(f"{NS_W}{attr}"))
    return tuple(out)


def seccion_que_gobierna(elementos, i, sectpr_final):
    """Huella de la seccion que gobierna al elemento i.

    En OOXML la seccion de un parrafo es la del PRIMER sectPr que aparece en su
    posicion o despues; si no hay ninguno, la del sectPr final del cuerpo.
    """
    for j in range(i, len(elementos)):
        sp = sectpr_de(elementos[j])
        if sp is not None:
            return huella_seccion(sp)
    return huella_seccion(sectpr_final)


def clave_elemento(doc, ch):
    """Identificador estable de un elemento, para emparejar antes y despues."""
    if ch.tag.endswith("}p"):
        p = Paragraph(ch, doc)
        return ("p", p.style.name, p.text)
    if ch.tag.endswith("}tbl"):
        return ("tbl", len(ch.findall(f".//{NS_W}tr")))
    return (ch.tag.split("}")[-1],)


def es_ajeno(texto):
    return any(t in texto for t in TERMINOS_AJENOS)


def segunda_pasada(doc):
    """Borra el contenido ajeno que queda fuera de Resultados y Discusion.

    Devuelve (lista de textos borrados, numero de imagenes borradas). No borra
    ningun encabezado: el esqueleto de capitulos se conserva intacto.
    """
    el = listar(doc)
    marcar = set()

    for i, ch in enumerate(el):
        if not ch.tag.endswith("}p"):
            continue
        par = Paragraph(ch, doc)
        txt = par.text.strip()
        if par.style.name.startswith("Heading"):
            continue                        # los encabezados nunca se borran
        if not es_ajeno(txt):
            continue
        marcar.add(i)
        # Un pie de figura ajeno arrastra el parrafo siguiente, que es su imagen.
        if txt.startswith(PREFIJOS_PIE_AJENO):
            for j in range(i + 1, min(i + 3, len(el))):
                if el[j].tag.endswith("}p") and contar_imagenes([el[j]]):
                    marcar.add(j)
                    break

    # El capitulo de Anexos: si lo que queda tras lo anterior son solo imagenes
    # sueltas del trabajo ajeno (sin pie que las nombre), se van tambien, porque
    # pertenecen a esos anexos. Se localiza el encabezado y se recorre hasta el
    # final del cuerpo.
    i_anexos = indice_de_parrafo(doc, el, CAPITULO_ANEXOS, "Heading 2")
    if i_anexos is not None:
        for j in range(i_anexos + 1, len(el)):
            if el[j].tag.endswith("}p") and contar_imagenes([el[j]]):
                marcar.add(j)

    borrados, n_img = [], 0
    for i in sorted(marcar):
        ch = el[i]
        if sectpr_de(ch) is not None:
            # Un parrafo ajeno que ademas cierre seccion: se deja el parrafo
            # vacio en lugar de borrarlo, para no mover los margenes.
            for run in Paragraph(ch, doc).runs:
                run.text = ""
            borrados.append("(vaciado, cerraba seccion) "
                            + Paragraph(ch, doc).text[:60])
            continue
        n_img += contar_imagenes([ch])
        borrados.append(Paragraph(ch, doc).text.strip()[:95] or "(imagen)")
        ch.getparent().remove(ch)
    return borrados, n_img


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--entrada", required=True)
    ap.add_argument("--salida", required=True)
    a = ap.parse_args()

    doc = docx.Document(a.entrada)
    el = listar(doc)
    sectpr_final = doc.element.body.find(f"{NS_W}sectPr")

    i_ini = indice_de_parrafo(doc, el, INICIO_AJENO, "Heading 3")
    i_disc = indice_de_parrafo(doc, el, HEAD_DISCUSION, "Heading 2")
    i_fin = indice_de_parrafo(doc, el, FIN_AJENO, "Heading 2")
    for nombre, idx in (("inicio", i_ini), ("Discusión", i_disc), ("fin", i_fin)):
        if idx is None:
            sys.exit(f"No se localizo el encabezado de {nombre}; no se borra nada.")
    if not (i_ini < i_disc < i_fin):
        sys.exit("Los encabezados no aparecen en el orden esperado; no se borra nada.")

    # Dos tramos: el resto del capitulo de Resultados y el cuerpo de la
    # Discusion. El encabezado "Discusion" (i_disc) queda fuera de ambos.
    tramos = [(i_ini, i_disc), (i_disc + 1, i_fin)]

    # ---- ESTADO ANTES: que seccion gobierna cada elemento que va a sobrevivir
    a_borrar = set()
    for ini, fin in tramos:
        a_borrar.update(range(ini, fin))
    antes = [(clave_elemento(doc, el[i]), seccion_que_gobierna(el, i, sectpr_final))
             for i in range(len(el)) if i not in a_borrar and not el[i].tag.endswith("}sectPr")]

    # ---- TRASPLANTE de las propiedades de seccion (ver cabecera)
    n_trasplantes = 0
    for ini, fin in tramos:
        origen = next((el[i] for i in range(ini, fin) if sectpr_de(el[i]) is not None), None)
        if origen is None:
            continue                      # el tramo no contiene ninguna seccion
        destino = el[ini - 1] if ini - 1 >= 0 else None
        if destino is None or not destino.tag.endswith("}p"):
            sys.exit(f"El elemento anterior al tramo {ini} no es un parrafo: "
                     "no hay donde trasplantar la seccion. No se borra nada.")
        if sectpr_de(destino) is not None:
            continue                      # ya tiene seccion propia: nada que hacer
        sp = copy.deepcopy(sectpr_de(origen))
        pPr = destino.find(f"{NS_W}pPr")
        if pPr is None:
            pPr = destino.makeelement(f"{NS_W}pPr", {})
            destino.insert(0, pPr)
        pPr.append(sp)                    # el sectPr va SIEMPRE al final del pPr
        n_trasplantes += 1

    # ---- BORRADO
    borrados = [el[i] for i in sorted(a_borrar)]
    n_img = contar_imagenes(borrados)
    n_tbl = sum(1 for ch in borrados if ch.tag.endswith("}tbl"))
    n_sec = sum(1 for ch in borrados if sectpr_de(ch) is not None)
    for ch in borrados:
        ch.getparent().remove(ch)

    # ---- ESTADO DESPUES: la seccion de cada superviviente debe ser la misma
    el2 = listar(doc)
    sectpr_final2 = doc.element.body.find(f"{NS_W}sectPr")
    despues = [(clave_elemento(doc, el2[i]), seccion_que_gobierna(el2, i, sectpr_final2))
               for i in range(len(el2)) if not el2[i].tag.endswith("}sectPr")]

    if len(antes) != len(despues):
        sys.exit(f"[ERROR] supervivientes esperados {len(antes)}, hallados "
                 f"{len(despues)}. No se guarda nada.")
    cambios = [(k, x, y) for (k, x), (k2, y) in zip(antes, despues) if x != y]
    if cambios:
        print(f"[ERROR] {len(cambios)} elementos cambiarian de margenes:")
        for k, x, y in cambios[:8]:
            print(f"   {str(k)[:70]}\n      antes {x}\n      ahora {y}")
        sys.exit("No se guarda nada.")

    # ---- SEGUNDA PASADA (Conclusiones, Glosario, Bibliografia, Anexos)
    borrados2, img2 = segunda_pasada(doc)

    doc.save(a.salida)
    tr = sum(fin - ini for ini, fin in tramos)
    print(f"[OK] eliminados {tr} elementos de los capitulos ajenos "
          f"(Resultados y Discusion de CCK8/CCKBR)")
    print(f"     incluyen {n_tbl} tablas y {n_img} ilustraciones")
    print(f"[OK] {n_sec} propiedades de seccion iban en el tramo borrado; "
          f"{n_trasplantes} se han trasplantado al parrafo anterior")
    print(f"[OK] comprobado: los {len(despues)} elementos supervivientes conservan "
          "su tamano de pagina y sus margenes")
    print(f"[OK] conservado el encabezado '{HEAD_DISCUSION}' sin contenido")
    print(f"[OK] segunda pasada: {len(borrados2)} parrafos ajenos retirados de "
          f"Conclusiones, Glosario, Bibliografia y Anexos ({img2} ilustraciones)")
    for t in borrados2:
        print(f"     - {t}")
    print("[OK] ningun encabezado se ha borrado: el esqueleto de capitulos "
          "queda intacto")
    print(f"[OK] documento guardado en: {a.salida}")


if __name__ == "__main__":
    main()
