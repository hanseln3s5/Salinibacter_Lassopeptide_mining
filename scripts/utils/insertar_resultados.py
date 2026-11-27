#!/usr/bin/env python3
"""
insertar_resultados.py - Inserta el apartado de Resultados del pangenoma en el
                         docx del TFM, sin tocar el fichero original.

El texto procede de other/redaccion/resultados_pangenoma.md y todas sus cifras
salen de las tablas y de la figura que genera el flujo (paso 05, paso 06 y
scripts/utils/ic_heaps.py). Aqui solo se maqueta: se crean los encabezados de
nivel 3, los parrafos de cuerpo, la figura con su pie y la tabla de composicion
del pangenoma, y todo ello se injerta justo despues del encabezado "Resultados".

Decisiones de maquetacion:
  * El contenido se INSERTA tras el encabezado "Resultados". El capitulo de
    Resultados que el docx heredaba de otro trabajo (docking de CCK8 con CCKBR)
    lo retira antes scripts/utils/limpiar_capitulos_ajenos.py, de modo que este
    script debe ejecutarse SOBRE EL DOCUMENTO YA LIMPIO.
  * La numeracion continua la del documento: la ultima figura es la Ilustracion
    16 y la ultima tabla numerada es la Tabla 6, de modo que la figura nueva es
    la Ilustracion 17 y las tablas de apoyo van con prefijo S (suplementarias),
    como ya las nombra el propio flujo.
  * Los nombres de especie entre asteriscos (*Salinibacter ruber*) se convierten
    en cursiva real, no en asteriscos literales.

Uso:
  python insertar_resultados.py --entrada  other/docx/HBLC_TFM_con_metodologia.docx \
                                --salida   other/docx/HBLC_TFM_con_resultados.docx
"""
import argparse
import os
import re
import sys

import docx
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Cm, Pt

PROY = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
FIGURA = os.path.join(PROY, "results/03_pangenome/apertura/figura_rarefaccion.png")
TABLA_S4 = os.path.join(PROY, "results/tables/tabla_S4_composicion_pangenoma.tsv")

# Figuras del capitulo, con su pie. La numeracion continua la del documento: la
# ultima ilustracion del texto heredado es la 16, de modo que la primera de este
# capitulo es la 17. Un marcador ("FIG", clave) inserta la figura y su pie.
FIGURAS = {
 "rarefaccion": (
   FIGURA,
   "Ilustración 17 - Apertura del pangenoma de Salinibacter ruber (85 genomas). "
   "(A) Curvas de rarefacción del pangenoma (azul) y del genoma núcleo (naranja); "
   "la línea es la mediana de 100 permutaciones del orden de los genomas y la "
   "banda sombreada abarca los percentiles 2,5 y 97,5. (B) Número de clústeres de "
   "genes nuevos aportados por cada genoma adicional, en escala logarítmica doble, "
   "con el ajuste de la ley de Heaps (\u03b1 = 0,624, R\u00b2 = 0,987). Un exponente "
   "\u03b1 < 1 define un pangenoma abierto."),
 "catalogo": (
   os.path.join(PROY, "results/figures/figura_4_catalogo_bgc.png"),
   "Ilustración 18 - Catálogo de clústeres de genes biosintéticos de los 85 "
   "genomas de Salinibacter ruber. (A) Número de regiones por clase de producto "
   "predicha por antiSMASH. (B) Distribución del número de regiones por genoma. "
   "(C) Proporción de regiones situadas en el borde de un contig, por clase; una "
   "región en el borde puede estar truncada, de modo que esta proporción acota "
   "cualquier afirmación sobre la integridad del operón."),
 "familias": (
   os.path.join(PROY, "results/figures/figura_5_familias_gcf.png"),
   "Ilustración 19 - Familias de clústeres génicos (GCF) definidas con BiG-SCAPE "
   "a un corte de distancia de 0,3, incluyendo en la red las referencias de MIBiG "
   "v4.0. (A) Número de clústeres por familia. (B) Familias que contienen alguna "
   "referencia experimental de MIBiG. (C) Mapa de presencia y ausencia de cada "
   "familia por cepa."),
 "priorizacion": (
   os.path.join(PROY, "results/figures/figura_6_sensibilidad_priorizacion.png"),
   "Ilustración 20 - Análisis de sensibilidad de la priorización. Para cada una "
   "de las doce regiones mejor clasificadas se representa la frecuencia con la "
   "que queda en el primer puesto y la frecuencia con la que queda entre las "
   "cinco primeras, al perturbar aleatoriamente los ocho pesos en un \u00b1 35 % y "
   "renormalizarlos, sobre 1.000 réplicas. Una región que conserva el primer "
   "puesto en la práctica totalidad de las réplicas no depende de la elección "
   "concreta de los pesos."),
 "precursores": (
   os.path.join(PROY, "results/figures/figura_7_precursores.png"),
   "Ilustración 21 - Péptidos precursores recuperados en las regiones "
   "priorizadas. (A) Distribución de la longitud del péptido núcleo; la banda "
   "sombreada marca el intervalo admitido de 15 a 26 residuos. (B) Residuo de "
   "cierre del macrolactamo (Asp o Glu) y su posición en el núcleo. (C) Tamaño "
   "del macrolactamo en residuos. (D) Longitud media del anillo, del bucle y de "
   "la cola en los 18 modelos construidos con LassoPred; la cola se obtiene por "
   "diferencia, ya que el núcleo se reparte entre esas tres regiones. Los marcos "
   "abiertos de lectura se enumeraron sin el filtro de longitud mínima habitual, "
   "porque los precursores de lassopéptido quedan por debajo de ese umbral y no "
   "están anotados."),
 "topologia": (
   os.path.join(PROY, "results/09_topologia/figura_validacion_topologia.png"),
   "Ilustración 22 - Validación geométrica de la topología de lazo de los 18 "
   "modelos, con la microcina J25 (PDB 6N60) como control positivo, en naranja. "
   "Cada modelo se identifica por el candidato, la dirección de plegado (dex o "
   "lev) y el rango de la solución de enhebrado propuesta por LassoPred (r1 a "
   "r3). (A) Distancia entre el nitrógeno del extremo amino y el carbono del "
   "grupo carboxilo de la cadena lateral que cierra el macrolactamo; la banda "
   "sombreada marca el intervalo aceptado de 1,2 a 1,5 Å. (B) Número de cruces "
   "de la cola por el interior del anillo; un número impar indica una cola "
   "enhebrada. (C) Residuos voluminosos de la cola situados a menos de 8 Å del "
   "centro del anillo, separados según queden por encima o por debajo de su "
   "plano."),
}

# ---------------------------------------------------------------------------
# Texto del apartado. Cada elemento es (estilo, texto); "FIG" y "TBL" son
# marcadores que el maquetador sustituye por la figura y por la tabla.
# ---------------------------------------------------------------------------
CONTENIDO = [
 ("Heading 3", "Un conjunto de 85 genomas no redundantes de *Salinibacter ruber*"),
 ("Body Text",
  "De los 373 ensamblados recuperados de las bases de datos del NCBI, 271 superaron "
  "los filtros de calidad y de tamaño, y de ellos 85 constituyeron el conjunto final "
  "de representantes no redundantes tras delimitar la especie y desreplicar los clones "
  "(Tabla S1; Tabla S2). Las 186 exclusiones se repartieron en tres causas: 49 genomas "
  "quedaron fuera de la componente de ANI que contiene la cepa tipo, 47 resultaron "
  "redundantes con un representante de mayor calidad (ANI \u2265 99,9 %) y 90 fueron "
  "excedentes del tope de 85 genomas impuesto al diseño, que se aplicó ya dentro de la "
  "especie y por orden de calidad decreciente."),
 ("Body Text",
  "El conjunto final fue homogéneo en calidad y en tamaño. La completitud estimada por "
  "CheckM2 estuvo prácticamente saturada en todos los casos (media 99,99 %, intervalo "
  "99,99\u2013100,00 %) y la contaminación se mantuvo baja (media 0,40 %, DE 0,37, intervalo "
  "0,07\u20133,02 %; Tabla S1). Los ensamblados midieron 3,84 \u00b1 0,15 Mb (media \u00b1 DE, "
  "intervalo 3,53\u20134,54 Mb), con un contenido en G+C de 65,82 \u00b1 0,28 % y una "
  "fragmentación moderada (mediana de 54 contigs, intervalo 1\u2013320; N50 mediano 164 188 pb, "
  "intervalo 20 086\u20133 766 556 pb). Esta dispersión en la continuidad refleja la mezcla de "
  "ensamblados cerrados y de borrador presente en el conjunto, y es la razón por la que "
  "más adelante se registró de forma explícita la posición de cada clúster biosintético "
  "respecto al borde del contig."),
 ("Body Text",
  "La adscripción a *S. ruber* se verificó por ANI frente a la cepa tipo DSM 13855 "
  "(GCF_000013045.1): los 84 representantes restantes mostraron valores de 98,25 % de "
  "media (intervalo 95,03\u201399,72 %), todos por encima del umbral de especie del 95 % "
  "(Tabla S2). Entre representantes, en cambio, la identidad fue algo menor y más "
  "variable (mediana 98,11 %, intervalo 94,51\u201399,89 %, n = 3 570 pares), y 198 pares "
  "(5,5 %) quedaron por debajo del 95 %. Esto es consecuencia directa del criterio de "
  "enlace simple empleado para delimitar la especie, que exige que cada genoma esté "
  "conectado a la componente de la cepa tipo pero no que todos los pares entre sí "
  "superen el umbral. Por tanto, nuestros resultados sobre los límites de la especie "
  "deben interpretarse con cautela, ya que el conjunto analizado parece abarcar la "
  "práctica totalidad de la diversidad descrita para *S. ruber* y bordea el límite "
  "operativo con sus linajes más divergentes."),
 ("Body Text",
  "La reanotación homogénea con Prokka, usando el proteoma de la cepa tipo como "
  "evidencia primaria, produjo 275 551 regiones codificantes, con 3 242 \u00b1 134 CDS por "
  "genoma (intervalo 2 937\u20133 857) y 3 928 tRNA en total (44\u201350 por genoma; Tabla S3). No "
  "se recuperó ningún gen de rRNA en ningún genoma, un resultado esperable porque los "
  "operones ribosómicos colapsan en los ensamblados de lectura corta y quedan fuera de "
  "los contigs depositados; se comprobó que barrnap tampoco los detectaba en los "
  "ensamblados originales del NCBI, de modo que la ausencia es una propiedad de los "
  "datos públicos y no de nuestra anotación."),

 ("Heading 3", "El pangenoma de *Salinibacter ruber* es abierto"),
 ("Body Text",
  "El pangenoma reconstruido con anvi\u2019o a partir de los 85 genomas comprendió 10 775 "
  "clústeres de genes que agruparon 277 083 genes, con una media de 3 029,5 clústeres "
  "por genoma (intervalo 2 807\u20133 437). El pangenoma fue, por tanto, 3,6 veces mayor que "
  "el repertorio génico de una cepa individual."),
 ("Body Text",
  "Las curvas de rarefacción construidas con 100 permutaciones del orden de los genomas "
  "no alcanzaron una asíntota (Ilustración 17A). El tamaño del pangenoma siguió una ley "
  "de potencias creciente con el número de genomas muestreados (pan(n) ~ k\u00b7n^\u03b3, "
  "\u03b3 = 0,3169, R\u00b2 = 0,991; IC 95 % del remuestreo 0,296\u20130,338), y el número de genes "
  "nuevos aportados por cada genoma adicional decayó según la ley de Heaps con un "
  "exponente \u03b1 = 0,6245 (R\u00b2 = 0,987; Ilustración 17B). Al ajustar la ley de Heaps a "
  "cada permutación por separado en lugar de a la mediana, el exponente fue \u03b1 = 0,639 "
  "(IC 95 % 0,534\u20130,744, 1 000 permutaciones), de modo que el intervalo completo quedó "
  "por debajo de 1. Según el criterio de Tettelin et al. (2008), \u03b1 < 1 define un "
  "pangenoma abierto, y en nuestro caso la conclusión no dependió del estimador empleado "
  "ni del orden de muestreo."),
 ("FIG", "rarefaccion"),
 ("Body Text",
  "El carácter abierto se manifestó también en términos absolutos: el genoma número 85 "
  "siguió aportando una mediana de 38 clústeres de genes nuevos (Ilustración 17B), sin "
  "indicio de saturación. Por el contrario, el genoma núcleo se estabilizó muy deprisa: "
  "el ajuste exponencial core(n) = A\u00b7e^(\u2212n/\u03c4) + C dio una constante de decaimiento de "
  "\u03c4 = 6,20 genomas y una asíntota de C = 2 252 clústeres (R\u00b2 = 0,845), apenas 48 "
  "clústeres por encima del núcleo estricto observado con los 85 genomas. En conjunto, "
  "estos resultados parecen indicar que el acervo génico compartido de *S. ruber* está "
  "esencialmente delimitado con el muestreo disponible, mientras que su repertorio "
  "accesorio sigue sin agotarse."),

 ("Heading 3", "Un núcleo compacto frente a una nube accesoria extensa"),
 ("Body Text",
  "La descomposición del pangenoma en categorías de frecuencia mostró una distribución "
  "marcadamente bimodal (Tabla S4). El núcleo estricto, formado por los clústeres "
  "presentes en los 85 genomas, reunió 2 204 clústeres, apenas el 20,5 % del pangenoma, "
  "pero concentró el 72,1 % de todos los genes (199 676). El núcleo blando (\u2265 95 % de "
  "los genomas) añadió 166 clústeres (1,5 %) y el componente accesorio intermedio o "
  "*shell* (15\u201395 %) otros 1 047 (9,7 %). La nube o *cloud* (< 15 % de los genomas) fue, con "
  "diferencia, la categoría más numerosa en clústeres: 7 358, el 68,3 % del pangenoma, y "
  "sin embargo solo el 6,9 % de los genes."),
 ("TBL", ""),
 ("Body Text",
  "Los *singletons*, es decir, los clústeres exclusivos de un único genoma, sumaron 3 990, "
  "el 37,0 % del pangenoma frente al 1,5 % de los genes, con 46,9 \u00b1 38,7 *singletons* por "
  "genoma (mediana 39, intervalo 2\u2013233; Tabla S4). Su reparto fue desigual: tres cepas "
  "(SP3019, SP3002 y SP2008) aportaron entre 156 y 233 "
  "*singletons* cada una, más de tres veces la media. Sin embargo, esta observación debe "
  "interpretarse con cautela, ya que el número de *singletons* covarió de forma débil pero "
  "significativa con la fragmentación del ensamblado (\u03c1 de Spearman = 0,250, t = 2,36, "
  "gl = 83, p = 0,018), de modo que parte de la singularidad aparente de algunas cepas "
  "podría proceder de contigs cortos y de llamadas de genes incompletas más que de genes "
  "accesorios genuinos. Aun así, la fragmentación explicó solo el 6,3 % de la varianza de "
  "los rangos (\u03c1\u00b2 = 0,063), por lo que la mayor parte de la variación entre cepas no se "
  "atribuye a este factor."),
 ("Body Text",
  "Desde la perspectiva de cada cepa, el núcleo estricto representó el 72,8 % de su "
  "repertorio de clústeres (intervalo 64,1\u201378,5 %), lo que deja algo más de una cuarta "
  "parte del contenido génico de cada aislado como variable. Los 1 581 clústeres "
  "identificados como genes bacterianos de copia única se localizaron íntegramente en el "
  "núcleo estricto, sin un solo marcador en las categorías accesorias, lo que respalda la "
  "coherencia del conjunto y justifica su uso posterior como base de la filogenia de "
  "genes núcleo. Se detectaron parálogos, esto es, más de una copia en al menos un "
  "genoma, en 1 499 clústeres (13,9 % del pangenoma), de los cuales 623 pertenecían al "
  "núcleo estricto. Por tanto, el pangenoma de *S. ruber* combina un núcleo compacto y "
  "bien definido con una nube accesoria amplia y dispersa, que es precisamente el "
  "compartimento donde cabe esperar que residan los clústeres biosintéticos de "
  "distribución restringida."),

 # ------------------------------------------------- OE2: catalogo de BGC
 ("Heading 3", "Un catálogo de 491 clústeres biosintéticos dominado por terpenos"),
 ("Body Text",
  "La minería con antiSMASH v8.0.4 sobre los 85 genomas reanotados identificó 491 "
  "regiones biosintéticas, con una media de 5,78 regiones por genoma y una longitud "
  "media de 22,1 kb (Tabla S4; Ilustración 18A). El repertorio se distribuyó en seis "
  "clases de producto y resultó marcadamente desequilibrado: los terpenos "
  "concentraron más de la mitad de las regiones (255; 51,9 %), seguidos de los "
  "policétidos de tipo III (T3PKS, 85; 17,3 %) y de los precursores de terpeno (82; "
  "16,7 %). Las tres clases de RiPP sumaron las 69 regiones restantes: RiPP-like (28), "
  "regiones con elemento de reconocimiento o RRE-containing (27) y, la clase de "
  "interés de este trabajo, lassopéptido (14; 2,9 % del catálogo)."),
 ("Body Text",
  "Tres de las clases aparecieron en todos o casi todos los genomas, lo que las "
  "identifica como parte del repertorio constitutivo de la especie: T3PKS y dos "
  "familias de terpeno se detectaron exactamente una vez en cada uno de los 85 "
  "genomas. Por el contrario, las regiones de lassopéptido se repartieron en "
  "14 genomas distintos, uno por genoma, de modo que ninguna cepa portó más de un "
  "clúster de esta clase."),
 ("FIG", "catalogo"),
 ("Body Text",
  "La proporción de regiones situadas en el borde de un contig fue del 31,2 % (153 de "
  "491), y es el dato que condiciona la interpretación de todo el catálogo: una región "
  "en el borde puede estar truncada, de modo que ni su contenido génico ni su ausencia "
  "de parecido con lo conocido pueden tomarse al pie de la letra (Bağcı et al., 2025). "
  "La proporción no fue homogénea entre clases (Ilustración 18C): alcanzó el 50,0 % en "
  "RiPP-like (14 de 28) y el 44,4 % en RRE-containing (12 de 27), mientras que fue "
  "menor en terpeno (28,6 %; 73 de 255) y, sobre todo, en lassopéptido (21,4 %; 3 de "
  "14). Que la clase de interés sea la menos afectada favorece el análisis posterior, "
  "aunque conviene recordar que con solo 14 regiones la precisión de esa proporción es "
  "baja."),
 ("Body Text",
  "La detección ortogonal con DeepBGC, que no se basa en reglas sobre dominios "
  "conservados, recuperó 124 de las 491 regiones (25,3 %). Esta concordancia modesta "
  "era esperable, porque ambos métodos tienen sensibilidades muy distintas por clase, y "
  "no se interpreta como una tasa de validación del catálogo completo. Sí resulta "
  "informativa en la clase de interés: 12 de las 14 regiones de lassopéptido fueron "
  "detectadas también por DeepBGC, de modo que la práctica totalidad de los clústeres "
  "que después se priorizaron cuenta con soporte de dos aproximaciones independientes."),
 ("Body Text",
  "La comparación con los clústeres caracterizados experimentalmente mostró que el "
  "repertorio es, en su práctica totalidad, ajeno a lo descrito. Solo 8 de las 491 "
  "regiones (1,6 %) obtuvieron alguna coincidencia significativa de KnownClusterBlast "
  "con MIBiG v4.0, todas ellas de clase T3PKS, todas frente a la misma entrada "
  "(BGC0001575, plantazolicina) y con un porcentaje de genes compartidos bajo (10,5 %). "
  "Ninguna de las 14 regiones de lassopéptido presentó coincidencia alguna. Este "
  "resultado debe leerse, sin embargo, como una afirmación sobre el género y no sobre "
  "una región concreta: *Salinibacter* está prácticamente ausente de las bases de datos "
  "de clústeres caracterizados, de modo que la ausencia de parecido es la norma en este "
  "conjunto y no distingue entre candidatos."),

 # ------------------------------------------------- OE4: familias de clusteres
 ("Heading 3", "Veinte familias de clústeres, ninguna con referencia caracterizada"),
 ("Body Text",
  "La agrupación de las 491 regiones con BiG-SCAPE v2.0.3 a un corte de distancia de "
  "0,3, incluyendo en la red las referencias de MIBiG v4.0, produjo 20 familias de "
  "clústeres génicos (GCF), y ninguna de ellas contuvo una entrada de referencia de "
  "MIBiG (Ilustración 19B). La distribución de tamaños fue muy desigual y reprodujo la "
  "estructura del pangenoma: tres familias estuvieron presentes en los 85 genomas "
  "(FAM_00014, de clase T3PKS, y FAM_00008 y FAM_00009, de terpeno), otras dos en 84 y "
  "82 genomas, y en el extremo opuesto siete familias aparecieron en un único genoma."),
 ("Body Text",
  "Las 14 regiones de lassopéptido se repartieron en siete familias, ninguna de ellas "
  "frecuente: la mayor (FAM_00029) agrupó cinco regiones en cinco genomas (5,9 % del "
  "conjunto), seguida de FAM_00030 con tres y FAM_00025 con dos, mientras que cuatro "
  "familias fueron exclusivas de un genoma. Tres familias (FAM_00024, FAM_00025 y "
  "FAM_00028) agruparon regiones anotadas a la vez como lassopéptido y como "
  "RRE-containing, lo que es coherente con que ambas etiquetas de antiSMASH reconozcan "
  "elementos del mismo tipo de operón. Por tanto, el repertorio de lassopéptidos de "
  "*S. ruber* no es un único clúster conservado en la especie, sino un conjunto de "
  "variantes de distribución restringida."),
 ("FIG", "familias"),

 # ------------------------------------------------- OE3: precursores y RRE
 ("Heading 3", "Precursores con residuo de cierre y un RRE específico de lassopéptido"),
 ("Body Text",
  "La enumeración exhaustiva de marcos abiertos de lectura en las regiones priorizadas, "
  "sin aplicar el filtro de longitud mínima que emplean los predictores de genes, "
  "produjo 3.017 precursores candidatos en 17 regiones, con péptidos núcleo de 15 a 26 "
  "aminoácidos (Tabla S5; Ilustración 21A). El residuo de cierre del macrolactamo se "
  "repartió entre aspartato (1.668 candidatos) y glutamato (1.349), y el tamaño del "
  "anillo se concentró en las tres posiciones descritas para esta familia: 7 residuos "
  "(1.111), 9 (1.090) y 8 (816). Conviene subrayar que estas cifras cuentan "
  "*candidatos*, no precursores validados: el procedimiento está deliberadamente "
  "ajustado a sensibilidad, de modo que a cada región le corresponden decenas de marcos "
  "compatibles con el patrón y la discriminación entre ellos se delega en RODEO."),
 ("FIG", "precursores"),
 ("Body Text",
  "La validación independiente con RODEO 2 se verificó primero sobre un resultado "
  "conocido: ejecutado sobre el operón mcjABCD de la microcina J25 (AF061787), RODEO "
  "recuperó como precursor de mayor puntuación el núcleo experimental "
  "GGAGHVPEYFVGIGTPISFYG con su secuencia líder correcta (Tabla S7), de modo que la "
  "instalación local reproduce el comportamiento esperado. Sobre las regiones propias, "
  "183 de los candidatos coincidieron de forma exacta con la predicción de RODEO y 103 "
  "lo hicieron de forma parcial, difiriendo únicamente en la posición del sitio de "
  "corte. Las discrepancias no se resolvieron a favor de ninguno de los dos métodos: se "
  "registraron de forma explícita en la tabla de precursores, porque la posición exacta "
  "del corte determina el tamaño del anillo y, con ello, la topología que después se "
  "modela."),
 ("Body Text",
  "La confirmación más informativa de que estas regiones corresponden a operones de "
  "lassopéptido genuinos procedió del elemento de reconocimiento de RiPP. RREFinder, "
  "ejecutado en local en modo de precisión sobre las 478 proteínas de las 17 regiones "
  "priorizadas, identificó 29 dominios RRE en 26 proteínas. Su reparto discrimina "
  "por completo entre clases: los 29 dominios se concentran en las 11 regiones de "
  "lassopéptido y ninguna de las 6 regiones de T3PKS incluidas como contraste "
  "presenta ninguno. Veintiséis de los dominios "
  "correspondieron al perfil Stand_Alone_Lasso_RRE, específico de esta familia, con "
  "valores de E de hasta 3,0 \u00d7 10\u207b\u00b2\u2079 y puntuaciones de bits de hasta 95,8. Las tres "
  "regiones finalmente seleccionadas para el modelado presentaron todas este dominio "
  "(NZ_JANUAW010000004.1.region001, E = 2,7 \u00d7 10\u207b\u00b2\u2077; "
  "NZ_JANTZM010000019.1.region001, E = 3,6 \u00d7 10\u207b\u00b2\u2079; "
  "CAJPAG010000002.1.region001, E = 1,1 \u00d7 10\u207b\u00b2\u2077). Dado que el RRE es el dominio que "
  "reconoce la secuencia líder del precursor, su presencia constituye una evidencia "
  "independiente de la anotación de clase de antiSMASH."),
 ("Body Text",
  "El modo exploratorio de RREFinder, más sensible por construcción, no recuperó "
  "ningún dominio sobre las 452 proteínas que superaron su filtro de longitud. Esta "
  "discrepancia con el modo de precisión no se interpreta como ausencia de RRE, puesto "
  "que contradice el resultado del modo más conservador, sino como una limitación de la "
  "ejecución del modo exploratorio que queda pendiente de resolver; los resultados que "
  "se discuten proceden en su totalidad del modo de precisión."),

 # ------------------------------------------------- OE4: priorizacion
 ("Heading 3", "La priorización selecciona tres candidatos de tres familias distintas"),
 ("Body Text",
  "Las 491 regiones se ordenaron mediante la puntuación ponderada de ocho criterios "
  "declarados de antemano. La región mejor clasificada fue "
  "NZ_JANUAW010000004.1.region001, de la cepa 0,05.61, con una puntuación de 0,8041, "
  "seguida de NZ_JANTZM010000019.1.region001 (cepa SP3002) y "
  "NZ_CAMTTM010000009.1.region001 (cepa ESAV87), ambas con 0,7959, y de "
  "CAJPAG010000002.1.region001 (cepa DZ05) con 0,7947. El análisis de sensibilidad "
  "mostró que la primera posición es estable frente a la elección de los pesos: la "
  "región mejor clasificada se mantuvo en el primer puesto en el 99,1 % de 1.000 "
  "réplicas en las que cada peso se perturbó aleatoriamente un \u00b1 35 % y se "
  "renormalizó (Ilustración 20)."),
 ("FIG", "priorizacion"),
 ("Body Text",
  "El alcance de esta ordenación debe precisarse, porque es menor de lo que la "
  "puntuación sugiere. Dentro de las 14 regiones de lassopéptido, cuatro de los ocho "
  "criterios resultaron constantes y por tanto no contribuyen al orden: las 14 regiones "
  "presentaron las mismas dos de las cuatro piezas canónicas del operón, ninguna obtuvo "
  "coincidencia con MIBiG, ninguna pertenece a una familia con referencia experimental "
  "y todas son, por definición, de la clase objetivo. Esos cuatro criterios suman el "
  "59 % del peso total. De los cuatro restantes, tres (posición respecto al borde del "
  "contig, soporte por DeepBGC y longitud del núcleo) alcanzan su valor máximo en las "
  "nueve regiones mejor clasificadas, de modo que el orden entre ellas lo determina un "
  "único criterio con peso 0,10: la conservación de la familia. La diferencia entre la "
  "primera región y la cuarta son nueve milésimas de puntuación, que proceden "
  "íntegramente de que la familia de la primera está presente en 12 de los 85 genomas "
  "frente a 5 de la segunda. Se trata, por tanto, de un criterio de calidad del dato "
  "—un clúster conservado es menos probable que sea un artefacto de ensamblado o de "
  "anotación— y no de una jerarquía de interés biológico."),
 ("Body Text",
  "De las regiones mejor clasificadas se seleccionaron tres para el modelado "
  "estructural, imponiendo una condición adicional: un único representante por familia "
  "de clústeres. Por este motivo NZ_CAMTTM010000009.1.region001, tercera por "
  "puntuación, se descartó al pertenecer a la misma familia (FAM_00029) que "
  "NZ_JANTZM010000019.1.region001, y su lugar lo ocupó CAJPAG010000002.1.region001. "
  "Los tres candidatos finales pertenecen así a tres familias distintas (FAM_00024, "
  "FAM_00029 y FAM_00025), con núcleos de 25, 18 y 24 aminoácidos y cierre en Asp9, "
  "Asp8 y Glu8 respectivamente, lo que evita que el esfuerzo de modelado y "
  "acoplamiento se concentre en variantes de una misma secuencia."),

 # ------------------------------------------------- OE5: modelos
 ("Heading 3", "Modelos tridimensionales y validación de la topología"),
 ("Body Text",
  "LassoPred se ejecutó sobre el núcleo de los tres candidatos en las dos direcciones "
  "de plegado que contempla el método, y cada ejecución devolvió tres soluciones de "
  "enhebrado alternativas, ordenadas por la longitud de bucle predicha, de modo que se "
  "obtuvieron 18 modelos. Las tres soluciones de un mismo candidato comparten la "
  "secuencia y el tamaño del anillo y se diferencian en dónde sitúan el límite entre "
  "el bucle y la cola: para el primer candidato, por ejemplo, bucles de 12, 7 y 9 "
  "residuos sobre un anillo de 9. No son, por tanto, estados sucesivos de un mismo "
  "modelo, sino hipótesis distintas sobre la misma molécula, y se conservaron todas "
  "porque ninguna medida disponible permite descartar unas frente a otras."),
 ("Body Text",
  "Los 18 modelos requirieron completar la minimización que LassoPred deja a medias en "
  "la distribución empleada, según se detalla en Materiales y métodos. El efecto es "
  "medible sobre el enlace isopeptídico: en los modelos tal como los entrega la "
  "herramienta la distancia entre el nitrógeno del extremo amino y el carbono del "
  "grupo carboxilo de la cadena lateral queda entre 1,64 y 1,96 Å, lejos de la "
  "distancia de un enlace amida, mientras que tras ejecutar las tres etapas de "
  "minimización definidas por la propia herramienta los 18 modelos convergen a un "
  "intervalo de 1,332 a 1,344 Å, con una media de 1,337 Å. La microcina J25, "
  "estructura experimental empleada como control, presenta 1,339 Å medidos con el "
  "mismo procedimiento (Ilustración 22A). Si los modelos se hubieran validado sin "
  "completar la minimización, los 18 habrían sido rechazados por un anillo que en "
  "realidad sí cierra."),
 ("FIG", "topologia"),
 ("Body Text",
  "La validación geométrica la superaron los 18 modelos. Los tres criterios exigidos "
  "se cumplieron en todos los casos: el macrolactamo cierra, con un radio medio del "
  "anillo entre 4,78 y 5,49 Å frente a los 4,85 Å del control; la cola atraviesa el "
  "anillo, con exactamente un cruce interior en los 18 modelos y en el control, que es "
  "el número impar propio de una cola enhebrada y no de un péptido simplemente "
  "ramificado (Ilustración 22B); y existe al menos un tapón estérico, con una media de "
  "2,3 residuos voluminosos a menos de 8 Å del centro del anillo. Ocho de los 18 "
  "modelos presentan tapones a ambos lados del plano del anillo, como el control, que "
  "tiene dos por encima y uno por debajo (Ile17, Phe19 y Tyr20); los diez restantes "
  "los concentran a un solo lado (Ilustración 22C). Este punto es el más débil de la "
  "validación y conviene no exagerarlo: el criterio aplicado exige un tapón en total, "
  "no uno a cada lado, y por tanto es menos estricto que el que describe la "
  "bibliografía para un lassopéptido canónico."),
 ("Body Text",
  "El control positivo se comportó como debía: los mismos criterios aplicados a la "
  "microcina J25 la reconocen como lazo y detectan los tres tapones estéricos "
  "esperados. Sin este resultado ningún veredicto sobre los candidatos sería "
  "interpretable, porque los umbrales son geométricos y no están calibrados de forma "
  "independiente. Ninguno de los modelos presenta puentes disulfuro —el único candidato "
  "con cisteína, CAJPAG010000002.1.region001, tiene una sola y por tanto no puede "
  "formarlos—, de modo que los tres se asignan a la clase II, la misma del control y la "
  "mayoritaria entre los lassopéptidos descritos."),
 ("Body Text",
  "La comparación de plegamiento frente a la microcina J25 mediante TM-align dio "
  "valores de 0,093 a 0,186, con máximos de 0,152, 0,186 y 0,145 para cada uno de los "
  "tres candidatos. Estos valores no deben leerse como evidencia en contra: el "
  "TM-score se "
  "diseñó para dominios proteicos y su umbral convencional de 0,5 no es aplicable a "
  "cadenas de 18 a 25 residuos, en las que el factor de normalización desciende hasta "
  "valores próximos a 0,5 Å y cualquier par de estructuras produce puntuaciones bajas. "
  "Se reportan por transparencia, pero el plegamiento se juzga aquí con los criterios "
  "geométricos anteriores. Tampoco se dispone de una medida de confianza del "
  "predictor: a diferencia de AlphaFold, LassoPred no calcula pLDDT, y la minimización "
  "en Amber deja el factor B a cero."),
 ("Body Text",
  "El análisis fisicoquímico se realizó sobre un modelo del primer candidato. Conviene "
  "señalar que, al superar los 18 modelos la validación y no disponerse de ninguna "
  "medida de confianza que los ordene, la elección de ese modelo concreto es "
  "arbitraria; por ese mismo motivo el acoplamiento molecular no se limita a él, sino "
  "que se preparó para los 18, de forma que la dispersión de las puntuaciones sirva "
  "como medida de la incertidumbre del modelado. Sobre ese modelo se obtuvo una masa "
  "de 2.842,03 Da, un punto isoeléctrico teórico de 4,05 "
  "y una carga neta de −6,4 a pH 7,4, es decir un péptido marcadamente aniónico. El "
  "índice de inestabilidad de 18,18 lo clasifica como estable y el GRAVY de −0,508 "
  "como hidrofílico. La superficie accesible al disolvente es de 2.467,8 Å², con un "
  "45,5 % de superficie cargada, un 32,3 % hidrofóbica y un 22,2 % polar. El "
  "plegamiento resulta compacto: el radio de giro de 8,1 Å frente a los 15,18 Å "
  "esperados para la misma cadena desplegada da una compacidad de 1,87, y se "
  "contabilizan 41 contactos entre la cola y el anillo a menos de 8 Å junto con 23 "
  "puentes de hidrógeno intramoleculares, consistentes con una cola retenida dentro "
  "del anillo y no simplemente próxima a él."),
 ("Body Text",
  "[PENDIENTE: resultados del acoplamiento molecular con HADDOCK 2.4, que es el único "
  "paso manual del flujo: puntuaciones por ejecución, fracción de contactos nativos "
  "recuperados en el control positivo y comparación frente al control negativo "
  "lineal.]"),
]

PIE_FIGURA = (
    "Ilustración 17 - Apertura del pangenoma de Salinibacter ruber (85 genomas). "
    "(A) Curvas de rarefacción del pangenoma (azul) y del genoma núcleo (naranja); la "
    "línea es la mediana de 100 permutaciones del orden de los genomas y la banda "
    "sombreada abarca los percentiles 2,5 y 97,5. (B) Número de clústeres de genes nuevos "
    "aportados por cada genoma adicional, en escala logarítmica doble, con el ajuste de "
    "la ley de Heaps (\u03b1 = 0,624, R\u00b2 = 0,987). Un exponente \u03b1 < 1 define un "
    "pangenoma abierto."
)
PIE_TABLA = (
    "Tabla S4 - Composición del pangenoma de Salinibacter ruber por categorías de "
    "frecuencia. Núcleo estricto: clústeres presentes en los 85 genomas; núcleo blando: "
    "presentes en \u2265 95 % y < 100 % de los genomas; accesorio o shell: \u2265 15 % y "
    "< 95 %; nube o cloud: < 15 %; singletons: presentes en un solo genoma, incluidos ya "
    "en la nube. Los porcentajes de clústeres se calculan sobre los 10 775 clústeres de "
    "genes y los de genes sobre los 277 083 genes agrupados. Con parálogos: clústeres con "
    "más de una copia en al menos un genoma. SCG: genes bacterianos de copia única."
)


def texto_con_cursiva(parrafo, texto):
    """Escribe el texto en el parrafo convirtiendo *...* en cursiva real."""
    for i, trozo in enumerate(re.split(r"\*([^*]+)\*", texto)):
        if not trozo:
            continue
        run = parrafo.add_run(trozo)
        run.italic = (i % 2 == 1)   # los trozos impares son los que iban entre *


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--entrada", required=True)
    ap.add_argument("--salida", required=True)
    ap.add_argument("--anclaje", default="Resultados",
                    help="texto exacto del encabezado tras el que se inserta")
    a = ap.parse_args()

    doc = docx.Document(a.entrada)

    # --- localizar el encabezado "Resultados" de nivel 2 -------------------
    ancla = None
    for p in doc.paragraphs:
        if p.style.name == "Heading 2" and p.text.strip() == a.anclaje:
            ancla = p
            break
    if ancla is None:
        sys.exit(f"No se encontro el encabezado '{a.anclaje}' de nivel 2")

    # --- leer la tabla de composicion --------------------------------------
    filas = [l.rstrip("\n").split("\t") for l in open(TABLA_S4) if l.strip()]

    # --- construir los elementos al final del documento y luego moverlos ----
    # python-docx solo sabe anadir al final; por eso se crea aqui cada bloque y
    # despues se reinserta detras del anclaje en orden inverso, que es la forma
    # fiable de injertar contenido en mitad de un documento ya maquetado.
    nuevos = []

    for estilo, texto in CONTENIDO:
        if estilo == "FIG":
            # texto = clave del catalogo FIGURAS; vacio = la del pangenoma
            ruta, pie_txt = FIGURAS.get(texto or "rarefaccion", (FIGURA, PIE_FIGURA))
            if not os.path.exists(ruta):
                print(f"[AVISO] falta la figura {ruta}: se omite")
                continue
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            # 15,5 cm es el ancho util de la caja de texto del documento
            p.add_run().add_picture(ruta, width=Cm(15.5))
            nuevos.append(p._p)
            pie = doc.add_paragraph(pie_txt, style="Normal")
            pie.alignment = WD_ALIGN_PARAGRAPH.CENTER
            for r in pie.runs:
                r.font.size = Pt(9)
            nuevos.append(pie._p)
            continue

        if estilo == "TBL":
            # La columna "definicion" del TSV no se lleva a la tabla del documento:
            # las definiciones de cada categoria van en el pie, que es donde se
            # leen mejor, y asi la tabla cabe sin apreturas en el ancho de pagina.
            cols = [0, 2, 3, 4, 5, 6, 7]
            cab = ["Categoría", "Clústeres", "% pangenoma", "Genes", "% genes",
                   "Con parálogos", "SCG"]
            etiquetas = {
                "nucleo_estricto": "Núcleo estricto",
                "nucleo_blando": "Núcleo blando",
                "accesorio_shell": "Accesorio (shell)",
                "nube_cloud": "Nube (cloud)",
                "(de ellos) singletons": "    de los cuales, singletons",
                "TOTAL": "Total",
            }
            t = doc.add_table(rows=len(filas), cols=len(cols))
            t.style = "Table Grid"
            t.autofit = True
            for i, fila in enumerate(filas):
                for j, c in enumerate(cols):
                    valor = cab[j] if i == 0 else fila[c]
                    if i > 0 and c == 0:
                        valor = etiquetas.get(valor, valor)
                    cel = t.cell(i, j)
                    cel.text = valor
                    for par in cel.paragraphs:
                        if j > 0:
                            par.alignment = WD_ALIGN_PARAGRAPH.RIGHT
                        for r in par.runs:
                            r.font.size = Pt(8)
                            # cabecera y fila de totales en negrita
                            r.bold = (i == 0 or fila[0] == "TOTAL")
            nuevos.append(t._tbl)
            pie = doc.add_paragraph(PIE_TABLA, style="Normal")
            for r in pie.runs:
                r.font.size = Pt(9)
            nuevos.append(pie._p)
            nuevos.append(doc.add_paragraph("", style="Body Text")._p)
            continue

        p = doc.add_paragraph(style=estilo)
        texto_con_cursiva(p, texto)
        if estilo == "Body Text":
            p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        nuevos.append(p._p)
        if estilo == "Body Text":
            nuevos.append(doc.add_paragraph("", style="Body Text")._p)

    # Reinsercion en orden inverso: cada bloque se coloca inmediatamente
    # despues del anclaje, de modo que al recorrer la lista del final al
    # principio queda el orden original.
    for el in reversed(nuevos):
        ancla._p.addnext(el)

    doc.save(a.salida)
    print(f"[OK] {len(nuevos)} bloques insertados tras '{a.anclaje}'")
    print(f"[OK] documento guardado en: {a.salida}")


if __name__ == "__main__":
    main()
