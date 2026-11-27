#!/usr/bin/env python3
"""
insertar_metodologia.py - Sustituye el capitulo de Materiales y metodos del
documento de la memoria por el texto completo correspondiente al flujo de
analisis realmente ejecutado.

Por que hace falta: el capitulo contenia, ademas de los dos primeros
subapartados del TFM, texto heredado de otro trabajo (acoplamiento de CCK8 al
receptor CCKBR) que no corresponde a este estudio. El script elimina todos los
elementos del cuerpo del documento comprendidos entre el encabezado "Materiales
y metodos" y el encabezado del capitulo siguiente ("Resultados") -incluidos los
parrafos, las tablas y las figuras de ese bloque- y escribe en su lugar la
metodologia completa.

El documento original NO se modifica: se guarda una copia nueva.

Las cifras que dependen del resultado del analisis se dejan escritas como
[PENDIENTE: ...] para que se completen cuando el flujo termine (lo hace
scripts/21_informe_seguimiento.py para el informe de seguimiento, y aqui se
sustituyen a mano o relanzando el script con --cifras).

Uso:
  python insertar_metodologia.py --entrada HBLC_TFM.docx \
      --salida other/docx/HBLC_TFM_con_metodologia.docx
"""

import argparse
import os
import sys

# ---------------------------------------------------------------------------
# Texto del capitulo. Cada elemento es (estilo, texto).
#   "H"  -> encabezado de subapartado (Heading 3 del documento)
#   "P"  -> parrafo de texto normal (Body Text del documento)
# Se escribe en castellano, que es el idioma de la memoria, con la version de
# cada programa y la referencia bibliografica entre parentesis, y justificando
# las decisiones metodologicas que condicionan los resultados.
# ---------------------------------------------------------------------------
METODOLOGIA = [
("P", "Este trabajo se desarrolló íntegramente in silico y se organizó en cuatro "
      "fases consecutivas: (i) recuperación, control de calidad y anotación de los "
      "genomas públicos de Salinibacter ruber y reconstrucción de su pangenoma; "
      "(ii) minería de los clústeres de genes biosintéticos (BGC) y priorización de "
      "candidatos; (iii) recuperación del péptido precursor del lassopéptido "
      "priorizado y modelado tridimensional con validación de la topología de nudo "
      "de lazo; y (iv) evaluación de la interacción con una diana molecular "
      "justificada mediante acoplamiento molecular. Todos los análisis se "
      "ejecutaron en un servidor Linux con 24 núcleos y 89 GB de memoria."),

("H", "Reproducibilidad y trazabilidad del análisis"),
("P", "Todo el flujo se implementó como un conjunto de scripts numerados que se "
      "ejecutan en orden y que leen sus parámetros de un único fichero de "
      "configuración, de modo que no existe ninguna ruta ni umbral escrito dentro "
      "de los análisis. Cada proceso con componente estocástico (remuestreos, "
      "bootstrap filogenético, acoplamiento molecular) se ejecutó con una semilla "
      "fija (2026). Cada paso genera un registro fechado con la versión del código, "
      "es idempotente —al relanzarlo no repite el trabajo ya hecho— y deja "
      "constancia tanto de los elementos conservados como de los descartados y del "
      "motivo del descarte. Al finalizar, un paso específico exporta los entornos "
      "de software, la tabla de versiones de todas las herramientas, las sumas de "
      "comprobación SHA-256 de los genomas de entrada y de las tablas de resultados, "
      "y la lista de números de acceso analizados, que constituyen el material "
      "depositado junto al código."),

("H", "Recuperación de los genomas públicos"),
("P", "Los ensamblados del género Salinibacter se recuperaron de las secciones "
      "RefSeq y GenBank del NCBI mediante ncbi-genome-download v0.3.3 (Blin, 2023). "
      "La herramienta se ejecutó primero en modo de simulación (--dry-run), lo que "
      "permitió inventariar los ensamblados disponibles y estimar el espacio y el "
      "tiempo necesarios antes de la descarga efectiva; el inventario reunió "
      "[PENDIENTE: n de ensamblados listados] registros. La descarga se realizó en "
      "formato FASTA de nucleótidos, GenBank e informe de ensamblado, con la tabla "
      "de metadatos asociada. Dado que un mismo ensamblado está depositado por "
      "duplicado en RefSeq (GCF_) y GenBank (GCA_) con idéntico identificador "
      "numérico, se conservó únicamente la versión de RefSeq cuando existía el par: "
      "mantener ambas copias duplicaría cada genoma en el pangenoma y en el "
      "recuento de clústeres. Tras este filtrado se obtuvieron [PENDIENTE: n de "
      "ensamblados únicos] ensamblados únicos, que se descomprimieron y se "
      "renombraron con el formato <número de acceso>__<cepa>."),

("H", "Control de calidad de los ensamblados"),
("P", "La calidad de cada ensamblado se evaluó con un script propio que calcula en "
      "una sola lectura del fichero el número de contigs, la longitud total, el "
      "contig mayor, N50, L50, N90, el contenido en G+C, el número de bases "
      "ambiguas y el número de contigs de al menos 20 kb. Esta última métrica es "
      "relevante porque un BGC de lassopéptido mide del orden de 10 a 25 kb y debe "
      "caber completo en un contig para poder afirmar que el operón está íntegro. "
      "La completitud y la contaminación se estimaron con CheckM2 v1.1.0 (Chklovski "
      "et al., 2023), que emplea modelos de aprendizaje automático en lugar de "
      "juegos fijos de marcadores y por ello se comporta mejor en linajes poco "
      "representados en las bases de datos, como es el caso de Salinibacter."),
("P", "Se consideraron aptos los ensamblados con un máximo de 500 contigs, N50 de al "
      "menos 20 kb, longitud total comprendida entre 2,5 y 5,0 Mb —el genoma de "
      "S. ruber mide del orden de 3,5 a 3,8 Mb—, completitud igual o superior al "
      "90 % y contaminación igual o inferior al 5 %, criterios equivalentes a la "
      "categoría de alta calidad de los estándares MIMAG (Bowers et al., 2017). El "
      "control de calidad no limitó el número de genomas conservados: el recorte al "
      "tamaño objetivo del conjunto se aplicó después de delimitar la especie, ya "
      "que hacerlo antes habría consumido el cupo con genomas de otras especies del "
      "género."),

("H", "Verificación taxonómica y desreplicación"),
("P", "Las etiquetas de especie de las bases de datos públicas contienen errores y "
      "cepas mal asignadas; un genoma mal clasificado incorporado al análisis "
      "infla artificialmente el genoma accesorio y hace que el pangenoma parezca "
      "más abierto de lo que es, que es precisamente la magnitud que este trabajo "
      "cuantifica. Por ello la identidad de cada genoma se verificó de forma "
      "independiente de la anotación de NCBI calculando la identidad media de "
      "nucleótidos (ANI) todos contra todos con skani v0.4.0 (Shaw y Yu, 2023). "
      "Sobre el grafo de genomas unidos por aristas de ANI igual o superior al "
      "95 % —el límite habitualmente aceptado para delimitar especies procariotas "
      "(Jain et al., 2018)— se identificó la componente conexa que contiene la cepa "
      "tipo S. ruber DSM 13855 (GCF_000013045.1), y los genomas situados fuera de "
      "ella se excluyeron como congéneres."),
("P", "Dentro de la especie, los ensamblados con ANI igual o superior al 99,9 % se "
      "agruparon como réplicas de una misma cepa y de cada grupo se conservó un "
      "único representante, el de mayor calidad según los criterios anteriores. "
      "Esta desreplicación evita contabilizar varias veces el mismo clúster "
      "biosintético y sesgar tanto la curva de rarefacción como el recuento de "
      "familias de clústeres. Finalmente se conservaron los [PENDIENTE: n final] "
      "representantes de mayor calidad, hasta un máximo de 85 genomas, "
      "manteniéndose siempre la cepa tipo por ser el ancla de comparación del "
      "análisis. La clasificación taxonómica estandarizada con GTDB-Tk no se "
      "ejecutó, puesto que su base de datos de referencia ocupa del orden de "
      "110 GB y la delimitación por ANI frente a la cepa tipo resuelve la cuestión "
      "sin recurrir a ella; la omisión se recoge aquí de forma explícita."),

("H", "Anotación genómica homogénea"),
("P", "Los genomas de NCBI están anotados con versiones distintas de PGAP según el "
      "año de su depósito, de modo que comparar pangenomas o clústeres entre "
      "anotaciones heterogéneas introduce diferencias que son artefacto del "
      "anotador y no biología. Por ello todos los genomas se reanotaron con los "
      "mismos parámetros mediante Prokka v1.15.6 (Seemann, 2014), con las opciones "
      "--kingdom Bacteria --genus Salinibacter --species ruber, prefijo de "
      "identificador único por genoma y anotación de ARN no codificantes (--rfam). "
      "Como evidencia primaria se empleó el proteoma de la cepa tipo "
      "(GCF_000013045.1, 2.955 proteínas), lo que homogeneiza los nombres de gen "
      "entre cepas y reduce la proporción de productos anotados como proteína "
      "hipotética. La predicción de genes codificantes la realiza internamente "
      "Prodigal v2.6.3 (Hyatt et al., 2010). El flujo registra la configuración de "
      "anotación empleada y, si esta cambia, reanota la totalidad de los genomas, "
      "de forma que no puedan coexistir anotaciones obtenidas con criterios "
      "distintos."),

("P", "Dos características del conjunto de datos se hacen explícitas por su "
      "efecto sobre los análisis posteriores. En primer lugar, cuatro de los "
      "ensamblados contienen un número reducido de códigos de ambigüedad de la "
      "IUPAC (R, S, Y), que se convirtieron a N al preparar las secuencias, "
      "conversión que no afecta a la identificación de grupos de genes. En segundo "
      "lugar, los genes de ARN ribosómico están ausentes de los ensamblados, como "
      "se comprobó con barrnap v0.9, situación habitual cuando el operón "
      "ribosómico colapsa durante el ensamblado de lecturas cortas; esto no afecta "
      "a este trabajo, ya que la filogenia se basa en marcadores proteicos de copia "
      "única y los análisis de clústeres biosintéticos no emplean ARN ribosómico."),

("H", "Reconstrucción del pangenoma y cuantificación de su apertura"),
("P", "El pangenoma se reconstruyó siguiendo el flujo pangenómico de anvi'o v9 "
      "(Delmont y Eren, 2018; Eren et al., 2021). Para cada genoma se generó una "
      "base de datos de contigs (anvi-gen-contigs-database) sin fragmentar las "
      "secuencias, sobre la que se anotaron los genes de copia única "
      "(anvi-run-hmms). No se realizó anotación funcional del pangenoma frente a "
      "COG20 ni KOfam, puesto que los objetivos del trabajo no contemplan un "
      "análisis de enriquecimiento funcional y la reconstrucción del pangenoma no "
      "depende de ella; la función del entorno génico de los clústeres "
      "biosintéticos se obtuvo de antiSMASH mediante Pfam, TIGRFAM y Pfam2GO. Las "
      "bases individuales se integraron en un almacén único "
      "(anvi-gen-genomes-storage) y los grupos de genes ortólogos se calcularon con "
      "anvi-pan-genome aplicando un minbit de 0,5 y un factor de inflación de MCL "
      "de 2, valor recomendado para comparaciones dentro de una misma especie. La "
      "búsqueda de similitud se realizó con DIAMOND (Buchfink et al., 2021), que es "
      "el método por omisión de anvi'o: con del orden de 2,5 × 10⁵ proteínas, un "
      "BLASTP todos contra todos requiere decenas de horas frente a unos treinta "
      "minutos de DIAMOND, y en comparaciones intraespecíficas, donde las "
      "identidades son altas, la diferencia de sensibilidad es despreciable. Sobre "
      "la base pangenómica se añadió una capa de similitud genómica "
      "(anvi-compute-genome-similarity) y se exportó la matriz de presencia y "
      "ausencia de grupos de genes (anvi-summarize); la representación interactiva "
      "se obtuvo con anvi-display-pan."),
("P", "El grado de apertura del pangenoma no se evaluó únicamente de forma visual. "
      "Para cada tamaño de muestra n se generaron 100 ordenaciones aleatorias de "
      "los genomas y se calcularon el tamaño del pangenoma (unión de grupos de "
      "genes), el del genoma núcleo (intersección) y el número de genes nuevos "
      "aportados por el enésimo genoma, resumidos como mediana e intervalo de los "
      "percentiles 2,5 y 97,5. Sobre la mediana de genes nuevos se ajustó la ley de "
      "Heaps, n_nuevos(n) = k·n^(−α) (Tettelin et al., 2005), cuyo exponente α "
      "permite clasificar el pangenoma como abierto (α < 1) o cerrado (α > 1), y se "
      "reportan el valor de α y el coeficiente de determinación del ajuste. El "
      "tamaño asintótico del genoma núcleo se estimó con un ajuste exponencial "
      "core(n) = A·e^(−n/τ) + C."),

("H", "Filogenia de genes núcleo"),
("P", "Para poder interpretar la distribución de los clústeres biosintéticos en "
      "términos evolutivos —y no solo describirla— se reconstruyó una filogenia a "
      "partir de los genes de copia única. Los marcadores del conjunto Bacteria "
      "(74 genes) se extrajeron y alinearon con GToTree v1.8.18 (Lee, 2019), "
      "admitiendo hasta un 20 % de marcadores ausentes por genoma, y el "
      "alineamiento concatenado se usó para inferir el árbol por máxima "
      "verosimilitud con IQ-TREE v3.1.2 (Minh et al., 2020), seleccionando el "
      "modelo de sustitución con ModelFinder (-m MFP) según el criterio de "
      "información bayesiano y estimando el soporte de las ramas con 1.000 "
      "réplicas de ultrafast bootstrap y la prueba SH-aLRT."),

("H", "Minería de clústeres de genes biosintéticos"),
("P", "Los clústeres de genes biosintéticos se identificaron con antiSMASH v8.0.4 "
      "(Blin et al., 2025) a partir de los ficheros GenBank generados por Prokka. "
      "Se empleó la opción --genefinding-tool none para conservar las coordenadas y "
      "los identificadores de la anotación propia: permitir que antiSMASH volviera "
      "a predecir los genes haría que las coordenadas dejaran de coincidir con las "
      "del pangenoma y con las de la agrupación en familias, y los recuentos no "
      "serían comparables. El análisis se restringió al dominio Bacteria "
      "(--taxon bacteria) y se ejecutó con un nivel de rigurosidad relajado "
      "(--hmmdetection-strictness relaxed), decisión orientada a la sensibilidad: "
      "los precursores de los RiPP son cortos y poco conservados, de modo que en "
      "modo estricto se pierden clústeres reales; el exceso de candidatos se "
      "resuelve después en la fase de priorización y con la validación específica "
      "del precursor."),
("P", "Se activaron los módulos comparativos y funcionales necesarios para "
      "argumentar novedad y describir el contexto génico: ClusterBlast general "
      "(--cb-general), KnownClusterBlast frente a los clústeres caracterizados "
      "experimentalmente (--cb-knownclusters), SubClusterBlast (--cb-subclusters), "
      "ClusterCompare frente a MIBiG v4.0 (--cc-mibig; Terlouw et al., 2023), "
      "anotación de dominios con clusterhmmer, fullhmmer y TIGRFAM, Active Site "
      "Finder (--asf), asignación funcional Pfam2GO (--pfam2go), árboles de "
      "ortología de genes del metabolismo secundario (--smcog-trees) y detección "
      "del elemento de reconocimiento de RiPP (--rre)."),
("P", "Como control de sensibilidad se realizó además una detección ortogonal con "
      "DeepBGC (Hannigan et al., 2019), que no se basa en reglas sobre dominios "
      "conservados sino en un modelo de secuencia de dominios Pfam entrenado, y por "
      "ello puede recuperar clústeres atípicos que las reglas no capturan. DeepBGC "
      "no sustituye a antiSMASH: su función aquí es permitir afirmar que las "
      "regiones candidatas se detectan por dos aproximaciones independientes, lo "
      "que acota el riesgo de falsos negativos."),

("H", "Agrupación en familias de clústeres y evaluación de la novedad"),
("P", "Las regiones detectadas se agruparon en familias de clústeres génicos (GCF) "
      "con BiG-SCAPE v2.0.3 (Navarro-Muñoz et al., 2020), incluyendo en la red de "
      "similitud las entradas de referencia de MIBiG v4.0 y conservando los "
      "clústeres que no agrupan con ningún otro (--include-singletons). El análisis "
      "se repitió con dos puntos de corte de distancia, 0,3 —valor estándar para "
      "definir GCF— y 0,5, como análisis de sensibilidad: una conclusión que cambia "
      "al desplazar el corte no se consideró robusta. La pertenencia de una familia "
      "a MIBiG define el límite de lo conocido: si una GCF contiene una entrada de "
      "referencia, el clúster no es novedoso. De forma complementaria, los "
      "clústeres se vectorizaron con BiG-SLiCE (Kautsar et al., 2021) para "
      "situarlos en el espacio de familias de BiG-FAM, lo que permite valorar la "
      "novedad frente a todo el material depositado y no solo frente a MIBiG. "
      "Además de la red global, se realizó una segunda ejecución de BiG-SCAPE "
      "restringida a las regiones con señal de lassopéptido, con el mismo punto de "
      "corte de 0,3, para resolver su agrupación dentro de la clase sin que la "
      "diluyan las familias mayoritarias de terpenos y policétidos del conjunto. No "
      "se empleó CORASON: su reconstrucción del contexto génico comparado se "
      "distribuía con BiG-SCAPE 1 y no forma parte de BiG-SCAPE 2, de modo que la "
      "variación del entorno génico se describe a partir de las anotaciones de "
      "antiSMASH y del reconocimiento de las piezas del operón recogido en el "
      "catálogo."),

("H", "Catálogo de clústeres e integridad del operón"),
("P", "Toda la información necesaria para priorizar se reunió en una tabla única "
      "mediante un script propio que extrae, de los ficheros GenBank de región y de "
      "la salida de antiSMASH, el genoma y la cepa de origen, el contig y las "
      "coordenadas, la longitud, la clase de producto predicha, la mejor "
      "coincidencia de KnownClusterBlast con su porcentaje de similitud, la familia "
      "asignada por BiG-SCAPE y si esta contiene referencias de MIBiG, la "
      "concordancia con DeepBGC y el reconocimiento de las piezas canónicas del "
      "operón de un RiPP (péptido precursor, peptidasa, ciclasa dependiente de ATP "
      "y transportador). Se registró asimismo si la región toca el borde de un "
      "contig: un clúster situado en el borde está probablemente truncado, y los "
      "propios autores de BGC Atlas advierten de que los clústeres que no se "
      "asignan a ninguna familia suelen ser fragmentos interrumpidos y no entidades "
      "químicamente novedosas (Bağcı et al., 2025). Por este motivo el campo se "
      "arrastró hasta el final del análisis y la integridad del operón se trató "
      "como condición previa a cualquier afirmación de novedad."),

("H", "Criterios de priorización de los clústeres candidatos"),
("P", "La elección del clúster que se modela se formalizó como una puntuación "
      "ponderada de ocho criterios normalizados al intervalo [0,1]: integridad del "
      "operón (piezas canónicas presentes sobre cuatro; peso 0,22), región no "
      "situada en el borde de un contig (0,20), novedad frente a MIBiG, calculada "
      "como el complemento de la similitud con el mejor clúster conocido (0,16), "
      "ausencia de referencias experimentales en su familia (0,12), conservación, "
      "medida como la fracción de genomas que portan esa familia (0,10), "
      "pertenencia a la clase de lassopéptido (0,09), soporte por la detección "
      "ortogonal con DeepBGC (0,06) y longitud del núcleo del precursor dentro del "
      "intervalo esperado (0,05). Los dos primeros criterios reciben el mayor peso "
      "porque son condiciones previas a cualquier interpretación de novedad. La "
      "contribución de cada criterio al resultado se documenta por candidato, y la "
      "robustez de la decisión se evaluó perturbando aleatoriamente los pesos en un "
      "±35 %, renormalizándolos y repitiendo la ordenación 1.000 veces, lo que "
      "permite informar de la frecuencia con la que cada candidato se mantiene en "
      "el primer puesto y entre los cinco primeros."),

("H", "Recuperación y validación del péptido precursor"),
("P", "Los predictores de genes de uso general aplican una longitud mínima de marco "
      "abierto de lectura superior a la de la mayoría de los precursores de "
      "lassopéptido, que miden del orden de 40 a 60 aminoácidos, de modo que el gen "
      "más importante del clúster queda con frecuencia sin anotar (Tietz et al., "
      "2017). Por ello, además de las secuencias codificantes anotadas, se "
      "enumeraron con un script propio todos los marcos abiertos de lectura de "
      "entre 25 y 120 aminoácidos presentes en las seis pautas de lectura de cada "
      "región, sin aplicar el filtro de longitud habitual. Cada marco se puntuó "
      "según los rasgos descritos para los precursores de esta familia: motivo "
      "conservado YxxP en la región líder, sitio de unión del elemento de "
      "reconocimiento; treonina en la posición −2 respecto al sitio de corte; "
      "inicio del núcleo por glicina o cisteína; marcadores alternativos Gly8 y "
      "Ala6 propios de los sistemas sin YxxP; y, de forma determinante, presencia "
      "de un residuo de aspartato o glutamato en las posiciones 7, 8 o 9 del "
      "núcleo, que es el que cierra el macrolactamo (Maksimov et al., 2012; "
      "Kretsch et al., 2023; Barrett y Mitchell, 2024). Para cada candidato se "
      "propusieron el sitio de corte, el péptido núcleo, el residuo de cierre y el "
      "tamaño del anillo."),
("P", "La presencia del elemento de reconocimiento de RiPP (RRE) se evaluó por dos "
      "vías independientes. La primera es el módulo --rre de antiSMASH, cuyo "
      "resultado se recoge por región en el catálogo de clústeres. La segunda es "
      "RREFinder (Kloosterman et al., 2020), ejecutado en local sobre las proteínas "
      "de las regiones priorizadas en sus dos modos: el de precisión, basado en "
      "perfiles curados de la colección RREFam, y el exploratorio, más sensible, "
      "que reenvía los candidatos del primer barrido contra una base de perfiles "
      "ampliada mediante HHsuite. El modo de precisión se aplicó a las 478 proteínas "
      "codificadas en las 17 regiones priorizadas y detectó 29 dominios en 26 "
      "proteínas de 11 de esas regiones; el modo exploratorio se ejecutó sobre las "
      "452 proteínas que superan su filtro de longitud y no recuperó ningún dominio, "
      "discrepancia que se declara como limitación y por la cual los resultados "
      "discutidos proceden únicamente del modo de precisión. "
      "Además, los precursores se validaron de forma independiente con RODEO 2 "
      "(Tietz et al., 2017), que localiza marcos abiertos de lectura en la vecindad "
      "de los genes biosintéticos y los puntúa con un clasificador entrenado sobre "
      "precursores curados manualmente. RODEO se ejecutó en local, sobre los "
      "ficheros GenBank de cada región y con la base de datos Pfam-A instalada en el "
      "servidor, lo que hace el análisis independiente de la disponibilidad del "
      "servicio web y reproducible; para ello se centró su ventana de análisis de "
      "±8 secuencias codificantes en la ciclasa de cada clúster, el gen más "
      "conservado del operón, y se abrió deliberadamente el intervalo de longitud "
      "del precursor a 20–120 aminoácidos. Antes de analizar las regiones propias "
      "se verificó que la instalación reproduce un resultado conocido: sobre el "
      "operón mcjABCD de la microcina J25 (número de acceso AF061787), RODEO "
      "recuperó como precursor de mayor puntuación el núcleo experimental "
      "GGAGHVPEYFVGIGTPISFYG, con su secuencia líder correcta. Las discrepancias "
      "entre la predicción propia y la de RODEO se registraron explícitamente en "
      "lugar de resolverse a favor de una u otra."),

("H", "Modelado estructural del lassopéptido"),
("P", "La topología de nudo de lazo no se obtiene de forma fiable con predictores "
      "de estructura de propósito general, entrenados con proteínas plegadas, que "
      "tienden a devolver el péptido lineal o en horquilla sin enhebrar la cola a "
      "través del macrolactamo; y un modelo sin nudo carece de la propiedad que "
      "explica la actividad de esta familia (Maksimov et al., 2012; Hegemann, 2020). "
      "Por ello el modelado se realizó con LassoPred (Ouyang et al., 2025), "
      "desarrollado específicamente para esta clase de moléculas: un clasificador "
      "anota las regiones de anillo, bucle y cola a partir de la secuencia mediante "
      "descriptores del modelo de lenguaje de proteínas ESM, y un constructor "
      "ensambla el nudo imponiendo las restricciones geométricas del rotaxano, con "
      "minimización posterior en campo de fuerzas de Amber. De este modo la "
      "topología es una restricción del método y no un resultado que haya que "
      "esperar que el predictor acierte. LassoPred se ejecutó en local sobre la "
      "secuencia del núcleo de cada candidato priorizado, en las dos direcciones de "
      "plegado posibles (right y left), obteniéndose hasta tres topologías "
      "alternativas por ejecución, ordenadas por la longitud de bucle predicha. La "
      "construcción geométrica se realizó con PyMOL v3.1.0 (Schrödinger, LLC) y la "
      "minimización con AmberTools v26.0 (tleap, cpptraj v7.6.2 y sander). Se "
      "comprobó previamente que cada núcleo cumple los requisitos del método: al "
      "menos 12 residuos, únicamente aminoácidos estándar, un aspartato o glutamato "
      "en las posiciones 7 a 9 y un mínimo de 5 residuos tras la posición del "
      "enlace isopeptídico."),
("P", "La ejecución de LassoPred requirió dos intervenciones sobre el protocolo "
      "distribuido por sus autores, que se declaran aquí porque afectan a la "
      "geometría de los modelos obtenidos. La primera es el cierre efectivo del "
      "macrolactamo. LassoPred declara el enlace isopeptídico en tleap aunque los "
      "dos átomos se encuentren a unos 7,5 Å, y delega el cierre en tres "
      "minimizaciones sucesivas de restricción decreciente definidas en su propia "
      "distribución: la primera sujeta el péptido completo y relaja únicamente el "
      "disolvente, la segunda libera cadenas laterales y esqueleto salvo los "
      "carbonos α, y la tercera se ejecuta sin restricciones y es la que cierra el "
      "anillo. En la versión empleada, las llamadas de dinámica molecular de su "
      "función de producción están desactivadas en el código porque se escribieron "
      "para su ejecución en GPU, de modo que de forma predeterminada solo se "
      "completa la primera minimización y los modelos se entregan con el enlace "
      "isopeptídico entre 1,5 y 2,6 Å, es decir con el anillo sin cerrar. Mediante "
      "un script propio se ejecutaron las tres etapas con sander, empleando los "
      "mismos ficheros de entrada, el mismo campo de fuerzas y sin modificar ningún "
      "parámetro ni umbral; la distancia del enlace pasó de 2,105 Å en el modelo "
      "entregado a 1,639 Å tras la primera etapa, 1,355 Å tras la segunda y 1,334 Å "
      "tras la tercera, valor propio de un enlace amida. La segunda intervención es "
      "de ejecución y no afecta al cálculo: LassoPred invoca pmemd.MPI, que es "
      "software comercial no disponible en este servidor, de modo que se interpuso "
      "un envoltorio que redirige esas llamadas a sander en serie y filtra los "
      "argumentos que este no reconoce. Ambas modificaciones, y la medida de su "
      "efecto, forman parte del material depositado junto al código."),

("H", "Validación geométrica de la topología de nudo de lazo"),
("P", "Ningún modelo se dio por válido sin una comprobación geométrica "
      "independiente, cuyos criterios se fijaron antes de obtener los modelos. "
      "Mediante un script propio se evaluó, para cada estructura: la distancia "
      "entre el nitrógeno α del extremo N-terminal y el carbono carboxílico de la "
      "cadena lateral del residuo de cierre, que debe corresponder a un enlace "
      "amida real (1,2–1,5 Å); el enhebrado efectivo de la cola, comprobando si "
      "algún segmento Cα(i)–Cα(i+1) de la cola atraviesa el plano del macrolactamo "
      "—ajustado por mínimos cuadrados sobre los Cα del anillo— y si el punto de "
      "cruce queda dentro del polígono del anillo, de forma que un lassopéptido "
      "auténtico presenta un número impar de cruces interiores, mientras que la "
      "ausencia de cruces indica un péptido ramificado sin nudo; la presencia de "
      "tapones estéricos, definidos como residuos voluminosos de la cola situados a "
      "menos de 8 Å del centro del anillo, contabilizados por separado a cada lado "
      "de su plano y exigiendo al menos uno en total —criterio deliberadamente menos "
      "estricto que exigir tapón a ambos lados, que resultaría excesivo para modelos "
      "predichos, y que se declara así porque condiciona qué modelos se aceptan—; los "
      "puentes disulfuro, identificados como pares de azufres γ a 1,9–2,2 Å, que "
      "permiten asignar la clase estructural (la clase II carece de ellos, mientras "
      "que las clases I, III y IV los presentan en posiciones distintas). No se "
      "empleó ninguna medida de confianza del predictor porque LassoPred no la "
      "proporciona: a diferencia de los modelos de AlphaFold, sus coordenadas no "
      "llevan pLDDT y la minimización en Amber deja el factor B a cero, de modo que "
      "la fiabilidad de cada modelo se juzga únicamente por los criterios "
      "geométricos anteriores. Los modelos se compararon además con la estructura "
      "experimental de la microcina J25 (PDB 6N60, cadena del péptido), el "
      "lassopéptido de clase II resuelto que sirve de control, mediante TM-align "
      "v20240303 (Zhang y Skolnick, 2005), tomando el TM-score normalizado por la "
      "longitud de la referencia. Este valor se reporta por transparencia, pero no "
      "se utiliza como criterio: el TM-score se diseñó para dominios proteicos y su "
      "umbral habitual de 0,5 no es aplicable a cadenas de veinte a veinticinco "
      "residuos, en las que el factor de normalización d0 desciende hasta valores "
      "próximos a 0,5 Å. Solo se aceptaron los modelos que cumplían simultáneamente "
      "el cierre del anillo, el enhebrado de la cola y la presencia de al menos un "
      "tapón estérico; en caso de que ningún modelo los cumpliera, se declara así "
      "como limitación en lugar de aceptar un modelo no representativo."),

("H", "Propiedades fisicoquímicas, de superficie y estabilidad conformacional"),
("P", "Del modelo aceptado se calcularon, a partir de la secuencia, la masa "
      "molecular, el punto isoeléctrico teórico, la carga neta a pH 7,4, el índice "
      "de inestabilidad, el GRAVY, la composición por tipo de residuo y el momento "
      "hidrofóbico, empleando los módulos de análisis de proteínas de Biopython "
      "v1.88 (Cock et al., 2009) y la escala de Kyte-Doolittle. Sobre la estructura "
      "se determinó la superficie accesible al disolvente total y por residuo con el "
      "algoritmo de Shrake-Rupley, de lo que se derivó la proporción de superficie "
      "hidrofóbica, polar y cargada, así como la identidad de los residuos "
      "expuestos del anillo y del bucle, que según la bibliografía forman la mayor "
      "parte de la interfaz con la diana y permiten por tanto interpretar el "
      "acoplamiento en términos mecanísticos. Como descriptores de la estabilidad "
      "del enhebrado se calcularon el radio de giro y su cociente con el esperado "
      "para una cadena desplegada de la misma longitud, el número de contactos "
      "entre la cola y el anillo a menos de 8 Å y el número de puentes de hidrógeno "
      "intramoleculares. No se realizaron simulaciones de dinámica molecular, de "
      "modo que la estabilidad se valora mediante estos descriptores geométricos y "
      "la concordancia entre modelos independientes; esta limitación se declara "
      "explícitamente."),

("H", "Acoplamiento molecular con la ARN polimerasa bacteriana"),
("P", "Como diana se seleccionó la ARN polimerasa bacteriana, por ser el blanco "
      "descrito para los lassopéptidos antimicrobianos de referencia microcina J25 "
      "y capistruina (Knappe et al., 2008; Braffman et al., 2019). Se partió de la "
      "estructura experimental del complejo entre la microcina J25 y la ARN "
      "polimerasa de Escherichia coli (código PDB 6N60), de la que se separaron, "
      "mediante un script propio, las cadenas del enzima y el péptido de "
      "referencia, eliminando aguas y ligandos cristalográficos no relevantes y "
      "conservando los iones Zn y Mg por formar parte del sitio activo. Los "
      "residuos de la interfaz no se fijaron por conjetura: se derivaron de la "
      "propia estructura experimental, tomando como activos los residuos del enzima "
      "situados a menos de 5 Å del péptido y como pasivos los de la segunda capa, a "
      "menos de 9 Å. El acoplamiento se realizó con HADDOCK 2.4 (van Zundert et "
      "al., 2016) en modalidad proteína-proteína, empleando como residuos activos "
      "del ligando los expuestos del anillo y del bucle identificados en el "
      "apartado anterior."),
("H", "Preparación de las estructuras para el acoplamiento"),
("P", "Las estructuras no se subieron tal como salieron de los pasos "
      "anteriores, porque la topología de HADDOCK 2.4 impone restricciones de "
      "formato que, incumplidas, provocan el rechazo del envío. Del receptor se "
      "conservaron únicamente las subunidades con algún átomo a menos de 5 Å del "
      "péptido de referencia en el cristal —en 6N60 resultaron ser β y β′, "
      "mientras que las subunidades α, ω y σ y las dos hebras de ADN no aportan "
      "ningún residuo a la interfaz—, se les aplicó un desplazamiento para "
      "eliminar el solapamiento de numeración entre cadenas, que HADDOCK rechaza, "
      "y se fundieron en una sola cadena para que el enzima se trate como un único "
      "cuerpo rígido y su arquitectura del canal no pueda disociarse durante el "
      "acoplamiento. Se conservó una tabla de equivalencias con la numeración "
      "original del PDB publicado, que es la que se cita en los resultados. Los "
      "iones se filtraron por distancia a la interfaz: se conservó el ion Mg2+ "
      "del sitio activo, situado a 5,9 Å, y se descartaron los dos iones Zn2+, "
      "a 36,6 y 65,2 Å, por quedar fuera de la región acoplada. El ion "
      "conservado se escribió como registro HETATM con la carga incorporada al "
      "nombre del átomo y del residuo, formato que exige el programa. La "
      "preparación del receptor es determinista: al repetirla reproduce el "
      "mismo fichero átomo por átomo."),
("P", "De los ligandos se eliminaron los hidrógenos procedentes de la "
      "minimización, ya que HADDOCK los reconstruye con su propio campo de "
      "fuerzas, y se tradujeron los nombres de residuo no estándar. Esta "
      "traducción fue necesaria por dos motivos independientes. El primero es que "
      "LassoPred nombra con un código propio el residuo que forma el "
      "macrolactama, al que le falta el oxígeno sustituido por el nitrógeno del "
      "residuo 1 al cerrarse el anillo. El segundo es que el campo de fuerzas de "
      "Amber empleado en la minimización no escribe los nombres canónicos, sino "
      "que codifica el estado de protonación en el propio nombre del residuo: la "
      "histidina neutra con el protón sobre NE2 se escribe HIE en lugar de HIS, y "
      "existen variantes equivalentes para la histidina protonada en ND1 o "
      "doblemente protonada, para la cisteína en puente disulfuro y para los "
      "ácidos y bases neutralizados. Ninguno de esos nombres figura en la "
      "topología de HADDOCK, que los interpreta como residuos desconocidos y "
      "aborta la lectura del fichero. Se tradujeron todos al nombre canónico y, "
      "puesto que el programa regenera la protonación según su propio campo de "
      "fuerzas y esa información se pierde al convertir el fichero, se dejó "
      "registrado en una tabla auxiliar qué estado traía cada residuo afectado."),
("P", "La limitación que no puede resolverse en esta preparación, y que se "
      "declara explícitamente, es que el protocolo de ciclación de HADDOCK 2.4 "
      "solo admite enlaces peptídicos cabeza-cola y puentes disulfuro: un "
      "macrolactama entre el nitrógeno del residuo 1 y la cadena lateral de un "
      "residuo interno no puede definirse como enlace covalente, de modo que el "
      "péptido entra en la topología como una cadena lineal que mantiene la "
      "conformación de lazo. Para que el anillo no se abriera durante la "
      "refinación se generó, para cada modelo, un fichero de restricciones "
      "inequívocas que fija la distancia del enlace isopeptídico al valor medido "
      "en el modelo minimizado, y no se declaró ningún segmento flexible en el "
      "ligando. El cierre del anillo se verifica después sobre las poses "
      "obtenidas: si se abre, el resultado no es interpretable. Como la "
      "microcina J25 del control positivo es también un lassopéptido y su "
      "macrolactama presenta la misma limitación, recibió idéntico tratamiento, "
      "ya que un control sin restricción no validaría el protocolo aplicado a los "
      "candidatos."),
("P", "Dado que el acoplamiento es el único paso que se ejecuta manualmente en un "
      "servidor web, y que este valida el formato después de la subida y se "
      "detiene en el primer error, se incorporó al flujo una comprobación previa "
      "que revisa en local todas las entradas de las ejecuciones previstas y reproduce "
      "los criterios de aceptación del programa: nombres de residuo ajenos a la "
      "topología, ausencia de identificador de cadena, solapamiento de numeración, "
      "átomos duplicados, confórmeros alternativos y códigos de inserción. La "
      "comprobación verifica además que cada átomo citado en los ficheros de "
      "restricciones exista realmente en el ligando correspondiente, porque una "
      "restricción sobre un átomo inexistente no produce ningún error de lectura: "
      "se descarta en silencio y el anillo queda sin sujeción. Si alguna entrada "
      "no pasa la comprobación, el paso falla y no llega a escribirse el protocolo "
      "de ejecución."),

("P", "El diseño incluyó deliberadamente dos controles. Como control positivo se "
      "volvió a acoplar la microcina J25 sobre la misma diana partiendo de "
      "estructuras separadas, y se comprobó si el protocolo recupera la pose "
      "cristalográfica; sin esta comprobación una puntuación de HADDOCK no es "
      "interpretable. Como control negativo se empleó el mismo péptido con la "
      "macrolactama abierta, obtenido a partir de las coordenadas del modelo "
      "aceptado renombrando el residuo de cierre a su equivalente estándar, "
      "omitiendo la declaración del enlace isopeptídico y aplicando la misma "
      "cadena de minimizaciones, de modo que lo único que cambia respecto al "
      "candidato es el enlace covalente. Los tres controles se sometieron a la "
      "misma validación geométrica que los modelos, lo que acota de forma "
      "importante qué miden: el enlace se abre efectivamente, pasando de "
      "aproximadamente 1,34 Å a entre 3,18 y 3,42 Å, pero la cola permanece "
      "enhebrada en los tres, porque la minimización es local y no despliega el "
      "péptido. En consecuencia el control negativo mide la pérdida del cierre "
      "covalente del macrolactamo y no la pérdida de la topología de lazo, y así "
      "se interpreta: una diferencia de puntuación frente a este control permite "
      "atribuir un efecto al enlace covalente, pero no al enhebrado, que sigue "
      "presente en ambas estructuras. Todas las ejecuciones —el control positivo, los modelos aceptados "
      "de los candidatos priorizados y un control negativo lineal por candidato— "
      "se realizaron con parámetros idénticos, ya que un parámetro que cambie "
      "entre ejecuciones invalida la comparación. En total se prepararon 22 ejecuciones "
      "de acoplamiento: los 18 modelos que superaron la validación topológica —los "
      "tres candidatos en las dos direcciones de plegado y con las tres soluciones de "
      "enhebrado de cada una—, el control positivo y tres controles negativos "
      "lineales, uno por candidato. El análisis de los complejos obtenidos se realizó "
      "con un script propio que extrae las puntuaciones y el tamaño de los "
      "agrupamientos, identifica los residuos del receptor a menos de 4 Å del "
      "péptido y los clasifica por tipo de interacción, y cuantifica la fracción de "
      "contactos nativos recuperados respecto a la interfaz experimental, métrica "
      "estándar en la evaluación de complejos (Lensink et al., 2007). La puntuación "
      "de HADDOCK no se interpreta como una energía libre de unión ni como una "
      "afinidad, sino de forma comparativa entre las tres ejecuciones."),

("H", "Herramientas computacionales y disponibilidad del código"),
("P", "Las herramientas empleadas, con sus versiones, fueron: "
      "ncbi-genome-download v0.3.3, CheckM2 v1.1.0, skani v0.4.0, Prokka v1.15.6, "
      "Prodigal v2.6.3, anvi'o v9, DIAMOND v2.1.12, GToTree v1.8.18, "
      "IQ-TREE v3.1.2, antiSMASH v8.0.4, HMMER v3.4, MIBiG v4.0, "
      "BiG-SCAPE v2.0.3, BiG-SLiCE v2.0.2, DeepBGC v0.1.23, RREFinder (perfiles "
      "RREFam v4 y RRE_v7), RODEO 2, LassoPred v1.0, AmberTools v26.0 (tleap, "
      "cpptraj v7.6.2 y sander), PyMOL v3.1.0, TM-align v20240303, Biopython v1.88, "
      "HADDOCK 2.4 y matplotlib v3.11.1 "
      "para la generación de figuras. Cada herramienta se ejecutó en un entorno "
      "aislado gestionado con micromamba, y los entornos se exportaron junto con el "
      "código. Los scripts del análisis, las tablas de resultados, las figuras, la "
      "tabla de versiones de software, las sumas de comprobación de los datos de "
      "entrada y la lista de números de acceso analizados se recogen en el "
      "repositorio del trabajo."),
]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--entrada", required=True)
    ap.add_argument("--salida", required=True)
    ap.add_argument("--inicio", default="Materiales y métodos",
                    help="texto del encabezado donde empieza el capitulo")
    ap.add_argument("--fin", default="Resultados",
                    help="texto del encabezado del capitulo siguiente")
    ap.add_argument("--cifras", action="store_true",
                    help="sustituye los marcadores [PENDIENTE: ...] por las "
                         "cifras reales calculadas a partir de las tablas del flujo")
    ap.add_argument("--proyecto", default="/mnt/das2/TFM")
    args = ap.parse_args()

    # Con --cifras se reutiliza la funcion que ya calcula los datos para el
    # informe de seguimiento, de modo que ambos documentos citan exactamente las
    # mismas cifras y no puede haber discrepancias entre ellos.
    texto_final = list(METODOLOGIA)
    if args.cifras:
        import importlib.util
        ruta21 = os.path.join(os.path.dirname(os.path.dirname(
            os.path.abspath(__file__))), "21_informe_seguimiento.py")
        spec = importlib.util.spec_from_file_location("inf21", ruta21)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        c = mod.recopilar(args.proyecto)
        reemplazos = {
            "[PENDIENTE: n de ensamblados listados]": "n_disponibles_ncbi",
            "[PENDIENTE: n de ensamblados únicos]": "n_descargados",
            "[PENDIENTE: n final]": "n_final",
        }
        nuevos, hechos = [], 0
        for tipo, t in texto_final:
            for marcador, clave in reemplazos.items():
                if marcador in t and clave in c:
                    t = t.replace(marcador, str(c[clave][0])); hechos += 1
            nuevos.append((tipo, t))
        texto_final = nuevos
        print(f"[INFO] {hechos} marcadores sustituidos por cifras reales")

    try:
        from docx import Document
    except ImportError:
        sys.exit("[ERROR] falta python-docx (pip install python-docx)")

    if not os.path.exists(args.entrada):
        sys.exit(f"[ERROR] no encuentro {args.entrada}")

    doc = Document(args.entrada)
    cuerpo = doc.element.body

    # Se localizan los encabezados de inicio y fin entre los parrafos del cuerpo
    idx_inicio = idx_fin = None
    for p in doc.paragraphs:
        t = p.text.strip()
        if idx_inicio is None and t == args.inicio:
            idx_inicio = list(cuerpo).index(p._p)
        elif idx_inicio is not None and t == args.fin and idx_fin is None:
            idx_fin = list(cuerpo).index(p._p)
    if idx_inicio is None or idx_fin is None:
        sys.exit(f"[ERROR] no localizo los encabezados '{args.inicio}' / '{args.fin}'")

    hijos = list(cuerpo)
    a_borrar = hijos[idx_inicio + 1:idx_fin]
    print(f"[INFO] capitulo localizado: {len(a_borrar)} elementos del cuerpo "
          f"(parrafos, tablas y figuras) se sustituyen")

    # Se guarda la referencia al encabezado para insertar el texto justo despues
    encabezado = hijos[idx_inicio]
    for el in a_borrar:
        cuerpo.remove(el)

    # Estilos: se usan los que ya emplea el documento, para no introducir
    # formatos nuevos. Si no existieran, se cae a los nombres estandar.
    estilos = {s.name for s in doc.styles}
    est_h = "Heading 3" if "Heading 3" in estilos else "Heading 2"
    est_p = "Body Text" if "Body Text" in estilos else "Normal"

    anterior = encabezado
    for tipo, texto in texto_final:
        p = doc.add_paragraph(texto, style=est_h if tipo == "H" else est_p)
        anterior.addnext(p._p)       # se encadena en orden tras el anterior
        anterior = p._p

    os.makedirs(os.path.dirname(args.salida) or ".", exist_ok=True)
    doc.save(args.salida)

    n_h = sum(1 for t, _ in texto_final if t == "H")
    n_p = sum(1 for t, _ in texto_final if t == "P")
    palabras = sum(len(t.split()) for _, t in texto_final)
    print(f"[OK] metodologia escrita: {n_h} subapartados, {n_p} parrafos, "
          f"{palabras} palabras")
    print(f"[OK] documento -> {args.salida}")
    print(f"[INFO] el original NO se ha modificado: {args.entrada}")
    print("[AVISO] revisar los marcadores [PENDIENTE: ...], que se completan al "
          "cerrar el analisis")


if __name__ == "__main__":
    main()
