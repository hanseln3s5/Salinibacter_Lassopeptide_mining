# Genome mining of *Salinibacter ruber*: prioritization of biosynthetic gene clusters and *in silico* structural modelling of lasso peptides

This repository contains the reproducible workflow of a Master's thesis (MSc in
Bioinformatics and Biostatistics, Universitat Oberta de Catalunya and Unicersitat de Barcelona — Drug Design
and Structural Biology) and of the manuscript derived from it.

**Author:** Hansel Bienvenido López Chevalier · **Supervisor:** José Ramón Blas
Pastor · **Course coordinator:** Anna Garcia-Elias

> Documentation, tables and figure captions are written in English; code comments
> and runtime messages are in Spanish.

---

## 1. Scope

Microorganisms have historically been a fundamental source of therapeutic
molecules, and genome mining has become a central strategy to predict
specialized metabolites without first resorting to cultivation and bioactivity
screening. However, relatively little attention has been paid to halophilic
bacteria, and no systematic survey of biosynthetic gene clusters (BGCs) has been
reported for the genus *Salinibacter*, whose open pangenome and adaptation to
hypersaline environments make it an attractive, and largely unexplored,
candidate.

In this workflow we mined the publicly available genome assemblies of
*Salinibacter ruber*, prioritized their BGCs, and modelled a candidate lasso
peptide and its interaction with a justified molecular target. We analyzed only
public data and ran every step *in silico*, so the whole analysis can be
repeated from the accession numbers listed in `metadata/`.

## 2. What the pipeline does

1. **Genome retrieval and curation.** Assemblies are downloaded with
   `ncbi-genome-download` and screened on assembly statistics (contigs, N50,
   length) and on CheckM2 completeness and contamination. Taxonomic identity is
   verified independently of the NCBI labels with GTDB-Tk and with average
   nucleotide identity (ANI), and near-identical assemblies are dereplicated at
   ≥ 99.9 % ANI. Both decisions matter: a misassigned genome inflates the
   accessory genome, whereas redundant assemblies duplicate the same BGCs and
   bias the rarefaction curve.
2. **Homogeneous annotation and pangenome reconstruction.** All genomes are
   re-annotated with Prokka under identical settings, and the pangenome is built
   with the anvi'o workflow. Pangenome openness is quantified by resampling
   (median and 95 % percentile bands) and by fitting Heaps' law, so that the
   statement "the pangenome is open" is reported as a parameter with a goodness
   of fit rather than as a visual impression.
3. **Core-gene phylogeny.** A maximum-likelihood tree (GToTree, IQ-TREE with
   ModelFinder and 1000 ultrafast bootstrap replicates) places cluster
   distribution in an evolutionary context, which allows us to distinguish
   clusters conserved across the lineage from clusters restricted to a clade.
4. **Biosynthetic gene cluster mining.** BGCs are detected with antiSMASH 8 in
   relaxed mode, since RiPP precursors are short and poorly conserved and are
   systematically missed under strict rules. DeepBGC is run as an orthogonal,
   model-based detection step, which provides cross-validation of the catalogue.
5. **Gene cluster families and novelty.** Clusters are grouped with BiG-SCAPE 2
   at two distance cut-offs, including MIBiG 4.0 references, and are also
   projected onto the BiG-FAM space with BiG-SLiCE. Contig-edge status is carried
   through the entire analysis, because a cluster truncated by a contig boundary
   can be mistaken for chemical novelty.
6. **Transparent prioritization.** Candidates are ranked by a weighted score
   built on eight declared criteria (operon integrity, contig-edge status,
   novelty against MIBiG and against gene cluster families, conservation,
   orthogonal support, product class and core length). A weight-perturbation
   analysis reports how often each candidate remains the top hit, so that the
   choice of candidate does not depend on the particular weights chosen.
7. **Precursor recovery.** Short ORFs are enumerated without the minimum-length
   filter applied by general-purpose gene callers, and are scored on the
   features described for lasso peptide precursors (YxxP motif, Thr at −2,
   Asp/Glu at core positions 7–9). RREFinder and RODEO 2.0 are used as
   independent corroboration.
8. **Structural modelling and topology validation.** Model inputs declare the
   isopeptide bond as a covalent restraint, which is required because structure
   predictors otherwise tend to return the open peptide. Each model is then
   validated geometrically: isopeptide bond length, threading of the tail through
   the macrolactam plane, steric plugs and disulfide bridges. Acceptance
   criteria are declared *a priori*, and models that fail them are reported as
   such instead of being accepted.
9. **Physicochemical and surface characterization** of the accepted model
   (sequence descriptors, solvent-accessible surface area by residue class,
   radius of gyration, tail–ring contacts).
10. **Molecular docking** against bacterial RNA polymerase, with a positive
    control (re-docking of microcin J25 onto the same target to test whether the
    protocol recovers the experimental pose of PDB 6N60) and a negative control
    (the unthreaded, linear peptide). Docking scores are therefore interpreted
    comparatively, and not as binding affinities.

## 3. Repository layout

```
scripts/        pipeline code, numbered in execution order, plus utils/
environments/   exported micromamba environments (YAML)
tables/         result tables (TSV) as cited in the manuscript
figures/        final figures (PNG + SVG + PDF)
metadata/       software versions, SHA-256 checksums, MANIFEST, NCBI accessions
docs/           methodological notes and protocols for the web-server steps
```

## 4. Reproducing the analysis

```bash
# 1. Clone the repository and review the single configuration file
#    (paths, quality thresholds, resources and random seed)
git clone <repository-url> && cd <repository>
$EDITOR scripts/config.sh

# 2. Recreate the software environments (one per tool)
for y in environments/*.yml; do micromamba create -y -f "$y"; done

# 3. Run the pipeline inside a detached screen session
bash scripts/run_all.sh
bash scripts/run_all.sh --estado     # report the current step
screen -r tfm_sruber                 # follow it live (Ctrl-A, D to detach)
```

Individual steps and partial reruns:

```bash
bash scripts/01_descarga_genomas.sh --dry-run-only   # inventory, no download
bash scripts/run_all.sh --desde 08 --hasta 12        # resume a given range
```

Three steps run on external web servers (RODEO 2.0, AlphaFold3 and HADDOCK 2.4)
and are deliberately not automated. The pipeline writes every input file and a
step-by-step protocol, pauses with an explicit notice, and resumes as soon as the
downloaded results are placed in the indicated folder.

| Step | Server | Generated protocol |
|---|---|---|
| Precursor validation | RODEO 2.0 | `docs/COMO_EJECUTAR_RODEO.md` |
| Structure prediction | AlphaFold3 / ColabFold | `docs/PROTOCOLO_MODELADO.md` |
| Molecular docking | HADDOCK 2.4 | `docs/PROTOCOLO_HADDOCK.md` |

## 5. Reproducibility

Overall, we aimed at an analysis that a third party can repeat and audit:

* a single configuration file (`scripts/config.sh`) holds all paths, thresholds,
  resources and a fixed random seed, so that every stochastic step is repeatable;
* software environments are exported and tool versions are tabulated;
* SHA-256 checksums are provided for input genomes and for result tables;
* `metadata/accesiones_ncbi.txt` lists the exact accessions analysed;
* every step is idempotent, hence re-running the pipeline never repeats finished
  work and interrupted runs can be resumed safely;
* filtering and prioritization decisions are logged together with their reason:
  the repository contains tables of discarded genomes and clusters, and not only
  of retained ones.

## 6. Data availability

Genome assemblies were retrieved from the NCBI RefSeq and GenBank sections; their
accession numbers are listed in `metadata/accesiones_ncbi.txt`. No sequence data
are redistributed here, since they are retrieved by
`scripts/01_descarga_genomas.sh`.

## 7. Limitations

Our approach is entirely computational. Therefore, the predicted cluster, the
modelled topology and the docking poses constitute testable hypotheses rather
than demonstrated activities, and they would require heterologous expression and
structural or functional assays to be confirmed. Likewise, the results refer to
the genome assemblies currently deposited for *S. ruber* and may not be
extrapolated to the genus as a whole.

## 8. Citation

See `CITATION.cff`.

## 9. License

Code is released under the MIT License (see `LICENSE`). The thesis manuscript
itself is licensed under Creative Commons BY-NC-ND 3.0 Spain.
