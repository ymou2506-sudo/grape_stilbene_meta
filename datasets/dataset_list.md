# Dataset inventory

Public grapevine stress/elicitor transcriptome studies audited for the meta-analysis.
The machine-readable registry is `datasets/studies.tsv`; run-level sample annotation
is in `config/samplesheet.tsv` (all runs) and `config/samplesheet.clean.tsv`
(samples entering the primary analysis). All RNA-seq data were re-quantified with
Salmon against PN40024.v4 (Ensembl Plants release 60) transcripts augmented with
VCost v4.3 genes missing from that release; microarrays were mapped to the same
VCost v4 gene identifiers.

## Included in the primary meta-analysis (13 studies, 521 samples)

| Study | Accession | Species / genotypes | Tissue | Stress / elicitor | Platform | n | Reference |
|---|---|---|---|---|---|---|---|
| S01 | GSE42312 | *V. vinifera* Monastrell | suspension cells | cyclodextrin + MeJA | microarray (GrapeGen, GPL11004) | 24 | GEO accession |
| S02 | PRJNA1295527 | *V. vinifera* | leaf | powdery mildew | 10x snRNA-seq, pseudo-bulk proxy | 37 | Bonarota et al. 2025, MPMI 38(6) |
| S04 | PRJNA897013 | *Vitis* spp. hybrid panel | leaf | powdery mildew | RNA-seq | 144 | Massonnet et al. 2022, Front Plant Sci 13:1096862 |
| S05 | PRJNA279229 / GSE67191 | *V. vinifera* Central Asian panel | leaf | powdery mildew | RNA-seq | 96 | Amrine et al. 2015, Hortic Res 2:15037 |
| S07 | GSE182149 | *V. vinifera* Kober 5BB / Zitian | leaf | downy mildew | RNA-seq | 18 | Gong et al. 2022, Front Microbiol 13:846504 |
| S08 | GSE206244 | *V. vinifera* N20-020 / N23-018 | leaf | downy mildew | microarray (Agilent, GPL30912) | 24 | Azevedo et al. 2022, Physiol Plant 174:e13771 |
| S09 | PRJNA879269 | *V. vinifera* | leaf discs | downy mildew / oregano essential-oil priming | RNA-seq | 46 | Vigneron et al. 2023, Sci Rep 13:14664 |
| S10 | PRJNA1398830 | *V. vinifera* Moldova / Red Globe | leaf | downy mildew | RNA-seq | 18 | Xun et al. 2026, Front Microbiol 17:1805591 |
| S11 | GSE59436 | *V. vinifera* | berry skin | UV-C | microarray (NimbleGen) | 6 | Suzuki et al. 2015, Plant Physiol 168:47-59 |
| S12 | PRJNA787359 | *V. amurensis* / *V. vinifera* | dormant bud | cold / dormancy | RNA-seq | 12 | Ma et al. 2022, BMC Genomics 23:551 |
| S13 | PRJNA402079 | *V. vinifera* | shoot | cold | RNA-seq | 60 | Londo et al. 2018 |
| S16 | PRJNA607103 | *V. quinquangularis* Shang-24 | leaf | powdery mildew | RNA-seq | 18 | Jiao et al. 2021, Phytopathology 111(11) |
| S17 | PRJNA607105 | *V. pseudoreticulata* Hunan-1 | leaf | powdery mildew | RNA-seq | 18 | Jiao et al. 2021, Phytopathology 111(11) |

RNA-seq: 467 samples from 10 studies; microarray: 54 samples from 3 studies.

## Audited but not part of the primary synthesis

| Study | Accession | Reason |
|---|---|---|
| S03 | PRJCA070161 (NGDC) | single-cell data; no publicly accessible reads at the time of analysis |
| S06 | figshare (Mu et al. 2026, Plant Biotechnol J) | *V. piasezkii* Baishui-40 constitutive-defence time course; analysed separately (Figure 8, Supplementary Methods) |
| S14 | PRJNA187271 | 3'-DGE tag-seq (24-25 bp tags), not quantifiable with the transcript-level pipeline |
| S15 | none | no public accession; cited as literature evidence only |
