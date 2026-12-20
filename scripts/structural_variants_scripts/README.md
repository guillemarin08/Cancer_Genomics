# Structural variants and copy number of the tongue tumor AD2881

Somatic structural variants (SVs) and allele-specific copy number were called in the whole-genome sequencing data of the primary tongue squamous cell carcinoma `AD2881` against the matched normal tongue tissue `AD2882` (ENA `ERP147586`, patient with a clinically early-stage T2N0M0 tumor). The same tumor was analysed for point mutations in the group part of the project (VEP annotation and prioritization, mutational signatures); those results are referred to in the discussion.

## Data and reference

| Item | Value |
|---|---|
| Tumor BAM | `/data/courses/cancergenomics/2026/bam/AD2881.recal.bam` (BWA-MEM, MarkDuplicates, BQSR) |
| Normal BAM | `/data/courses/cancergenomics/2026/bam/AD2882.recal.bam` |
| Reference | GRCh38, `Homo_sapiens_assembly38.fasta` (GATK bundle, 3366 contigs incl. alt/decoy/HLA) |
| SNP pileup for FACETS | `/data/courses/cancergenomics/2026/facets/AD2881__AD2882.snp_pileup.gz` |
| Read length / insert size | 150 bp; median insert 252 bp (tumor), 248 bp (normal) |
| Sex (DELLY read depth chrX/autosomes) | male in both samples (0.49 / 0.48) |

All tools ran from the course Apptainer containers on the IBU cluster: DELLY 2.8.2, Manta 1.6.0, Ensembl VEP 116, wally 0.9.2, facets-suite (FACETS 0.6.0). R 4.3.2 (data.table, ggplot2) for the comparison step.

## Workflow

Run the scripts in this folder in order with `sbatch` (create `logs/structural_variants/` first). DELLY, Manta and FACETS are independent and can run in parallel; 03 needs 01 and 02, 04 needs 03, 05 needs 04.

| Script | What it does |
|---|---|
| [`00_inspect_inputs.sh`](00_inspect_inputs.sh) | BAM headers (read groups, chromosome names), reference, help of each container |
| [`01_delly_somatic_SV.sh`](01_delly_somatic_SV.sh) | `delly sr` on tumor + normal (hg38 exclude list of the DELLY authors), then `delly filter -f somatic -p` with a tumor/control sample file |
| [`02_manta_somatic_SV.sh`](02_manta_somatic_SV.sh) | `configManta.py` + `runWorkflow.py` (tumor/normal, whole genome); keeps PASS calls of `somaticSV.vcf.gz`; resumes an interrupted run |
| [`03_VEP_annotation_SV.sh`](03_VEP_annotation_SV.sh) | genes overlapped by each PASS SV (VEP 116, offline cache, `--max_sv_size 300000000`) |
| [`04_compare_SV_callers.sh`](04_compare_SV_callers.sh) / [`.R`](04_compare_SV_callers.R) | one row per SV event, overlap between callers, known cancer genes (OncoKB list of the course), summary plots, regions for wally |
| [`05_wally_plots.sh`](05_wally_plots.sh) | read-level plot of every PASS SV, tumor above normal, paired-end view with clipped and supplementary reads |
| [`06_facets_CNV.sh`](06_facets_CNV.sh) | FACETS, two-pass (purity cval 1000, cval 500), hg38, full output (QC, arm and gene level) |
| [`06b_facets_CNV_autosomes.sh`](06b_facets_CNV_autosomes.sh) | same as 06 after removing chrX/chrY from the pileup (male sample, see below) |
| [`07_clonality_CCF.sh`](07_clonality_CCF.sh) / [`.R`](07_clonality_CCF.R) | optional bonus step: cancer cell fraction of every somatic SNV and clustering into clones (binomial mixture) |

Two SVs were considered the same event when they lie on the same chromosomes and both breakpoints are within 500 bp. The SV type is not required to match, because Manta 1.6 reports inversions as pairs of breakends (BND) where DELLY reports `INV`. Manta writes both mates of a breakend, so mates were merged into one event.

## Results

### Somatic SV calls

| | DELLY | Manta |
|---|---|---|
| All calls | 75,383 (tumor + normal genotyped) | 82 somatic candidates |
| Somatic PASS records | 7 | 17 |
| Somatic PASS events | 7: 4 DEL, 2 INV, 1 translocation | 10: 5 translocations, 2 intra-chromosomal BND, 2 DUP, 1 DEL |
| Shared with the other caller | 1 | 1 |
| Run time (6 cores) | 5.5 h | about 6 h + 53 min (resumed after the time limit) |

Only one event was called by both tools: a 126 kb inversion on chr1 (DELLY chr1:25,283,643–25,409,778; Manta breakends 17 bp and 71 bp away). The summary plots are in `output/structural_variants/04_comparison/plots/`.

![SV types by caller](../../docs/structural_variants/01_sv_types_by_caller.png)

### Visual review with wally

Every PASS SV was plotted (`output/structural_variants/05_wally/`). In the paired-end view wally colours discordant pairs by orientation: teal and blue for inversion-type pairs, red for deletion-type, green for duplication-type, and pink/orange/light orange/lilac for inter-chromosomal pairs. Each SV was judged on three things: clustered discordant pairs or clipped reads ending at the breakpoint, whether this signal is absent in the normal, and whether the region is repetitive (many mismatch columns, very high or missing coverage).

| SV | Event | Caller | What the reads show | Call |
|---|---|---|---|---|
| SV01 | INV chr1:25.28–25.41 Mb (RHD/RHCE) | both | inversion-type pairs at both ends in the tumor only | likely somatic |
| SV06 | DEL chr1:227.89–227.99 Mb, 96 kb (WNT9A) | DELLY | deletion-type pairs at both ends in the tumor, none in the normal | likely somatic |
| SV04 | TRA chr1:30.68 Mb – chr9:129.51 Mb | Manta | inter-chromosomal pairs and stacked clipped reads on both sides in the tumor; single scattered pairs in the normal | likely somatic |
| SV11 | TRA chr8:49.04 Mb – chr12:16.75 Mb | Manta | small cluster of pairs on chr8 in the tumor only; some background pairs on chr12 in both samples | plausible |
| SV15 | DEL chr18:75.86 Mb, 326 bp | DELLY | coverage gap and split reads joining both ends in the tumor; a few clipped reads in the normal | probable, germline not excluded |
| SV09 | TRA chr3:87.56 Mb – chr19:4.51 Mb | Manta | 2–3 pairs in the tumor, 1 in the normal | weak |
| SV07 | DEL chr2:117.98 Mb, 112 bp | DELLY | few clipped reads; deletion-type pair also in the normal | weak |
| SV02 | DEL chr2:60.56 Mb, 55 bp (BCL11A) | Manta | same clipped reads and pairs in tumor and normal | doubtful |
| SV08 | DUP chr2:240.04 Mb, 54 bp | Manta | clipped reads stacked at the same positions in the normal | doubtful |
| SV03 | INV chr9:83.89–85.84 Mb (NTRK2) | DELLY | clean left breakpoint, but the right one has the same signal in the normal, in a repetitive region | doubtful |
| SV14 | DEL chr9:109.52 Mb, 641 bp | DELLY | nearly identical cluster of pairs and split reads in the normal | germline or artefact |
| SV10 | TRA chr7:92.55 Mb – chr16:64.16 Mb | Manta | large clusters of inter-chromosomal pairs in both samples | germline or artefact |
| SV13 | BND chr9:65.29–65.74 Mb | Manta | pericentromeric segmental duplications, pairs in both samples | artefact |
| SV12 | TRA chr9:42 kb – `chr12_GL877875v1_alt` | Manta | breakend on an alternative contig, subtelomeric partner | mapping artefact |
| SV16 | TRA chr21:10.45 Mb – chr22:10.75 Mb | DELLY | acrocentric short arms, coverage above 200x, pairs in both samples | artefact |

Five of the sixteen candidates hold up when the reads are inspected. None of them clearly disrupts a known driver gene.

SV01, the inversion found by both callers (tumor top, normal bottom):

![SV01](../../docs/structural_variants/SV01_INV.png)

SV06, 96 kb deletion called by DELLY, with deletion-type pairs only in the tumor:

![SV06](../../docs/structural_variants/SV06_DEL.png)

SV10, an example of a call with the same signal in the normal:

![SV10](../../docs/structural_variants/SV10_TRAinterchr.png)

### Copy number, purity and ploidy (FACETS)

| | Purity pass (cval 1000) | High-sensitivity pass (cval 500) |
|---|---|---|
| Purity | 0.30 | 0.30 |
| Ploidy | 2.14 | 2.14 |
| dipLogR | −0.03 | −0.03 |
| Genome doubled | no | no |
| Fraction of genome altered | 0.21 | 0.21 |
| Fraction LOH | 4.4·10⁻⁵ | 2.7·10⁻⁴ |
| LST / NtAI / HRD-LOH | 3 / 5 / 0 | 3 / 7 / 0 |

The tumor is near-diploid and has a low tumor cell content. The altered genome consists almost only of single-copy gains (total copy number 3, minor allele 1); there is practically no LOH, no homozygous deletion on the autosomes, and the genomic scar scores give no sign of homologous recombination deficiency.

![FACETS](../../docs/structural_variants/AD2881__AD2882_hisens.png)

Genes of interest (gene-level output; `cf` = fraction of all cells carrying the change):

| Region | Genes | Total / minor copies | cf | State |
|---|---|---|---|---|
| 3q26–q29 | PIK3CA, SOX2, TP63 | 3 / 1 | 0.19 | gain |
| 5p | TERT | 3 / 1 | 0.19 | gain |
| 8q | MYC | 3 / 1 | 0.18 | gain |
| 9q | NOTCH1 | 3 / 1 | 0.14 | gain |
| 11q13 | CCND1, FADD | 3 / 1 | 0.14 | gain |
| 17p | TP53 | 5 / 1 | 0.11 | flagged by FACETS: `unfocal_amp;subclonal_amp` |
| 9p21 | CDKN2A | 2 / 1 | – | diploid, no LOH |
| 7p, 4q | EGFR, FAT1 | 2 / 1 | – | diploid |

The arm-level table reports chrX as a homozygous deletion. This is an artefact: the patient is male, so chrX has one copy in tumor and normal and no heterozygous SNPs; at gene level FACETS gives it total copy number 1, minor copy number 0 and `cf` = 0.30, exactly the purity. To test whether chrX was setting the purity, FACETS was run again on autosomes only (06b). Purity (0.30), ploidy (2.1) and the cellular fractions of all gains were unchanged; only the altered fraction dropped to 0.17 because chrX was no longer counted. The purity estimate is therefore not driven by chrX, but the SNV allele frequencies below suggest it is still too high.

### Tumor heterogeneity and clonality (bonus step)

For every somatic SNV the cancer cell fraction (CCF) was computed from its allele frequency, the FACETS purity and the local copy number, assuming one mutated copy:

CCF = VAF x (p x tcn + 2 x (1 - p)) / (p x m), with p = purity and m = 1.

The SNVs were then clustered with a binomial mixture fitted by EM, the model behind PyClone and sciClone: instead of treating each CCF as a fixed point, the likelihood models the read counts of each site, so a mutation covered by 60 reads weighs more than one covered by 20. The likelihood is conditioned on at least 3 alternative reads, because sites below that threshold cannot be called at all and would otherwise bias low-CCF clusters upwards. The number of clusters was chosen by BIC among one to five.

2,444 autosomal SNVs passed the depth filters (depth >= 20, >= 3 alt reads). BIC clearly selects two clusters (8,784 against 8,986 for one and 8,800 for three):

| Cluster | CCF | SNVs | Share | Median VAF | Median depth |
|---|---|---|---|---|---|
| 1 | 1.46 | 111 | 8 % | 0.243 | 39 |
| 2 | 0.59 | 2,333 | 92 % | 0.111 | 40 |

![CCF clusters](../../docs/structural_variants/02_ccf_clusters.png)

The dominant cluster does not sit at CCF 1, which is where the truncal mutations of a tumor should be. The VAF histogram shows the same thing directly: its mode is at 0.091, not at the 0.15 expected for a clonal heterozygous mutation at purity 0.30.

![VAF histogram](../../docs/structural_variants/01_vaf_histogram.png)

Taking the 1,671 SNVs that lie on diploid segments (tcn 2, lcn 1), where a clonal heterozygous mutation has VAF = p / 2, the mode of the VAF distribution gives a purity of 0.18 and the median 0.22. This is an estimate independent of FACETS, and it agrees with the cellular fractions that FACETS itself assigned to the gains (0.14-0.19).

Driver mutations (95 % intervals from the binomial uncertainty of the VAF):

| Mutation | Depth | VAF | Local tcn | CCF (95 % interval) |
|---|---|---|---|---|
| TP53 p.Arg213Ter | 32 | 0.156 | 5 | 1.51 (0.60-2.99) |
| TERT promoter C228T | 38 | 0.105 | 3 | 0.81 (0.28-1.77) |
| CDKN2A p.Thr18_Ala19del | 53 | 0.170 | 2 | 1.13 (0.58-1.91) |

All three are compatible with being clonal, but the intervals are too wide to exclude a subclonal origin: at this purity and a depth of 30-50 reads, each driver rests on 4 to 9 alternative reads. The TP53 estimate is the least reliable of the three, because it sits on the 17p segment that FACETS flagged as an unfocal, subclonal amplification, so its local copy number is itself uncertain.

## Discussion and critical evaluation

**Copy number and purity.** The gains of 3q (PIK3CA/SOX2/TP63), 5p (TERT), 8q (MYC) and 11q13 (CCND1/FADD) are the regions most often gained in head and neck squamous cell carcinoma. FACETS puts their cellular fractions at 0.14-0.19, below the purity it reports (0.30), which taken at face value would make them subclonal. The SNV data argue instead that the purity is overestimated. The mode of the VAF distribution on diploid segments gives a purity near 0.18-0.22, and with a purity of about 0.20 both observations line up: the gains reach a cellular fraction of 0.19 / 0.20, that is essentially all tumor cells, and the dominant SNV cluster moves from CCF 0.59 to about 0.89. The simplest reading of the sample is therefore one dominant clone carrying both the gains and the bulk of the point mutations, not a tumor in which almost everything is subclonal. The small cluster at CCF 1.46 (2.2 after rescaling) is most likely made of mutations present on two copies, which breaks the one-mutated-copy assumption of the CCF formula.

Two caveats keep this from being a proof. The rescaling assumes that most somatic SNVs of a tumor are truncal, which is usual but not guaranteed, and low-VAF calls in a low-purity sample can also be enriched in artefacts that Mutect2 did not filter. What makes the purity explanation more convincing is that two independent measurements, the cellular fractions of the copy number segments and the allele frequencies of the SNVs, point at the same value.

Two results connect with the point mutations of the group part. The 5p gain adds to the TERT promoter mutation C228T (chr5:1,295,113 G>A) found with VEP. The TP53 stop-gain p.Arg213Ter is not accompanied by LOH of 17p; the only change there is a weak subclonal amplification that FACETS itself flags, so no second hit of TP53 is seen at the copy-number level. CDKN2A is diploid without LOH, so its in-frame deletion is the only hit found in that gene (promoter methylation was not assessed).

**Low purity limits everything.** With 20-30 % tumor cells a clonal heterozygous change is carried by only about 10-15 % of the reads, and subclonal events by fewer. The logR changes are small (the gains barely rise above zero in the top panel of the FACETS plot), single-copy losses and small subclonal events are hard to separate from noise, and the 21 % altered genome is probably a lower bound. The same limit explains why the CCF intervals of the three drivers span almost the whole range, and why the SV callers below find so little.

**SV callers disagree.** DELLY and Manta share one event out of 7 and 10. Both work close to their detection limit at this purity, they use different evidence (DELLY: paired-end and split-read clustering with genotyping of both samples; Manta: local assembly of candidate regions) and different somatic models. Most calls of either tool fall into one of two groups in the read plots: the same signal is present in the normal (SV10, SV14, SV02, SV08), pointing to germline variants or systematic artefacts that passed the somatic filters, or the breakpoints sit in regions that are hard to map (centromeres, acrocentric short arms, subtelomeres, an alternative contig). Part of the discrepancy with the normal comes from mapping quality: the callers ignore low-MAPQ reads that wally (minimum MAPQ 1) still shows. A panel of normals for SVs and an exclude list for Manta (only DELLY used one) would remove much of this noise.

**Choices that affect the result.** The 500 bp matching tolerance is generous for precise calls but small for imprecise ones; it did not change the overlap here (the shared inversion matched within 71 bp). FACETS results depend on the segmentation parameters; the two passes gave the same purity and ploidy, which supports the fit. The wally review is visual and qualitative, so the classification above is a ranking of confidence, not a validation; orthogonal confirmation (PCR across the breakpoints, long reads) would be needed for any SV to be reported clinically.

**Overall.** AD2881 is a near-diploid tumor of low purity (0.30 by FACETS, closer to 0.20 by the SNV allele frequencies) with few somatic SVs and a copy-number profile typical of head and neck squamous cell carcinoma. Once the purity is corrected, the sample looks like a single dominant clone carrying the gains of 3q, 5p, 8q, 9q and 11q together with the bulk of the point mutations. Its biology is better explained by those point mutations (TP53 loss of function, TERT promoter activation, CDKN2A) and by the arm-level gains than by structural rearrangements.

## Main output files

| File | Content |
|---|---|
| `output/structural_variants/01_delly/AD2881_AD2882.delly.somatic.PASS.vcf.gz` | somatic PASS SVs, DELLY |
| `output/structural_variants/02_manta/AD2881_AD2882.manta.somatic.PASS.vcf.gz` | somatic PASS SVs, Manta |
| `output/structural_variants/04_comparison/sv_all_calls.tsv` | one row per SV event with genes, cancer genes and overlap |
| `output/structural_variants/05_wally/SV*.png` | read-level plots |
| `output/structural_variants/06_facets/AD2881__AD2882/` | FACETS summary, QC, segments, arm- and gene-level calls, plots |
| `output/structural_variants/06b_facets_autosomes/AD2881__AD2882_autosomes/` | FACETS on autosomes only |
| `output/structural_variants/07_clonality/` | per-SNV VAF and CCF, cluster table, BIC, driver CCF, plots |