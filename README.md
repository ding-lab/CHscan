# CHscan v1.1

**CHscan** is a Perl pipeline for detecting **clonal hematopoiesis (CH) mutations** from normal/blood BAM files.
It runs on **Compute1 (LSF)** and wraps two existing pipelines:

- [somaticwrapper](https://github.com/ding-lab/somaticwrapper) (branch `tonly.v3.1`): tumor-only Mutect2 calling
- [rcwrapper](https://github.com/ding-lab/rcwrapper) (branch `v1.3`): bam-readcount at known CH hotspot positions

Contact: Song Cao (scao@wustl.edu)

---

## Overview

Starting from a table of BAM files, CHscan:

1. Selects the normal/blood BAMs and links them into the run folder, one subfolder per patient.
2. Runs Mutect2 in tumor-only mode (somaticwrapper) to produce a merged MAF with read counts.
3. Keeps non-silent mutations in CH genes and adds the VAF.
4. Links the same BAMs for readcount and copies the CH hotspot list into each patient folder.
5. Runs bam-readcount on the hotspot positions (rcwrapper).
6. Keeps hotspots that pass the VAF and variant-read cutoffs, and merges them with the CH mutations of step 3 into one table.

---

## Pipeline steps

| Step | Description |
|------|-------------|
| **0** | Submit all steps with dependencies |
| **1** | Set up the run folder for Mutect2 (link BAMs as `<rdir>/<patient>/<patient>.remDup.bam`) |
| **2** | Run somaticwrapper tumor-only pipeline (Mutect2 -> `maf.rc`) |
| **3** | Filter the MAF for CH genes, remove silent mutations, add VAF |
| **4** | Set up the run folder for hotspots (link BAMs as `<patient>.N.bam`, copy hotspot vcf as `<patient>.rc.vcf`) |
| **5** | Run rcwrapper (bam-readcount of CH hotspots) |
| **6** | Filter the hotspot readcount summary by VAF and variant reads, and merge the result with the CH mutations of step 3 |

In step 0, the CH MAF filter (step 3) waits for the somaticwrapper report job, and the
hotspot filter and merge (step 6) waits for the rcwrapper report job and for step 3.
When step 6 is run on its own, the CH mutation table of step 3 must already exist.

---

## Requirements

- Compute1 with LSF and docker images `scao/dailybox` and `ensemblorg/ensembl-vep:release_102.0`
- A clone of somaticwrapper checked out on `tonly.v3.1` and a clone of rcwrapper checked out on `v1.3`.
  CHscan checks the branches and stops if they differ; it never switches a branch itself,
  because queued jobs call the helper scripts in those folders at run time.
- `LSF_DOCKER_VOLUMES` must include the storage of the BAMs, the references, the run folder and the three git folders.

---

## Input

### BAM table (`--bam`)

Tab-delimited, no header (or a header starting with `Patient_ID`):

| Column | Content |
|--------|---------|
| 1 | Patient ID (used as the sample folder name; must not contain `.`) |
| 2 | Sample name |
| 3 | (not used) |
| 4 | Tissue type, e.g. `Normal`, `Hip Replacement` |
| 5 | Data type, e.g. `WXS` |
| 6 | Full path of the BAM file (index expected as `<bam>.bai`) |

A BAM is used when the tissue type matches `--tnpat` (or the file ends in `.N.bam`), the data type
matches `--dtype`, and, if given, the sample name matches `--snpat`. One BAM is used per patient.

### Reference files

- `--chgene`: CH gene list, one gene symbol per line
- `--hotspot`: CH hotspot list, tab-delimited: chr, start, end, reference, variant
- `--hotspotmaf`: annotation of the same hotspots, MAF columns without header (col 1 gene, col 5 chr, col 6 start, col 11 reference, col 13 variant, col 37 protein change); used for the merged table

---

## Usage

```
perl chscan.pl --bam <bam table> --rdir <run folder> --ref <reference fasta> \
  --users <compute1 user> --groupname <job group> --q general --step 0
```

| Option | Description | Default |
|--------|-------------|---------|
| `--bam` | BAM table (required for steps 0, 1, 4) | |
| `--rdir` | Run folder for the results (required); the folder name is used as the run name | |
| `--log` | Folder for job scripts and LSF logs; must be outside `--rdir` | `<rdir>.log` |
| `--ref` | Reference fasta (required for steps 0, 2, 5) | |
| `--users` | Compute1 username, used in the job group `/<users>/<groupname>` (required) | |
| `--groupname` | Job group name (required) | |
| `--step` | Step to run, 0-6 (required) | |
| `--q` | LSF queue | `general` |
| `--sre` | Force rerun in somaticwrapper (1/0) | `0` |
| `--swstep` | somaticwrapper step used by step 2 | `0` |
| `--mincov_t` | Minimum coverage for Mutect2 calls | `14` |
| `--minvaf` | Minimum VAF for Mutect2 calls | `0.05` |
| `--tnpat` | Regex on tissue type | `Normal\|Replacement\|Cell pellet` |
| `--snpat` | Regex on sample name | none |
| `--dtype` | Regex on data type | `WXS` |
| `--chgene` | CH gene list | see `chscan.pl` |
| `--hotspot` | CH hotspot list | see `chscan.pl` |
| `--hotspotmaf` | CH hotspot MAF for annotating hotspots in the merged table (`none`: no annotation) | see `chscan.pl` |
| `--hs_minvaf` | Minimum hotspot VAF in percent (exclusive) | `5` |
| `--hs_minreads` | Minimum hotspot variant reads | `2` |
| `--swdir`, `--swbranch` | somaticwrapper folder and expected branch (`none` skips the check) | `tonly.v3.1` |
| `--rcdir`, `--rcbranch` | rcwrapper folder and expected branch (`none` skips the check) | `v1.3` |
| `--dry` | 1: print the wrapper and `bsub` commands without running them | `0` |

Run with `--dry 1` first to see what will be submitted. Folder setup (steps 1 and 4) is still done in a dry run.

---

## Output

One run folder, laid out like a somaticwrapper run folder (`<name>` is the name of `<rdir>`):

```
<rdir>/<patient>/<patient>.remDup.bam       BAM link for Mutect2
<rdir>/<patient>/<patient>.N.bam            BAM link for readcount
<rdir>/<patient>/<patient>.rc.vcf           CH hotspot list
<rdir>/<patient>/mutect2/                   Mutect2 results
<rdir>/<patient>/<patient>.mutect2.maf      per-patient MAF
<rdir>/<patient>/<patient>.N.rc.vaf         per-patient hotspot readcount
<rdir>/<name>.mutect2.maf.rc                merged MAF with read counts
<rdir>/<name>.mutect2.ch.with.header.rmsilent.maf              CH mutations (MAF)
<rdir>/<name>.mutect2.ch.with.header.rmsilent.maf.cut.tsv      selected columns
<rdir>/<name>.mutect2.ch.with.header.rmsilent.maf.cut.vaf.tsv  selected columns + t_vaf
<rdir>/<name>.vaf.summary.tsv               readcount of all hotspots
<rdir>/<name>.vaf.summary.0.05.r2.tsv       hotspots passing the cutoffs
<rdir>/<name>.mutect2.hotspot.merged.tsv    CH mutations and hotspots passing the cutoffs, in one table
<rdir>.log/                                 job scripts and LSF logs of somaticwrapper, rcwrapper and CHscan
```

The two final results are `*.cut.vaf.tsv` (CH mutations called by Mutect2) and
`*.vaf.summary.0.05.r2.tsv` (CH hotspots supported by reads). `*.mutect2.hotspot.merged.tsv` holds both,
one row per sample and variant:

| Column | Content |
|--------|---------|
| `Sample` | Patient ID |
| `Source` | `mutect2`, `hotspot`, or `mutect2;hotspot` (same sample, position and alleles in both; read counts are then the Mutect2 ones) |
| `Hugo_Symbol`, `Variant_Classification`, `HGVSp_Short` | From the MAF. Hotspot rows: gene and protein change from the hotspot MAF (`--hotspotmaf`, matched by chr, start, ref, alt); the class is derived from the protein change when the hotspot MAF has none (`fs` -> Frame_Shift_Ins/Del, `*` -> Nonsense_Mutation, `e21-2` -> Splice_Site, `p.V617F` -> Missense_Mutation, otherwise `Hotspot`) |
| `Chromosome`, `Start_Position`, `End_Position`, `Reference_Allele`, `Variant_Allele` | Variant |
| `Depth`, `Ref_Count`, `Var_Count` | Read counts |
| `VAF` | Fraction (the hotspot table itself has percent) |

Every folder inside `<rdir>` is treated as a sample, so do not put other folders there.

---

## Files

| File | Description |
|------|-------------|
| `chscan.pl` | Main pipeline script |
| `ch_maf_filter.pl` | CH gene filter of the merged MAF (step 3) |
| `hotspot_vaf_filter.pl` | VAF / variant-read filter of the hotspot summary (step 6) |
| `ch_merge.pl` | Merge of the CH mutations and the filtered hotspots (step 6) |
| `work_log_test_ch` | Example work log: one-sample test run |
| `work_log_sennet082526_ch` | Example work log: all samples of sennet082526 |
