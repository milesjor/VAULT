# VAULT

**Variant Analysis with UMI for Long-read Technology**

VAULT groups amplicon reads by unique molecular identifier (UMI). Use the
main command to call variants in individual groups against a common reference,
or run grouping alone and use `vault vdj` to characterize IGH rearrangements.
The two analyses share grouped FASTQ files but do not require each other's results.

## Installation

From the unpacked VAULT directory, on a Unix-like system with Conda:

```bash
conda env create -n vault -f tools/vault_env.yaml
conda activate vault
python ./vault -h
```

Run the commands below from this directory. Use a separate output directory
for each sample and parameter set. Avoid spaces and shell metacharacters in paths.
Use unique read IDs (the first token in each FASTQ header), one sequence and one
quality line per record. Gzip-compressed FASTQ is supported.

| Analysis | Requirements |
|---|---|
| UMI adapter matching | Cutadapt and seqtk. For the example workflow use Cutadapt 2.7. |
| Reference-based calls | minimap2, samtools and bcftools. For long reads also install Sniffles separately. |
| IGH clonotyping | IgBLAST with organism data, V/D/J databases and matching auxiliary file. The Conda environment includes edlib and pyspoa. |
| Separate assembly command | Canu and Medaka; these are not required for per-UMI IGH consensus. |

The environment file installs a platform-compatible Cutadapt, not necessarily
2.7. To use separate executables, set the variables below or pass
`--cutadapt_path` and `--sniffles_path` directly. Sniffles 1 is the default
(command syntax tested with 1.0.12b). For Sniffles 2, use
`--sv_caller sniffles2 --sniffles_path /path/to/sniffles`.

```bash
export VAULT_CUTADAPT27=/path/to/cutadapt
export VAULT_SNIFFLES1=/path/to/sniffles
```

## Quick start

Run the included nanopore example with an explicit adapter error tolerance:

```bash
python ./vault \
  -q example/nanopore_reads.fastq.gz -r example/reference.fa \
  -u CATCTTACGATTACGCCAACCACTGCGGNNNNNTGNNNNNGACACATTCTCCCAGGCCCTACTT \
  -s run_panx1 -a map-ont -e 0.08 -T 5 -t 4 -b 1 \
  --minlength 300 --maxlength 20000 --unmapped_reads --group_filter
```

Use your own adapter sequence for other libraries. Include both fixed flanks,
use N for each random base, and retain fixed spacers inside the UMI. For paired
short reads use `-a sr -q R1.fastq.gz -p R2.fastq.gz` with matching IDs in the
same order. The short-read workflow skips structural variant calling.

## Main options

| Option | Meaning |
|---|---|
| `-s` | Fresh sample output directory for the main command. |
| `-r` | Analysis reference FASTA. Optional for grouping alone without mapping. |
| `-e auto` | Estimate adapter matching tolerance from sampled alignments; fallback 0.08. A number overrides it. |
| `--unmapped_reads` | Despite its name, preselect **mapped** reads before UMI extraction. |
| `-T` | Minimum exact group size: 5 for full analysis, 2 for grouping alone. |
| `-t`, `-b` | Concurrent groups during variant calling and threads requested per external tool, respectively. Start with `-t 4 -b 1`. |
| `--only_group_reads` | Stop after writing grouped FASTQs. |
| `--umiCluster` | Optional read rescue during grouping; off by default. |
| `--group_filter` | Exclude low-confidence groups during variant analysis; off by default. |
| `-F`, `-f` | Minimum DP4 non-reference fraction per small variant (0.67) and SV support fraction (0.5). |

### Grouping and read rescue

Concordant UMI observations from one template count once. Conflicting tags
are excluded. Only groups meeting `-T` by exact matches can become output
groups. With `--umiCluster`, a below-threshold UMI can contribute reads to
one eligible group if a single random-base substitution, depth, error model
and base qualities support the assignment. This does not create additional
molecules. Check `correction.tsv` and compare with an exact-only run before
interpreting rare variants. Nearby UMIs can represent distinct molecules.

### Variant filters

For VCF INFO/DP4=a,b,c,d, ALTC=c+d and VARP=(c+d)/(a+b+c+d), rounded
to two decimals. This measures pooled non-reference support at the site,
not the fraction of all reads in the group. The site filter excludes
QUAL <10, DP <3, IMF <0.5 where present, VARP below `-F`, or ALTC <3.

With `--group_filter`, non-INDEL records with ALTC >1 and VARP <0.90
contribute to a group screen. Pool their non-reference counts over their
combined DP4 depth to obtain p. Compute the sample standard deviation s of
their VARPs (zero for one record). Round both to two decimals. Exclude the
group only if 0.35 < p < 0.65 and s < 0.40. Groups without eligible records
pass. The group decision is independent of `-F`.

## IGH clonotyping

Group reads first. This example uses the adapter matching the included
[primer panel](tools/igh_primers_default.tsv). Replace it for your library.

```bash
python ./vault --only_group_reads -T 2 -s sample -q reads.fastq.gz \
  -u CATCTTACGATTACGCCAACCACTGNNNNNTGNNNNNCTTACCTGAGGAGACGGTGACC
```

Set the IgBLAST paths for your installation. Database arguments are BLAST
database prefixes, not FASTA files. Use a fresh `-o` for each run.

```bash
db=/path/to/human_IGH
python ./vault vdj --mode perumi -s sample -o sample/vdj \
  --igblastn /path/to/igblastn --threads 8 \
  --germV "${db}V" --germD "${db}D" --germJ "${db}J" \
  --auxiliary_data /path/to/human_gl.aux \
  --do_consensus --consensus_top_k 5 --consensus_top_p 5
```

* For multiplex J primers, use `--primer_panel panel.tsv` instead of `-u`
  for single-end grouping and supply the same panel to `vdj`. Follow the
  bundled TSV format: role, id, core5to3, full5to3. IUPAC bases are supported.
* In V2 per-UMI human IGH mode the genomic J screen is on by default.
  `tools/human_ighj_hg38.fa` contains the reverse complement of UCSC hg38
  chr14:105863048-105865608 (1-based inclusive, 2561 bases; IGHJ1-6 with
  intervening sequence and flanks). This is separate from the required
  `--germJ` IgBLAST database. Override with `--j_locus oriented_J.fa` for
  a different reference, or use `--no_j_locus` to disable the screen.
  Non-human runs have no automatic reference. The screen flags inserts
  >=100 nt with <=5% edit distance to a genomic substring. This heuristic
  does not establish rearrangement status. See `run_metadata.json` for the
  reference path, source and file SHA-256.
* Reads are oriented and split by amplicon structure within each UMI.
  SPOA consensus precedes primer trimming and IgBLAST. Defaults require
  two reads per UMI and two supporting reads per structure.
* Clones are grouped in three order-independent layers inside each
  `(signature_kind, CDR3nt or junction_nt)` candidate family (CDR3 first,
  junction otherwise; never mixing types or unproven `j_anchor` records):
  distinct J candidate sets (e.g. `IGHJ4,IGHJ5`) are retained as independent
  clonotypes rather than narrowed or collapsed by single-UMI noise, while
  compatible nonempty V sets (e.g. FR1/FR2 vs FR3 resolution differences) are
  merged only within sequence-compatible, non-bridging components (and D when
  `--include_d` is set). Each UMI is classified into `RESOLVED`,
  `GENE_AMBIGUOUS` (normal reportable clonotype with multi-gene candidate set),
  `SHARED_UNRESOLVED` (e.g. V-less calls compatible with ≥2 distinct V clones,
  recorded in `ambiguous_signatures.tsv` and retained in family totals without
  double-counting), or `QC_FAILED`. Only J anchors without a CDR3 or junction
  remain diagnostic even when genomic screening is disabled. Missing FR remains
  a QC failure. A partial signature with no compatible target remains a
  separate candidate. `--min_vless_freq` still applies to V-less candidates.
  Missing D alone cannot resolve D when `--include_d` is enabled. Partial
  signatures cannot bridge incompatible V or D assignments.
* Before correction and ranking, both flanks of the exact junction are
  checked independently, including within a single V/J signature. Only the
  shared interval is compared, from the junction outwards. Different flank
  pairs require at least 15 bp of combined overlap. Each side allows at most
  `ceil(overlap * structure_edit_pct / 100)` edits, capped at 25% of that
  side. Contradictory structures in one UMI give `flank_conflict`; UMIs with
  insufficient flank evidence cannot be corrected into a neighbour.
  `--strictQC` enables extra quality checks. The separate
  `vdj --umiCluster` option corrects UMI counts **within** assigned clonotypes
  (default off, `--umi_cluster_ratio 3`); it is not main-command read rescue.
* With `--do_consensus`, both `RESOLVED` and `GENE_AMBIGUOUS` clonotypes are
  eligible: rank must be at most K and percentage strictly above P when both
  selectors are set (a single selector applies alone; omitting both selects
  rank ≤3 and percentage >10%). In the default per-UMI workflow, `fraction`,
  `clonotype_fraction` and `--consensus_top_p` use all eligible UMIs
  (`denominator` = assigned roots after the V-less cutoff plus shared
  unresolved groups, counted once). `assigned_fraction` instead uses only
  assigned roots (`assigned_denominator`, also `final` in the QC summary).
* Each independent root votes at most once per structure and once across
  cores. In `membership.tsv`, `vote` refers to the structure. A non-empty
  `core_id` identifies the representative used for that core; `core_exact=1`
  means both flanks and the junction match the entire core contiguously.
  `core_umi` and `core_exact_umi` count these representatives and matches.
  `core_status` distinguishes `NOT_SELECTED`, `NO_VJ_SPAN` (no usable V-J
  coordinates), `NO_UNIQUE_ANCHOR`, `PARTIAL` (missing roots or insufficient
  flanks), `NO_EXACT_SUPPORT` (review before use) and `OK`.
  No missing V sequence is inferred.
* In `vdj_core.support.tsv`, `covered_umi` excludes gaps, `support_fraction`
  divides base matches by covered UMIs, `coverage_fraction` divides covered
  UMIs by total UMIs, and `overall_support` divides matches by total UMIs.
  `terminal_gap_umi` is the subset of `gap_umi` at the outer ends of the alignment.
  Consensus sequences are MRD target candidates and require downstream
  specificity and sensitivity validation (see EuroMRD 2024 guidelines). Full
  amplicons include primer and UMI bases; use trimmed or VDJ sequences for
  insert comparisons.

## Restarting per-group variant calls

Use `vault perumi` with the same grouped inputs and calling parameters.
A group is reused only if its `.complete.json` matches the reference, FASTQ,
caller settings, tool fingerprints and validated BAM/index, coverage and VCFs.
Missing or damaged results are recomputed. Failed workers leave diagnostic
staging folders outside `perfect_umi`. Use separate output directories for
unrelated samples and different alignment modes. For read extraction with
paired inputs, a mapped record (SAM flag 0x4 clear) retains both mates sharing
the same read name. An unmapped record with a reference name is not a hit.

## Outputs

Paths below are relative to the sample directory or the specified VDJ output.

| Path | Contents |
|---|---|
| `grouped_reads/perfect_umi/` | FASTQ per retained group; file prefixes give template counts. |
| `grouped_reads/groups.tsv`, `assignments.tsv.gz` | Group depths and read-to-group mapping. |
| `grouped_reads/grouping.json` or `panel_grouping.json` | Completion, calibration and retained counts. |
| `per_umi_process/perfect_umi/` | Per-group alignments, coverage and calls. |
| `per_umi_process/pass.group.lst`, `wrong.group.lst` | Retained and rejected groups. |
| `per_umi_process/pass_snv_from_perfect_umi.flt.vcf` | Final small variants, including indels. |
| `per_umi_process/summary/snv_vaf.tsv` | Groups supporting a single SNV allele divided by passing groups at depth ≥3 at that site. |
| `report.html`, `clonotype.summary.tsv`, `clonotype.all.tsv` | Reportable and full clonotype tables with `gene_resolution`, `clonotype_umi_count`/`clonotype_fraction`, `family_umi_count`/`family_fraction`, `prelim_denominator`/`prelim_fraction`. Hidden rows have rank 0 and blank final fraction. |
| `family_summary.tsv` | Layer-1 `(kind, nt)` candidate family UMI totals separated into `RESOLVED`, `GENE_AMBIGUOUS`, and `SHARED_UNRESOLVED`. |
| `J_anchor_only.tsv`, `J_locus_only.tsv` | Diagnostic structures, not molecule counts. These tables can overlap. |
| `filtered_umi.tsv`, `ambiguous_signatures.tsv` | Excluded groups and `SHARED_UNRESOLVED` signatures with candidate clone lists. |
| `umi_group_calls.tsv`, `structure_calls.tsv` | Per-group decisions (including `gene_resolution`) and structure annotations. |
| `consensus/clone_*/` | Selected clone consensus FASTAs (`amplicon`, `trimmed`, `vdj`, `vdj_core`), per-base core support (`vdj_core.support.tsv`), structure support and membership. Rank IDs are local to a run. |

## Additional commands

Use `python ./vault COMMAND -h` for all arguments.

| Command | Purpose |
|---|---|
| `perumi` | Call variants from existing grouped FASTQs. |
| `summarize` | Generate sample summaries. |
| `filter` | Apply group filtering to an existing per_umi_process directory. |
| `vaf` | Calculate molecular SNV frequencies. |
| `vdj` | Annotate IGH rearrangements and report clonotypes. |
| `consensus` | Assemble individual groups with Canu and Medaka. |
| `position` | Convert VCF coordinates between analysis and standard references. |
| `circos` | Prepare tracks for circular plots. |

For example, after grouping a reference-based library in `sample`:

```bash
python ./vault perumi -s sample -r reference.fa -t 4 -b 1 --group_filter
python ./vault summarize -s sample -q reads.fastq.gz -r reference.fa
python ./vault vaf -s sample/per_umi_process -n sample
```

Use a fresh sample directory when changing inputs or references. The standalone
filter rewrites derived files; run it on a copy and regenerate summaries and VAF.

## Citation and license

[Long-read Individual-molecule Sequencing Reveals CRISPR-induced Genetic Heterogeneity in Human ESCs](https://doi.org/10.1186/s13059-020-02143-8).
See [LICENSE](LICENSE) for terms of use.
