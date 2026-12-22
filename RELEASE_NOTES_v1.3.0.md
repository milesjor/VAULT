# VAULT v1.3.0

VAULT v1.3.0 makes UMI assignments traceable, updates molecular variant
statistics, and expands IGH clonotyping. **Results can differ from v1.2.0
even with the same reads.**

## Bug fixes

- **Normalized SNV burden:** Exclude indels and include passing UMI groups
  with valid coverage but zero SNVs. Previously, indels were counted and
  groups without small variants were omitted, which could inflate the mean.
- **SV filtering and frequency:** Exclude rejected UMI groups from filtered
  SV calls. The numerator now counts only SV-positive groups from the same
  passing population used for the denominator.

## Variant analysis

- Count concordant UMI observations from the same template once and exclude
  conflicting assignments. Inspect group sizes and template assignments in
  `grouped_reads/groups.tsv` and `grouped_reads/assignments.tsv.gz`.
- Use `--umiCluster` to optionally rescue reads into existing eligible groups.
  Rescue is off by default and does not create new molecules.
- Calculate within-group non-reference support from DP4 counts. The optional
  group screen is independent of the small-variant site threshold (`-F`).
- Report molecular SNV frequencies by allele in
  `per_umi_process/summary/snv_vaf.tsv`. The denominator is the number of
  passing groups with depth of at least three at that position.
- Use the run's recorded SV file for summaries.
- Validate per-group inputs, tool settings and outputs before reusing calls
  with `vault perumi`. Incomplete or invalid groups are recomputed.
- Read grouped FASTQs directly from `grouped_reads/perfect_umi/` in
  `vault consensus`, including compressed files.

## IGH clonotyping

- Add multiplex primer panels and a bundled human IGHJ genomic screen.
  The screen does not replace the IgBLAST germline databases.
- Build structure-specific SPOA consensus sequences before IgBLAST in the
  V2 per-UMI workflow. Report resolved, gene-ambiguous, shared unresolved
  and QC-failed assignments separately.
- Inspect family counts, clonotype membership and per-base consensus support.
  Shared unresolved UMIs contribute once to family totals. Candidate MRD
  targets require independent validation.

## Upgrading from v1.2.0

- Recreate the environment from `tools/vault_env.yaml` to include
  `pysam`, `edlib` and `pyspoa`. Install Sniffles separately for long-read
  variant calling. IGH annotation requires IgBLAST and reference databases.
- Adapter matching now defaults to `-e auto` (fallback 0.08). Set `-e 0.08`
  explicitly to retain the previous fixed tolerance. This does not restore
  the previous grouping or filtering algorithms.
- Start a fresh output directory for the first run. Review downstream
  scripts that parse older summary files or compare results across versions.
- Main-command `--umiCluster` rescues reads during grouping. The separate
  `vdj --umiCluster` option corrects UMI counts within assigned clonotypes.

## Example verification

The bundled Nanopore example on macOS with `-e 0.08 -T 5 --group_filter`
produced 22 analyzed groups, 16 passing groups, 51 SNV observations
(13 distinct SNVs) and 11 SV-positive passing groups (68.75%).
These counts describe the example, not a sensitivity benchmark.
