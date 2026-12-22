import argparse
import math
import os
import sys
from _version import vault_version
from tools import (
    umi_group_filter,
    call_consensus,
    change_VCF_pos,
    draw_circos,
    vaf_calculator,
    summarize_data,
    per_umi_variant,
    vdj_mrd,
)


def validate_file(x):
    if not os.path.exists(x):
        raise argparse.ArgumentTypeError("{0} does not exist".format(x))
    return x


def positive_int(x):
    value = int(x)
    if value < 1:
        raise argparse.ArgumentTypeError("must be an integer >= 1")
    return value


def percentage(x):
    value = float(x)
    if not 0 <= value <= 100:
        raise argparse.ArgumentTypeError("must be between 0 and 100")
    return value


def umi_ratio(x):
    value = float(x)
    if not math.isfinite(value) or value <= 1:
        raise argparse.ArgumentTypeError("must be a finite ratio > 1")
    return value


def get_argparse(dispatch=True):
    parser = argparse.ArgumentParser(
        description='VAULT: analysis of UMI-labeled reads in IDMseq and iMiGseq.',
        epilog='See https://github.com/milesjor/VAULT for more details.'
    )

    subparsers = parser.add_subparsers(
        title='subcommands',
        description='valid subcommands',
        help='additional help',
        dest='subcommands_name'
    )
    parser.add_argument('-v', '--version', action='version',
                        version=vault_version, help='show the current version')

    # ======================
    # main VAULT required options
    # ======================
    req = parser.add_argument_group(title='Required options')
    req.add_argument('--primer_panel', dest='group_panel', type=validate_file,
                     help='single-end --only_group_reads: use panel J primers instead of -u')
    req.add_argument('-u', '--umi_adapter', type=str,
                     help='UMI adapter sequence; NNNATGCNNN-like region is automatically treated as UMI')
    req.add_argument('-s', '--save_path', type=str,
                     help='path/to/save/ (VAULT result folder)')
    req.add_argument('-r', '--refer', type=validate_file,
                     help='path/to/ref.fa (reference sequence; not required when --only_group_reads is set)')
    req.add_argument('-q', '--fastq', type=validate_file,
                     help='path/to/reads.fastq or .fastq.gz')

    # ======================
    # main VAULT optional options
    # ======================
    opt = parser.add_argument_group(title='Optional options')
    opt.add_argument('-e', '--error', default='auto',
                     help='adapter error tolerance: auto (reference alignment; fallback 0.08) or [0,1)')
    opt.add_argument('--umiCluster', dest='group_correction', action='store_true',
                     help='rescue low-Q sub-threshold UMIs into unique exact groups before FASTQ dispatch [off]')
    opt.add_argument('--umi_sub_rate', type=float,
                     help='override substitution probability for grouping correction only [auto]')
    opt.add_argument('-t', '--thread', type=positive_int, default=5,
                     help='number of parallel workers (Python/multiprocessing) [5]')
    opt.add_argument(
        '-T', '--threshold', type=positive_int, default=None,
        help='minimal read number per UMI group [5 for full analysis; '
             '2 with --only_group_reads]'
    )
    opt.add_argument('-b', '--bash_thread', type=int, default=1,
                     help='thread count for bash-based tools (minimap2, bcftools, sniffles, etc.) [1]')
    opt.add_argument('-F', '--allele_freq', type=float, default=0.67,
                     help='minimum DP4 non-reference fraction per variant [0.67], not VAF')
    opt.add_argument('-f', '--sv_freq', type=float, default=0.5,
                     help='allele frequency cutoff for SV filtering in final aggregation [0.5]')
    opt.add_argument('-p', '--pe_fastq', type=validate_file,
                     help='read2.fastq for Illumina paired-end sequencing')
    opt.add_argument('-a', '--align_mode', type=str, default='map-ont',
                     choices=['lr:hq', 'sr', 'map-ont', 'map-pb'],
                     help='alignment mode for minimap2: -ax [lr:hq|sr|map-ont|map-pb] [map-ont]')
    opt.add_argument('--minlength', type=int, default=0,
                     help='filter FASTQ reads shorter than this length [0: disabled]')
    opt.add_argument('--maxlength', type=int, default=0,
                     help='filter FASTQ reads longer than this length [0: disabled]')
    opt.add_argument('--unmapped_reads', action='store_true',
                     help='extract mapped reads (via minimap2) before UMI analysis')
    opt.add_argument('--group_filter', action='store_true',
                     help='filter out low-confidence UMI groups in final aggregation')
    opt.add_argument('--silence', action='store_true',
                     help='hide per-UMI variant-calling progress messages')
    opt.add_argument(
        '--only_group_reads',
        dest='only_group_reads',
        action='store_true',
        help='only perform UMI analysis and per-UMI FASTQ grouping; '
             'skip downstream per-UMI variant calling and final summarization'
    )
    opt.add_argument(
        '--only_group_fastq',
        dest='only_group_fastq',
        action='store_true',
        help=argparse.SUPPRESS
    )

    opt.add_argument(
        '--cutadapt_path',
        type=str,
        help='path to a specific cutadapt executable; '
             'if not provided, VAULT will try $VAULT_CUTADAPT27, then cutadapt in PATH'
    )
    opt.add_argument(
        '--sv_caller',
        choices=['sniffles1', 'sniffles2'],
        default='sniffles1',
        help='SV caller command style for long-read modes [sniffles1]'
    )
    opt.add_argument(
        '--sniffles_path',
        type=str,
        help='path to a specific sniffles executable'
    )
    opt.add_argument(
        '--sniffles_min_support',
        type=int,
        default=3,
        help='minimum supporting reads for Sniffles SV calling [3]'
    )

    # ======================
    # subcommands: perumi
    # ======================

    perumi = subparsers.add_parser(
        'perumi',
        help='run per-UMI variant calling on existing grouped FASTQ files',
        description=(
            'Run per-UMI variant calling on pre-generated grouped FASTQ files under '
            './grouped_reads/perfect_umi, and aggregate VCFs, without re-doing UMI extraction or grouping.'
        )
    )
    perumi.set_defaults(func=per_umi_variant.perumi_main)
    perumi.add_argument('-s', '--save_path', type=str, required=True,
                        help='path/to/VAULT_result_folder/ (folder containing grouped_reads/perfect_umi)')
    perumi.add_argument('-r', '--refer', type=validate_file, required=True,
                        help='path/to/ref.fa (same reference as in the main VAULT run)')
    perumi.add_argument('-t', '--thread', type=int, default=5,
                        help='number of parallel workers over UMI groups [5]')
    perumi.add_argument('-b', '--bash_thread', type=int, default=1,
                        help='thread count for minimap2/bcftools/sniffles inside each worker [1]')
    perumi.add_argument('-a', '--align_mode', type=str, default='map-ont',
                        choices=['lr:hq', 'sr', 'map-ont', 'map-pb'],
                        help='minimap2 -ax mode used for per-UMI variant calling [map-ont]')
    perumi.add_argument('-F', '--allele_freq', type=float, default=0.67,
                        help='minimum DP4 non-reference fraction per variant [0.67], not VAF')
    perumi.add_argument('-f', '--sv_freq', type=float, default=0.5,
                        help='allele frequency cutoff for SV filtering in final aggregation [0.5]')
    perumi.add_argument('--group_filter', action='store_true',
                        help='apply UMI group filter in final_clean_up (same behavior as --group_filter in main VAULT)')
    perumi.add_argument('--sv_caller', choices=['sniffles1', 'sniffles2'],
                        default='sniffles1',
                        help='SV caller command style for long-read modes [sniffles1]')
    perumi.add_argument('--sniffles_path', type=str,
                        help='path to a specific sniffles executable')
    perumi.add_argument('--sniffles_min_support', type=int, default=3,
                        help='minimum supporting reads for Sniffles SV calling [3]')
    perumi.add_argument('--silence', action='store_true',
                        help='hide per-UMI variant-calling progress messages')

    # ======================
    # subcommand: vdj
    # ======================
    vdj = subparsers.add_parser(
        'vdj',
        help='detect IGH V(D)J clonotypes (MRD) via UMI structure consensus and IgBLAST',
        description=(
            'Detect IGH V(D)J and incomplete J-anchored clonotypes from VAULT grouped reads '
            '(or raw FASTQ in --mode raw). In per-UMI mode, reads within each UMI are '
            'clustered by amplicon structure and sequence similarity, assembled into full-length '
            'POA consensus (spoa), stripped of 5\'/3\' primers and UMI/tag sequences (supporting '
            'IUPAC degenerate primer panels), annotated by IgBLAST, checked for within-UMI '
            'consistency, and merged by (CDR3_nt, J_gene) with V-gene set compatibility.'
        )
    )
    vdj.set_defaults(func=vdj_mrd.vdj_main)
    vdj.add_argument('--legacy_perumi', action='store_true', help='use the original read-voting workflow')
    vdj.add_argument('--grouped_fastq', type=validate_file, help='reuse a VAULT query.raw.fastq.gz with contiguous group|read records')
    locus = vdj.add_mutually_exclusive_group()
    locus.add_argument('--j_locus', type=validate_file, help='Oriented genomic J FASTA (human perumi default: bundled hg38 IGHJ)')
    locus.add_argument('--no_j_locus', action='store_true', help='Disable genomic J screening; anchor-only structures remain diagnostic')
    vdj.add_argument('--poa_depth', type=positive_int, default=40, help='max reads per UMI structure for SPOA')
    vdj.add_argument('--structure_length_pct', type=percentage, default=7)
    vdj.add_argument('--structure_edit_pct', type=percentage, default=13)

    # ---- basic IO / mode ----
    vdj.add_argument('-s', '--save_path', type=str, required=True,
                     help='path/to/VAULT_result_folder/ (used to locate grouped_reads; also default output base)')
    vdj.add_argument('-o', '--out_dir', type=str, default=None,
                     help='output folder [default: <save_path>/vdj]')
    vdj.add_argument('--mode', type=str, default='auto',
                     choices=['auto', 'perumi', 'raw'],
                     help='auto: use perumi if grouped_reads exists; otherwise raw [auto]')
    vdj.add_argument('-q', '--fastq', type=validate_file, default=None,
                     help='raw FASTQ(.gz) for --mode raw (required in raw mode)')
    vdj.add_argument('--grouped_dir', type=str, default=None,
                     help='override grouped FASTQ directory [default: <save_path>/grouped_reads/perfect_umi]')

    # ---- UMI primer & multiplex primer panel (IUPAC supported) ----
    vdj.add_argument(
        '-u', '--umi_adapter', type=str, default=None,
        help=(
            'Full UMI primer sequence used in VAULT -u (e.g. '
            'CATCTTACGATTACGCCAACCACTGNNNNNTGNNNNNCTTACCTGAGGAGACGGTGACC). '
            'Optional when --primer_panel includes J primer full5to3 with N-mask.'
        )
    )
    vdj.add_argument(
        '--primer_panel', type=validate_file, default=None,
        help=(
            'TSV file defining multiplex V (FR1/FR2/FR3), J (JH), and universal (F5) primers; '
            'supports IUPAC degenerate bases (R, Y, S, W, K, M, B, D, H, V, N). '
            '[default: built-in tools/igh_primers_default.tsv]'
        )
    )

    # ---- optional adapter/cutadapt overrides (kept for --mode raw compatibility) ----
    vdj.add_argument('--adapter_5', type=str, default=None,
                     help='Override 5\' adapter used for raw-mode cutadapt trimming (default: derived from -u)')
    vdj.add_argument('--adapter_3', type=str, default=None,
                     help='Override 3\' adapter used for raw-mode cutadapt trimming (default: revcomp-derived from -u)')
    vdj.add_argument('--cutadapt_path', type=str,
                     help='path to cutadapt executable (only used in --mode raw)')
    vdj.add_argument('--cutadapt_error_rate', type=float, default=0.10,
                     help='cutadapt -e error rate in --mode raw [0.10]')
    vdj.add_argument('--cutadapt_revcomp', dest='cutadapt_revcomp',
                     action='store_true', default=True,
                     help='consider reverse-complement orientation in --mode raw [enabled]')
    vdj.add_argument('--no_cutadapt_revcomp', dest='cutadapt_revcomp',
                     action='store_false', help=argparse.SUPPRESS)

    # ---- IgBLAST core ----
    vdj.add_argument('--igblastn', type=str, default='igblastn',
                     help='igblastn executable name or full path [igblastn]')
    vdj.add_argument('--germV', type=str, required=True,
                     help='IgBLAST V germline BLAST DB prefix (e.g. /path/human_IGHV)')
    vdj.add_argument('--germD', type=str, required=True,
                     help='IgBLAST D germline BLAST DB prefix (e.g. /path/human_IGHD)')
    vdj.add_argument('--germJ', type=str, required=True,
                     help='IgBLAST J germline BLAST DB prefix (e.g. /path/human_IGHJ)')
    vdj.add_argument('--auxiliary_data', type=validate_file, required=True,
                     help='IgBLAST auxiliary data file (e.g. human_gl.aux)')
    vdj.add_argument('--organism', type=str, default='human',
                     help='IgBLAST organism [human]')
    vdj.add_argument('--threads', type=positive_int, default=8,
                     help='worker / IgBLAST threads [8]')

    # ---- QC, UMI clustering, and V-less clonotype switches ----
    vdj.add_argument(
        '--umiCluster', dest='umi_cluster', action='store_true', default=False,
        help='enable within-clone directional UMI error-correction clustering '
             '(one substitution from a parent UMI; default: off)'
    )
    vdj.add_argument(
        '--umi_cluster_ratio', '--umiClusterRatio', type=umi_ratio, default=None,
        help='minimum major/minor UMI depth ratio (>1; default 3), requires --umiCluster'
    )
    vdj.add_argument(
        '--stricQC', '--strictQC', dest='strict_qc', action='store_true', default=False,
        help='enable strict de novo UMI QC (require intact F5 tag and >=2 raw reads '
             'with exact CDR3nt/junction match in the winning structure) [default: off]'
    )
    vdj.add_argument(
        '--min_vless_freq', type=percentage, default=0.05,
        help='minimum UMI proportion (0~1 fraction, where 1 = 100%%, or >1..100 percent; '
             'e.g. 0.05 or 5 for 5%%) to report a V-less (CDR3 or junction, V_gene=NONE) '
             'clonotype as a normal result [0.05 (5%%)]'
    )

    # ---- per-group calling filters / knobs ----
    vdj.add_argument('--require_productive', action='store_true', default=False,
                     help='restrict calling to productive rearrangements only '
                          '(stop_codon=F, vj_in_frame=T, productive=T) [False]')
    vdj.add_argument('--min_reads_per_umi', type=positive_int, default=2,
                     help='skip UMI groups with raw reads < this threshold [2]')
    vdj.add_argument('--min_support', type=positive_int, default=2,
                     help='minimum reads required to form an intra-UMI structure consensus [2]')
    vdj.add_argument('--top_k', type=positive_int, default=50,
                     help='report top K clonotypes in clonotype.summary.tsv [50]')
    vdj.add_argument('--max_reads_per_group', type=int, default=0,
                     help='cap raw reads loaded per UMI group [0: no cap]')

    # ---- identity thresholds ----
    vdj.add_argument('--min_v_identity', type=percentage, default=0.0,
                     help='minimum V alignment identity; accept 0~1 (fraction) or 0~100 (percent). 0 disables [0]')
    vdj.add_argument('--min_j_identity', type=percentage, default=0.0,
                     help='minimum J alignment identity; accept 0~1 (fraction) or 0~100 (percent). 0 disables [0]')

    # ---- clonotype key controls ----
    vdj.add_argument('--include_d', action='store_true',
                     help='also require D-gene compatibility when merging clonotypes [False]')
    vdj.add_argument('--use_allele', action='store_true',
                     help='use allele-level calls (e.g. IGHV1-69*13) instead of gene-level (IGHV1-69)')
    vdj.add_argument('--cdr3_mode', type=str, default='nt',
                     choices=['nt', 'aa'],
                     help='clonotype CDR3 tag mode (per-UMI pipeline merges by CDR3nt + J) [nt]')

    # ---- consensus calling pipeline controls ----
    vdj.add_argument('--do_consensus', action='store_true',
                     help='build per-structure clonal consensus sequences; polishing flags are legacy only')
    vdj.add_argument(
        '--consensus_top_k',
        type=positive_int,
        default=None,
        help='limit clonal consensus to top K clonotypes by UMI count [default: 3 when neither K nor P is set]'
    )
    vdj.add_argument(
        '--consensus_top_p',
        type=percentage,
        default=None,
        help='build clonal consensus only for clonotypes with UMI percent > P '
             '(per-UMI: denominator includes shared unresolved groups) '
             '[default: 10 when neither K nor P is set]'
    )
    vdj.add_argument('--racon_rounds', type=int, default=2,
                     help='legacy only: racon polishing rounds [2]')
    vdj.add_argument('--consensus_threads', type=positive_int, default=8,
                     help='legacy only: consensus threads [8]')
    vdj.add_argument('--consensus_fallback_min_reads', type=int, default=10,
                     help=argparse.SUPPRESS)
    vdj.add_argument('--consensus_length_bin', type=positive_int, default=50,
                     help='legacy only: major read length bin width [50]')
    vdj.add_argument('--consensus_length_min_reads', type=positive_int, default=3,
                     help='legacy only: minimum reads in major length bin [3]')
    vdj.add_argument('--no_consensus_length_filter', action='store_true',
                     help='legacy only: disable major length filter')
    vdj.add_argument('--enable_medaka', action='store_true',
                     help='legacy only: run optional medaka polishing on clonal consensus')
    vdj.add_argument('--medaka_model', type=str, default='auto',
                     help='legacy only: medaka model name; "auto" lets medaka use its default model [auto]')
    vdj.add_argument('--medaka_consensus', type=str, default=None,
                     help='legacy only: path to medaka_consensus executable; if not provided, use medaka_consensus in PATH')

    # ======================
    # subcommands: summarize
    # ======================

    summarize = subparsers.add_parser(
        'summarize',
        help='summarize the result of a VAULT run',
        description=(
            'Summarize key metrics from a finished VAULT analysis, including read counts, '
            'molecule counts, SNV/SV loads, and coverage statistics.'
        )
    )
    summarize.set_defaults(func=summarize_data.summarize_main)
    summarize.add_argument('-s', '--save_path', type=str, required=True,
                          help='path/to/VAULT_result_folder/ (the same folder given to vault -s)')
    summarize.add_argument('-r', '--refer', type=validate_file, required=True,
                          help='path/to/ref.fa (reference sequence used in VAULT analysis)')
    summarize.add_argument('-q', '--fastq', type=validate_file, required=True,
                          help='path/to/raw_reads.fastq(.gz) analyzed by VAULT')
    summarize.add_argument('-T', '--somatic_VAF', type=float, default=0.01,
                          help='VAF threshold to define a somatic SNV [0.01]')
    summarize.add_argument('--unmapped_reads', action='store_true',
                          help='use this if you also used --unmapped_reads in the main VAULT analysis')

    # ======================
    # subcommands: consensus
    # ======================

    consensus = subparsers.add_parser(
        'consensus',
        help='get consensus sequence from VAULT result',
        description=(
            'Generate consensus sequences from VAULT per-UMI results using canu + medaka. '
            'You only need to provide the VAULT result folder (-s), which contains '
            './per_umi_process, ./grouped_reads, and ./umi_analysis.'
        )
    )
    consensus.set_defaults(func=call_consensus.consensus_main)
    consensus.add_argument('-s', '--save_path', type=str, required=True,
                           help='path/to/VAULT_result_folder/')
    consensus.add_argument('-t', '--thread', type=int, default=6,
                           help='number of parallel workers [6]')
    consensus.add_argument('-T', '--sub_thread', type=int, default=4,
                           help='thread count for each consensus worker [4]')
    consensus.add_argument('--threshold', type=int, default=20,
                           help='process UMI groups with read count >= this threshold [20]')

    # ======================
    # subcommands: position
    # ======================

    position = subparsers.add_parser(
        'position',
        help='liftover VAULT VCF coordinates to a standard reference',
        description=(
            'Correct VAULT VCF coordinates by aligning the VAULT analysis '
            'reference to a standard reference genome.'
        )
    )
    position.set_defaults(func=change_VCF_pos.position_main)
    position.add_argument('-v', '--vcf', dest='vcf_file', type=validate_file,
                          help='path/to/file.vcf or file.vcf.gz')
    position.add_argument('--vault_result', type=str,
                          help='path/to/VAULT_result_folder; convert VCFs directly under per_umi_process')
    position.add_argument('-c', '--chr_name', type=str,
                          help='force all converted CHROM/CHR2 names to this value')
    position.add_argument('-s', '--save_path', type=str,
                          help='optional output directory')
    position.add_argument('--analysis_ref', type=validate_file, required=True,
                          help='reference FASTA used by VAULT analysis')
    position.add_argument('--standard_ref', type=validate_file, required=True,
                          help='standard reference FASTA for downstream annotation')
    position.add_argument('--minimap2_path', type=str, default='minimap2',
                          help='minimap2 executable path [minimap2]')

    # ======================
    # subcommands: circos
    # ======================

    circos = subparsers.add_parser(
        'circos',
        help='prepare data for circos (used in iMiGseq)',
        description=(
            'Prepare data for circos plots. For VCF files, it will correct positions and remove indels. '
            'For depth files, it will bin coverage by user-defined bin size.'
        )
    )
    circos.set_defaults(func=draw_circos.circos_main)
    circos.add_argument('-n', '--name', type=str, default="circos",
                        help='prefix of output files [circos]')
    circos.add_argument('-d', '--depth_file', type=validate_file,
                        help='depth file generated by `samtools depth`')
    circos.add_argument('-s', '--save_path', type=str, required=True,
                        help='path/to/save/')
    circos.add_argument('-v', '--vcf_file', type=validate_file,
                        help='path/to/file.vcf')
    circos.add_argument('-b', '--bin_size', type=int, default=30,
                        help='bin size in base pairs for depth binning [30]')
    circos.add_argument('-g', '--genome', type=str,
                        choices=[
                            'mmt_nod_F6_10N_to_C57',
                            'hchrM.F9.UMIs',
                            'hchrM.F6.UMIs',
                            'hchrM.bamh1.UMIs',
                            'mmt_c57_F6_10N'
                        ],
                        help='predefined genome used in VAULT (for automatic chr_name handling)')
    circos.add_argument('-c', '--chr_name', type=str,
                        help='chromosome name shown in VCF file. If -g is provided, '
                             '-c will be set automatically (chrM for human, chrMT for mouse).')
    circos.add_argument('-A', '--keep_1alt', action='store_true',
                        help='keep only 1 ALT allele per site in VCF (for easier SNV annotation)')

    group_filter = subparsers.add_parser(
        'filter',
        help='filter out low-confidence UMI groups',
        description=(
            'Filter out low-confidence UMI groups after VAULT analysis. '
            'This is equivalent to `vault --group_filter` applied post-hoc.'
        )
    )
    group_filter.set_defaults(func=umi_group_filter.filter_main)
    group_filter.add_argument('-s', '--save_path', type=str, required=True,
                              help='path/to/per_umi_process (folder generated by VAULT)')
    group_filter.add_argument('-r', '--refer', type=validate_file, help='accepted for compatibility; filtering uses VCF DP4')
    group_filter.add_argument('-f', '--sv_freq', type=float, default=None, help='SV support fraction [previous or 0.5]')
    group_filter.add_argument('-F', '--allele_freq', type=float, default=0.67,
                              help='minimum DP4 non-reference fraction per variant [0.67], not VAF')

    vaf = subparsers.add_parser(
        'vaf',
        help='calculate variant allele frequency (VAF) based on UMI group counts',
        description=(
            'Calculate VAF for individual SNVs: '
            'VAF = (passed groups with this ALT) / (passed groups covering this position at depth >=3).'
        )
    )
    vaf.set_defaults(func=vaf_calculator.get_vaf)
    vaf.add_argument('-s', '--save_path', type=str, required=True,
                     help='path/to/per_umi_process (folder generated by VAULT)')
    vaf.add_argument('-n', '--name', type=str, default='VAFcalculator',
                     help='output file name prefix [VAFcalculator]')

    # ======================
    # parse & dispatch
    # ======================
    args = parser.parse_args()
    if args.subcommands_name in (None, 'perumi', 'filter'):
        if not 0 < args.allele_freq <= 1 or (args.sv_freq is not None and not 0 <= args.sv_freq <= 1):
            parser.error('require 0 < -F <= 1 and 0 <= -f <= 1')
    if args.subcommands_name and (args.group_correction or args.umi_sub_rate is not None):
        parser.error('grouping options belong to the main command; for VDJ use vault vdj --umiCluster')

    if args.subcommands_name == 'vdj':
        if args.group_panel:
            parser.error('put --primer_panel after the vdj subcommand')
        if args.umi_cluster_ratio is not None and not args.umi_cluster:
            parser.error('--umi_cluster_ratio requires --umiCluster')
        if args.umi_cluster_ratio is None:
            args.umi_cluster_ratio = 3.0
        if args.max_reads_per_group < 0:
            parser.error('--max_reads_per_group must be nonnegative')
        if not 0 <= args.cutadapt_error_rate < 1:
            parser.error('--cutadapt_error_rate must be in [0,1)')
        if args.umi_cluster and args.max_reads_per_group:
            parser.error('--umiCluster requires uncapped UMI depth; omit --max_reads_per_group')

    if getattr(args, "only_group_fastq", False):
        args.only_group_reads = True
    args.only_group_fastq = bool(getattr(args, "only_group_reads", False))

    if args.subcommands_name is None and args.threshold is None:
        args.threshold = 2 if args.only_group_reads else 5

    if args.subcommands_name in ["summarize", "consensus", "position", "circos",
                                 "filter", "vaf", "perumi", "vdj"]:
        if not dispatch:
            return args
        args.func(args)
        sys.exit(0)
    else:
        # main VAULT run
        if args.pe_fastq is not None:
            args.align_mode = 'sr'

        require_refer = not bool(getattr(args, "only_group_reads", False))
        if args.minlength < 0 or args.maxlength < 0 or (args.maxlength and args.maxlength < args.minlength):
            parser.error('invalid read length range')
        try:
            if args.error != 'auto' and not 0 <= float(args.error) < 1:
                raise ValueError
        except ValueError:
            parser.error('UMI error rate must be auto or in [0,1)')
        if args.umi_sub_rate is not None and (not args.group_correction or not 0 <= args.umi_sub_rate < 1):
            parser.error('--umi_sub_rate needs --umiCluster and a value in [0,1)')
        if args.unmapped_reads and not args.refer:
            parser.error('--unmapped_reads needs -r/--refer')

        missing = []
        if args.group_panel and (args.umi_adapter or require_refer or args.pe_fastq or args.unmapped_reads):
            parser.error('--primer_panel grouping needs single-end --only_group_reads without -u or mapping')
        if args.umi_adapter is None and not args.group_panel:
            missing.append("-u/--umi_adapter")
        if args.save_path is None:
            missing.append("-s/--save_path")
        if require_refer and args.refer is None:
            missing.append("-r/--refer")
        if args.fastq is None:
            missing.append("-q/--fastq")

        if missing:
            sys.stderr.write(
                "usage: vault [-h] [-v] -u UMI_ADAPTER -s SAVE_PATH "
                + ("-r REFER " if require_refer else "")
                + "-q FASTQ\n"
                "             [-e ERROR] [-t THREAD] [-T THRESHOLD] [-b BASH_THREAD]\n"
                "             [-F ALLELE_FREQ] [-f SV_FREQ] [-p PE_FASTQ]\n"
                "             [-a {sr,map-ont,map-pb}]\n"
                "             [--minlength MINLENGTH] [--maxlength MAXLENGTH]\n"
                "             [--cutadapt_path CUTADAPT_PATH]\n"
                "             [--sv_caller {sniffles1,sniffles2}]\n"
                "             [--sniffles_path SNIFFLES_PATH]\n"
                "             [--unmapped_reads] [--group_filter]\n"
                "             [--only_group_reads]\n"
                "subcommands: \n"
                "       vault {summarize,consensus,position,circos,filter,vaf,perumi,vdj} ...\n\n"
                "ERROR: the following arguments are required: "
                + ", ".join(missing) + "\n"
            )
            sys.exit(1)

    return args
