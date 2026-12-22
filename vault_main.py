#!/usr/bin/env python3
# Chongwei 20190619
# Email: bicwei@gmail.com

import argparse
import hashlib
from pathlib import Path
import tempfile
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
import os
import multiprocessing
import re
import glob
import sys
import shlex
import shutil
import arguments
import time
from datetime import datetime
from tools import extract_mapped_reads, umi_group_filter, call_consensus, change_VCF_pos, draw_circos
from tools import read_length_filter
from tools import cutadapt27, sniffles1
from variants_calling import snv_calling, sv_calling
import logging
import gzip


def _is_group_only(args) -> bool:
    """Return True if running in 'grouping only' mode.

    Backward compatible with the old flag name (--only_group_reads).
    """
    return bool(getattr(args, "only_group_reads", False) or getattr(args, "only_group_fastq", False))


def _command_output(cmd, timeout=10):
    try:
        result = subprocess.run(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
            timeout=timeout,
        )
    except Exception as e:
        return "ERROR: %s" % e

    output = "\n".join(
        line.strip()
        for line in (result.stdout + "\n" + result.stderr).splitlines()
        if line.strip()
    )
    if output:
        return output
    return "no version output (exit code %s)" % result.returncode


def _first_version_line(output, needles=None):
    lines = [line.strip() for line in output.splitlines() if line.strip()]
    if not lines:
        return output

    if needles:
        for line in lines:
            lower = line.lower()
            if any(needle in lower for needle in needles):
                return line

    return lines[0]


def _tool_path(tool):
    if not tool:
        return "not used"
    return shutil.which(tool) or tool


def _tool_version(tool, version_args, needles=None):
    if not tool:
        return "not used"

    output = _command_output([tool] + list(version_args))
    return _first_version_line(output, needles)


def log_software_versions(args, cutadapt_bin, sniffles_bin=None):
    logging.info("%s    --------- software versions ---------"
                 % datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
    logging.info("VAULT:        %s", getattr(arguments, "vault_version", "unknown"))
    logging.info("python:       %s (%s)", sys.version.split()[0], sys.executable)
    logging.info("cutadapt:     %s (%s)",
                 _tool_version(cutadapt_bin, ["--version"]),
                 _tool_path(cutadapt_bin))
    logging.info("seqtk:        %s (%s)",
                 _tool_version("seqtk", [], ["version:"]),
                 _tool_path("seqtk"))

    if _is_group_only(args):
        logging.info("")
        return

    logging.info("minimap2:     %s (%s)",
                 _tool_version("minimap2", ["--version"]),
                 _tool_path("minimap2"))
    logging.info("samtools:     %s (%s)",
                 _tool_version("samtools", ["--version"], ["samtools"]),
                 _tool_path("samtools"))
    logging.info("bcftools:     %s (%s)",
                 _tool_version("bcftools", ["--version"], ["bcftools"]),
                 _tool_path("bcftools"))

    if sniffles_bin:
        sniffles_args = (
            ["--version"]
            if getattr(args, "sv_caller", "sniffles1") == "sniffles2"
            else ["-h"]
        )
        logging.info("sniffles:     %s (%s)",
                     _tool_version(sniffles_bin, sniffles_args, ["version"]),
                     _tool_path(sniffles_bin))
    logging.info("")


def validate_file(x):
    if not os.path.exists(x):
        raise argparse.ArgumentTypeError("{0} does not exist".format(x))
    return x


def find_all_index(adapt, search='N'):
    index = [x for x in range(adapt.find(search), len(adapt)) if adapt[x] == search]
    return index


def get_base_name(fq_path):
    """
    Return base name without directory and compressed/FASTQ extension.
    Examples:
        /path/nanopore_reads.fastq.gz -> nanopore_reads
        /path/nanopore_reads.300-20000.fastq.gz -> nanopore_reads.300-20000
        /path/nanopore_reads.fastq -> nanopore_reads
    """
    base = os.path.basename(fq_path)
    if base.endswith('.gz'):
        base = base[:-3]
    if base.endswith('.fastq') or base.endswith('.fq'):
        base = base.rsplit('.', 1)[0]
    return base


def filter_fastq_by_length_gz(fastq_in, min_len, max_len, save_path, base_name):
    """
    Filter reads by length and write gzipped FASTQ.
    This replaces read_length_filter.filter_length() in the main pipeline.
    """
    out_path = os.path.join(save_path, base_name + '.fastq.gz')

    if fastq_in.endswith('.gz'):
        fin = gzip.open(fastq_in, 'rt')
    else:
        fin = open(fastq_in, 'r')

    with fin, gzip.open(out_path, 'xt') as fout:
        while True:
            header = fin.readline()
            if not header:
                break
            seq = fin.readline()
            plus = fin.readline()
            qual = fin.readline()
            if (not re.match(r'^@\S',header) or not plus.startswith('+') or not seq.strip()
                    or len(seq.rstrip('\r\n')) != len(qual.rstrip('\r\n'))):
                raise ValueError(f'Invalid FASTQ record in {fastq_in}: {header[:80]!r}')

            L = len(seq.strip())
            if (min_len == 0 or L >= min_len) and (max_len == 0 or L <= max_len):
                fout.write(header)
                fout.write(seq)
                fout.write(plus)
                fout.write(qual)

    return out_path


def analyze_umi(args):
    """
    Run UMI extraction via check_umi.sh.
    This step splits the adapter into left flank / UMI / right flank,
    then runs 5'-UMI and 3'-UMI analysis in parallel.
    """
    # split UMI adapter into left flank, UMI, right flank
    args.umi_adapter = args.umi_adapter.upper()
    n_index = find_all_index(args.umi_adapter)
    if not n_index or n_index[0] == 0 or n_index[-1] == len(args.umi_adapter)-1:
        raise ValueError('The UMI adapter needs an N mask with a flank on each side')
    left_flank = args.umi_adapter[0:n_index[0]]
    right_flank = args.umi_adapter[n_index[-1] + 1:]
    umi = args.umi_adapter[n_index[0]:n_index[-1] + 1]
    logging.info("left_flank:   %s", left_flank)
    logging.info("umi:          %s", umi)
    logging.info("right_flank:  %s", right_flank)

    if not os.path.isdir(args.save_path):
        os.mkdir(args.save_path)

    inputs = [('umi_analysis', args.fastq)]
    if args.pe_fastq:
        inputs.append(('umi_analysis2', args.pe_fastq))
    jobs = [(name, fastq, end) for name, fastq in inputs for end in ('5','3')]
    workers = min(len(jobs), int(args.thread))
    script = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'check_umi.sh')
    with ThreadPoolExecutor(max_workers=workers) as pool:
        pending = []
        for name, fastq, end in jobs:
            cmd = ['bash', script, '-n', name, '-l', left_flank, '-u', umi, '-r', right_flank,
                   '-q', fastq, '-s', args.save_path, '-e', str(args.error),
                   '-t', str(max(1, int(args.thread)//workers)), '-'+end]
            logging.info("%s", shlex.join(cmd))
            pending.append(pool.submit(subprocess.run, cmd, check=True, stdout=subprocess.PIPE))
        for job in pending:
            job.result()


def extract_umi_reads(args):
    """
    Collect read IDs that contain UMI (5' or 3') and use seqtk subseq
    to extract their reads into <basename>_umi.fastq.gz (and .pe.fastq.gz if PE).
    """
    path = args.save_path
    base_name = get_base_name(args.fastq)
    outfastq = os.path.join(args.save_path, base_name + '_umi.fastq.gz')

    # collect read IDs with UMI, and call seqtk once
    five_fa = os.path.join(path, "umi_analysis", "5end_UMIs", "umi_analysis.05.adapter_with_right_flank.fasta")
    three_fa = os.path.join(path, "umi_analysis", "3end_UMIs", "umi_analysis.05.adapter_with_right_flank.fasta")
    five_name_file = os.path.join(path, "umi_analysis", "5.read.with.umi.name.lst")
    three_name_file = os.path.join(path, "umi_analysis", "3.read.with.umi.name.lst")
    both_name_file = os.path.join(path, "umi_analysis", "5_3.read.with.umi.name.lst")

    def collect_headers(fasta_path, header_path):
        """
        Collect read IDs from FASTA headers and write raw headers to header_path.
        Returns a list of read IDs.
        """
        names = []
        if not os.path.exists(fasta_path):
            return names
        with open(fasta_path, 'r') as fin, open(header_path, 'w') as fout:
            for line in fin:
                if line.startswith('>'):
                    fout.write(line)
                    header = line[1:].strip()
                    read_id = header.split()[0]
                    names.append(read_id)
        return names

    names5 = collect_headers(five_fa, five_name_file)
    names3 = collect_headers(three_fa, three_name_file)
    if args.pe_fastq:
        for end in ('5','3'):
            mate = os.path.join(path, 'umi_analysis2', end+'end_UMIs', 'umi_analysis2.05.adapter_with_right_flank.fasta')
            names5.extend(collect_headers(mate, os.path.join(path,'umi_analysis2',end+'.read.with.umi.name.lst')))

    all_names = sorted(set(names5) | set(names3))
    if not all_names:
        raise ValueError('No adapter-matched reads at either end')
    with open(both_name_file, 'w') as fh:
        for rid in all_names:
            fh.write(rid + "\n")

    cmd = (
        "set -C\nseqtk subseq "
        f"{shlex.quote(args.fastq)} {shlex.quote(both_name_file)} "
        f"| gzip -c > {shlex.quote(outfastq)}"
    )
    subprocess.run(
        ['bash', '-o', 'pipefail', '-c', cmd],
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT
    ).stdout.decode('utf-8').strip()

    if args.pe_fastq is not None:
        outfastq_pe = args.save_path + '/' + base_name + '_umi.pe.fastq.gz'
        cmd_pe = (
            "set -C\nseqtk subseq "
            f"{shlex.quote(args.pe_fastq)} {shlex.quote(both_name_file)} "
            f"| gzip -c > {shlex.quote(outfastq_pe)}"
        )
        subprocess.run(
            ['bash', '-o', 'pipefail', '-c', cmd_pe],
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT
        ).stdout.decode('utf-8').strip()
    else:
        outfastq_pe = None

    return outfastq, outfastq_pe


def _sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def _variant_outputs(folder, base, mode):
    import pysam
    bam = folder / (base + '.sv.sorted.bam')
    with pysam.AlignmentFile(str(bam), 'rb', require_index=True) as reader:
        reader.check_truncation()
    depth = folder / (base + '.coverage.txt')
    summary = folder / (base + '.coverage.3plus.txt')
    with depth.open() as f:
        covered = sum(int(line.split()[2]) >= 3 for line in f)
    if summary.read_text().split() != [base, str(covered)]:
        raise ValueError('Invalid depth summary for ' + base)
    files = [bam, Path(str(bam)+'.bai'), depth, summary]
    for kind in (['snv'] if mode == 'sr' else ['snv','sv']):
        vcf = folder / 'vcf' / (base+'.'+kind+'.vcf')
        with vcf.open() as f:
            header = next((line for line in f if not line.startswith('##')), '')
            if not header.startswith('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO'):
                raise ValueError('Missing VCF header: '+str(vcf))
            if any(len(line.rstrip('\n').split('\t')) < 8 for line in f):
                raise ValueError('Malformed VCF: '+str(vcf))
        files.append(vcf)
    return {str(p.relative_to(folder)): _sha(p) for p in files}


def _finished(folder, base, mode, inputs):
    try:
        record = json.loads((folder/'.complete.json').read_text())
        return (isinstance(record, dict) and record.get('inputs') == inputs and
                record.get('outputs') == _variant_outputs(folder, base, mode))
    except (OSError, ValueError, IndexError):
        return False


class ProcessUmi:
    """Run variant calling on FASTQ groups produced by the dispatcher."""

    # ========= Step2: per-UMI variant calling (parallel) =========
    @staticmethod
    def _variant_worker(
        save_path,
        bash_thread,
        align_mode,
        refer,
        fastq1,
        fastq2,
        base,
        sv_caller,
        sniffles_bin,
        sniffles_min_support,
    ):
        """
        Worker that actually runs snv_calling / sv_calling in multiprocessing.Pool.
        Each worker operates on a single UMI group (one per-UMI FASTQ).
        """
        vcf_dir = os.path.join(save_path, "vcf")
        os.makedirs(vcf_dir, exist_ok=True)

        fastq_file = (fastq1, fastq2) if fastq2 else fastq1

        snv_calling(save_path, bash_thread, align_mode, refer, fastq_file, base)
        if align_mode != "sr":
            sv_calling(
                save_path,
                bash_thread,
                refer,
                fastq_file,
                base,
                sv_caller=sv_caller,
                sniffles_bin=sniffles_bin,
                min_support=sniffles_min_support,
            )

    @staticmethod
    def _variant_worker_from_task(task):
        """
        Run one queued per-UMI variant-calling task and return its group name.

        This wrapper lets Pool.imap_unordered() report completed groups as they
        finish, instead of queuing every task with apply_async() and checking
        errors only after all workers have joined.
        """
        dest, base, mode, inputs = Path(task[0]), task[6], task[2], task[-1]
        # Never accept stale files after a failed command. Publish the marker last.
        stage = Path(tempfile.mkdtemp(prefix=base+'.', dir=dest.parent.parent))
        ProcessUmi._variant_worker(str(stage), *task[1:-1])
        outputs = _variant_outputs(stage, base, mode)
        (dest/'vcf').mkdir(exist_ok=True, parents=True)
        marker = dest/'.complete.json'
        marker.write_text('{}')
        for path in list(stage.glob('*')) + list((stage/'vcf').glob('*')):
            if path.is_file():
                path.replace(dest / path.relative_to(stage))
        (stage/'vcf').rmdir()
        record = stage/'complete.json'
        record.write_text(json.dumps(dict(inputs=inputs, outputs=outputs), sort_keys=True))
        record.replace(marker)
        stage.rmdir()
        return base

    @staticmethod
    def run_variant_on_grouped_fastq(args):
        """
        Step2: run per-UMI variant calling on existing per-UMI FASTQ files.

        Input FASTQ:
            grouped_reads/perfect_umi/*.fastq.gz

        For each group <base>, the worker will output:
            per_umi_process/perfect_umi/<base>/vcf/<base>.snv.vcf
            per_umi_process/perfect_umi/<base>/vcf/<base>.sv.vcf (if not SR mode)

        This function uses multiprocessing.Pool with args.thread workers.
        """
        root = os.path.join(args.save_path, "grouped_reads", "perfect_umi")
        files = set(os.listdir(root))
        bases = {n[:-9] for n in files if n.endswith('.fastq.gz') and not n.endswith('.read2.fastq.gz')}
        mates = {n[:-15] for n in files if n.endswith('.read2.fastq.gz')}
        if not bases or (mates and mates != bases) or (getattr(args,'pe_fastq',None) and mates != bases):
            raise ValueError('Missing or unpaired UMI inputs: '+root)
        for name in ('grouping.json', 'panel_grouping.json'):
            manifest = os.path.join(args.save_path, 'grouped_reads', name)
            if os.path.exists(manifest):
                with open(manifest) as fh:
                    info = json.load(fh)
                    if not info.get('complete') or info.get('groups', len(bases)) != len(bases):
                        raise ValueError('Incomplete UMI grouping: '+manifest)

        if args.align_mode != "sr" and not getattr(args, "sniffles_bin", None):
            try:
                args.sniffles_bin = sniffles1.resolve_sniffles(
                    getattr(args, "sniffles_path", None),
                    getattr(args, "sv_caller", "sniffles1"),
                )
            except FileNotFoundError as e:
                logging.error(str(e))
                raise

        sv_caller = getattr(args, "sv_caller", "sniffles1")
        sniffles_min_support = getattr(args, "sniffles_min_support", 3)

        perumi_root = os.path.join(args.save_path, "per_umi_process", "perfect_umi")
        os.makedirs(perumi_root, exist_ok=True)

        existing = {entry.name for entry in os.scandir(perumi_root) if entry.is_dir()}
        if existing - bases:
            raise ValueError('Unexpected output groups; use a fresh directory')
        tools = ['minimap2','samtools','bcftools']
        if args.align_mode != 'sr':
            tools.append(args.sniffles_bin)
        config = dict(schema=1, reference=_sha(args.refer), mode=args.align_mode,
                      caller=sv_caller, support=sniffles_min_support,
                      tools={str(t):_sha(shutil.which(t) or t) for t in tools})
        tasks = []
        for fname in sorted(files):
            if not fname.endswith(".fastq.gz"):
                continue
            if fname.endswith(".read2.fastq.gz"):
                # read2 is handled together with read1
                continue

            base = fname[:-len(".fastq.gz")]
            fastq1 = os.path.join(root, fname)
            fastq2_path = os.path.join(root, base + ".read2.fastq.gz")
            fastq2 = fastq2_path if os.path.exists(fastq2_path) else None

            save_path = os.path.join(perumi_root, base)
            inputs = dict(config, r1=_sha(fastq1), r2=_sha(fastq2) if fastq2 else None)
            if _finished(Path(save_path), base, args.align_mode, inputs):
                logging.info("Verified complete group %s", base)
                continue

            tasks.append((
                save_path,
                args.bash_thread,
                args.align_mode,
                args.refer,
                fastq1,
                fastq2,
                base,
                sv_caller,
                getattr(args, "sniffles_bin", None),
                sniffles_min_support,
                inputs,
            ))

        if not tasks:
            logging.info("All UMI groups verified under %s", root)
            return

        qc = Path(perumi_root).parent/'group_qc.json'
        if qc.exists():
            prior = json.loads(qc.read_text())
            prior['complete'] = False
            qc.write_text(json.dumps(prior))
        logging.info("%s    Start per-UMI variant calling on %d grouped FASTQ files ..."
                     % (datetime.now().strftime("%Y-%m-%d %H:%M:%S"), len(tasks)))

        worker_count = max(1, min(int(args.thread), len(tasks)))
        logging.info(
            "%s    Run per-UMI variant calling with %d worker process(es); "
            "each worker uses %d bash thread(s)."
            % (
                datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
                worker_count,
                int(args.bash_thread),
            )
        )

        completed = 0
        try:
            with multiprocessing.Pool(worker_count) as pool:
                for base in pool.imap_unordered(
                    ProcessUmi._variant_worker_from_task,
                    tasks,
                    chunksize=1,
                ):
                    completed += 1
                    if not getattr(args, "silence", False):
                        logging.info(
                            "Finished per-UMI variant calling for %s "
                            "(%d/%d)",
                            base,
                            completed,
                            len(tasks),
                        )
        except Exception:
            logging.exception(
                "Per-UMI variant calling failed after %d/%d completed group(s).",
                completed,
                len(tasks),
            )
            raise

        logging.info("%s    Per-UMI variant calling finished"
                     % datetime.now().strftime("%Y-%m-%d %H:%M:%S"))


def final_clean_up(args):
    """
    Aggregate per-UMI VCFs, apply UMI group filtering (optional),
    and produce final SNV/Indel and SV call sets.
    """
    logging.info("%s    Start aggregating per-UMI VCFs and applying final filters ..."
                 % datetime.now().strftime("%Y-%m-%d %H:%M:%S"))

    root = os.path.join(args.save_path, 'per_umi_process')
    groups = {e.name for e in os.scandir(os.path.join(root, 'perfect_umi')) if e.is_dir()}
    for kind in (['snv'] if args.align_mode == 'sr' else ['snv','sv']):
        for group in groups:
            expected = os.path.join(root,'perfect_umi',group,'vcf',group+'.'+kind+'.vcf')
            if not os.path.isfile(expected):
                raise FileNotFoundError('Incomplete group output: '+expected)
        pattern = os.path.join(glob.escape(root),'perfect_umi','*','vcf','*.'+kind+'.vcf')
        if len(glob.glob(pattern)) != len(groups):
            raise ValueError('Unexpected additional VCFs under '+root)
        target = os.path.join(root,'all_'+kind+'_from_perfect_umi.vcf')
        find_vcf_files(pattern,target)
    umi_group_filter.run_qc(root,args,args.group_filter,args.align_mode != 'sr')

    logging.info("%s    Final VCF aggregation and filtering finished"
                 % datetime.now().strftime("%Y-%m-%d %H:%M:%S"))


def find_vcf_files(file_regex, allvcf):
    """
    Concatenate per-UMI VCFs that match file_regex into a single VCF (allvcf),
    with the VCF ID column set to the group directory name.
    """
    file_list = sorted(glob.glob(str(file_regex)))
    if len(file_list) >= 1:
        with open(allvcf, 'w') as of, open(file_list[0], 'r') as header:
            for line in header:
                if line.startswith('##'):
                    if line.startswith("##INFO=<ID=MQ,") and "Type=Integer" in line:
                        line = line.replace("Type=Integer", "Type=Float", 1)
                    of.writelines(line)
                elif line.startswith('#'):
                    of.writelines(line)

            for vcf in file_list:
                sample_id = os.path.basename(os.path.dirname(os.path.dirname(vcf)))
                with open(vcf) as vcf_file:
                    for line in vcf_file:
                        if not line.startswith('#'):
                            fields = line.rstrip('\n').split('\t')
                            fields[2] = sample_id
                            of.write('\t'.join(fields) + '\n')

    else:
        sys.stderr.write("No VCF file detected! Please check %s\n" % file_regex)
        sys.exit(1)


def auto_summarize_after_main(args, original_fastq):
    """
    Run `vault summarize` automatically after a successful full VAULT run.

    Use the original input FASTQ instead of args.fastq, because args.fastq may
    be replaced by length-filtered or mapped-read intermediates during analysis.
    """
    if _is_group_only(args):
        return

    vault_script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "vault")
    cmd = [
        sys.executable,
        vault_script,
        "summarize",
        "-q",
        original_fastq,
        "-s",
        args.save_path,
        "-r",
        args.refer,
        "-T",
        "0.01",
    ]
    if getattr(args, "unmapped_reads", False):
        cmd.append("--unmapped_reads")

    cmd_text = " ".join(shlex.quote(x) for x in cmd)
    logging.info("%s    Start automatic VAULT summarize ..."
                 % datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
    logging.info("auto summarize command: %s", cmd_text)
    subprocess.run(cmd, check=True)
    logging.info("%s    Automatic VAULT summarize finished"
                 % datetime.now().strftime("%Y-%m-%d %H:%M:%S"))


def check_tools(args, cutadapt_bin, sniffles_bin=None):
    """Sanity check external dependencies.

    VAULT has two very different execution paths:
      1) Full pipeline (alignment + per-UMI variant calling)
      2) Grouping-only (--only_group_reads): extract UMIs and write per-UMI FASTQ files

    In grouping-only mode we intentionally *do not* require alignment/variant tools
    (minimap2/samtools/bcftools/sniffles), because they are never invoked.
    """

    # cutadapt (adapter / UMI extraction)
    if call_consensus.check_tool(cutadapt_bin) is not True:
        logging.warning('ERROR: "cutadapt" is not available / not executable: %s', cutadapt_bin)
        sys.exit(1)

    # seqtk (FASTQ sub-selection to build per-UMI FASTQs)
    if call_consensus.check_tool("seqtk") is not True:
        logging.warning('ERROR: "seqtk" is not available.')
        sys.exit(1)

    # Optional pre-alignment still needs mapping tools in group-only mode.
    if args.unmapped_reads and (not shutil.which('minimap2') or not shutil.which('samtools')):
        raise ValueError('--unmapped_reads requires minimap2 and samtools')
    if _is_group_only(args):
        return

    # Alignment + variant calling dependencies
    if call_consensus.check_tool("minimap2") is not True:
        logging.warning('ERROR: "minimap2" is not available.')
        sys.exit(1)

    if call_consensus.check_tool("samtools") is not True:
        logging.warning('ERROR: "samtools" is not available.')
        sys.exit(1)

    if call_consensus.check_tool("bcftools") is not True:
        logging.warning('ERROR: "bcftools" is not available.')
        sys.exit(1)

    # SV caller is only required for long-read modes
    if getattr(args, "align_mode", None) in ("map-ont", "map-pb", "lr:hq"):
        if call_consensus.check_tool(sniffles_bin or "sniffles") is not True:
            logging.warning('ERROR: "sniffles" is not available: %s', sniffles_bin)
            sys.exit(1)


def main():
    args = arguments.get_argparse()
    if any(os.path.lexists(os.path.join(args.save_path, name))
           for name in ('umi_analysis','umi_analysis2','grouped_reads')):
        raise ValueError('Use a fresh grouping output path (-s); existing results will not be mixed')
    if args.group_panel:
        if not os.path.isdir(args.save_path):
            os.makedirs(args.save_path, exist_ok=True)
        ctime = datetime.now().strftime("%Y%m%d_%H.%M.%S")
        log_file = os.path.join(args.save_path, ctime + '_vault.log')
        logging.basicConfig(level=logging.DEBUG,
                            format='%(message)s',
                            filename=log_file,
                            filemode='w')
        logging.getLogger().addHandler(logging.StreamHandler(sys.stdout))
        logging.info(" ".join(sys.argv))
        logging.info("VAULT:        %s", getattr(arguments, "vault_version", "unknown"))
        logging.info("python:       %s (%s)", sys.version.split()[0], sys.executable)
        logging.info("group panel:  %s", args.group_panel)
        logging.info("fastq file:   %s", args.fastq)
        logging.info("UMI threshold: %s", args.threshold)
        logging.info("save path:    %s", args.save_path)
        from tools.vdj_primers import group_panel
        return group_panel(args)
    original_fastq = args.fastq

    # Resolve cutadapt path (possibly version 2.7); exit if not found.
    try:
        cutadapt_bin = cutadapt27.resolve_cutadapt(
            getattr(args, "cutadapt_path", None)
        )
    except FileNotFoundError as e:
        sys.stderr.write(str(e) + "\n")
        sys.exit(1)

    sniffles_bin = None
    if (
        getattr(args, "align_mode", None) in ("map-ont", "map-pb", "lr:hq")
        and not _is_group_only(args)
    ):
        try:
            sniffles_bin = sniffles1.resolve_sniffles(
                getattr(args, "sniffles_path", None),
                getattr(args, "sv_caller", "sniffles1"),
            )
        except FileNotFoundError as e:
            sys.stderr.write(str(e) + "\n")
            sys.exit(1)

    if not os.path.isdir(args.save_path):
        os.makedirs(args.save_path, exist_ok=True)

    ctime = datetime.now().strftime("%Y%m%d_%H.%M.%S")
    log_file = args.save_path + '/' + ctime + '_vault.log'
    logging.basicConfig(level=logging.DEBUG,
                        format='%(message)s',
                        filename=log_file,
                        filemode='w')
    logging.getLogger().addHandler(logging.StreamHandler(sys.stdout))

    logging.info(" ".join(sys.argv))
    logging.info("\n%s    --------- received arguments ---------" % datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
    logging.info("umi adapter:    %s", args.umi_adapter)
    logging.info("fastq file:     %s", args.fastq)
    if args.pe_fastq is not None:
        logging.info("read2 file:    %s", args.pe_fastq)
    logging.info("refer file:     %s", args.refer)
    logging.info("requested adapter error rate: %s", args.error)
    logging.info("align mode:     %s", args.align_mode)
    logging.info("thread:         %s", args.thread)
    logging.info("UMI threshold:  %s", args.threshold)
    logging.info("save path:      %s", args.save_path)
    logging.info("cutadapt bin:   %s", cutadapt_bin)
    if sniffles_bin:
        logging.info("sv caller:      %s", getattr(args, "sv_caller", "sniffles1"))
        logging.info("sniffles bin:   %s", sniffles_bin)
        logging.info("sniffles min support: %s",
                     getattr(args, "sniffles_min_support", 3))
    logging.info("")
    log_software_versions(args, cutadapt_bin, sniffles_bin)

    # export cutadapt path to environment, used by check_umi.sh
    os.environ["VAULT_CUTADAPT_BIN"] = cutadapt_bin
    if sniffles_bin:
        args.sniffles_bin = sniffles_bin
        os.environ["VAULT_SNIFFLES_BIN"] = sniffles_bin

    check_tools(args, cutadapt_bin, sniffles_bin)

    # ====== Step0: read length filter (optional) ======
    if args.minlength != 0 or args.maxlength != 0:
        if args.pe_fastq is not None:
            logging.info("ERROR! Pair-end fastq file provided: %s", args.pe_fastq)
            logging.info("ERROR! NO NEED for read length filter for short reads!")
            logging.info("ERROR! Please run without --minlength and --maxlength")
            sys.exit(1)

        if args.maxlength == 0:
            logging.info("%s    Start filtering reads by length >= %d ..."
                         % (datetime.now().strftime("%Y-%m-%d %H:%M:%S"), args.minlength))
        else:
            logging.info("%s    Start filtering reads by length %d - %d ..."
                         % (datetime.now().strftime("%Y-%m-%d %H:%M:%S"), args.minlength, args.maxlength))

        base0 = get_base_name(args.fastq)
        if args.maxlength == 0:
            label = f"{args.minlength}+"
        else:
            label = f"{args.minlength}-{args.maxlength}"
        filtered_basename = f"{base0}.{label}"
        logging.info("Filtered fastq basename will be %s", filtered_basename)

        args.fastq = filter_fastq_by_length_gz(
            args.fastq,
            args.minlength,
            args.maxlength,
            args.save_path,
            filtered_basename
        )

    # ====== Step1: extract mapped reads (optional) ======
    if args.unmapped_reads is True:
        logging.info("%s    Start extracting mapped reads ..."
                     % datetime.now().strftime("%Y-%m-%d %H:%M:%S"))

        save_path = args.save_path + '/'
        file_name = get_base_name(args.fastq)

        extract_mapped_reads.pre_alignment(args, save_path, file_name)
        extract_mapped_reads.extract_reads_by_name(args, save_path, file_name)

        mapped_fastq = save_path + file_name + '.mapped.fastq'
        if os.path.exists(mapped_fastq):
            subprocess.run(["gzip", "-f", mapped_fastq], check=True,
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            args.fastq = mapped_fastq + '.gz'
        else:
            args.fastq = mapped_fastq

        if args.pe_fastq is not None:
            mapped_fastq_pe = save_path + file_name + '.read2.mapped.fastq'
            if os.path.exists(mapped_fastq_pe):
                subprocess.run(["gzip", "-f", mapped_fastq_pe], check=True,
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE)
                args.pe_fastq = mapped_fastq_pe + '.gz'
            else:
                args.pe_fastq = mapped_fastq_pe

    # ====== Step2: UMI extraction ======
    from tools.umi_error import match_tolerance
    from tools.umi_grouping import group
    calibration = match_tolerance(args)
    args.error = str(calibration['tolerance'])
    logging.info("error rate:     %s", args.error)
    logging.info("%s    Start extracting UMIs from reads ..."
                 % datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
    analyze_umi(args)

    logging.info("Index UMI observations and dispatch templates after -T")
    mask = args.umi_adapter[args.umi_adapter.index('N'):args.umi_adapter.rindex('N')+1]
    group(args, mask, calibration, paths=extract_umi_reads(args))

    # ====== Step5: per-UMI variant calling + final aggregation ======
    if _is_group_only(args):
        logging.info("%s    --only_group_reads is set: skip per-UMI variant calling and final aggregation."
                     % datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
        logging.info("\n%s    ------------ Jobs done (grouping only)! ------------\n"
                     % datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
    else:
        logging.info("%s    Start per-UMI variant calling ..."
                     % datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
        ProcessUmi.run_variant_on_grouped_fastq(args)

        final_clean_up(args)

        auto_summarize_after_main(args, original_fastq)
        logging.info("\n%s    ------------ Jobs done! ------------\n"
                     % datetime.now().strftime("%Y-%m-%d %H:%M:%S"))


if __name__ == '__main__':
    main()
