#!/usr/bin/env python3
# Chongwei 20191203
# bicwei@gmail.com

import argparse
import os
import shlex
import subprocess
import re
import sys


def get_argparse():
    parser = argparse.ArgumentParser(description='This is for extracting mapped reads')
    parser.add_argument('-s', '--save_path', type=str, help='path/to/save/ default:[dir/to/fastq]')
    parser.add_argument('-r', '--refer', type=validate_file, required=True, help='path/to/ref.fa')
    parser.add_argument('-q', '--fastq', type=validate_file, required=True, help='path/to/reads.fastq')
    parser.add_argument('-a', '--align_mode', type=str, default='map-ont',
                        choices=['sr', 'map-ont', 'map-pb'], help='parameter in alignment, minimap2 -ax [sr|map-ont|map-pb]')
    parser.add_argument('-t', '--thread', type=int, default='56', help='thread/process number, default: [56]')
    parser.add_argument('-p', '--pe_fastq', type=str, help='read2.fastq for illumina pair-end sequencing')

    args = parser.parse_args()
    if args.pe_fastq is not None:
        args.align_mode = 'sr'

    return args


def validate_file(x):
    if not os.path.exists(x):
        raise argparse.ArgumentTypeError("{0} does not exist".format(x))
    return x


def pre_alignment(args, save_path, file_name):
    fastq_inputs = shlex.quote(args.fastq)
    if args.pe_fastq is not None:
        fastq_inputs += " " + shlex.quote(args.pe_fastq)
    sam = shlex.quote(save_path + file_name + '.sam')
    bam = shlex.quote(save_path + file_name + '.bam')
    log = shlex.quote(save_path + file_name + '_alignment_summary.log')
    cmd = """minimap2 -t {thread} -ax {ax} {refer} {fastq} > {sam} 2>>{log}
             samtools sort -@ {thread} {sam} -o {bam} 2>>{log}
             samtools index -@ {thread} {bam}
             echo {name}_samtools_flagstat {sam} >> {log}
             samtools flagstat {sam} >> {log}
             awk '!/^@/' {sam} | cut -f 3 | sort | uniq -c | sort -n >> {log}""".format(thread=args.thread,
                                                                                       ax=shlex.quote(args.align_mode),
                                                                                       refer=shlex.quote(args.refer),
                                                                                       fastq=fastq_inputs,
                                                                                       name=shlex.quote(file_name),
                                                                                       sam=sam,
                                                                                       bam=bam,
                                                                                       log=log)
    subprocess.run(['bash', '-eo', 'pipefail', '-c', cmd], check=True)


def extract_reads_by_name(args, save_path, file_name):
    sam = shlex.quote(save_path + file_name + '.sam')
    name_lst = shlex.quote(save_path + file_name + '.mapped.lst')
    mapped_fastq = shlex.quote(save_path + file_name + '.mapped.fastq')
    cmd = """samtools view -F 4 {sam} | cut -f1 | sort -u > {name_lst}
             seqtk subseq {fastq} {name_lst} | seqtk seq -l0 > {mapped_fastq}""".format(fastq=shlex.quote(args.fastq),
                                                                                        sam=sam,
                                                                                        name_lst=name_lst,
                                                                                        mapped_fastq=mapped_fastq)
    subprocess.run(['bash', '-eo', 'pipefail', '-c', cmd], check=True)

    if args.pe_fastq is not None:
        cmd = "seqtk subseq {fastq} {name_lst} | seqtk seq -l0 > {mapped_fastq}".format(
            fastq=shlex.quote(args.pe_fastq),
            name_lst=name_lst,
            mapped_fastq=shlex.quote(save_path + file_name + '.read2.mapped.fastq'),
        )
        subprocess.run(['bash', '-eo', 'pipefail', '-c', cmd], check=True)


def get_name(args):
    save_path = args.save_path

    split = re.split(r'/', args.fastq)
    file_name = split[-1]
    file_name = re.sub(r'\.(?:fastq|fq|fasta|fa)(?:\.gz)?$', '', file_name)

    if not save_path:
        if not split[1:]:
            save_path = './'
        else:
            save_path = os.path.dirname(args.fastq)

    if not os.path.isdir(save_path):
        os.mkdir(save_path)
    save_path = save_path + "/"

    return save_path, file_name


def extract_main(args):
    [save_path, file_name] = get_name(args)

    print("\n-------------- received arguments -------------")
    print("fastq file :   %s" % args.fastq)
    if args.pe_fastq is not None:
        print("read2 file :   %s" % args.pe_fastq)
    print("save path  :   %s" % args.save_path)
    print("align mode :   %s" % args.align_mode)
    print("refer file :   %s\n" % args.refer)

    pre_alignment(args, save_path, file_name)
    extract_reads_by_name(args, save_path, file_name)
    print("\nextract mapped reads done!\n")
    sys.exit(0)


if __name__ == '__main__':
    args = get_argparse()
    extract_main(args)
