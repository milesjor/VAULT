#!/usr/bin/env python3

from collections import Counter, defaultdict
from pathlib import Path
import csv
from .umi_group_filter import PASS, info_fields, load_reference, records, snv_record
from .vaf_calculator import qc_counts, write_vaf
import sys
import logging
from datetime import datetime
import os
import glob
import gzip
import json


def check_read_number(checked_fastq):
    paths = sorted(glob.glob(checked_fastq)) or [checked_fastq]
    total = 0

    for path in paths:
        opener = gzip.open if path.endswith(".gz") else open
        name = path[:-3] if path.endswith(".gz") else path

        if name.endswith((".fastq", ".fq")):
            lines = 0
            with opener(path, "rt") as infile:
                for _ in infile:
                    lines += 1
            total += lines // 4

        elif name.endswith((".fasta", ".fa")):
            with opener(path, "rt") as infile:
                total += sum(1 for line in infile if line.startswith(">"))

    return str(total)


def format_number(value):
    if isinstance(value, float):
        text = ("%.6f" % value).rstrip("0").rstrip(".")
        return text if text else "0"
    return str(value)


def summarize_numeric_values(values):
    if not values:
        return 'NA'

    values = sorted(values)
    count = len(values)
    total = sum(values)
    avg = total / count
    if count % 2 == 1:
        median = values[count // 2]
    else:
        median = (values[count // 2 - 1] + values[count // 2]) / 2

    return ",".join([
        format_number(avg),
        format_number(median),
        format_number(values[0]),
        format_number(values[-1]),
    ])


def summarize_snvs(root,ref_size,lengths,depth,counts,threshold):
    summary = root/'summary'
    write_vaf(root,depth,counts)
    full = {g for g,n in lengths.items() if n>=.95*ref_size}
    with (summary/'pass.95p.group.lst').open('w') as passed, \
            (summary/'pass.coverage.3plus.length.txt').open('w') as cov, \
            (summary/'pass.coverage.3plus.length.95p.txt').open('w') as high:
        for g,n in sorted(lengths.items()):
            print(g,n,file=cov)
            if g in full:
                print(g,file=passed)
                print(g,n,file=high)
    with (root/'group_decisions.tsv').open() as f, \
            (summary/'all.coverage.3plus.length.txt').open('w') as out:
        for r in csv.DictReader(f,delimiter='\t'):
            print(r['group'],r['covered_bp'],file=out)
    logging.info('covered_region_of_molecule(avg,median,min,max) is: %s',summarize_numeric_values(lengths.values()))
    logging.info('p95_coverage_molecule is: %s',len(full))
    low = {k:n for k,n in counts.items() if n/depth[k[:2]] < threshold}
    snvs = Counter()
    with (root/PASS).open() as src, (summary/(PASS[:-4]+'.95p.vcf')).open('w') as high, \
            (summary/(PASS[:-4]+'.snvONLY.vcf')).open('w') as out, \
            (summary/(PASS[:-4]+'.snvONLY.somatic.vcf')).open('w') as rare:
        for line in src:
            if line.startswith('#'):
                for f in (high,out,rare):
                    f.write(line)
                continue
            row = line.rstrip().split('\t')
            g = row[2]
            if g in full:
                high.write(line)
            if snv_record(row):
                snvs[g]+=1
                out.write(line)
                if (row[0],int(row[1]),row[3],row[4]) in low:
                    rare.write(line)
    loads=[]
    with (summary/'pass.1molecule_2snv_3coverage_4divide.txt').open('w') as f, \
            (summary/'pass.snv.count.per.group.txt').open('w') as c:
        for g,n in sorted(lengths.items()):
            print(snvs[g],g,file=c)
            print(g,snvs[g],n,snvs[g]/n if n else 'NA',file=f)
            if n:
                loads.append(snvs[g]*ref_size/n)
    with (summary/'pass.somatic.1count.2snv.txt').open('w') as f:
        for (chrom,pos,ref,alt),n in sorted(low.items()):
            print(n,pos,ref,alt,chrom,file=f)
    bp=sum(lengths.values())
    logging.info('covered_group_bases is: %s',bp)
    logging.info('molecule_with_snv is: %s',len(snvs))
    logging.info('total_snv_number is: %s',sum(snvs.values()))
    logging.info('unique_snv_number is: %s',len(counts))
    logging.info('snv_alleles_with_single_covered_group is: %s',sum(depth[k[:2]]==1 for k in counts))
    logging.info('normalized_snv_number_per_molecule(avg,median,min,max) is: %s',summarize_numeric_values(loads))
    logging.info('total_somatic_snv_number is: %s',sum(low.values()))
    logging.info('unique_somatic_snv_number is: %s',len(low))
    logging.info('somatic_snv_load_per_Mbp is: %s',sum(low.values())*1e6/bp if bp else 'NA')


def summarize_sv(root,meta,passing):
    """SV-positive groups / exactly the same passed group population."""
    pos = defaultdict(set)
    events = Counter()
    types = Counter()
    if meta['sv_file']:
        for r in records(root/meta['sv_file']):
            if r[2] not in passing:
                raise ValueError('SV outside pass list: '+r[2])
            info = info_fields(r[7])
            kind = info.get('SVTYPE','OTHER')
            pos['all'].add(r[2])
            pos[kind].add(r[2])
            types[kind]+=1
            events[r[0],int(r[1]),kind,info.get('SVLEN','.'),info.get('CHR2',r[0]),info.get('END','.')]+=1
    with (root/'summary/all_sv.1count.2pos.3type.4length.txt').open('w') as f:
        for (chrom,p,kind,length,chrom2,end),n in sorted(events.items()):
            print(n,p,kind,length,chrom,chrom2,end,file=f)
    for kind,label in [('all','sv'),('DEL','deletion'),('INS','insertion'),('INV','inversion'),('DUP','duplication')]:
        n = len(pos[kind])
        pct = f'{100*n/len(passing):.2f}%' if passing and meta['sv_file'] else 'NA'
        logging.info('molecule_with_%s is: %s/%s',label,n if meta['sv_file'] else 'NA',pct)
        if kind!='all':
            logging.info('total_%s is: %s',label,types[kind] if meta['sv_file'] else 'NA')
    logging.info('total_sv_number is: %s',sum(events.values()) if meta['sv_file'] else 'NA')
    logging.info('unique_sv_number is: %s',len(events) if meta['sv_file'] else 'NA')


def read_usage(args):
    path = args.save_path
    root = Path(path)/'per_umi_process'
    meta,lengths,depth,counts = qc_counts(root)
    raw_fastq = args.fastq
    unmapped_reads = args.unmapped_reads

    raw_read_number = check_read_number(raw_fastq)
    logging.info("raw_read_number is: %s" % raw_read_number)

    # 新实现：兼容 .mapped.fastq 和 .mapped.fastq.gz，并在缺失时安全返回 0
    if unmapped_reads is True:
        pattern_plain = os.path.join(path, '*.mapped.fastq')
        pattern_gz = os.path.join(path, '*.mapped.fastq.gz')

        if glob.glob(pattern_plain):
            used_read_number = check_read_number(pattern_plain)
        elif glob.glob(pattern_gz):
            used_read_number = check_read_number(pattern_gz)
        else:
            logging.warning("No *.mapped.fastq[.gz] found under %s", path)
            used_read_number = "0"
    else:
        used_read_number = "N/A"

    logging.info("used_read_number is: %s" % used_read_number)

    reads_with_umi = 'NA'
    ids = set()
    for end in ('5','3'):
        src = Path(path)/'umi_analysis'/(end+'end_UMIs')/'umi_analysis.05.adapter_with_right_flank.fasta'
        if not src.is_file():
            break
        with src.open() as f:
            ids.update(line.split()[0] for line in f if line.startswith('>'))
    else:
        reads_with_umi = len(ids)
    logging.info("reads_with_umi is: %s" % reads_with_umi)
    manifest = os.path.join(path, 'grouped_reads', 'grouping.json')
    if not os.path.isfile(manifest):
        manifest = os.path.join(path, 'grouped_reads', 'panel_grouping.json')
    if os.path.isfile(manifest):
        with open(manifest) as fh:
            grouping = json.load(fh)
        if not grouping.get('complete'):
            raise ValueError('Incomplete UMI grouping: '+manifest)
        logging.info('reads_with_umi counts adapter hits before mask and conflict checks (R1).')
        for field in ('ambiguous','assigned','exact_retained','rescued_reads','retained'):
            logging.info('UMI templates %s: %s',field,grouping[field])

    logging.info('detected_molecule_number is: %s',meta['groups'])
    logging.info('detected_passed_molecule_number is: %s',len(lengths))
    ref_size = sum(map(len,load_reference(Path(args.refer)).values()))
    logging.info('refer_seq_length is: %s',ref_size)
    summarize_snvs(root,ref_size,lengths,depth,counts,args.somatic_VAF)
    summarize_sv(root,meta,lengths)


def summarize_main(args):
    per_umi_dir = os.path.join(args.save_path, "per_umi_process")
    if not os.path.isdir(per_umi_dir):
        raise FileNotFoundError(
            "VAULT per_umi_process folder not found: %s. "
            "Please check -s/--save_path points to a finished VAULT result folder."
            % per_umi_dir
        )

    os.makedirs(os.path.join(per_umi_dir, "summary"), exist_ok=True)

    ctime = datetime.now().strftime("%Y%m%d_%H.%M.%S")
    log_file = args.save_path + '/per_umi_process/summary/' + ctime + '_vault_summary.txt'
    logging.basicConfig(level=logging.DEBUG,
                        format='%(message)s',
                        filename=log_file,
                        filemode='w')
    logging.getLogger().addHandler(logging.StreamHandler(sys.stdout))

    logging.info(" ".join(sys.argv))
    logging.info("\n-------------- received arguments -------------")
    logging.info("-vault path:             %s" % args.save_path)
    logging.info("-raw fastq file:         %s" % args.fastq)
    logging.info("-reference sequence:     %s" % args.refer)
    logging.info("-somatic VAF threshold:  %s" % args.somatic_VAF)
    logging.info("-unmapped reads?:        %s" % args.unmapped_reads)
    logging.info("-result saved in:        %s" % (args.save_path + "/per_umi_process/summary/\n"))

    read_usage(args)

    logging.info("\n------------ Jobs done! ------------\n")

    # 把 summarize 的输出内容 append 到主 vault log 末尾
    try:
        main_logs = glob.glob(os.path.join(args.save_path, "*_vault.log"))
        if main_logs:
            # 按文件名排序（YYYYmmdd_HH.MM.SS_vault.log），最后一个就是最新的一次 vault run
            main_logs_sorted = sorted(main_logs)
            main_log = main_logs_sorted[-1]

            with open(log_file, "r") as sf, open(main_log, "a") as mf:
                mf.write("\n\n===== VAULT summarize output (%s) =====\n" % ctime)
                mf.writelines(sf.readlines())
        else:
            logging.warning("No main vault log (*_vault.log) found under %s, skip appending summarize output.",
                            args.save_path)
    except Exception as e:
        logging.warning("Failed to append summarize output to main VAULT log: %s", e)

    sys.exit(0)
