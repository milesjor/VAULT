"""Use the original VAULT DP4 statistics for group and site filtering."""
import csv
import gzip
import json
import shutil
import subprocess
from collections import Counter, defaultdict
from contextlib import ExitStack
from statistics import stdev
from pathlib import Path

from .filter_sv import filter_sv

SCHEMA = 'dp4-v1'
BASES = 'ACGT'
SNV = 'all_snv_from_perfect_umi'
SV = 'all_sv_from_perfect_umi'
PASS = 'pass_snv_from_perfect_umi.flt.vcf'
EXTRA = (
    ('VARP', 'Float', 'Variant Percentage: Variant allele number divided by total allele number'),
    ('DP4P', 'Float', 'DP4 Percentage: Dp4 read number divided by UMI group read number'),
    ('ALTC', 'Integer', 'alt-read count from DP4'),
    ('REFC', 'Integer', 'ref-read count from DP4'),
)


def info_fields(text):
    return dict(field.partition('=')[::2] for field in text.split(';'))


def records(path):
    with path.open() as f:
        for line in f:
            if not line.startswith('#') and line.strip():
                yield line.rstrip('\n').split('\t')


def snv_record(row):
    # DP4 cannot attribute pooled non-reference support to a specific ALT.
    return (len(row[3]) == len(row[4]) == 1 and row[3] in BASES
            and row[4] in BASES and 'INDEL' not in info_fields(row[7]))


def header(source, *streams):
    with source.open() as f:
        for line in f:
            if line.startswith('#CHROM'):
                for field,kind,description in EXTRA:
                    for out in streams:
                        out.write(f'##INFO=<ID={field},Number=1,Type={kind},Description="{description}">\n')
            for out in streams:
                out.write(line)
            if line.startswith('#CHROM'):
                return
    raise ValueError('VCF header missing: '+str(source))


def load_reference(path):
    from Bio import SeqIO
    opener = gzip.open if path.name.endswith('.gz') else open
    with opener(path,'rt') as f:
        return {k:str(v.seq).upper() for k,v in SeqIO.to_dict(SeqIO.parse(f,'fasta')).items()}


def dp4_counts(row):
    """DP4 order: ref forward, ref reverse, non-ref forward, non-ref reverse."""
    try:
        fields = info_fields(row[7])['DP4']
        values = tuple(map(int, fields.split(',')))
        if len(values) != 4 or min(values) < 0 or not sum(values):
            raise ValueError
    except (KeyError, ValueError) as exc:
        raise ValueError(f'Invalid or missing DP4 at {row[0]}:{row[1]} in {row[2]}') from exc
    return sum(values[2:]), sum(values)


def legacy_summary(name, total, eligible):
    """Pool DP4 counts across qualifying records, not across all templates."""
    if not eligible:
        return None
    fractions = [round(n/dp, 2) for n, dp in eligible]
    coverage = [round(dp/total, 2) for _, dp in eligible]
    k = len(eligible)
    denominator = sum(dp for _, dp in eligible)
    called = sum(n for n, _ in eligible)
    pooled = round(called/denominator, 2)
    spread = round(stdev(fractions), 2) if k > 1 else 0.
    return [name, k, pooled, denominator, f'{denominator-called},{called}',
            round(sum(fractions)/k, 2), spread, round(sum(coverage)/k, 2),
            ','.join(map(str, fractions)), ','.join(map(str, coverage))]


def group_rejected(summary):
    return summary is not None and .35 < summary[2] < .65 and summary[6] < .4


def add_pcent(save_path, outvcf):
    root = Path(save_path)
    source = root/(SNV+'.vcf')
    eligible = defaultdict(list)
    candidates = Counter()
    with open(outvcf, 'w') as out:
        header(source, out)
        for row in records(source):
            name = row[2]
            total = int(name.split('_', 1)[0])
            alt, dp = dp4_counts(row)
            ratio = round(alt/dp, 2)
            if 'INDEL' not in info_fields(row[7]):
                candidates[name] += 1
                if alt > 1 and ratio < .90:
                    eligible[name].append((alt, dp))
            row[7] += f';ALTC={alt};REFC={dp-alt};VARP={ratio};DP4P={round(dp/total, 2)}'
            print(*row, sep='\t', file=out)

    # Flush all groups after EOF, including the last qualifying group.
    summaries = {}
    with (root/'umi_group.flt.summary.txt').open('w') as out:
        stats = csv.writer(out, delimiter='\t', lineterminator='\n')
        stats.writerow(('process_umi record_count var_read_pcet total_read_count reads_combine '
                        'average_var_pcent var_stdev average_dp4_pcent var_percent_list dp4_percent_list').split())
        for name, support in eligible.items():
            summary = legacy_summary(name, int(name.split('_', 1)[0]), support)
            stats.writerow(summary)
            summaries[name] = summary
    return summaries, candidates


def filter_sites(root, approved, fraction):
    # Match the full VCF ID rather than searching for substrings of a group name.
    source = root/(SNV+'.pcent.vcf')
    retained = root/(SNV+'.pcent.rem.vcf')
    filtered = root/(SNV+'.pcent.rem.flt.vcf')
    with source.open() as src, retained.open('w') as dst:
        for line in src:
            if line.startswith('#') or line.split('\t', 3)[2] in approved:
                dst.write(line)
    expr = f'QUAL<10 || INFO/DP<3 || INFO/IMF<0.5 || INFO/VARP<{fraction} || INFO/ALTC<3'
    subprocess.run(['bcftools', 'filter', '-s', 'LowQual', '-e', expr,
                    '-Ov', '-o', str(filtered), str(retained)], check=True)
    with filtered.open() as src, (root/PASS).open('w') as dst:
        for line in src:
            if line.startswith('#') or 'LowQual' not in line.split('\t', 7)[6].split(';'):
                dst.write(line)


def run_qc(root, args, enabled, has_sv):
    root = Path(root)
    manifest = root/'group_qc.json'
    prior = json.loads(manifest.read_text()) if manifest.exists() else {}
    if prior and prior.get('schema') != SCHEMA:
        raise ValueError('Use a fresh copy of the raw VCF and coverage inputs without previous QC outputs')
    fraction = args.allele_freq
    sv_frac = args.sv_freq if args.sv_freq is not None else prior.get('sv_fraction',.5)
    meta = dict(complete=False, schema=SCHEMA, group_filter=enabled, fraction=fraction,
                sv_fraction=sv_frac, sv_file=f'{SV}.filtered.{sv_frac}.sorted.vcf' if has_sv else None)
    manifest.write_text(json.dumps(meta,indent=2))
    folders = sorted(p for p in (root/'perfect_umi').iterdir() if p.is_dir())
    if not folders:
        raise ValueError('No per-group directories in '+str(root))
    summaries, candidates = add_pcent(root, root/(SNV+'.pcent.vcf'))
    if candidates.keys() - {folder.name for folder in folders}:
        raise ValueError('Unexpected group ID in merged VCF')
    with ExitStack() as stack:
        def output(name):
            return stack.enter_context((root/name).open('w'))
        def table(name, fields):
            w = csv.writer(output(name),delimiter='\t',lineterminator='\n')
            w.writerow(fields.split())
            return w

        rejected = csv.writer(output('wrong.group.summary.txt'),delimiter='\t',lineterminator='\n')
        all_groups = table('group_decisions.tsv','group total_reads status candidate_sites covered_bp')
        passing, wrong = output('pass.group.lst'), output('wrong.group.lst')
        coverage = output('coverage.3plus.txt')
        approved = set()
        for folder in folders:
            name = folder.name
            total = int(name.split('_',1)[0])
            summary = summaries.get(name)
            excluded = enabled and group_rejected(summary)
            with (folder/(name+'.coverage.txt')).open() as depth:
                length = sum(int(s.split()[2])>=3 for s in depth if s.strip())
            all_groups.writerow([name,total,'FILTER' if excluded else 'PASS',candidates[name],length])
            if excluded:
                rejected.writerow(summary)
                print(name,file=wrong)
                continue
            approved.add(name)
            print(name,file=passing)
            print(name,length,file=coverage)
    filter_sites(root, approved, fraction)
    shutil.copyfile(root/PASS,root/'pass_snv_from_perfect_umi.vcf')
    if has_sv:
        filter_sv(str(root/(SV+'.vcf')),str(root),sv_frac,approved)
    meta.update(complete=True,groups=len(folders),passed=len(approved))
    manifest.write_text(json.dumps(meta,indent=2))


def filter_main(args):
    root=Path(args.save_path)
    manifest = root/'group_qc.json'
    has_sv = (json.loads(manifest.read_text())['sv_file'] is not None if manifest.exists()
              else (root/(SV+'.vcf')).exists())
    run_qc(root,args,True,has_sv)
    print('Group QC updated. Re-run vault summarize and vault vaf to refresh their derived reports.')
