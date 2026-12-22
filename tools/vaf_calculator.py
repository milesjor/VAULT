"""Shared molecular denominator for summarize and vaf, based on passing groups at depth >=3."""
from collections import Counter, defaultdict
from pathlib import Path
import json

from .umi_group_filter import PASS, SCHEMA, records, snv_record


def qc_counts(root):
    root = Path(root)
    if not (root/'group_qc.json').exists():
        raise ValueError('Missing group QC; run this version of vault filter -s ... -r ... on a copy first')
    meta = json.loads((root/'group_qc.json').read_text())
    if meta.get('schema') != SCHEMA or not meta.get('complete'):
        raise ValueError('Incomplete or incompatible group QC; use completed DP4 results')
    passing = set((root/'pass.group.lst').read_text().splitlines())
    if len(passing) != meta['passed']:
        raise ValueError('Inconsistent group list')
    calls = defaultdict(dict)
    for r in records(root/PASS):
        if not snv_record(r):
            continue
        group = r[2]
        key = (r[0],int(r[1]))
        if group not in passing or key in calls[group] or len(r[4]) != 1:
            raise ValueError(f'Unexpected SNV vote: {group} {key}')
        calls[group][key] = (r[3],r[4])
    lengths = Counter({g:0 for g in passing})
    depth = Counter()
    counts = Counter()
    for g in passing:
        with (root/'perfect_umi'/g/(g+'.coverage.txt')).open() as f:
            for line in f:
                chrom, pos, dp = line.split()
                if int(dp) < 3:
                    continue
                key = chrom, int(pos)
                lengths[g] += 1
                depth[key] += 1
                change = calls[g].pop(key,None)
                if change:
                    counts[key+change] += 1
    if any(calls.values()):
        raise ValueError('SNV outside group-specific coverage at depth >=3')
    return meta,lengths,depth,counts


def write_vaf(root,depth,counts,name=None):
    """Use the same detailed output and retain the legacy numeric column order."""
    root = Path(root)
    folder = root/'summary' if name is None else root
    folder.mkdir(exist_ok=True)
    prefix = 'pass.snv.2pos.4count' if name is None else name+'_snv.count'
    freq = 'pass.snv.2pos.4count.5VAF' if name is None else name+'_snv.freq'
    with (folder/(prefix+'.txt')).open('w') as count_file, (folder/(freq+'.txt')).open('w') as freq_file, \
            (folder/('snv_vaf.tsv' if name is None else name+'_snv_vaf.tsv')).open('w') as detail:
        print('chrom','pos','ref','alt','alt_groups','covered_groups','vaf','single_covered_group',sep='\t',file=detail)
        for (chrom,pos,ref,alt),n in sorted(counts.items()):
            dp = depth[chrom,pos]
            pct = n/dp
            print(chrom,pos,ref,alt,n,dp,pct,int(dp==1),sep='\t',file=detail)
            print(chrom,pos,pos,n,ref,alt,file=count_file)
            fields = (n,pct) if name is None else (pct,n)
            print(chrom,pos,pos,*fields,ref,alt,file=freq_file)
    filename = 'pass.coverage.3plus.pos.molecule.txt' if name is None else 'all.coverage.3plus.pos.txt'
    with (folder/filename).open('w') as f:
        for (chrom,pos),n in sorted(depth.items()):
            print(n,pos,chrom,file=f)


def get_vaf(args):
    _,_,depth,counts = qc_counts(args.save_path)
    write_vaf(args.save_path,depth,counts,args.name)
    print('Calculated allele-specific VAF for',len(counts),'SNVs.')
