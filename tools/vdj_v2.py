"""Per-UMI VDJ workflow: evidence is independent of the two reporting switches."""
import json
import csv
import sys
from Bio.Seq import Seq
import hashlib
import shlex
from pathlib import Path
from . import vdj_mrd as old
from .vdj_primers import Panel
from .vdj_consensus import prepare


def digest(path):
    h = hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(1048576), b''):
            h.update(block)
    return h.hexdigest()


def evidence(args, logger):
    out = Path(args.out_dir)
    if getattr(args, 'j_locus', None):
        args.j_locus_source = 'custom'
    elif getattr(args, 'organism', 'human').lower() == 'human' and not getattr(args, 'no_j_locus', False):
        args.j_locus = str(Path(__file__).with_name('human_ighj_hg38.fa'))
        args.j_locus_source = 'bundled_hg38_IGHJ'
    else:
        args.j_locus = None
        args.j_locus_source = 'disabled'
    args.j_locus_sha256 = digest(args.j_locus) if args.j_locus else None
    logger.info('J locus: '+args.j_locus_source+' '+str(args.j_locus))
    panel = Panel(args.primer_panel, args.umi_adapter)
    path = args.grouped_fastq
    if not path:
        directory = Path(args.grouped_dir or Path(args.save_path)/'grouped_reads'/'perfect_umi')
        manifest = directory.parent/'panel_grouping.json'
        if not manifest.exists():
            manifest = directory.parent/'grouping.json'
        info = json.loads(manifest.read_text()) if manifest.exists() else {}
        if info.get('complete') is False:
            raise ValueError('Incomplete UMI grouping: '+str(directory))
        if info.get('rescued_reads') and args.umi_cluster:
            logger.warn('Input includes rescued reads. VDJ clustering uses the augmented group depths.')
        if 'panel_sha256' in info and (not args.primer_panel or digest(args.primer_panel) != info['panel_sha256']):
            raise ValueError('Use the same --primer_panel as for UMI grouping')
        path, counts, total = old._build_query_raw_fastq(args,'perumi',str(out),logger)
        if ('groups' in info and info['groups'] != len(counts)) or (
                not args.max_reads_per_group and 'retained' in info and info['retained'] != total):
            raise ValueError('Grouped reads do not match '+str(manifest))
    logger.info('V2 structure consensus and annotation: '+str(path))
    stats, rows = prepare(args,panel,path,out)
    if not stats:
        raise ValueError('No grouped reads')
    logger.info(f'{len(stats)} groups, {len(rows)} structures')
    return dict(stats=stats, rows=rows, mask=panel.mask, input_sha256=digest(path))


def run(args, logger):
    if min(args.min_reads_per_umi,args.min_support,args.threads,args.top_k)<1 or args.max_reads_per_group<0:
        raise ValueError('Invalid depth, threads or top_k')
    if not 0 <= args.min_vless_freq <= 100:
        raise ValueError('Invalid V-less frequency')
    if args.enable_medaka:
        raise ValueError('Medaka requires --legacy_perumi')
    out = Path(args.out_dir)
    data = evidence(args, logger)
    report(args,data,out)
    logger.info('V2 completed')

from collections import Counter, defaultdict
from .vdj_consensus import split, poa, poa_with_support
from .vdj_primers import region
from .vdj_clonotype import (evaluate, call, merge_calls, correct, vdj_span,
                            partition_flanks, MIN_FLANK_OVERLAP)


def table(path, fields, rows):
    with path.open('w', newline='') as f:
        keys = fields.split()
        w = csv.DictWriter(f, keys, delimiter='\t', extrasaction='ignore', lineterminator='\n')
        w.writeheader()
        for row in rows:
            w.writerow({k:','.join(sorted(row[k])) if isinstance(row.get(k),(list,frozenset))
                        else row.get(k,'') for k in keys})


def write_fasta(path, records):
    with path.open('w') as f:
        for name, seq in records:
            if seq:
                f.write(f'>{name}\n{seq}\n')


def _cluster_core_parts(parts_list, edit_pct):
    """Use the same two-sided test as before UMI correction."""
    records = (((pair,), pair) for pair in parts_list)
    return list(partition_flanks(records, edit_pct))


def assemble(args, directory, clone):
    directory.mkdir(parents=True, exist_ok=True)
    buckets = defaultdict(list)
    core = {}
    clone.update(core_status='NO_VJ_SPAN', core_umi=0, core_exact_umi=0)
    for c in clone['members']:
        for r in c['eligible']:
            buckets[region(r['fr']),r['j_primer']].append((c['root'],r['trimmed'],r))
            seq = vdj_span(r)
            if seq:
                clone['core_status'] = 'NO_UNIQUE_ANCHOR'
            if seq.find(clone['nt']) >= 0 and seq.find(clone['nt']) == seq.rfind(clone['nt']):
                candidate = (r['exact'], r['n'], len(seq), seq, r['id'])
                prev = core.get(c['root'])
                if prev is None or candidate > prev:
                    core[c['root']] = candidate
    summary, members = [], []
    files = defaultdict(list)
    for (fr,j),records in sorted(buckets.items()):
        # Sort by depth and sequence content so clustering/POA are order-independent.
        records.sort(key=lambda x:(-x[2]['n'], x[1], x[2]['full'], x[2]['id']))
        for cluster in split(records,args):
            chosen = {}
            name = 'structure_%03d' % (len(summary)+1)
            for root, _, r in cluster:
                members.append(dict(structure=name,root=root,id=r['id'],vote=int(root not in chosen)))
                chosen.setdefault(root,r)
            seqs = list(chosen.values())
            for label, values in [('amplicon',[r['full'] for r in seqs]),
                                  ('trimmed',[r['trimmed'] for r in seqs]),
                                  ('vdj',[vdj_span(r) for r in seqs])]:
                values = [s for s in values if s]
                if values:
                    files[label].append((name+'|UMI='+str(len(values)),poa(values)))
            summary.append(dict(structure=name,FR=fr,J_primer=j,UMIs=len(seqs),
                                reads=sum(x[2]['n'] for x in cluster),
                                full_bp=len(files['amplicon'][-1][1])))
    for label,records in files.items():
        write_fasta(directory/(label+'.consensus.fasta'),records)
    table(directory/'structure_summary.tsv','structure FR J_primer UMIs reads full_bp',summary)
    nt = clone['nt']
    write_fasta(directory/(clone['kind']+'.fasta'),[(clone['clone'],nt)])
    by_id = {m['id']:m for m in members}
    if core:
        # One representative per independent root. Retain its structure ID even when
        # a different structure was chosen for the amplicon vote.
        sources = defaultdict(list)
        for _, _, _, seq, rid in core.values():
            sources[tuple(seq.split(nt))].append(rid)
        raw_parts = [pair for pair, ids in sources.items() for _ in ids]
        core_clusters = _cluster_core_parts(raw_parts, getattr(args, 'structure_edit_pct', 13))
        core_records, support_rows = [], []
        clone['core_umi'] = len(core)
        clone['core_status'] = 'OK' if len(core) == len({c['root'] for c in clone['members']}) else 'PARTIAL'
        for idx, parts in enumerate(core_clusters, 1):
            core_id = f'core_{idx:03d}'
            left = min(len(a) for a, b in parts)
            right = min(len(b) for a, b in parts)
            left_seq, left_sup = poa_with_support(
                [a[-left:] for a, b in parts], outer_end='left') if left else ('', [])
            right_seq, right_sup = poa_with_support(
                [b[:right] for a, b in parts], outer_end='right') if right else ('', [])
            n_umi = len(parts)
            nt_sup = [(b, n_umi, n_umi, 0) for b in nt]
            seq = left_seq + nt + right_seq
            exact = 0
            for a, b in set(parts):
                match = int(a.endswith(left_seq) and b.startswith(right_seq))
                for rid in sources[a,b]:
                    by_id[rid].update(core_id=core_id, core_exact=match)
                    exact += match
            clone['core_exact_umi'] += exact
            if not exact:
                clone['core_status'] = 'NO_EXACT_SUPPORT'
            elif (not left or not right or left+right < MIN_FLANK_OVERLAP) and clone['core_status'] == 'OK':
                clone['core_status'] = 'PARTIAL'
            header = (f"{clone['clone']}|{core_id}|UMI={n_umi}" if len(core_clusters) > 1
                      else f"{clone['clone']}|UMI={n_umi}")
            if not exact:
                header += '|NO_EXACT_SUPPORT'
            core_records.append((header, seq))
            for pos, (base, sup, cov, ends) in enumerate(left_sup + nt_sup + right_sup, 1):
                support_rows.append(dict(
                    position=pos, consensus_base=base, supporting_umi=sup,
                    covered_umi=cov, support_fraction=f'{sup / cov:.6f}', core_id=core_id,
                    total_umi=n_umi, gap_umi=n_umi-cov, terminal_gap_umi=ends,
                    coverage_fraction=f'{cov / n_umi:.6f}', overall_support=f'{sup / n_umi:.6f}',
                    core_exact_umi=exact,
                ))
        write_fasta(directory/'vdj_core.consensus.fasta', core_records)
        table(directory/'vdj_core.support.tsv',
              'position consensus_base supporting_umi covered_umi support_fraction core_id '
              'total_umi gap_umi terminal_gap_umi coverage_fraction overall_support core_exact_umi',
              support_rows)
    table(directory/'membership.tsv','structure root id vote core_id core_exact',members)


def report(args, data, out):
    from html import escape
    groups = defaultdict(list)
    rows = [evaluate(r,args) for r in data['rows']]
    for r in rows:
        groups[r['group']].append(r)
    calls = [call(m,groups[m['group']],data['mask'],args) for m in data['stats']]
    for c in calls:
        c.setdefault('gene_resolution', 'QC_FAILED')
        c.setdefault('candidate_clones', '')
    clones = list(merge_calls(calls, args.include_d, getattr(args, 'structure_edit_pct', 13)))
    for x in clones:
        x['pre_cluster'] = len(x['members'])
        x['count'] = correct(x['members'],args.umi_cluster,args.umi_cluster_ratio)
        x['reads'] = sum(c['total'] for c in x['members'])
    clones.sort(key=lambda x:(-x['count'],-x['reads'],x['nt'],sorted(x['J']),sorted(x['V'])))
    fam_shared = Counter((c['kind'], c['nt']) for c in calls if c['status'] == 'shared_unresolved')
    shared_total = sum(fam_shared.values())
    prelim_denom = sum(x['count'] for x in clones) + shared_total
    minimum = args.min_vless_freq
    if minimum>1:
        minimum /= 100
    k,p = args.consensus_top_k,args.consensus_top_p
    if k is None and p is None:
        k,p = 3,10
    for x in clones:
        prelim_frac = (x['count'] / prelim_denom) if prelim_denom else 0.0
        x.update(prelim_denominator=prelim_denom, prelim_fraction=f'{prelim_frac:.9f}')
        x['_show'] = bool(x['V']) or prelim_frac >= minimum
        if not x['_show']:
            for c in x['members']:
                c['status'] = 'vless_below_threshold'
                c['gene_resolution'] = 'QC_FAILED'
    assigned = sum(x['count'] for x in clones if x['_show'])
    denom = assigned + shared_total

    # Layer-1 candidate family statistics: each independent UMI is counted at most once.
    fam_clones = defaultdict(list)
    for x in clones:
        if x['_show']:
            fam_clones[(x['kind'], x['nt'])].append(x)

    family_rows = []
    family_stats = {}
    for fkey in sorted(set(fam_clones) | set(fam_shared)):
        f_clones = fam_clones.get(fkey, [])
        res_umi = sum(x['count'] for x in f_clones if x['gene_resolution'] == 'RESOLVED')
        amb_umi = sum(x['count'] for x in f_clones if x['gene_resolution'] == 'GENE_AMBIGUOUS')
        shr_umi = fam_shared.get(fkey, 0)
        f_umi = res_umi + amb_umi + shr_umi
        f_frac = f'{f_umi / denom:.9f}' if denom else ''
        f_info = dict(
            kind=fkey[0], nt=fkey[1], clonotypes=len(f_clones),
            resolved_umi=res_umi, gene_ambiguous_umi=amb_umi,
            shared_unresolved_umi=shr_umi, family_umi_count=f_umi,
            family_denominator=denom, family_fraction=f_frac,
        )
        family_stats[fkey] = f_info
        family_rows.append(f_info)
    family_rows.sort(key=lambda r: (-r['family_umi_count'], r['kind'], r['nt']))

    ranked = []
    for i,x in enumerate(clones,1):
        x['aa'] = str(Seq(x['nt']).translate()) if x['kind'] != 'j_anchor' and len(x['nt'])%3==0 else ''
        name = f'clone_{i:04d}'
        show = x['_show']
        fraction = f"{x['count']/denom:.9f}" if (show and denom) else ''
        rank = len(ranked)+1 if show else 0
        select = show and args.do_consensus and (k is None or rank<=k) and (p is None or 100*x['count']>p*denom)
        f_info = family_stats.get((x['kind'], x['nt']))
        x.update(
            clone=name, rank=rank, denominator=denom, fraction=fraction,
            assigned_denominator=assigned,
            assigned_fraction=f"{x['count']/assigned:.9f}" if show and assigned else '',
            core_status='NOT_SELECTED', core_umi=0, core_exact_umi=0,
            selected=int(select), vless=int(not x['V']),
            clonotype_umi_count=x['count'], clonotype_fraction=fraction,
            family_umi_count=f_info['family_umi_count'] if (show and f_info) else x['count'],
            family_fraction=f_info['family_fraction'] if (show and f_info) else '',
            family_shared_unresolved=f_info['shared_unresolved_umi'] if (show and f_info) else 0,
        )
        if show:
            ranked.append(x)
        for c in x['members']:
            c['clone'] = name
        if select:
            assemble(args,out/'consensus'/name,x)
    for c in calls:
        if c.get('_candidates'):
            c['candidate_clones'] = ';'.join(sorted(m['clone'] for m in c['_candidates']))
        c['called'] = int(c['status']=='called')
        c['group_id'] = c['group']
        c['read_count'] = c['total']
        c['counted'] = int(c['called'] and c.get('root')==c['group'])
        if not c['called'] and c['status'] != 'shared_unresolved':
            c['gene_resolution'] = 'QC_FAILED'
    assert sum(c['counted'] for c in calls)==assigned
    assert sum(r['family_umi_count'] for r in family_rows)==denom
    fields = (
        'rank clone V D J kind nt aa vless gene_resolution pre_cluster count '
        'denominator fraction reads selected prelim_denominator prelim_fraction '
        'clonotype_umi_count clonotype_fraction family_umi_count family_fraction '
        'family_shared_unresolved assigned_denominator assigned_fraction core_status core_umi core_exact_umi'
    )
    table(out/'clonotype.all.tsv',fields,clones)
    table(out/'clonotype.summary.tsv',fields,ranked[:args.top_k])
    table(out/'family_summary.tsv',
          'kind nt clonotypes resolved_umi gene_ambiguous_umi shared_unresolved_umi '
          'family_umi_count family_denominator family_fraction',
          family_rows)
    group_fields = 'group_id read_count structures bad_length no_direction small status gene_resolution best exact kind nt aa V D J clone called counted'
    table(out/'umi_group_calls.tsv',group_fields,calls)
    table(out/'filtered_umi.tsv',group_fields,[c for c in calls if not c['called']])
    table(out/'umi_cluster_map.tsv','group umi clone total parent parent_reads distance root counted umi_reads correction',calls)
    sf = 'group id n used fr j_primer fr_edit j_edit vcut jcut kind nt aa V D J productive exact flags valid strict'
    table(out/'structure_calls.tsv',sf,rows)
    table(out/'J_anchor_only.tsv',sf,[r for r in rows if r['kind']=='j_anchor'])
    unresolved = Counter(
        (c['kind'], c['nt'], c['V'], c['D'], c['J'], c['gene_resolution'], c.get('candidate_clones', ''))
        for c in calls if c['status'] in ('ambiguous_assignment', 'shared_unresolved')
    )
    table(out/'ambiguous_signatures.tsv', 'kind nt V D J gene_resolution candidate_clones groups',
          [dict(kind=k, nt=n, V=v, D=d, J=j, gene_resolution=gr, candidate_clones=cc, groups=count)
           for (k, n, v, d, j, gr, cc), count in sorted(unresolved.items())])
    table(out/'J_locus_only.tsv',sf,[r for r in rows if 'J_locus_only' in r['flags']])
    write_fasta(out/'primer_trimmed.fa',[(r['id'],r['trimmed']) for r in rows if r['trimmed_airr']])
    qc = dict(groups=len(calls),structures=len(rows),reads=sum(c['total'] for c in calls),
              basic=sum(any(r['valid'] for r in groups[c['group']]) for c in calls),
              pre_cluster=sum(x['pre_cluster'] for x in clones),final=assigned,
              family_denominator=denom,
              resolved_umi=sum(x['count'] for x in ranked if x['gene_resolution']=='RESOLVED'),
              gene_ambiguous_umi=sum(x['count'] for x in ranked if x['gene_resolution']=='GENE_AMBIGUOUS'),
              shared_unresolved_umi=shared_total,
              clones=len(clones),
              prelim_denominator=prelim_denom, ambiguous_groups=sum(unresolved.values()),
              anchor_structures=sum(r['kind']=='j_anchor' for r in rows),
              genomic_structures=sum('J_locus_only' in r['flags'] for r in rows),
              reportable=len(ranked),unknown_umi=sum(not c['umi'] for c in calls if c['called']))
    table(out/'qc_summary.tsv',' '.join(qc),[qc])
    metadata = dict(qc=qc,status=Counter(c['status'] for c in calls),input_sha256=data['input_sha256'],
                    command=shlex.join(sys.argv),settings={k:v for k,v in vars(args).items() if not callable(v)})
    (out/'run_metadata.json').write_text(json.dumps(metadata,indent=2))
    html = '<meta charset="utf-8"><title>VAULT V2</title><h1>VAULT V2</h1>'
    html += '<p>'+escape(str(qc))+'</p><table cellpadding="6"><tr><th>Rank<th>V<th>J<th>Kind<th>Resolution<th>NT<th>UMIs<th>Family UMIs<th>Fraction (all eligible)<th>Core status<th>Exact / core UMIs'
    for x in ranked[:args.top_k]:
        html += '<tr><td>'+str(x['rank'])+'<td>'+escape(','.join(sorted(x['V'])) or 'NONE')
        html += '<td>'+escape(','.join(sorted(x['J'])))+'<td>'+escape(x['kind'])
        html += '<td>'+escape(x['gene_resolution'])+'<td>'+escape(x['nt'])
        html += f'<td>{x["count"]}<td>{x["family_umi_count"]}<td><meter value="{x["fraction"]}"></meter> {float(x["fraction"]):.2%}'
        html += f'<td>{x["core_status"]}<td>{x["core_exact_umi"]} / {x["core_umi"]}'
    (out/'report.html').write_text(html+'</table>')
