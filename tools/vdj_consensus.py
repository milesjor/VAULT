"""Structure-aware UMI and clone consensuses."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import groupby
import gzip
import edlib
import spoa
from Bio import SeqIO
from .vdj_primers import CODES, rc, hit
from . import vdj_mrd as old
from .vdj_clonotype import signature


def poa_with_support(seqs, qualities=None, *, outer_end=None):
    """Count votes and non-gap coverage; optionally count unaligned ends per column."""
    if not seqs:
        return '', []
    if len(seqs) == 1:
        seq = seqs[0]
        support = [(b, 1, 1, 0) if outer_end else (b, 1, 1) for b in seq]
        return seq, support
    if qualities is None:
        # Sort by sequence content so POA output is invariant to input UMI order.
        seqs = sorted(seqs)
    _, msa = spoa.poa(seqs, algorithm=1)
    pos = [0]*len(msa)
    total = len(msa)
    result = []
    support = []
    for col in zip(*msa):
        votes = Counter()
        raw = Counter()
        ends = 0
        for i, c in enumerate(col):
            if c != '-':
                q = ord(qualities[i][pos[i]])-33 if qualities else 0
                votes[c] += 100 + max(0, min(45, q))
                raw[c] += 1
                pos[i] += 1
            elif ((outer_end == 'left' and pos[i] == 0)
                  or (outer_end == 'right' and pos[i] == len(seqs[i]))):
                ends += 1
        covered = total - col.count('-')
        if votes and covered * 2 >= total:
            if qualities is not None:
                base = votes.most_common(1)[0][0]
            else:
                base = min(votes.items(), key=lambda x: (-x[1], x[0]))[0]
            result.append(base)
            counts = (base, raw[base], covered)
            support.append(counts + (ends,) if outer_end else counts)
    return ''.join(result), support


def poa(seqs, qualities=None):
    seq, _ = poa_with_support(seqs, qualities)
    return seq


def split(records, args):
    # Compare to fixed seeds to avoid bridging distinct length populations.
    clusters = []
    for record in records:
        s = record[1]
        options = []
        for i, cluster in enumerate(clusters):
            seed = cluster[0][1]
            if abs(len(seed)-len(s)) > min(34, max(18, args.structure_length_pct*len(seed)/100)):
                continue
            limit = int(args.structure_edit_pct*max(len(seed), len(s))/100)
            d = edlib.align(s, seed, k=limit)['editDistance']
            if d >= 0:
                options.append((d, i))
        if options:
            clusters[min(options)[1]].append(record)
        else:
            clusters.append([record])
    return sorted(clusters, key=len, reverse=True)


def process(task):
    idx, gid, reads, args, panel = task
    oriented = []
    counts = Counter()
    for rid, seq, qual in reads:
        if not 100 <= len(seq) <= 2500:
            counts['length'] += 1
            continue
        hit = panel.orient(seq.upper(), qual)
        if not hit:
            counts['direction'] += 1
            continue
        s, q = hit
        oriented.append((sum(q.encode())/len(q), s, q, rid))
    rows = []
    for n, cluster in enumerate(split(sorted(oriented, reverse=True), args)):
        if len(cluster) < args.min_support:
            counts['small'] += len(cluster)
            continue
        use = cluster[:args.poa_depth]
        seq = poa([x[1] for x in use], [x[2] for x in use])
        rows.append(dict(id=f'u{idx}_{n}', group=gid, n=len(cluster), used=len(use),
                         full=seq, members=[x[3] for x in cluster], **panel.trim(seq)))
    return dict(group=gid, total=len(reads), bad_length=counts['length'],
                no_direction=counts['direction'], small=counts['small'], structures=len(rows)), rows


def families(path, args):
    seen = set()
    for key, records in groupby(old.iter_fastq_records(str(path)), lambda r:r[0].split('|')[0]):
        if key in seen:
            raise ValueError('Non-contiguous UMI: '+key)
        seen.add(key)
        reads = []
        ids = set()
        for rid, s, q in records:
            if not key or not rid.partition('|')[2] or rid in ids or len(s) != len(q):
                raise ValueError('Invalid grouped FASTQ record: '+rid)
            ids.add(rid)
            if not args.max_reads_per_group or len(reads) < args.max_reads_per_group:
                reads.append((rid, s, q))
        yield key, reads


def read_annotations(expected, airr):
    required = {'sequence_id','sequence','j_call','v_call','d_call','cdr3','junction','rev_comp'}
    result = {}
    for row in old.parse_airr_tsv(str(airr)):
        if not required.issubset(row) or None in row or None in row.values():
            raise ValueError('Malformed or truncated IgBLAST AIRR record')
        key = row['sequence_id']
        if key not in expected or key in result:
            raise ValueError('Unexpected or duplicate IgBLAST sequence ID: '+key)
        seq = expected[key]
        observed = row['sequence'].upper()
        if observed != seq and not (row['rev_comp'] == 'T' and observed == rc(seq)):
            raise ValueError('IgBLAST sequence mismatch: '+key)
        result[key] = row
    if len(result) != len(expected):
        raise ValueError(f'Incomplete IgBLAST output: {len(result)}/{len(expected)}')
    return result


def prepare(args, panel, path, out):
    from argparse import Namespace
    args = Namespace(**{k:v for k,v in vars(args).items() if not callable(v)})
    locus = []
    if args.j_locus:
        with open(args.j_locus) as f:
            locus = [str(x.seq).upper() for x in SeqIO.parse(f,'fasta')]
        if not locus or any(not seq or set(seq) - CODES.keys() for seq in locus):
            raise ValueError('Empty or invalid J locus FASTA')
    stats, rows = [], []
    tasks = ((i, g, r, args, panel) for i,(g,r) in enumerate(families(path,args)))
    with ProcessPoolExecutor(min(args.threads, 4)) as pool, gzip.open(out/'membership.tsv.gz','wt') as f:
        f.write('id\tread_id\n')
        # Bound pending FASTQ payloads on Python versions with eager map().
        from itertools import islice
        while batch := list(islice(tasks, 32)):
            for meta, group in pool.map(process, batch):
                stats.append(meta)
                for r in group:
                    rows.append(r)
                    for rid in r['members']:
                        f.write(r['id']+'\t'+rid+'\n')
    expected = {}
    queries = out/'queries.fa'
    with queries.open('w') as f, (out/'full.fa').open('w') as full:
        for r in rows:
            full.write('>'+r['id']+'\n'+r['full']+'\n')
            core = r['trimmed']
            scan = core
            if not r['vcut'] and not r.get('fcut'):
                tag = hit(panel.f5,r['full'][:38],4)
                if tag:
                    scan = core[tag[2]:]
            if len(scan) >= 100 and any(edlib.align(scan,s,mode='HW',k=len(scan)//20)['editDistance'] >= 0 for s in locus):
                r['flags'].append('J_locus_only')
            if set(r['flags']) - {'weak_F5','internal_F5','J_locus_only','no_FR'}:
                continue
            for name in ('trimmed','jtrim'):
                expected[name+'_'+r['id']] = r[name]
                f.write('>'+name+'_'+r['id']+'\n'+r[name]+'\n')
    airr = out/'results.airr.tsv'
    ann = {}
    if queries.stat().st_size:
        old.run_igblast_airr(args.igblastn, str(queries), str(airr), args.germV, args.germD,
                             args.germJ, args.auxiliary_data, args.threads, args.organism)
        ann = read_annotations(expected,airr)
    by_group = {}
    for r in rows:
        by_group.setdefault(r['group'], []).append(r)
        for name in ('trimmed','jtrim'):
            r[name+'_airr'] = ann.get(name+'_'+r['id'], {})
    for gid, reads in families(path,args):
        seqs = {rid:s.upper() for rid,s,_ in reads}
        for r in by_group.get(gid, []):
            _, nt = signature(r, args)
            r['exact'] = 0
            if nt:
                rev = rc(nt)
                r['exact'] = sum(nt in seqs[i] or rev in seqs[i] for i in r['members'])
            del r['members']
    return stats, rows
