"""Molecule calls, layered gene-set grouping and optional directional UMI correction."""
from collections import Counter, defaultdict
import re
import math
import edlib
from .vdj_primers import rc, CODES, region
from .vdj_mrd import _pass_identity, _row_pass_productive


def genes(field, allele):
    return frozenset(x if allele else x.split('*')[0] for x in field.split(',') if x)


def common(sets):
    present = [frozenset(s) for s in sets if s]
    return frozenset.intersection(*present) if present else frozenset()


def normalize(gid, mask):
    m = re.fullmatch(r'\d+_(?:(5end|3end)_)?([ACGT]+)(?:_([ACGT]+))?', gid)
    if not m:
        return ''
    end, seq, other = m.groups()
    if other and rc(seq) != other:
        return ''
    if end == '3end':
        seq = rc(seq)
    if len(seq) != len(mask) or any(b not in CODES[c] for b,c in zip(seq,mask)):
        return ''
    return ''.join(b for b,c in zip(seq,mask) if c == 'N')


def signature(row, args):
    a = row['trimmed_airr']
    for kind in ('cdr3', 'junction'):
        if a.get(kind):
            return kind, a[kind]
    start = int(a.get('j_sequence_start') or 0)
    end = int(a.get('j_sequence_end') or 0)
    floor = float(args.min_j_identity or 0)
    floor = max(85, floor * 100 if floor <= 1 else floor)
    if (a.get('j_call') and a.get('rev_comp') != 'T' and start > 0 and end-start+1 >= 20
            and _pass_identity(a.get('j_identity', ''), floor)):
        anchor = row['trimmed'][max(0, start-31):start+14]
        if len(anchor) >= 20 and not set(anchor)-set('ACGT'):
            return 'j_anchor', anchor
    return 'junction', ''


def evaluate(row, args):
    a = row['trimmed_airr']
    control = row['jtrim_airr']
    flags = list(row['flags'])
    g = {k:genes(a.get(k.lower()+'_call',''),args.use_allele) for k in 'VDJ'}
    kind, nt = signature(row, args)
    if kind == 'j_anchor':
        flags.append('J_anchor_only')
    if not g['J'] or not nt or set(nt)-set('ACGT') or nt not in row['trimmed']:
        flags.append('no_junction_call')
    if a.get('rev_comp') == 'T':
        flags.append('reverse_IgBlast')
    if not _pass_identity(a.get('j_identity',''),args.min_j_identity) or (
            g['V'] and not _pass_identity(a.get('v_identity',''),args.min_v_identity)):
        flags.append('identity')
    if args.require_productive and (kind == 'j_anchor' or not _row_pass_productive(a)):
        flags.append('productive_filter')
    if kind == 'j_anchor':
        if nt and nt not in row.get('jtrim', ''):
            flags.append('nt_shift_or_missing')
    elif nt and control.get(kind) != nt:
        flags.append('nt_shift_or_missing')
    soft = {'weak_F5', 'nt_shift_or_missing'}
    hard = set(flags) - soft
    strict_flags = set(flags)
    return dict(row, **g, flags=flags, nt=nt, kind=kind,
                aa='' if kind == 'j_anchor' else a.get(kind+'_aa',''),
                productive=a.get('productive',''), valid=not hard,
                strict=not strict_flags and row['exact']>=2)


def call(meta, rows, mask, args):
    gid = meta['group']
    result = dict(meta, umi=normalize(gid,mask), status='no_call', best='', nt='', kind='',
                  V=frozenset(), D=frozenset(), J=frozenset(), aa='', exact=0, eligible=[])
    if meta['total'] < args.min_reads_per_umi:
        return dict(result,status='low_depth')
    good = [r for r in rows if r['valid']]
    if not good:
        return result
    if len({(r['kind'],r['nt']) for r in good}) != 1:
        return dict(result,status='junction_conflict')
    for gene in 'VJD':
        options = [r[gene] for r in good if r[gene]]
        result[gene] = common(options)
        if options and not result[gene] and (gene != 'D' or args.include_d):
            return dict(result,status=gene+'_conflict')
    eligible = [r for r in good if r['strict'] or not args.strict_qc]
    winner = max(eligible or good,key=lambda r:(r['exact'],r['n'],r['id']))
    if eligible:
        for gene in 'VJD':
            result[gene] = common([r[gene] for r in eligible])
    return dict(result, best=winner['id'], eligible=eligible, nt=winner['nt'], aa=winner['aa'],
                exact=winner['exact'],kind=winner['kind'],status='called' if eligible else 'strict_fail')


def compatible(a, b, include_d):
    return all(not a[g] or not b[g] or a[g] & b[g] for g in ('VJD' if include_d else 'VJ'))


_FR_RANK = {'FR1': 3, 'FR2': 2, 'FR3': 1}
MIN_FLANK_OVERLAP = 15


def _call_fr_rank(call_rec):
    best = 0
    for r in call_rec.get('eligible', ()):
        rank = _FR_RANK.get(region(r.get('fr', '')), 0)
        if rank > best:
            best = rank
    return best


def vdj_span(row):
    a = row.get('trimmed_airr', {})
    start, end = int(a.get('v_sequence_start') or 0), int(a.get('j_sequence_end') or 0)
    if 1 <= start <= end <= len(row.get('trimmed', '')):
        return row['trimmed'][start-1:end]
    return ''


def _profile(c):
    """Use the V-J interval when available. Partial calls can still contradict a flank."""
    nt = c['nt']
    parts = set()
    for r in c.get('eligible', ()):
        seq = vdj_span(r) or r.get('trimmed', '')
        i = seq.find(nt)
        if nt and i >= 0 and i == seq.rfind(nt):
            pair = (seq[:i], seq[i+len(nt):])
            if any(pair):
                parts.add(pair)
    return tuple(sorted(parts))


def _side_matches(a, b, pct):
    # Compare outwards from the junction. A longer FR product may extend past the other.
    if len(a) > len(b):
        a, b = b, a
    if not a or b.startswith(a):
        return True
    n = len(a)
    limit = min(n // 4, math.ceil(n * pct / 100))
    mode = 'NW' if n == len(b) else 'SHW'
    return edlib.align(a, b, mode=mode, k=limit)['editDistance'] >= 0


def _compatible_profiles(a, b, pct):
    if not a or not b:
        return not a and not b
    for left, right in a:
        for other_left, other_right in b:
            overlap = min(len(left), len(other_left)) + min(len(right), len(other_right))
            if overlap < MIN_FLANK_OVERLAP and (left, right) != (other_left, other_right):
                return False
            if not (_side_matches(left[::-1], other_left[::-1], pct)
                    and _side_matches(right, other_right, pct)):
                return False
    return True


def partition_flanks(records, pct):
    """Compare unique profiles, requiring compatibility with every member, not just a seed."""
    grouped = defaultdict(list)
    for profile, record in records:
        grouped[profile].append(record)

    def order(p):
        return -len(grouped[p]), -sum(len(a)+len(b) for a, b in p), p

    clusters = []
    for p in sorted(grouped, key=order):
        for block in clusters:
            if all(_compatible_profiles(p, q, pct) for q in block):
                block.append(p)
                break
        else:
            clusters.append([p])
    for block in clusters:
        yield [r for p in block for r in grouped[p]]


def _signature_flank(calls):
    """Retain the stricter representative V check between different gene signatures."""
    counts = Counter(max((a for a,b in c['_flanks']), key=len, default='') for c in calls)
    counts.pop('', None)
    return min(counts, key=lambda s: (-counts[s], -len(s), s), default='')


def _display_gene_set(members, gene):
    """Choose display gene set without letting a single same/shorter-FR UMI overrule a tied core."""
    present = [c[gene] for c in members if c[gene]]
    if not present:
        return frozenset()
    narrow = common(present)
    if not narrow:
        return frozenset().union(*present)
    v_counts = Counter(present)
    if len(v_counts) == 1:
        return narrow
    narrow_umis = v_counts.get(narrow, 0)
    broader_umis = len(present) - narrow_umis
    if gene == 'V' and narrow_umis == 1 and broader_umis >= 2:
        narrow_fr = max((_call_fr_rank(c) for c in members if c['V'] == narrow), default=0)
        broader_fr = max((_call_fr_rank(c) for c in members if c['V'] and c['V'] != narrow), default=0)
        if narrow_fr <= broader_fr:
            broader = [(cnt, len(s), tuple(sorted(s)), s) for s, cnt in v_counts.items() if s != narrow]
            return min(broader, key=lambda x: (-x[0], -x[1], x[2]))[3]
    return narrow


def _gene_resolution(v_set, j_set, d_set, include_d):
    if len(v_set) == 1 and len(j_set) == 1 and (not include_d or len(d_set) == 1):
        return 'RESOLVED'
    return 'GENE_AMBIGUOUS'


def _partition_nonempty(keys, adj):
    """Order-independent partition into compatible non-bridging cliques."""
    if not keys:
        return []
    key_set = set(keys)
    seen = set()
    components = []
    for start in sorted(keys):
        if start in seen:
            continue
        comp = []
        stack = [start]
        seen.add(start)
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in sorted(adj[u] & key_set):
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
        components.append(sorted(comp))

    result = []
    for comp in components:
        n_fields = len(comp[0])
        has_common = all(bool(common(k[i] for k in comp)) for i in range(n_fields))
        is_clique = all(v in adj[u] for i, u in enumerate(comp) for v in comp[i + 1:])
        if has_common and is_clique:
            result.append(comp)
            continue
        bridges = []
        for u in comp:
            nb = sorted((adj[u] & set(comp)) | {u})
            nb_common = all(bool(common(k[i] for k in nb)) for i in range(n_fields))
            nb_clique = all(b in adj[a] for i, a in enumerate(nb) for b in nb[i + 1:])
            if not (nb_common and nb_clique):
                bridges.append(u)
        if bridges:
            for b in bridges:
                result.append([b])
            rest = [u for u in comp if u not in set(bridges)]
            result.extend(_partition_nonempty(rest, adj))
        else:
            for u in comp:
                result.append([u])
    return result


def _merge_bucket(rows, fields, edit_pct):
    """Partition called genes, then test missing genes against the fixed full clusters."""
    def signature_key(c):
        return tuple(tuple(sorted(c[g])) for g in fields)

    signatures = defaultdict(list)
    for c in rows:
        signatures[signature_key(c)].append(c)
    full = sorted(k for k in signatures if all(k))
    flanks = {k: _signature_flank(signatures[k])[::-1] for k in full}
    adj = {k: set() for k in full}
    for i, a in enumerate(full):
        for b in full[i+1:]:
            if (all(set(x) & set(y) for x, y in zip(a, b))
                    and _side_matches(flanks[a], flanks[b], 8)):
                adj[a].add(b)
                adj[b].add(a)

    clusters = []
    for comp in _partition_nonempty(full, adj):
        records = ((c['_flanks'], c) for k in comp for c in signatures[k])
        for members in partition_flanks(records, edit_pct):
            clusters.append(dict(members=members, pending=[],
                                 genes=[common(c[g] for c in members) for g in fields],
                                 profiles={c['_flanks'] for c in members},
                                 flank=_signature_flank(members)[::-1]))

    separate = defaultdict(list)
    for key in sorted(k for k in signatures if not all(k)):
        batches = defaultdict(list)
        for c in signatures[key]:
            batches[c['_flanks']].append(c)
        for profile, batch in sorted(batches.items()):
            flank = _signature_flank(batch)[::-1]
            targets = [cl for cl in clusters
                       if all(not s or set(s) & g for s,g in zip(key, cl['genes']))
                       and _side_matches(flank, cl['flank'], 8)
                       and all(_compatible_profiles(profile, p, edit_pct) for p in cl['profiles'])]
            if not targets:
                separate[key].extend(batch)
            elif len(targets) == 1:
                targets[0]['pending'].extend(batch)
            else:
                for c in batch:
                    c.update(status='shared_unresolved', gene_resolution='SHARED_UNRESOLVED',
                             _candidates=[cl['members'][0] for cl in targets])

    # Do not allow two partial signatures to bridge mutually exclusive V or D calls.
    for cl in clusters:
        pending = cl['pending']
        if pending:
            joint = cl['members'] + pending
            batches = partition_flanks(((c['_flanks'], c) for c in pending), edit_pct)
            if (all(common(c[g] for c in joint) for g in fields)
                    and len(list(batches)) == 1):
                cl['members'].extend(pending)
            else:
                for c in pending:
                    separate[signature_key(c)].append(c)
        yield cl['members']
    for key in sorted(separate):
        yield from partition_flanks(((c['_flanks'], c) for c in separate[key]), edit_pct)


def merge_calls(calls, include_d, edit_pct=13):
    """Keep distinct J sets; resolve flank conflicts before any UMI correction or ranking."""
    fields = ('V', 'D') if include_d else ('V',)
    buckets = defaultdict(list)
    for c in calls:
        if c['status'] != 'called':
            continue
        profile = c['_flanks'] = _profile(c)
        if len(profile) > 1 and not _compatible_profiles(profile, profile, edit_pct):
            c.update(status='flank_conflict', gene_resolution='QC_FAILED')
            continue
        buckets[c['kind'], c['nt'], tuple(sorted(c['J']))].append(c)

    for (kind, nt, j_key), rows in sorted(buckets.items()):
        j_set = frozenset(j_key)
        for members in _merge_bucket(rows, fields, edit_pct):
            members.sort(key=lambda c: c['group'])
            v_set = _display_gene_set(members, 'V')
            d_set = (_display_gene_set(members, 'D') if include_d
                     else frozenset().union(*(c['D'] for c in members)))
            res = _gene_resolution(v_set, j_set, d_set, include_d)
            for c in members:
                c['gene_resolution'] = res
            yield dict(kind=kind, nt=nt, aa=members[0]['aa'], members=members,
                       V=v_set, J=j_set, D=d_set, gene_resolution=res)


def correct(members, enabled, ratio=3.0):
    """Pool identical oriented UMIs, then compare only to independent roots."""
    if not math.isfinite(ratio) or ratio <= 1:
        raise ValueError('UMI depth ratio must be finite and > 1')
    buckets = defaultdict(list)
    for c in members:
        c.update(parent=c['group'], parent_reads=c['total'], umi_reads=c['total'],
                 distance=0, root=c['group'], correction='unknown_umi' if enabled else 'disabled')
        if enabled and c['umi']:
            if '_flanks' in c and not any(len(l)+len(r) >= MIN_FLANK_OVERLAP for l, r in c['_flanks']):
                c['correction'] = 'insufficient_flanks'
                continue
            buckets[c['umi']].append(c)
    depths = {s:sum(c['total'] for c in rows) for s,rows in buckets.items()}
    roots = {}
    for seq in sorted(buckets, key=lambda s:(-depths[s], s)):
        rows = buckets[seq]
        leader = min(rows, key=lambda c:(-c['total'], c['group']))
        depth = depths[seq]
        candidates = []
        for k, base in enumerate(seq):
            for alt in 'ACGT':
                if alt == base:
                    continue
                neighbour = seq[:k]+alt+seq[k+1:]
                if neighbour in roots and depths[neighbour]/depth >= ratio:
                    candidates.append(neighbour)
        best = max((depths[s] for s in candidates), default=0)
        parents = [s for s in candidates if depths[s] == best]
        if len(parents) == 1:
            root = roots[parents[0]]
            reason = 'one_substitution'
        else:
            root = roots[seq] = leader['group']
            reason = 'ambiguous_parent' if parents else 'independent'
        for c in rows:
            merged = root != leader['group']
            c.update(parent=root, parent_reads=best if merged else depth,
                     umi_reads=depth, distance=int(merged), root=root,
                     correction=reason if merged or c is leader else 'identical')
    return len({c['root'] for c in members})
