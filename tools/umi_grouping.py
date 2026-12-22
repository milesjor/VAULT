"""Index UMI observations, apply -T on exact templates and dispatch each input once."""
import gzip
import hashlib
import json
import logging
from collections import Counter, defaultdict, OrderedDict
from itertools import zip_longest
from pathlib import Path
from typing import NamedTuple

from .umi_correction import rescue
from .umi_error import substitution_rate
from .vdj_primers import CODES, panel_hits, rc
from .vdj_mrd import iter_fastq_records, open_maybe_gzip


class Hit(NamedTuple):
    mate: int
    end: str
    start: int
    tag: str
    quality: str


def cutadapt_hits(folder, mate, end, mask):
    """Cutadapt's match and two flank reports follow input order, including failed cuts."""
    name = 'umi_analysis' if mate == 1 else 'umi_analysis2'
    prefix = folder/name/(end+'end_UMIs')
    def path(suffix):
        return prefix/(name+suffix)

    if not path('.02.extracted.UMI_adapter.fasta').stat().st_size:
        return
    n = len(mask)
    with path('.02.match.tsv').open() as matches, path('.03.cut_left_flank.detail').open() as left, \
            path('.05.cut_right_flank.detail').open() as right:
        for record, detail in zip_longest(matches, left):
            if not record or not detail:
                raise ValueError('Incomplete Cutadapt match report')
            rid, offset, quality = record.rstrip('\n').split('\t')
            a = detail.rstrip('\n').split('\t')
            if rid != a[0]:
                raise ValueError('Out-of-order Cutadapt match: '+rid)
            if a[1]=='-1':
                continue
            b = next(right,'').rstrip('\n').split('\t')
            if rid != b[0]:
                raise ValueError('Out-of-order right flank: '+rid)
            if b[1]=='-1' or int(b[2])!=n:
                continue
            tag = b[4].upper()
            start = int(a[3])
            q = quality[start:start+n]
            if len(q)!=n or len(tag)!=n or tag!=a[6][:n].upper():
                raise ValueError('Invalid UMI coordinates: '+rid)
            if end=='3':
                tag,q = rc(tag),q[::-1]
            yield rid,Hit(mate,end,int(offset)+start,tag,q)
        if next(right,None) is not None:
            raise ValueError('Extra rows in right flank report')


def observations(args, panel, stats, mask):
    if panel is None:
        for mate in ([1,2] if args.pe_fastq else [1]):
            for end in ('5','3'):
                yield from cutadapt_hits(Path(args.save_path),mate,end,mask)
        return
    checksum = hashlib.sha256()
    total = 0
    for rid,seq,q in iter_fastq_records(args.fastq):
        if not length_ok(args,len(seq)):
            continue
        total += 1
        checksum.update(f'{rid}\n{seq}\n{q}\n'.encode())
        for end,k,tag in panel_hits(seq.upper(),panel,stats['calibration']['tolerance']):
            qual = q[k:k+len(tag)]
            yield rid,Hit(1,end,k,tag,qual if end=='5' else qual[::-1])
    stats.update(reads_after_length=total, input_sha256=checksum.hexdigest())


def length_ok(args,n):
    return n>=args.minlength and (not args.maxlength or n<=args.maxlength)


def index_hits(hits,mask,out,stats,args):
    fixed = [(i,b) for i,b in enumerate(mask) if b in 'ACGT']
    bases = errors = 0
    index = {}
    multiple = defaultdict(list)
    with gzip.open(out/'observations.tsv.gz','xt') as table:
        table.write('read_id\tmate\tend\tstart0\tumi\tquality_phred33\tvalid_mask\n')
        for rid,h in hits:
            known = all(b in 'ACGT' for b in h.tag)
            if known:
                bases += len(fixed)
                errors += sum(h.tag[i]!=b for i,b in fixed)
            valid = known and all(b in CODES[p] for b,p in zip(h.tag,mask))
            table.write(f'{rid}\t{h.mate}\t{h.end}\t{h.start}\t{h.tag}\t{h.quality}\t{int(valid)}\n')
            if not valid:
                continue
            if rid in index:
                multiple[rid].append(h)
            else:
                index[rid] = h
    rate = substitution_rate(stats['calibration'],bases,errors,args.umi_sub_rate)
    ambiguous = 0
    with (out/'ambiguous.tsv').open('x') as table:
        table.write('read_id\tmate\tend\tstart0\tumi\tquality_phred33\n')
        for rid,more in multiple.items():
            first = index[rid]
            if any(h.tag!=first.tag for h in more):
                ambiguous += 1
                del index[rid]
                for h in [first]+more:
                    table.write(f'{rid}\t{h.mate}\t{h.end}\t{h.start}\t{h.tag}\t{h.quality}\n')
    stats.update(ambiguous=ambiguous, concordant_multi=len(multiple)-ambiguous, assigned=len(index))
    return index,multiple,rate


def group_name(tag,n,ends):
    if ends=={'5'}:
        return f'{n}_5end_{tag}'
    if ends=={'3'}:
        return f'{n}_3end_{rc(tag)}'
    return f'{n}_{tag}_{rc(tag)}'


def routing(index,multiple,mask,out,stats,args,rate):
    counts = Counter(h.tag for h in index.values())
    ends = defaultdict(set)
    qualities = defaultdict(list)
    for rid,h in index.items():
        ends[h.tag].add(h.end)
        others = multiple.get(rid,())
        ends[h.tag].update(v.end for v in others)
        if args.group_correction:
            # Concordant observations count once. Use the strongest support for a
            # potential child, weakest for a parent, never duplicate the template.
            quality = h.quality
            if others:
                choose = max if counts[h.tag]<args.threshold else min
                quality = ''.join(map(choose,zip(quality,*(v.quality for v in others))))
            qualities[h.tag].append(quality)

    with (out/'correction.tsv').open('x') as evidence:
        parents = rescue(mask,counts,qualities,args.threshold,rate if args.group_correction else None,evidence)
    totals = {u:n for u,n in counts.items() if n>=args.threshold}
    for child,parent in parents.items():
        totals[parent] += counts[child]
    names = {u:group_name(u,n,ends[u] if not args.group_panel else None) for u,n in totals.items()}
    routes = {}
    with (out/'groups.tsv').open('x') as table:
        table.write('exact_umi\texact_depth\tstatus\troot_umi\toutput_group\toutput_depth\n')
        for u,n in sorted(counts.items()):
            root = parents.get(u,u)
            status = 'exact' if u in totals else 'rescued' if u in parents else 'below_T'
            routes[u] = names.get(root,'')
            table.write(f'{u}\t{n}\t{status}\t{root if routes[u] else ""}\t{routes[u]}\t{totals.get(root,0)}\n')
    with gzip.open(out/'assignments.tsv.gz','xt') as table:
        table.write('read_id\texact_umi\toutput_group\n')
        for rid,h in index.items():
            table.write(f'{rid}\t{h.tag}\t{routes[h.tag]}\n')
    stats.update(exact_groups=len(counts), groups=len(totals), retained=sum(totals.values()),
                 rescued_groups=len(parents), rescued_reads=sum(counts[u] for u in parents),
                 exact_retained=sum(counts[u] for u in totals))
    return routes


class Buffers:
    """Batch writes so randomly interleaved groups do not open gzip per read."""
    def __init__(self, dest):
        self.dest = dest
        self.pending = OrderedDict()
        self.size = 0

    def flush(self,key):
        data = self.pending.pop(key)
        self.size -= len(data)
        with gzip.open(self.dest/key,'ab',compresslevel=5) as stream:
            stream.write(data)

    def write(self,key,record):
        data = self.pending.setdefault(key,bytearray())
        self.pending.move_to_end(key)
        data.extend(record)
        self.size += len(record)
        if len(data)>=256*1024:
            self.flush(key)
        while self.size>64*1024*1024 or len(self.pending)>16384:
            self.flush(next(iter(self.pending)))

    def finish(self):
        while self.pending:
            self.flush(next(iter(self.pending)))


def records(path):
    with open_maybe_gzip(str(path)) as stream:
        for header in stream:
            seq,plus,q = stream.readline(),stream.readline(),stream.readline()
            if (not header.startswith('@') or not header[1:].split() or not plus.startswith('+')
                    or not seq.strip() or len(seq.rstrip('\n'))!=len(q.rstrip('\n'))):
                raise ValueError('Invalid FASTQ: '+header[:80])
            yield header[1:].split()[0],seq.rstrip('\n'),q.rstrip('\n'),(header+seq+plus+q.rstrip('\n')+'\n').encode()


def dispatch(args,paths,dest,index,multiple,routes,stats):
    buffers = Buffers(dest)
    checksum = hashlib.sha256()
    written = 0
    sources = [records(p) for p in paths if p]
    for pair in zip_longest(*sources):
        if any(r is None for r in pair) or len({r[0] for r in pair})!=1:
            raise ValueError('Paired FASTQs must have matching read IDs in the same order')
        rid,seq,q,_ = pair[0]
        if args.group_panel:
            if not length_ok(args,len(seq)):
                continue
            checksum.update(f'{rid}\n{seq}\n{q}\n'.encode())
        if rid not in index:
            continue
        first = index[rid]
        if first is None:
            raise ValueError('Duplicate FASTQ read ID: '+rid)
        for h in (first,*multiple.get(rid,())):
            _,s,quality,_ = pair[h.mate-1]
            span = slice(h.start,h.start+len(h.tag))
            tag,qual = s[span].upper(),quality[span]
            if h.end=='3':
                tag,qual = rc(tag),qual[::-1]
            if tag!=h.tag or qual!=h.quality:
                raise ValueError('FASTQ does not match UMI sequence/quality: '+rid)
        index[rid] = None
        name = routes[first.tag]
        if name:
            for suffix,record in zip(('.fastq.gz','.read2.fastq.gz'),pair):
                buffers.write(name+suffix,record[-1])
            written += 1
    if any(index.values()) or written!=stats['retained']:
        raise ValueError('Missing reads during UMI dispatch')
    if args.group_panel and checksum.hexdigest()!=stats['input_sha256']:
        raise ValueError('FASTQ changed between grouping passes')
    buffers.finish()


def group(args, mask, calibration, paths=None, panel=None, panel_hash=None):
    dest = Path(args.save_path)/'grouped_reads'/'perfect_umi'
    dest.mkdir(parents=True,exist_ok=False)
    out = dest.parent
    manifest = out/('panel_grouping.json' if panel else 'grouping.json')
    stats = dict(complete=False, calibration=calibration, mask=mask, threshold=args.threshold,
                 correction=args.group_correction)
    if panel:
        stats.update(panel_sha256=panel_hash,panel=str(args.group_panel))
    with manifest.open('x') as f:
        json.dump(stats,f)
    hits = observations(args,panel,stats,mask)
    index,multiple,rate = index_hits(hits,mask,out,stats,args)
    if args.group_correction and not rate:
        logging.warning('No usable substitution rate; keeping exact groups only')
    routes = routing(index,multiple,mask,out,stats,args,rate)
    if not stats['groups']:
        manifest.write_text(json.dumps(stats,indent=2))
        raise ValueError('No valid UMI groups reached the read threshold')
    dispatch(args,paths or (args.fastq,),dest,index,multiple,routes,stats)
    stats['complete'] = True
    manifest.write_text(json.dumps(stats,indent=2))
    logging.info('Grouping results: %s',stats)
    if panel:
        print(stats)
    return stats
