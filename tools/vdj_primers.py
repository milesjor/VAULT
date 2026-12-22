"""Terminal primer matching. IUPAC symbols apply to primers, not read Ns."""
import csv
import hashlib
import re
from pathlib import Path
import edlib
from Bio.Data.IUPACData import ambiguous_dna_values
from Bio.Seq import reverse_complement as rc

CODES = {k: v for k, v in ambiguous_dna_values.items() if k != 'X'}
EQUAL = [(k, c) for k, values in CODES.items() for c in values if k != c]
READ_MASK = str.maketrans({k:'?' for k in CODES if k not in 'ACGT'})


def hit(primer, window, errors):
    match = edlib.align(primer, window.translate(READ_MASK), mode='HW', k=errors,
                        task='locations', additionalEqualities=EQUAL)
    if match['editDistance'] >= 0:
        start, end = match['locations'][0]
        return match['editDistance'], start, end + 1


def region(name):
    match = re.search('FR[123]', name.upper())
    return match[0] if match else name


class Panel:
    def __init__(self, path=None, adapter=None):
        self.v, self.j, self.tags = {}, {}, {}
        self.f5 = ''
        seen = set()
        with open(path or Path(__file__).with_name('igh_primers_default.tsv'), encoding='utf-8-sig') as f:
            reader = csv.DictReader(f, delimiter='\t')
            if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames):
                raise ValueError('Missing or duplicate primer panel column')
            for row in reader:
                name = (row.get('id') or '').strip()
                if not name or None in row or None in row.values():
                    raise ValueError(f'Invalid primer panel line {reader.line_num}')
                role = (row.get('role') or '').strip().lower()
                core = (row.get('core5to3') or row.get('core_5to3') or '').strip().upper()
                full = (row.get('full5to3') or row.get('full_5to3') or core).strip().upper()
                if not core or not full.endswith(core) or set(full) - CODES.keys():
                    raise ValueError('Invalid primer: ' + name)
                if name in seen:
                    raise ValueError('Duplicate primer ID: ' + name)
                seen.add(name)
                if role == 'universal' or name == 'F5':
                    if self.f5:
                        raise ValueError('Multiple universal primers')
                    self.f5 = core
                elif role == 'j' or name.startswith('JH'):
                    self.j[name] = (core, full)
                elif role in ('v', 'case_only') or name.startswith('VH'):
                    self.v[name] = core
                    self.tags[name] = full[:-len(core)]
                else:
                    raise ValueError('Unknown primer role: ' + name)
        if adapter and not path:
            adapter = adapter.upper()
            core = adapter.rsplit('N', 1)[-1]
            if not core or 'N' not in adapter or set(adapter) - CODES.keys():
                raise ValueError('Expected full -u primer with a random mask')
            self.j = {'JH': (core, adapter)}
        if not self.v or not self.j or not self.f5:
            raise ValueError('Panel must include V, J and universal F5')
        self.masks = set()
        for core, full in self.j.values():
            prefix = full[:-len(core)]
            if 'N' not in prefix:
                raise ValueError('J full sequence needs UMI mask before the annealing core')
            self.masks.add(prefix[prefix.index('N'):prefix.rindex('N')+1])
        if len(self.masks) != 1:
            raise ValueError('Incompatible J masks')
        self.mask = next(iter(self.masks))

    def jhit(self, seq):
        options = []
        for name, (p, full) in self.j.items():
            m = hit(p, seq[:max(72, len(full)+12)], 4)
            if m and 5 <= m[1] <= len(full)-len(p)+9:
                options.append((*m, name))
        if options:
            return min(options, key=lambda x: (x[0], -x[2], x[3]))

    def orient(self, seq, qual):
        rev = rc(seq)
        a, b = self.jhit(seq), self.jhit(rev)
        if a and (not b or a[0] < b[0]):
            return rev, qual[::-1]
        if b and (not a or b[0] < a[0]):
            return seq, qual

    def trim(self, seq):
        j = self.jhit(rc(seq))
        f = hit(self.f5, seq[:38], 4)
        tags = {}
        options = []
        for name, core in self.v.items():
            tag = self.tags[name] or self.f5
            if tag not in tags:
                tags[tag] = hit(tag, seq[:max(36,len(tag)+10)], 5)
            t = tags[tag]
            anchor = t[2] if t and t[1] <= 7 else None
            m = hit(core, seq[:max(62,len(tag)+len(core)+10)], 3)
            if not m:
                continue
            edit, start, end = m
            if anchor and abs(start-anchor) > 3 or not anchor and start > len(tag)+7:
                continue
            options.append((edit, abs(start-(anchor or len(tag))), end, name))
        flags = []
        if not f or f[1] > 7:
            flags.append('weak_F5')
        if not j:
            flags.append('no_J_primer')
        if not options:
            flags.append('no_FR')
        elif len({region(x[3]) for x in options if x[0] == min(options)[0]}) > 1:
            flags.append('ambiguous_FR')
        edit, _, start, fr = min(options) if options else (-1, 0, 0, '')
        fcut = f[2] if (f and f[1] <= 7) else 0
        left_cut = start if options else fcut
        stop = len(seq)-j[2] if j else len(seq)
        core = seq[left_cut:stop]
        if len(core) < 45:
            flags.append('short_insert')
        if any(hit(p, core, 2) for p in (self.f5, rc(self.f5))):
            flags.append('internal_F5')
        return dict(fr=fr, fr_edit=edit, vcut=start, fcut=fcut, jcut=len(seq)-stop,
                    j_primer=j[3] if j else '', j_edit=j[0] if j else -1,
                    flags=flags, trimmed=core, jtrim=seq[:stop])


def panel_hits(seq, panel, error):
    """Return the best-supported position(s) per end, before spacer filtering."""
    n = len(panel.mask)
    candidates = {}
    for core, full in panel.j.values():
        prefix = full[:-len(core)]
        tag = prefix[:prefix.index('N')]
        flank = full[len(tag)+n:]
        if not tag:
            raise ValueError('A left flank is required for grouping')
        for end, oriented in (('5',seq[:len(full)+10]), ('3',rc(seq[-len(full)-10:]))):
            left = hit(tag, oriented[:len(tag)+8], int(len(tag)*error))
            if not left or left[1] > 5:
                continue
            start = left[2]
            umi = oriented[start:start+n]
            if len(umi)!=n or set(umi)-set('ACGT'):
                continue
            right = hit(flank, oriented[start+n:], int(len(flank)*error))
            if right and right[1]==0:
                offset = start if end=='5' else len(seq)-start-n
                valid = all(b in CODES[p] for b,p in zip(umi,panel.mask))
                rank = (not valid, left[0]+right[0])
                key = end,offset,umi
                candidates[key] = min(rank,candidates.get(key,rank))
    for key,rank in candidates.items():
        if rank == min(r for k,r in candidates.items() if k[0]==key[0]):
            yield key


def extract_umi(seq, panel, error):
    winners = {u for _,_,u in panel_hits(seq,panel,error)
               if all(b in CODES[p] for b,p in zip(u,panel.mask))}
    if len(winners)==1:
        return winners.pop()


def group_panel(args):
    from .umi_grouping import group
    from .umi_error import match_tolerance
    panel = Panel(args.group_panel)
    panel_hash = hashlib.sha256(Path(args.group_panel).read_bytes()).hexdigest()
    group(args, panel.mask, match_tolerance(args), panel=panel, panel_hash=panel_hash)
