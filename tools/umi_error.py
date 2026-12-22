"""Separate adapter matching tolerance from a substitution-only UMI error model."""
import logging
import math
import random
import re
import shlex
import shutil
import subprocess

from .vdj_mrd import iter_fastq_records


def sample_reads(path, minlength, maxlength, limit=2000, seed=42):
    """Uniform, reproducible reservoir; do not store whole sequencing runs."""
    rng = random.Random(seed)
    sample = []
    seen = 0
    for _, seq, _ in iter_fastq_records(path):
        if len(seq) < minlength or (maxlength and len(seq) > maxlength):
            continue
        seen += 1
        if len(sample) < limit:
            sample.append(seq)
        else:
            i = rng.randrange(seen)
            if i < limit:
                sample[i] = seq
    return sample


def alignment_rates(paf):
    """Use one longest high-confidence primary alignment per sampled read."""
    best = {}
    for line in paf.splitlines():
        cols = line.split('\t')
        if 'tp:A:P' not in cols[12:] or not 20 <= int(cols[11]) < 255:
            continue
        cigar = next(tag[5:] for tag in cols[12:] if tag.startswith('cg:Z:'))
        ops = re.findall(r'(\d+)([=XID])', cigar)
        if ''.join(n+op for n,op in ops) != cigar:
            raise ValueError('Expected minimap2 --eqx CIGAR, got '+cigar)
        bases = sum(int(n) for n,op in ops if op in '=X')
        if bases < 100:
            continue
        subs = sum(int(n) for n,op in ops if op == 'X')
        length = sum(int(n) for n,op in ops)
        if cols[0] not in best or bases > best[cols[0]][0]:
            best[cols[0]] = bases, subs, length
    bases = sum(v[0] for v in best.values())
    stats = dict(aligned=len(best), aligned_bases=bases)
    if best:
        errors = sorted(1-(n-x)/size for n,x,size in best.values())
        stats.update(identity=(bases-sum(v[1] for v in best.values())) / sum(v[2] for v in best.values()),
                     error_p90=errors[math.ceil(.90*len(errors))-1],
                     substitution_rate=sum(v[1] for v in best.values())/bases)
    stats['usable'] = len(best)>=20 and bases>=5000
    return stats


def match_tolerance(args):
    requested = args.error
    stats = dict(requested=requested, alignment=None)
    need_estimate = requested == 'auto' or (args.group_correction and args.umi_sub_rate is None)
    if need_estimate and args.refer and shutil.which('minimap2'):
        sample = sample_reads(args.fastq, args.minlength, args.maxlength)
        cmd = ['minimap2', '-x', args.align_mode, '-t', str(args.thread),
               '-c', '--eqx', '--secondary=no', args.refer, '-']
        logging.info('Calibration on %d sampled reads: %s',len(sample),shlex.join(cmd))
        fasta = ''.join(f'>{i}\n{seq}\n' for i,seq in enumerate(sample))
        result = subprocess.run(cmd, input=fasta, text=True, stdout=subprocess.PIPE, check=True)
        stats['alignment'] = dict(alignment_rates(result.stdout), seed=42, sampled=len(sample),
                                  reference=args.refer, input='R1', preset=args.align_mode)
    alignment = stats['alignment'] or {}
    if requested != 'auto':
        tolerance, source = float(requested), 'manual'
    elif alignment.get('usable'):
        # Short flanks need slack for a single edit; do not follow gross outliers.
        tolerance = round(min(.15, max(.04, alignment['error_p90'])), 6)
        source = 'alignment_p90'
    else:
        tolerance, source = .08, 'fallback'
        logging.warning('No usable reference calibration; using adapter tolerance 0.08')
    stats.update(tolerance=tolerance, tolerance_source=source)
    logging.info('UMI match calibration: %s',stats)
    return stats


def substitution_rate(stats, fixed_bases, mismatches, override=None):
    """Use fixed bases before spacer validation to avoid a guaranteed zero rate."""
    alignment = stats.get('alignment') or {}
    stats.update(fixed_bases=fixed_bases, fixed_mismatches=mismatches)
    if override is not None:
        rate, source = override, 'manual'
    elif fixed_bases >= 1000:
        rate, source = mismatches/fixed_bases, 'fixed_umi_bases'
    elif alignment.get('usable'):
        rate, source = alignment['substitution_rate'], 'alignment_substitutions'
    else:
        rate, source = None, 'insufficient_evidence'
    if override is None and rate is not None and rate > .05:
        stats['outlier_rate'] = rate
        rate, source = None, 'auto_rate_above_0.05'
    stats.update(substitution_rate=rate, substitution_source=source)
    return rate
