"""Optional read rescue, never a second molecular count or a chain of merges."""
from functools import lru_cache
from statistics import median

ALPHA = .01
MIN_RATIO = 3
MIN_PARENT_Q = 25
MAX_CHILD_MEDIAN = 15
VETO_Q = 30


@lru_cache(maxsize=65536)
def count_tail(major, minor, rate):
    # Conditional on these two exact strings, for one specified substitution.
    from scipy.special import bdtrc
    return float(bdtrc(minor-1, major+minor, rate/(3-2*rate)))


def neighbours(tag, mask, depths, threshold):
    for i, code in enumerate(mask):
        if code != 'N':
            continue
        for b in 'ACGT':
            if b == tag[i]:
                continue
            candidate = tag[:i]+b+tag[i+1:]
            if depths.get(candidate, 0) >= threshold:
                yield candidate, i


def rescue(mask, depths, qualities, threshold, rate, evidence):
    """Use the original exact depths throughout; only below-T children can move."""
    evidence.write('child\tparent\tindex1\tminor\tmajor\tratio\ttail\tchild_median_Q\t'
                   'child_max_Q\tparent_median_Q\tdecision\n')
    parents = {}
    if not rate:
        return parents
    parent_q = {}
    for child in sorted(depths):
        k = depths[child]
        if k >= threshold:
            continue
        rows = []
        viable = []
        for parent,i in neighbours(child,mask,depths,threshold):
            m = depths[parent]
            tail = count_tail(m,k,rate)
            row = [child,parent,i+1,k,m,m/k,tail,'','','']
            if m < MIN_RATIO*k or tail < ALPHA:
                reason = 'depth_veto'
            else:
                q = [ord(s[i])-33 for s in qualities[child]]
                if (parent,i) not in parent_q:
                    parent_q[parent,i] = median(ord(s[i])-33 for s in qualities[parent])
                row[7:] = [median(q),max(q),parent_q[parent,i]]
                if row[7]>MAX_CHILD_MEDIAN or row[8]>=VETO_Q or row[9]<MIN_PARENT_Q:
                    reason = 'quality_veto'
                else:
                    viable.append(parent)
                    reason = 'candidate'
            rows.append((row,reason))
        if len(viable)==1:
            parents[child] = viable[0]
        for row,reason in rows:
            if reason=='candidate':
                reason = 'rescue' if child in parents else 'ambiguous_parent'
            evidence.write('\t'.join(map(str,row+[reason]))+'\n')
    return parents
