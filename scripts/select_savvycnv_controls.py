#!/usr/bin/env python3
"""
select_savvycnv_controls.py - choose the most suitable AND reliable control samples for a SavvyCNV case.

Why this exists
---------------
SavvyCNV (https://github.com/rdemolgen/SavvySuite) normalises every sample against the other samples in the same run,
so the set of controls you pass with -control decides how good the calls are.  SavvySuite's own helper,
SelectControlSamples, ranks candidates only by distance to the case in singular-vector space.  That ranking has no
quality control: re-sequenced copies of the case, relatives who carry the same CNV, trisomic, low-depth, noisy and
opposite-sex samples can all come out on top, it aborts when any file was made with different CoverageBinner options,
and by default it draws a random SVD subset (so the ranking is not reproducible).  This script keeps the same
similarity measure and adds the checks one otherwise does by hand.

What it does, per case
----------------------
 1. Reads .coverageBinner files directly (new gzip format and the old plain format) and rebins to -d.
 2. File-level filters (each reported with its reason): unreadable / incompatible bin size; CoverageBinner options
    (minimum mapping quality, double-clipped and secondary reads) different from the case; same sample name as the
    case (re-sequenced copy); other case samples; --exclude matches; low depth (< --min-depth-frac x pool median
    reads); sex mismatch (see below).
 3. Similarity: SelectControlSamples' method - SVD of log(normalised depth + 0.01) on a subset of samples, every sample
    projected on the singular vectors, Euclidean distance to the case.  Identical or near-duplicate profiles of the
    case (closer than any real batch-mate) are excluded.
 4. Reliability of the remaining candidates, judged against the case and against each candidate's own technical peers:
      noisy        reference-free bin-to-bin noise much higher than the pool and than the sample's closest peers;
      aberrant     > --max-aberrant-frac of informative bins in CNV-like runs or broad shifts once the sample is
                   compared with the mean of its nearest peers (aneuploidy, mosaicism, huge CNVs);
      shares CNV   shows the same dosage change as a CNV-like deviation of the case, and is an outlier at that locus
                   compared with the other controls (relatives, replicates, other carriers - such a control would
                   hide the case's CNV from SavvyCNV).  Deviations shared by many candidates are technical and ignored.
    A sample (or the case) with few close peers - a small batch - is not judged against peers, and a warning is given
    instead.  The checks are repeated until no new sample is flagged.
 5. Number of controls: SavvyCNV's denoising (informative-bin rule, SVD with -sv vectors blanked, noise definition) is
    re-implemented and verified against the Java code, so the case's noise can be predicted for the k nearest reliable
    controls.  The largest k within --noise-tol of the best predicted noise is chosen, between --min-controls (the
    paper advises >= 50 samples per batch) and --max-controls (run time grows roughly as n^2.3).
 6. Writes, next to each case (or in --outdir):
      <case>.selected_controls.txt   one path per line, ready for:  SavvyCNV -d N <case> -control $(cat <that file>)
      <case>.control_qc.tsv          every candidate: status, ranks, distance, sex, depth, noise, burden, reason
      <case>.report.txt              counts per exclusion reason, predicted noise vs k, comparison with simpler
                                     choices (nearest-k without QC, all eligible, random), warnings, the command line

Usage
-----
    python3 select_savvycnv_controls.py -c case.coverageBinner -p /path/to/all_samples/ -d 200000 -o selection/
    python3 select_savvycnv_controls.py -c caseA.coverageBinner caseB.coverageBinner -p '/data/run*/*.coverageBinner'

 -p takes files, directories (searched recursively), globs or @listfile (one path per line).  The case may sit in the
 control directory; it is never its own control.  Several -c cases are processed in turn and treated as non-controls of
 each other.  Use the SAME -d / --sv / --min-reads / --chr-regex / --female that you will give SavvyCNV: the
 selection is made for that analysis (the bin size changes which samples look noisy or similar).

Sex
---
 --sex auto (default): when chrX or chrY is analysed (per --chr-regex), controls must have the case's sex; otherwise sex
 is ignored.  Sex is called from the chrX:autosome depth ratio and chrY presence; the calls and ratios are in the QC
 table.  A chrX ratio shifted by a batch effect is settled by chrY; contradictions that look like sex-chromosome
 aneuploidy are 'ambiguous' and excluded.  Override with --case-sex M|F and --sex-table (file/sample name, M or F).
 If your cohort is mixed-sex and you care about autosomes only, run SavvyCNV with -chrRegex for the autosomes and pass
 the same --chr-regex here: sex is then ignored and same-batch controls of both sexes can be used.  On the simulated
 batches this lowered the noise of a small-batch case from 0.165 to 0.109 (predicted, and measured in a real SavvyCNV
 run).

Caveats
-------
 * Everything is computed from coverage alone: sex, relatedness (shared CNVs) and duplicates are inferred, not known.
   Check the QC table; use --exclude for known relatives or the same individual under another name.
 * The thresholds were tuned and validated on SIMULATED cohorts (three batches, planted noisy/low-depth/relative/
   replicate/aneuploid/mixed-option samples).  Look at the report on your own data before trusting it blindly, and adjust
   --noise-z / --noise-ratio / --max-aberrant-frac / --share-* if flags look too strict or too lax.
 * Peer-based checks need similar samples: with fewer than ~50 candidates or a case from a very small batch they are
   limited or skipped (warnings say so).
 * Speed: reading the .coverageBinner files is the slow part.  Each file's parsed result is cached (--cache-dir, default
   ~/.cache/select_savvycnv_controls; keyed by path, size, modification time, -d and --chr-regex; --no-cache to
   disable), so later runs on the same controls - another case, a changed threshold - skip it.  --threads sets parallel
   readers (and parallel noise predictions); beyond the point where the disk is saturated more threads do not help.
 * Memory grows with (informative bins x samples): about 340 MB for 265 samples at 200 kb bins.

Requires Python 3.8+ and numpy >= 1.20 (nothing else).
"""
import argparse
import glob
import gzip
import math
import hashlib
import os
import pickle
import re
import time
import struct
import sys
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import numpy as np

# =====================================================================================================
# 1. Reading .coverageBinner files (gzipped Java object serialisation) without Java
# =====================================================================================================
TC_NULL, TC_REFERENCE, TC_CLASSDESC, TC_OBJECT, TC_STRING, TC_ARRAY = 0x70, 0x71, 0x72, 0x73, 0x74, 0x75
TC_BLOCKDATA, TC_ENDBLOCKDATA, TC_RESET, TC_BLOCKDATALONG, TC_LONGSTRING = 0x77, 0x78, 0x79, 0x7A, 0x7C
SC_WRITE_METHOD, SC_EXTERNALIZABLE = 0x01, 0x04
BASE_HANDLE = 0x7E0000
_BOXED = ('java.lang.Integer', 'java.lang.Long', 'java.lang.Short', 'java.lang.Byte', 'java.lang.Double',
          'java.lang.Float', 'java.lang.Boolean', 'java.lang.Character')


class _ClassDesc:
    __slots__ = ('name', 'flags', 'fields', 'super')


class _Obj:
    __slots__ = ('cls', 'data', 'annot')


class _JavaReader:
    """Minimal reader for the subset of the Java serialisation protocol used by CoverageBinner
    (HashMap/LinkedHashMap, boxed primitives, String, byte[] and int[])."""

    def __init__(self, buf):
        self.b = buf
        self.p = 4  # skip 0xACED0005 stream header
        self.handles = []

    def _take(self, n):
        v = self.b[self.p:self.p + n]
        if len(v) != n:
            raise ValueError('truncated serialisation stream')
        self.p += n
        return v

    def _u1(self):
        return self._take(1)[0]

    def _u2(self):
        return struct.unpack('>H', self._take(2))[0]

    def _i4(self):
        return struct.unpack('>i', self._take(4))[0]

    def _utf(self, n=None):
        n = self._u2() if n is None else n
        return self._take(n).replace(b'\xc0\x80', b'\x00').decode('utf-8', 'replace')

    def _value(self, tc):
        if tc in 'BZ':
            v = self._take(1)[0]
            return bool(v) if tc == 'Z' else v
        if tc in 'CS':
            return struct.unpack('>h', self._take(2))[0]
        if tc == 'I':
            return self._i4()
        if tc == 'F':
            return struct.unpack('>f', self._take(4))[0]
        if tc == 'J':
            return struct.unpack('>q', self._take(8))[0]
        if tc == 'D':
            return struct.unpack('>d', self._take(8))[0]
        return self.content()

    def _annotation(self, sink):
        while True:
            if self.b[self.p] == TC_ENDBLOCKDATA:
                self.p += 1
                return
            sink.append(self.content())

    def classdesc(self):
        t = self._u1()
        if t == TC_NULL:
            return None
        if t == TC_REFERENCE:
            return self.handles[self._i4() - BASE_HANDLE]
        if t != TC_CLASSDESC:
            raise ValueError('unsupported class descriptor type 0x%02x' % t)
        cd = _ClassDesc()
        cd.name = self._utf()
        self._take(8)  # serialVersionUID
        self.handles.append(cd)
        cd.flags = self._u1()
        cd.fields = []
        for _ in range(self._u2()):
            tc = chr(self._u1())
            nm = self._utf()
            if tc in '[L':
                self.content()  # class-name string of the field type
            cd.fields.append((tc, nm))
        self._annotation([])
        cd.super = self.classdesc()
        return cd

    def content(self):
        t = self._u1()
        if t == TC_NULL:
            return None
        if t == TC_REFERENCE:
            return self.handles[self._i4() - BASE_HANDLE]
        if t == TC_STRING or t == TC_LONGSTRING:
            n = self._u2() if t == TC_STRING else struct.unpack('>q', self._take(8))[0]
            s = self._utf(n)
            self.handles.append(s)
            return s
        if t == TC_BLOCKDATA:
            return bytes(self._take(self._u1()))
        if t == TC_BLOCKDATALONG:
            return bytes(self._take(self._i4()))
        if t == TC_RESET:
            self.handles = []
            return self.content()
        if t == TC_ARRAY:
            cd = self.classdesc()
            n = self._i4()
            idx = len(self.handles)
            self.handles.append(None)
            if cd.name == '[B':
                arr = np.frombuffer(self._take(n), dtype=np.uint8)
            elif cd.name == '[I':
                arr = np.frombuffer(self._take(4 * n), dtype='>i4').astype(np.int64)
            else:
                arr = [self._value(cd.name[1]) for _ in range(n)]
            self.handles[idx] = arr
            return arr
        if t == TC_OBJECT:
            cd = self.classdesc()
            o = _Obj()
            o.cls, o.data, o.annot = cd.name, {}, []
            self.handles.append(o)
            chain = []
            c = cd
            while c is not None:
                chain.append(c)
                c = c.super
            for c in reversed(chain):
                if c.flags & SC_EXTERNALIZABLE:
                    raise ValueError('externalizable classes are not supported')
                for tc, nm in c.fields:
                    o.data[nm] = self._value(tc)
                if c.flags & SC_WRITE_METHOD:
                    self._annotation(o.annot)
            return o
        raise ValueError('unsupported serialisation token 0x%02x at offset %d' % (t, self.p - 1))


def _to_py(o):
    if isinstance(o, _Obj):
        if o.cls in _BOXED:
            return o.data['value']
        if o.cls.endswith('Map'):
            items = [_to_py(a) if isinstance(a, _Obj) else a for a in o.annot if not isinstance(a, bytes)]
            return dict(zip(items[0::2], items[1::2]))
        raise ValueError('unsupported object type ' + o.cls)
    return o


def decode_vlq(buf):
    """Decode CoverageBinner's variable-length per-chromosome encoding into 200bp (or -d) bin counts.
    Layout: 4-byte big-endian bin count, then one entry per bin: <128 -> 1 byte; 10xxxxxx -> 2 bytes (14 bit);
    110xxxxx -> 3 bytes (21 bit); 0xE0 -> 5 bytes (32 bit)."""
    a = np.asarray(buf, dtype=np.uint8)
    n = int.from_bytes(a[:4].tobytes(), 'big')
    b = a[4:]
    if n == 0:
        if b.size:
            raise ValueError('corrupt coverage vector')
        return np.zeros(0, dtype=np.int32)
    hi = np.flatnonzero(b >= 128)
    if hi.size == 0:
        if b.size != n:
            raise ValueError('corrupt coverage vector (length mismatch)')
        return b.astype(np.int32)
    # Entries are self-delimiting from their first byte, but continuation bytes can take any value, so find
    # the true first bytes by scanning only the >=128 bytes (all other bytes are 1-byte entries or inside a span).
    first, lens, cov = [], [], 0
    for p, v in zip(hi.tolist(), b[hi].tolist()):
        if p >= cov:
            ln = 2 if v < 192 else 3 if v < 224 else 5 if v == 224 else 0
            if ln == 0:
                raise ValueError('unexpected first byte %d in coverage vector' % v)
            first.append(p)
            lens.append(ln)
            cov = p + ln
    first = np.asarray(first, dtype=np.int64)
    lens = np.asarray(lens, dtype=np.int64)
    if cov > b.size:
        raise ValueError('corrupt coverage vector (entry runs past end)')
    is_start = np.ones(b.size, dtype=bool)
    for ln in (2, 3, 5):
        f = first[lens == ln]
        for k in range(1, ln):
            is_start[f + k] = False
    st = np.flatnonzero(is_start)
    if st.size != n:
        raise ValueError('corrupt coverage vector (decoded %d bins, expected %d)' % (st.size, n))
    b64 = b.astype(np.int64)
    sb = b64[st]
    out = sb.copy()
    m = (sb >= 128) & (sb < 192)
    out[m] = ((sb[m] & 63) << 8) | b64[st[m] + 1]
    m = (sb >= 192) & (sb < 224)
    out[m] = ((sb[m] & 31) << 16) | (b64[st[m] + 1] << 8) | b64[st[m] + 2]
    m = sb == 224
    out[m] = (b64[st[m] + 1] << 24) | (b64[st[m] + 2] << 16) | (b64[st[m] + 3] << 8) | b64[st[m] + 4]
    return out.astype(np.int64) if out.size and out.max() > 2**31 - 1 else out.astype(np.int32)


def rebin(v, mult):
    """Sum groups of `mult` consecutive bins (same as CoverageBinner.getVectors)."""
    if mult == 1:
        return v
    n = -(-len(v) // mult)
    full = len(v) // mult
    out = np.empty(n, dtype=np.int64)
    if full:
        out[:full] = v[:full * mult].reshape(full, mult).sum(axis=1, dtype=np.int64)
    if n > full:
        out[full] = v[full * mult:].sum(dtype=np.int64)
    return out


def read_coverage_binner(path):
    """Return (metadata dict, {chromosome: 200bp-bin count vector (decoded lazily as raw encoded arrays)})."""
    with open(path, 'rb') as f:
        magic = f.read(2)
    if magic == b'\x1f\x8b':
        raw = gzip.open(path, 'rb').read()
        if raw[:4] != b'\xac\xed\x00\x05':
            raise ValueError('not a CoverageBinner file (bad serialisation header)')
        rd = _JavaReader(raw)
        meta = _to_py(rd.content())
        vecs = _to_py(rd.content())
        meta = dict(meta)
        meta['format'] = 'new'
        return meta, vecs
    raw = open(path, 'rb').read()
    if raw[:4] != b'\xac\xed\x00\x05':
        raise ValueError('not a CoverageBinner file')
    vecs = _to_py(_JavaReader(raw).content())  # old format: plain int[] per chromosome
    meta = {'d': 200, 'mmq': 30, 'doubleclip': True, 'secondary': True, 'sourceFile': path, 'sample': path,
            'format': 'old'}
    return meta, vecs


# =====================================================================================================
# 2. Loading samples and assembling the pool (mirrors SavvyCNV / SelectControlSamples)
# =====================================================================================================
DEFAULT_CHR_REGEX = r'^chr[0-9]*$|^chr[XY]$|^[0-9]*$|^[XY]$'  # SavvyCNV's default
_AUT_RE = re.compile(r'^(chr)?([1-9]|1[0-9]|2[0-2])$')
_X_RE = re.compile(r'^(chr)?X$')
_Y_RE = re.compile(r'^(chr)?Y$')
SEX_BIN_BP = 1_000_000


def _trim_mean(x, lo=0.1, hi=0.9):
    x = np.sort(np.asarray(x, dtype=np.float64))
    if x.size == 0:
        return float('nan')
    a = int(x.size * lo)
    return float(x[a:max(int(x.size * hi), a + 1)].mean())


def _chr_key(name):
    s = re.sub(r'^chr', '', name, flags=re.I)
    if s.isdigit():
        return (0, int(s), name)
    return (1, {'X': 1, 'Y': 2, 'M': 3, 'MT': 3}.get(s.upper(), 9), name)


def load_sample(task):
    """Worker: read one .coverageBinner file and return everything the selection needs."""
    path, divider, chr_regex, cache_dir = task
    cfile = None
    if cache_dir:
        try:
            st = os.stat(path)
            key = '%s|%d|%d|%d|%s|%d|v2' % (os.path.realpath(path), st.st_size, st.st_mtime_ns, divider, chr_regex, SEX_BIN_BP)
            cfile = os.path.join(cache_dir, hashlib.sha1(key.encode()).hexdigest() + '.pkl')
            with open(cfile, 'rb') as fh:
                cached = pickle.load(fh)
            cached['path'] = path
            return cached
        except Exception:
            pass
    res = _load_sample_uncached(path, divider, chr_regex)
    if cfile and not res['error']:
        try:
            tmp = '%s.%d.tmp' % (cfile, os.getpid())
            with open(tmp, 'wb') as fh:
                pickle.dump(res, fh, protocol=4)
            os.replace(tmp, cfile)
        except Exception:
            pass
    return res


def _load_sample_uncached(path, divider, chr_regex):
    res = {'path': path, 'error': None, 'total': 0, 'sample': None, 'mmq': -1, 'doubleclip': None,
           'secondary': None, 'fmt': '?', 'counts': {}, 'x_ratio': float('nan'), 'y_ratio': float('nan')}
    try:
        meta, vecs = read_coverage_binner(path)
        d_file = int(meta['d'])
        res.update(sample=meta.get('sample'), d_file=d_file, mmq=int(meta['mmq']), fmt=meta['format'],
                   doubleclip=bool(meta['doubleclip']), secondary=bool(meta['secondary']))
        if divider % d_file != 0:
            res['error'] = ('bin size %d is not a multiple of this file\'s CoverageBinner bin size %d '
                            '(SavvyCNV would abort)' % (divider, d_file))
            return res
        mult = divider // d_file
        sex_mult = max(1, int(round(SEX_BIN_BP / d_file)))
        sex_bp = sex_mult * d_file
        pat = re.compile(chr_regex)
        counts, total = {}, 0
        aut, xcore, ycore = [], None, None
        for chrom, arr in vecs.items():
            want = bool(pat.match(chrom))
            is_a, is_x, is_y = bool(_AUT_RE.match(chrom)), bool(_X_RE.match(chrom)), bool(_Y_RE.match(chrom))
            if not (want or is_a or is_x or is_y):
                continue
            v = decode_vlq(arr) if res['fmt'] == 'new' else np.asarray(arr, dtype=np.int64)
            if want:
                c = rebin(v, mult)
                total += int(c.sum())
                counts[chrom] = c.astype(np.uint16) if (c.size == 0 or c.max() < 65536) else c.astype(np.int32)
            if is_a or is_x or is_y:
                if want and sex_bp % divider == 0:        # reuse the analysis bins: far less data to sum
                    cs = rebin(c, sex_bp // divider).astype(np.float64)
                else:
                    cs = rebin(v, sex_mult).astype(np.float64)
                if is_a:
                    aut.append(cs)
                else:  # chrX / chrY: drop pseudo-autosomal ends (hg19/hg38/T2T all fit inside these margins)
                    lo_b = int(math.ceil(3_000_000 / sex_bp))
                    hi_b = len(cs) - int(math.ceil(1_500_000 / sex_bp))
                    core = cs[lo_b:hi_b] if hi_b > lo_b else cs[:0]
                    if is_x:
                        xcore = core
                    else:
                        ycore = core
        a_mean = _trim_mean(np.concatenate(aut)) if aut else float('nan')
        res['x_ratio'] = (_trim_mean(xcore) / a_mean) if (xcore is not None and a_mean > 0) else float('nan')
        res['y_ratio'] = (_trim_mean(ycore) / a_mean) if (ycore is not None and a_mean > 0) else float('nan')
        res.update(counts=counts, total=total)
    except Exception as e:  # report per-file problems instead of killing the whole run
        res['error'] = '%s: %s' % (type(e).__name__, e)
    return res


def load_all(paths, divider, chr_regex, threads, cache_dir=None):
    if cache_dir:
        try:
            os.makedirs(cache_dir, exist_ok=True)
        except OSError:
            cache_dir = None
    tasks = [(p, divider, chr_regex, cache_dir) for p in paths]
    if threads <= 1 or len(tasks) < 4:
        return [load_sample(t) for t in tasks]
    with ProcessPoolExecutor(max_workers=threads) as ex:
        return list(ex.map(load_sample, tasks, chunksize=1))


def assemble_pool(samples, min_reads, store_frac=0.25):
    """Build the chunk x sample count matrix. A chunk is *stored* if it could be informative for some subset of the
    pool; SavvyCNV's exact informative-chunk rule is applied later by select_rows() for whichever sample set is
    being analysed.  `samples` is a list of dicts from load_sample()."""
    n = len(samples)
    chroms = sorted({c for s in samples for c in s['counts']}, key=_chr_key)
    longest = {c: max(len(s['counts'][c]) for s in samples if c in s['counts']) for c in chroms}
    total_positions = int(sum(longest.values()))
    thr = n * max(1.0, store_frac * min_reads)
    chunk_chr, chunk_pos, cols = [], [], []
    for ci, c in enumerate(chroms):
        tot = np.zeros(longest[c], dtype=np.int64)
        for s in samples:
            if c in s['counts']:
                v = s['counts'][c]
                tot[:len(v)] += v
        idx = np.flatnonzero(tot > thr)
        if idx.size == 0:
            continue
        mat = np.zeros((idx.size, n), dtype=np.float64)
        for j, s in enumerate(samples):
            v = s['counts'].get(c)
            if v is not None:
                ok = idx < len(v)
                mat[ok, j] = v[idx[ok]]
        cols.append(mat)
        chunk_chr.append(np.full(idx.size, ci, dtype=np.int32))
        chunk_pos.append(idx.astype(np.int64))
    if not cols:
        raise SystemExit('No genome bins have enough reads in the pool - try a larger -d.')
    return {'C': np.vstack(cols), 'chrom_names': chroms, 'chunk_chr': np.concatenate(chunk_chr),
            'chunk_pos': np.concatenate(chunk_pos), 'total_positions': total_positions}


def select_rows(C, totals, total_positions, min_reads):
    """SavvyCNV's informative-chunk rule: the chunk holds more than 1/50 of the average chunk's reads AND at least
    `min_reads` reads per sample on average."""
    m = C.shape[1]
    tot = C.sum(axis=1)
    return (tot * 50.0 * total_positions > float(np.sum(totals))) & (tot > m * min_reads)


# =====================================================================================================
# 3. SavvyCNV's normalisation, SVD noise cancellation and noise estimate (ported from SavvyCNV.java)
# =====================================================================================================
def normalise_savvy(C):
    """Depth normalisation exactly as SavvyCNV: per-sample scale, then per-chunk mean over samples.
    Returns V (normalised depth, 1.0 = average), E (expected reads per chunk and sample), scale."""
    n = C.shape[1]
    tot = C.sum(axis=1)
    scale = (C * (n / tot)[:, None]).sum(axis=0)
    scale = scale * n / scale.sum()
    X = C / scale[None, :]
    mean = X.mean(axis=1)
    return X / mean[:, None], scale[None, :] * mean[:, None], scale


def check_normality(values, sv_no):
    """Port of SavvyCNV.checkNormality. Returns (keep, messages); keep=True means the singular vector describes
    (almost) one sample only and SavvyCNV therefore does NOT remove it."""
    n = len(values)
    sq = values * values
    imax = int(np.argmax(sq))
    msgs, keep = [], False
    if sq[imax] > (1.0 / n) ** 0.1:
        keep = True
        msgs.append('SV%d is dominated by one sample (index %d, %.2f of its magnitude) - kept, not removed'
                    % (sv_no, imax, sq[imax]))
    else:
        cum = np.cumsum(np.sort(sq)[::-1])
        cnt = int(np.searchsorted(cum, 0.8, side='left')) + 1
        if cnt < math.sqrt(n):
            msgs.append('SV%d applies mostly to very few samples (%d samples carry 80%% of it)' % (sv_no, cnt))
    mean = values.mean()
    d = values - mean
    p2, p4 = (d ** 2).mean(), (d ** 4).mean()
    kurt = p4 / (p2 * p2) if p2 > 0 else float('inf')
    if kurt < 1.6:
        msgs.append('SV%d is bimodal across samples (kurtosis %.2f): two technical groups or both sexes present'
                    % (sv_no, kurt))
    v = np.sort(values)
    cs, css = np.cumsum(v), np.cumsum(v * v)
    tot, tots = cs[-1], css[-1]
    sd = math.sqrt(max((tots - tot * tot / n) / n, 0.0))
    if sd > 0 and n > 5:
        i = np.arange(1, n)
        s1, ss1 = cs[:-1], css[:-1]
        sd1 = np.sqrt(np.maximum((ss1 - s1 * s1 / i) / i, 0.0))
        sd2 = np.sqrt(np.maximum(((tots - ss1) - (tot - s1) ** 2 / (n - i)) / (n - i), 0.0))
        r = (sd1 + sd2) / sd
        k = int(np.argmin(r))
        if r[k] < 0.7 and (k + 1) > 2 and (n - (k + 1)) > 2:
            msgs.append('SV%d splits samples into two groups (%d / %d)' % (sv_no, k + 1, n - (k + 1)))
    return keep, msgs


def denoise_savvy(V, sv=5, hom_del_floor=0.1):
    """SVD noise cancellation as in SavvyCNV: remove the first `sv` singular vectors from log(normalised depth).
    Returns (A' exp-transformed i.e. denoised normalised depth, notes)."""
    low = V < hom_del_floor
    A = np.log(np.where(low, 1.0, V))
    U, s, Vt = np.linalg.svd(A, full_matrices=False)
    n = A.shape[1]
    s2 = s.copy()
    notes = []
    for i in range(min(sv * 2, n)):
        keep, msgs = check_normality(Vt[i], i)
        if i < sv:
            notes += msgs
        if (not keep) and i < sv:
            s2[i] = 0.0
    Ap = (U * s2) @ Vt
    with np.errstate(divide='ignore'):
        Ap[low] = np.log(V[low])  # zero-depth bins stay at -inf -> 0 after exp, as in SavvyCNV
    return np.exp(Ap), notes


def noise_savvy(Ap, cutoff=0.25):
    """Per-position variance (3.3% trimmed each side) and per-sample noise over low-noise positions, as SavvyCNV.
    Returns (pos_var, valid_mask, noise_sd (SavvyCNV 'noise including CNVs'), noise_robust (MAD based))."""
    n = Ap.shape[1]
    lo = n // 30
    seg = np.sort(Ap, axis=1)[:, lo:n - lo]
    cnt = seg.shape[1]
    pos_var = ((seg ** 2).sum(axis=1) - seg.sum(axis=1) ** 2 / cnt) / cnt
    valid = pos_var < cutoff * cutoff
    val = Ap[valid] - 1.01
    k = val.shape[0]
    var = ((val ** 2).sum(axis=0) - val.sum(axis=0) ** 2 / k) / k
    med = np.median(val, axis=0)
    rob = 1.4826 * np.median(np.abs(val - med), axis=0)
    return pos_var, valid, np.sqrt(np.maximum(var, 0.0)), rob


def emulate_savvy(C, totals, total_positions, min_reads=20, sv=5, cutoff=0.25):
    """Run the SavvyCNV normalisation + noise estimate on the sample set held in the columns of C."""
    rows = select_rows(C, totals, total_positions, min_reads)
    if rows.sum() < 50:
        raise SystemExit('Only %d informative genome bins - too few for SavvyCNV. Try a smaller -d or lower '
                         '-minReads.' % rows.sum())
    V, E, scale = normalise_savvy(C[rows])
    Ap, notes = denoise_savvy(V, sv)
    pos_var, valid, sd, rob = noise_savvy(Ap, cutoff)
    pois = np.sqrt((1.0 / E[valid]).mean(axis=0))  # shot-noise floor, SavvyCNV's 1/sqrt(reads)
    return {'rows': rows, 'V': V, 'E': E, 'Ap': Ap, 'pos_var': pos_var, 'valid': valid, 'noise_sd': sd,
            'noise_rob': rob, 'poisson': pois, 'notes': notes, 'scale': scale}


# =====================================================================================================
# 4. Similarity to the case: SelectControlSamples' singular-vector distance, plus sex inference
# =====================================================================================================
def sv_projection(C, totals, total_positions, min_reads, subset_idx):
    """SelectControlSamples' method: SVD of log(normalised depth + 0.01) on a subset of samples, then every sample
    (inside or outside the subset) is projected on the subset's singular vectors.  Returns Z (components x samples),
    the sample coordinates (equal to singular value x right-singular-vector for subset members)."""
    sub = np.asarray(subset_idx)
    rows = select_rows(C[:, sub], totals[sub], total_positions, min_reads)
    Cr = C[rows]
    s_n = len(sub)
    tot = Cr[:, sub].sum(axis=1)
    raw = (Cr * (s_n / tot)[:, None]).sum(axis=0)
    scale = raw * s_n / raw[sub].sum()
    mean_v = (Cr[:, sub] / scale[sub][None, :]).mean(axis=1)
    A = np.log(Cr / scale[None, :] / mean_v[:, None] + 0.01)
    U, s, _ = np.linalg.svd(A[:, sub], full_matrices=False)
    return U.T @ A, s, int(rows.sum())


def sv_distances(Z, case_idx, n_components=None):
    """Sum over the case sample(s) of the Euclidean distance in singular-vector space to every sample."""
    k = Z.shape[0] if not n_components else min(n_components, Z.shape[0])
    d = np.zeros(Z.shape[1])
    for c in case_idx:
        d += np.sqrt(((Z[:k] - Z[:k, [c]]) ** 2).sum(axis=0))
    return d


def _two_means(v, lo, hi):
    for _ in range(100):
        mid = (lo + hi) / 2
        a, b = v[v < mid], v[v >= mid]
        nl, nh = (a.mean() if a.size else lo), (b.mean() if b.size else hi)
        if abs(nl - lo) < 1e-9 and abs(nh - hi) < 1e-9:
            break
        lo, hi = nl, nh
    return lo, hi


def call_sex(x_ratio, y_ratio=None, margin=0.1):
    """Call M / F / ambiguous / NA.  Vote 1: chrX:autosome depth (~0.5 male, ~1.0 female; thresholds adapt to the pool
    when both sexes are present).  Vote 2: chrY presence (log scale, two clusters).  Batch effects can shift the X
    ratio, so a decisive Y vote settles an ambiguous X vote, and also a contradicting X vote that lies within 40% of
    the centre separation of the midpoint; other contradictions give 'ambiguous'."""
    x = np.asarray(x_ratio, dtype=float)
    ok = np.isfinite(x)
    lo_c, hi_c = 0.5, 1.0
    if ok.sum() >= 4:
        a, b = _two_means(x[ok], lo_c, hi_c)
        if b - a >= 0.3 and a > 0.2:
            lo_c, hi_c = a, b
    mid, sep = (lo_c + hi_c) / 2, hi_c - lo_c
    xv = [None if not np.isfinite(v) else 'M' if v < mid - margin * sep else 'F' if v > mid + margin * sep else '?' for v in x]
    yv = [None] * len(x)
    if y_ratio is not None:
        ly = np.log10(np.maximum(np.asarray(y_ratio, dtype=float), 0.0) + 1e-3)
        oky = np.isfinite(ly)
        if oky.sum() >= 4:
            a, b = _two_means(ly[oky], np.log10(0.004), np.log10(0.1))
            if b - a >= 0.5:
                m2, s2 = (a + b) / 2, b - a
                yv = [None if not np.isfinite(v) else 'M' if v > m2 + margin * s2 else 'F' if v < m2 - margin * s2 else '?' for v in ly]
    out = []
    for xr_, a_, b_ in zip(x, xv, yv):
        votes = {v for v in (a_, b_) if v in ('M', 'F')}
        if len(votes) == 1:
            out.append(votes.pop())
        elif len(votes) == 2:
            # X and Y disagree.  A chrX ratio close to the midpoint can simply be a batch / capture-kit shift (the Y
            # signal differs >50-fold between the sexes, so it is the safer vote there); a ratio near a sex's own
            # centre that contradicts Y looks like a real sex-chromosome aneuploidy (45,X / 47,XXY ...): ambiguous.
            out.append(b_ if abs(xr_ - mid) < 0.4 * sep else 'ambiguous')
        else:
            out.append('NA' if a_ is None and b_ is None else 'ambiguous')
    return out, (lo_c, hi_c)


# =====================================================================================================
# 5. Reliability checks on candidate controls, judged against the case (what SelectControlSamples lacks)
# =====================================================================================================
def aberrant_runs(ratio, sig, chr_ids, min_dev=0.25, z_thr=3.0, single_z=5.0, single_dev=0.35):
    """CNV-like runs in a denoised depth profile: >=2 adjacent informative bins deviating the same way by at least
    `min_dev` (and z_thr noise SDs), or one bin that is extreme.  Returns [(start, end_exclusive, sign)]."""
    dev = ratio - 1.0
    z = dev / sig
    sgn = np.where((np.abs(dev) >= min_dev) & (np.abs(z) >= z_thr), np.sign(dev), 0).astype(np.int8)
    n = len(sgn)
    change = np.ones(n, dtype=bool)
    change[1:] = (sgn[1:] != sgn[:-1]) | (chr_ids[1:] != chr_ids[:-1])
    starts = np.flatnonzero(change)
    ends = np.append(starts[1:], n)
    runs = []
    for a, b in zip(starts, ends):
        if sgn[a] == 0:
            continue
        if (b - a) >= 2 or (abs(z[a]) >= single_z and abs(dev[a]) >= single_dev):
            runs.append((int(a), int(b), int(sgn[a])))
    return runs


def broad_masks(logr, chr_ids, width, min_dev=0.2, z_thr=6.0):
    """Bins inside broad shifts: the median of `width` adjacent informative bins (one chromosome) departs from zero by
    at least `min_dev` (log scale) and by `z_thr` times the sample's own robust spread of such window medians.
    aberrant_runs() tests every bin on its own, so it only partly sees broad but modest shifts (a 1.5x duplication
    against 0.17 noise per bin passes that test in only about half of its bins).  A window median recovers them, is
    not moved by a few dropout bins, and the empirical spread makes the test adapt to noisy samples and to residual
    waves that are not white noise.  Returns (gain_mask, loss_mask)."""
    n = len(logr)
    gain, loss = np.zeros(n, dtype=bool), np.zeros(n, dtype=bool)
    width |= 1                                    # odd width: window median >= t  <=>  at least (width+1)/2 values >= t
    if n < 4 * width:
        return gain, loss
    inside = chr_ids[width - 1:] == chr_ids[:n - width + 1]
    # robust spread of window medians, estimated on every 5th window (the medians themselves are not needed below)
    mv = np.median(np.lib.stride_tricks.sliding_window_view(logr, width)[::5], axis=1)
    mv = mv[inside[::5]]
    se = 1.4826 * float(np.median(np.abs(mv - np.median(mv))))
    thr = max(min_dev, z_thr * se)
    need = (width + 1) // 2
    for mask, ind in ((gain, logr >= thr), (loss, logr <= -thr)):
        cs = np.concatenate([[0], np.cumsum(ind, dtype=np.int32)])
        idx = np.flatnonzero(inside & ((cs[width:] - cs[:-width]) >= need))
        if idx.size:
            cover = np.zeros(n + 1, dtype=np.int32)
            np.add.at(cover, idx, 1)
            np.add.at(cover, idx + width, -1)
            mask |= np.cumsum(cover[:n]) > 0
    return gain, loss
    m = np.median(np.lib.stride_tricks.sliding_window_view(logr, width), axis=1)
    inside = chr_ids[width - 1:] == chr_ids[:n - width + 1]
    mv = m[inside]
    se = 1.4826 * float(np.median(np.abs(mv - np.median(mv))))
    ok = inside & (np.abs(m) >= max(min_dev, z_thr * se))
    for mask, sel in ((gain, ok & (m > 0)), (loss, ok & (m < 0))):
        idx = np.flatnonzero(sel)
        if idx.size:
            cover = np.zeros(n + 1, dtype=np.int32)
            np.add.at(cover, idx, 1)
            np.add.at(cover, idx + width, -1)
            mask |= np.cumsum(cover[:n]) > 0
    return gain, loss


def cnv_segments(logr, sig, chr_ids, width):
    """CNV-like segments of a (peer-adjusted) log-depth profile: the union of the per-bin runs of aberrant_runs() and
    the broad shifts of broad_masks().  Returns [(start, end_exclusive, sign)]."""
    sgn = np.zeros(len(logr), dtype=np.int8)
    for a, b, s in aberrant_runs(np.exp(logr), sig, chr_ids):
        sgn[a:b] = s
    gain, loss = broad_masks(logr, chr_ids, width)
    both = gain & loss
    sgn[gain & ~both & (sgn == 0)] = 1
    sgn[loss & ~both & (sgn == 0)] = -1
    change = np.ones(len(sgn), dtype=bool)
    change[1:] = (sgn[1:] != sgn[:-1]) | (chr_ids[1:] != chr_ids[:-1])
    starts = np.flatnonzero(change)
    ends = np.append(starts[1:], len(sgn))
    return [(int(a), int(b), int(sgn[a])) for a, b in zip(starts, ends) if sgn[a] != 0]


def hmm_segments(logr, chr_ids, sigma, switch=1e-3, levels=(-0.693, 0.405)):
    """Segment a log-ratio profile with a 3-state HMM (neutral / loss ~0.5x / gain ~1.5x, Gaussian emissions with the
    sample's own noise, sticky transitions, Viterbi per chromosome).  Unlike per-bin tests it bridges gaps inside an
    event, so segments come out close to their true length.  Returns [(start, end_exclusive, sign)]."""
    mu = np.array([0.0, levels[0], levels[1]])
    stay, move = np.log(1.0 - switch), np.log(switch / 2.0)
    trans = np.full((3, 3), move)
    np.fill_diagonal(trans, stay)
    segs = []
    n = len(logr)
    cuts = np.flatnonzero(np.r_[True, chr_ids[1:] != chr_ids[:-1], True])
    for s, e in zip(cuts[:-1], cuts[1:]):
        x = np.clip(logr[s:e], -2.0, 1.5)
        em = -0.5 * ((x[:, None] - mu[None, :]) / sigma) ** 2
        m = e - s
        score = np.empty((m, 3))
        back = np.zeros((m, 3), dtype=np.int8)
        score[0] = em[0] + np.array([0.0, move, move])
        for i in range(1, m):
            cand = score[i - 1][:, None] + trans
            back[i] = np.argmax(cand, axis=0)
            score[i] = cand[back[i], np.arange(3)] + em[i]
        st = np.empty(m, dtype=np.int8)
        st[-1] = np.argmax(score[-1])
        for i in range(m - 1, 0, -1):
            st[i - 1] = back[i, st[i]]
        change = np.r_[True, st[1:] != st[:-1]]
        starts = np.flatnonzero(change)
        ends = np.r_[starts[1:], m]
        for a, b in zip(starts, ends):
            if st[a] != 0:
                segs.append((int(s + a), int(s + b), -1 if st[a] == 1 else 1))
    return segs


def robust_z(x):
    med = np.median(x)
    mad = 1.4826 * np.median(np.abs(x - med))
    return (x - med) / max(mad, 0.02 * abs(med), 1e-12), med


def pairwise_dist(Z):
    """Euclidean distances between all columns of Z."""
    g = Z.T @ Z
    sq = np.diag(g)
    return np.sqrt(np.maximum(sq[:, None] + sq[None, :] - 2 * g, 0.0))


def peer_reference(LV, D, targets, usable, k):
    """Mean log-depth of each target's k nearest usable peers (nearest in singular-vector space, excluding itself).
    Technical structure shared with technically similar samples cancels; CNVs, aneuploidy and noise remain."""
    usable = np.asarray(sorted(usable))
    ref = np.empty((LV.shape[0], len(targets)))
    for n, t in enumerate(targets):
        d = D[t, usable].copy()
        d[usable == t] = np.inf
        nn = usable[np.argsort(d, kind='stable')[:k]]
        ref[:, n] = LV[:, nn].mean(axis=1)
    return ref


def hf_noise(LV, chr_ids, pos):
    """Reference-free noise: robust SD of the bin-to-bin difference of log depth between strictly adjacent bins,
    divided by sqrt(2).  Smooth technical structure, CNVs and aneuploidy cancel in the difference, so this isolates
    shot noise plus excess jitter and does not depend on which other samples are in the pool."""
    adj = (chr_ids[1:] == chr_ids[:-1]) & (pos[1:] - pos[:-1] == 1)
    d = LV[1:][adj] - LV[:-1][adj]
    med = np.median(d, axis=0)
    return 1.4826 * np.median(np.abs(d - med), axis=0) / math.sqrt(2.0)


def nn_distance(D, cols, k):
    """Mean distance from each column in `cols` to its k nearest other columns of `cols`."""
    cols = np.asarray(cols)
    sub = D[np.ix_(cols, cols)].copy()
    np.fill_diagonal(sub, np.inf)
    return np.sort(sub, axis=1)[:, :k].mean(axis=1)


def peer_qc(pool, LV, D, rows_chr, rows_pos, case_col, members, args, check_case=True):
    """Aberration burden and CNV sharing, each sample judged against its own nearest peers (nearest in singular-
    vector space).  Technical structure shared with technically similar samples cancels; CNVs and aneuploidy remain."""
    k = args.peers
    usable = set(members)
    R = LV[:, members] - peer_reference(LV, D, members, usable, k)
    Rc = LV[:, [case_col]] - peer_reference(LV, D, [case_col], usable, k)
    allR = np.hstack([Rc, R])
    med = np.median(allR, axis=1, keepdims=True)
    bin_sd = 1.4826 * np.median(np.abs(allR - med), axis=1)
    valid = bin_sd < 2.0 * np.median(bin_sd)
    allR = allR[valid]
    allR = allR - np.median(allR, axis=0, keepdims=True)
    noise = 1.4826 * np.median(np.abs(allR), axis=0)
    sig = (bin_sd[valid] / bin_sd[valid].mean())[:, None] * noise[None, :]
    ratio = np.exp(allR)
    chr_ids, pos = rows_chr[valid], rows_pos[valid]
    nb = ratio.shape[0]
    out = {'abfrac': np.zeros(len(members)), 'case_runs': [], 'n_valid': nb}
    width = int(np.clip(round(3e6 / args.bin_size), 5, 25))      # broad-shift window: about 3 Mb, 5-25 bins
    for j in range(len(members)):
        out['abfrac'][j] = sum(b - a for a, b, _ in cnv_segments(allR[:, j + 1], sig[:, j + 1], chr_ids, width)) / nb
    if not check_case:
        return out
    # the HMM only extends / bridges events that the per-bin and broad-shift tests already see (seeds), so that
    # residual structure on its own cannot create segments
    seed = np.zeros(nb, dtype=np.int8)
    for a, b, sg in cnv_segments(allR[:, 0], sig[:, 0], chr_ids, width):
        seed[a:b] = sg
    for (a, b, sg) in hmm_segments(allR[:, 0], chr_ids, float(noise[0])):
        if b - a < args.share_min_bins or int((seed[a:b] == sg).sum()) < 3:
            continue
        dev_c = float(np.mean(ratio[a:b, 0] - 1.0))
        dev_m = (ratio[a:b, 1:] - 1.0).mean(axis=0)
        se_m = noise[1:] / math.sqrt(b - a)
        bulk = np.median(dev_m)
        bsd = max(1.4826 * np.median(np.abs(dev_m - bulk)), 0.02)
        rel = dev_m / dev_c
        hit = ((rel >= args.share_frac) & (rel <= 2.0) & (np.abs(dev_m) >= args.share_z * se_m)
               & ((dev_m - bulk) * sg / bsd >= args.share_outlier_z))
        out['case_runs'].append({'chrom': pool['chrom_names'][int(chr_ids[a])], 'start': int(pos[a]),
                                 'end': int(pos[b - 1]) + 1, 'bins': b - a, 'dosage': 1.0 + dev_c,
                                 'type': 'DEL' if sg < 0 else 'DUP', 'hit': hit, 'dev_m': dev_m})
    return out


def near_duplicates(d_sorted, typical_nn, max_dups=3):
    """Number of leading candidates separated from the rest by an abnormal gap in distance to the case - the
    signature of a re-sequenced copy of the case (SelectControlSamples would rank these first).  A copy must also be
    closer than the typical nearest-neighbour distance between unrelated samples (`typical_nn`); otherwise the gap
    only reflects an atypical case (small batch, many CNVs) whose nearest batch-mate is a legitimate control."""
    d = np.asarray(d_sorted, dtype=float)
    if len(d) < 25:
        return 0
    sp = np.diff(d)
    ref = np.median(sp[5:min(len(sp), 45)])
    best = 0
    for k in range(1, max_dups + 1):
        if sp[k - 1] > 6.0 * max(ref, 1e-9) and sp[k - 1] > 0.15 * d[k] and d[k - 1] < typical_nn:
            best = k
    return best


# =====================================================================================================
# 6. Selection driver
# =====================================================================================================
def log(msg):
    print(msg, file=sys.stderr, flush=True)


def read_table(path):
    out = {}
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith('#'):
                parts = re.split(r'[\t,; ]+', line)
                if len(parts) >= 2:
                    out[parts[0]] = parts[1]
    return out


def keys_of(r):
    b = os.path.basename(r['path'])
    ks = [r['path'], os.path.realpath(r['path']), b, re.sub(r'\.coverageBinner$', '', b)]
    if r.get('sample'):
        ks.append(r['sample'])
    return ks


def table_sex(table, r):
    for k in keys_of(r):
        if k in table:
            v = table[k].strip().upper()[:1]
            return {'M': 'M', 'F': 'F'}.get(v)
    return None


def hard_filters(R, case_i, other_cases, args, sex_table):
    """File-level exclusions that need no statistics. Returns (reasons {index: text}, info)."""
    case = R[case_i]
    reasons = {}
    user_ex = [re.compile(p) for p in (args.exclude or [])]
    for i, r in enumerate(R):
        if i == case_i:
            continue
        if r['error']:
            reasons[i] = 'unusable file: ' + r['error']
        elif os.path.realpath(r['path']) == os.path.realpath(case['path']):
            reasons[i] = 'is the case file itself'
        elif i in other_cases:
            reasons[i] = 'another case sample (cases are not used as controls)'
        elif (r['mmq'], r['doubleclip'], r['secondary']) != (case['mmq'], case['doubleclip'], case['secondary']):
            reasons[i] = ('CoverageBinner options differ from the case (mmq %d/%d, doubleclip %s/%s, secondary %s/%s)'
                          ' - SavvyCNV refuses to mix these' % (r['mmq'], case['mmq'], r['doubleclip'],
                                                               case['doubleclip'], r['secondary'], case['secondary']))
        elif case.get('sample') and r.get('sample') == case['sample'] and case['sample'] != case['path']:
            reasons[i] = 'same sample name as the case (%s): a re-sequenced copy of the same individual' % case['sample']
        elif any(p.search(k) for p in user_ex for k in keys_of(r)):
            reasons[i] = 'excluded by --exclude'
    ok = [i for i in range(len(R)) if i != case_i and i not in reasons]
    med = float(np.median([R[i]['total'] for i in ok])) if ok else 0.0
    for i in ok:
        if R[i]['total'] <= 0 or R[i]['total'] < args.min_depth_frac * med:
            reasons[i] = 'low depth (%d reads = %.0f%% of the pool median)' % (R[i]['total'], 100.0 * R[i]['total'] / max(med, 1))
    # sex
    ok = [i for i in range(len(R)) if i != case_i and i not in reasons]
    calls, centres = call_sex([R[i].get('x_ratio', float('nan')) for i in [case_i] + ok],
                              [R[i].get('y_ratio', float('nan')) for i in [case_i] + ok])
    sex = {i: c for i, c in zip([case_i] + ok, calls)}
    for i in [case_i] + ok:
        t = table_sex(sex_table, R[i]) if sex_table else None
        if t:
            sex[i] = t
    if args.case_sex:
        sex[case_i] = args.case_sex
    xr = lambda i: R[i].get('x_ratio', float('nan'))
    yr = lambda i: R[i].get('y_ratio', float('nan'))
    policy = args.sex
    if policy == 'auto':
        has_xy = bool(re.search(args.chr_regex, 'chrX') or re.search(args.chr_regex, 'X'))
        policy = 'match' if has_xy else 'ignore'
    note = None
    if policy == 'match' and sex[case_i] not in ('M', 'F'):
        note = ('Could not call the case sample\'s sex (chrX/autosome depth ratio %.2f, chrY/autosome %.3f) - sex matching '
                'DISABLED. Use --case-sex M|F, or --sex ignore if X/Y are excluded from your SavvyCNV run.'
                % (xr(case_i), yr(case_i)))
        policy = 'ignore'
    if policy == 'match':
        for i in ok:
            if sex[i] not in ('M', 'F'):
                reasons[i] = ('sex could not be called (chrX/autosome ratio %.2f, chrY/autosome ratio %.3f: the two disagree '
                              'or are in between - sex-chromosome aneuploidy or a batch effect; override with --sex-table)'
                              % (xr(i), yr(i)))
            elif sex[i] != sex[case_i]:
                reasons[i] = 'sex mismatch (case %s, control %s; chrX/autosome ratio %.2f)' % (sex[case_i], sex[i], xr(i))
    return reasons, {'sex': sex, 'policy': policy, 'centres': centres, 'note': note, 'median_reads': med}


def select_for_case(R, case_i, other_cases, args, sex_table):
    case = R[case_i]
    warnings = []
    hard, info = hard_filters(R, case_i, other_cases, args, sex_table)
    if info['note']:
        warnings.append(info['note'])
    elig = [i for i in range(len(R)) if i != case_i and i not in hard]
    log('  %d files considered, %d pass the file-level checks (sex policy: %s)' % (len(R) - 1, len(elig), info['policy']))
    if len(elig) < max(8, args.sv + 3):
        raise SystemExit('Only %d usable candidate controls remain after the file-level checks - see the QC table '
                         'for the reasons.' % len(elig))
    pool = assemble_pool([case] + [R[i] for i in elig], args.min_reads)
    C, tp = pool['C'], pool['total_positions']
    totals = np.array([case['total']] + [R[i]['total'] for i in elig], dtype=float)
    ncol = C.shape[1]
    rng = np.random.default_rng(args.seed)
    if args.svd_subset <= 0 or ncol <= args.svd_subset:
        subset = np.arange(ncol)
    else:
        subset = np.sort(rng.choice(np.arange(1, ncol), args.svd_subset, replace=False))
    Z, _, nrows = sv_projection(C, totals, tp, args.min_reads, subset)
    dist = sv_distances(Z, [0], args.dist_components)
    order = [int(c) for c in np.argsort(dist[1:], kind='stable') + 1]
    log('  %d informative genome bins; SVD on %d samples; ranking %d candidates by singular-vector distance'
        % (nrows, len(subset), len(order)))
    flag, metrics = {}, {}
    for c in order:
        if dist[c] <= 1e-9:
            flag[c] = 'identical coverage profile to the case'
    left = [c for c in order if c not in flag]
    kz = Z.shape[0] if not args.dist_components else min(args.dist_components, Z.shape[0])
    typical_nn = float(np.median(nn_distance(pairwise_dist(Z[:kz]), np.arange(Z.shape[1]), 1)))
    nd = near_duplicates(dist[left], typical_nn)
    for c in left[:nd]:
        flag[c] = ('near-duplicate of the case: much closer than any other sample (distance %.1f vs %.1f for the '
                   'next) - probably a re-sequenced copy or the same library' % (dist[c], dist[left[nd]]))
    # --- reliability checks ---------------------------------------------------------------------------------------
    rows_all = select_rows(C, totals, tp, args.min_reads)
    Vall, _, _ = normalise_savvy(C[rows_all])
    LV = np.log(np.maximum(Vall, 0.05))
    rows_chr, rows_pos = pool['chunk_chr'][rows_all], pool['chunk_pos'][rows_all]
    # peers and isolation use only the leading components (batch / technical position): a sample's own CNVs load
    # on later components, so they neither hide it from the burden check nor make relatives each other's peers
    D = pairwise_dist(Z[:min(Z.shape[0], args.peer_components)])
    # (1) noise: reference-free, so a sample from a small batch is not penalised for lacking similar samples.  A whole
    # batch can be rougher bin to bin than the rest of the pool, so a sample is only called noisy when it is also
    # noisier than its own closest technical peers.
    nhf = hf_noise(LV, rows_chr, rows_pos)
    cand = [c for c in order if c not in flag]
    cand_arr = np.asarray(cand)
    hz, hmed = robust_z(nhf[cand])
    for j, c in enumerate(cand):
        metrics[c] = {'noise_hf': float(nhf[c])}
        if hz[j] > args.noise_z and nhf[c] > args.noise_ratio * hmed:
            d_c = D[c, cand_arr].copy()
            d_c[j] = np.inf
            lmed = float(np.median(nhf[cand_arr[np.argsort(d_c, kind='stable')[:args.peers]]]))
            if nhf[c] > args.noise_ratio * lmed:
                flag[c] = ('noisy: bin-to-bin noise %.3f vs median %.3f of all candidates (robust z %.1f) and %.3f of its '
                           '%d closest peers' % (nhf[c], hmed, hz[j], lmed, args.peers))
    # (2) which samples have close peers?  Burden and CNV-sharing can only be judged against similar samples.
    allc = [0] + order
    nn = nn_distance(D, allc, args.peers)
    iso_cut = args.isolation * float(np.median(nn[1:]))
    pos_in_nn = {c: n + 1 for n, c in enumerate(order)}
    isolated = {c for c in order if nn[pos_in_nn[c]] > iso_cut}
    case_isolated = bool(nn[0] > iso_cut)
    if case_isolated:
        warnings.append('The case has few close peers among the candidates (it looks like a small batch/run): '
                        'technical deviations cannot be separated from CNVs, so the CNV-sharing check was skipped. '
                        'Add more controls processed like this sample if you can.')
    for c in isolated:
        metrics.setdefault(c, {})['isolated'] = True
    common_notes, q = set(), None
    for it in range(args.max_iter):
        members = [c for c in order if c not in flag]
        if len(members) < max(8, args.peers + 3):
            break
        q = peer_qc(pool, LV, D, rows_chr, rows_pos, 0, members, args, check_case=not case_isolated)
        common = [r['hit'].mean() > args.share_max_frac for r in q['case_runs']]
        for r, cm in zip(q['case_runs'], common):
            if cm:
                common_notes.add('%s:%d-%d %s' % (r['chrom'], r['start'] * args.bin_size, r['end'] * args.bin_size, r['type']))
        new = {}
        for j, c in enumerate(members):
            metrics.setdefault(c, {})['abfrac'] = float(q['abfrac'][j])
            if c in isolated:
                continue
            if q['abfrac'][j] > args.max_aberrant_frac:
                new[c] = 'carries large CNVs / aneuploidy (%.1f%% of informative bins aberrant)' % (100 * q['abfrac'][j])
            else:
                hits = [r for r, cm in zip(q['case_runs'], common) if (not cm) and r['hit'][j]]
                if hits:
                    new[c] = 'shares the case\'s CNV: ' + '; '.join('%s:%d-%d %s (dosage %.2f vs case %.2f)' % (
                        r['chrom'], r['start'] * args.bin_size, r['end'] * args.bin_size, r['type'],
                        1.0 + r['dev_m'][j], r['dosage']) for r in hits)
        log('  QC pass %d: %d candidates checked, %d flagged%s' % (
            it + 1, len(members), len(new), '' if not new else ' (' + ', '.join(sorted({v.split(':')[0].split(' (')[0] for v in new.values()})) + ')'))
        if not new:
            break
        flag.update(new)
    surv = [c for c in order if c not in flag]
    for cn in sorted(common_notes):
        warnings.append('The case deviates at %s, but that deviation is shared by many similar controls, so it is '
                        'treated as technical/common and no controls were excluded for it.' % cn)

    def case_noise(cols):
        cols = [0] + list(cols)
        e = emulate_savvy(C[:, cols], totals[cols], tp, args.min_reads, args.sv)
        return float(e['noise_rob'][0]), float(e['noise_sd'][0]), e

    lo, hi = min(args.min_controls, len(surv)), min(args.max_controls, len(surv))
    if args.n_controls:
        ks = [min(args.n_controls, len(surv))]
    else:
        ks = sorted({lo, hi} | {k for k in (60, 75, 100, 125, 150, 200) if lo < k < hi})
    def run_jobs(col_sets):
        """The emulations are independent and spend their time in numpy (GIL released): run them side by side."""
        if args.threads > 1 and len(col_sets) > 1:
            with ThreadPoolExecutor(max_workers=min(args.threads, len(col_sets))) as ex:
                return list(ex.map(case_noise, col_sets))
        return [case_noise(c) for c in col_sets]

    curve = [{'k': k, 'noise_rob': r[0], 'noise_sd': r[1]} for k, r in zip(ks, run_jobs([surv[:k] for k in ks]))]
    if args.n_controls or len(curve) == 1:
        k_sel = curve[-1]['k']
    else:
        best = min(c['noise_rob'] for c in curve)
        k_sel = max(c['k'] for c in curve if c['noise_rob'] <= best * (1 + args.noise_tol))
    if len(surv) < args.min_controls:
        warnings.append('Only %d reliable controls are available (< --min-controls %d). The paper recommends about '
                        '50 or more samples per SavvyCNV batch; consider adding more samples of this type.'
                        % (len(surv), args.min_controls))
    sel = surv[:k_sel]
    jobs = [sel]
    if not args.no_baselines:
        pick = order if len(order) <= 300 else list(rng.choice(order, 300, replace=False))
        jobs += [order[:k_sel], pick] + [list(rng.choice(order, k_sel, replace=False)) for _ in range(3)]
    out = run_jobs(jobs)
    fin = out[0][2]
    for msg in fin['notes']:
        warnings.append('Final control set: ' + msg)
    baselines = []
    if not args.no_baselines:
        baselines.append(('nearest %d by distance, no reliability checks (SelectControlSamples-style)' % k_sel, out[1][0], out[1][1]))
        baselines.append(('all %d eligible controls%s' % (len(pick), '' if len(pick) == len(order) else ' (random 300)'), out[2][0], out[2][1]))
        rr = [r[:2] for r in out[3:6]]
        baselines.append(('%d random eligible controls (mean of 3 draws)' % k_sel, float(np.mean([a for a, _ in rr])),
                          float(np.mean([b for _, b in rr]))))
    final_metrics = {c: {'noise_rob': float(fin['noise_rob'][j + 1]), 'noise_sd': float(fin['noise_sd'][j + 1]),
                         'poisson': float(fin['poisson'][j + 1])} for j, c in enumerate(sel)}
    return {'elig': elig, 'hard': hard, 'info': info, 'order': order, 'dist': dist, 'flag': flag, 'metrics': metrics,
            'final_metrics': final_metrics, 'sel': sel, 'surv': surv, 'k': k_sel, 'curve': curve, 'baselines': baselines,
            'case_runs': (q['case_runs'] if q else []), 'warnings': warnings, 'n_rows': nrows,
            'case_noise_final': (float(fin['noise_rob'][0]), float(fin['noise_sd'][0]), float(fin['poisson'][0])),
            'pool_to_R': [case_i] + elig}


# =====================================================================================================
# 7. Output and command line
# =====================================================================================================
_CATS = [('unusable file', 'unreadable / incompatible file'), ('is the case', 'the case itself'),
         ('another case', 'other case sample'), ('CoverageBinner options', 'CoverageBinner options differ'),
         ('same sample name', 'same sample name as case'), ('excluded by', 'excluded by --exclude'),
         ('low depth', 'low depth'), ('sex', 'sex mismatch / not callable'),
         ('identical', 'identical profile'), ('near-duplicate', 'near-duplicate of case'),
         ('noisy', 'noisy'), ('carries large', 'large CNVs / aneuploidy'), ('shares the case', 'shares the case\'s CNV')]


def category(reason):
    for p, lab in _CATS:
        if reason.startswith(p):
            return lab
    return 'other'


def write_outputs(R, case_i, res, args, prefix):
    to_R, case = res['pool_to_R'], R[case_i]
    col_of = {to_R[c]: c for c in range(1, len(to_R))}
    rank_of = {c: n + 1 for n, c in enumerate(res['sel'])}
    drank = {c: n + 1 for n, c in enumerate(res['order'])}
    med = res['info']['median_reads']
    rows, counts = [], {}
    for i, r in enumerate(R):
        if i == case_i:
            continue
        c = col_of.get(i)
        if i in res['hard']:
            status, reason = 'excluded', res['hard'][i]
        elif c in res['flag']:
            status, reason = 'excluded', res['flag'][c]
        elif c in rank_of:
            status, reason = 'selected', ''
        else:
            status, reason = 'not_selected', 'reliable, but not among the %d best matches' % res['k']
        counts[(status, category(reason) if status == 'excluded' else '')] = counts.get((status, category(reason) if status == 'excluded' else ''), 0) + 1
        m1 = res['metrics'].get(c, {})
        m2 = res['final_metrics'].get(c, {})
        rows.append([r['path'], r.get('sample') or '', status, rank_of.get(c, ''), drank.get(c, ''),
                     '%.3f' % res['dist'][c] if c else '', res['info']['sex'].get(i, 'NA'),
                     '%.3f' % r['x_ratio'] if np.isfinite(r.get('x_ratio', float('nan'))) else 'NA',
                     '%.4f' % r['y_ratio'] if np.isfinite(r.get('y_ratio', float('nan'))) else 'NA',
                     r['total'], '%.2f' % (r['total'] / med) if med else 'NA',
                     '%.4f' % m1['noise_hf'] if 'noise_hf' in m1 else '',
                     ('%.2f' % (100 * m1['abfrac'])) if 'abfrac' in m1 else ('n/a (few close peers)' if m1.get('isolated') else ''),
                     '%.4f' % m2['noise_rob'] if m2 else '', '%.4f' % m2['poisson'] if m2 else '', reason])
    rows.sort(key=lambda x: (0 if x[2] == 'selected' else 1 if x[2] == 'not_selected' else 2,
                             x[3] if x[3] != '' else 10 ** 9, x[0]))
    hdr = ['file', 'sample', 'status', 'selection_rank', 'distance_rank', 'sv_distance', 'sex', 'chrX_autosome_ratio',
           'chrY_autosome_ratio', 'reads', 'reads_vs_pool_median', 'bin_noise', 'aberrant_bins_pct', 'noise_in_selected_set',
           'poisson_floor', 'reason']
    with open(prefix + '.control_qc.tsv', 'w') as f:
        f.write('\t'.join(hdr) + '\n')
        for row in rows:
            f.write('\t'.join(str(x) for x in row) + '\n')
    sel_paths = [R[to_R[c]]['path'] for c in res['sel']]
    with open(prefix + '.selected_controls.txt', 'w') as f:
        f.write('\n'.join(sel_paths) + '\n')
    cn, cs, cp = res['case_noise_final']
    L = ['SavvyCNV control selection report', '=' * 34, '',
         'Case:            %s' % case['path'],
         'Case sample/sex: %s / %s (chrX:autosome ratio %.2f)   reads: %d' % (
             case.get('sample') or '-', res['info']['sex'].get(case_i, 'NA'), case.get('x_ratio', float('nan')), case['total']),
         'Bin size (-d):   %d   informative bins: %d   minReads: %d   singular vectors removed: %d' % (
             args.bin_size, res['n_rows'], args.min_reads, args.sv),
         '', 'Candidates', '----------',
         '  files considered:                 %d' % (len(R) - 1)]
    for (st, cat), n in sorted(counts.items(), key=lambda kv: (-kv[1], kv[0])):
        if st == 'excluded':
            L.append('  excluded - %-27s %d' % (cat, n))
    L += ['  reliable and eligible:            %d' % (counts.get(('selected', ''), 0) + counts.get(('not_selected', ''), 0)),
          '  SELECTED:                         %d' % len(sel_paths), '',
          'Predicted SavvyCNV noise of the case vs number of controls (nearest reliable controls)',
          '-----------------------------------------------------------------------------------']
    for c in res['curve']:
        L.append('  %4d controls: noise %.4f (SavvyCNV-style SD incl. CNVs %.4f)%s' % (
            c['k'], c['noise_rob'], c['noise_sd'], '   <-- chosen' if c['k'] == res['k'] else ''))
    L.append('  Case shot-noise floor (1/sqrt(reads)): %.4f.  README guidance: noise should be < ~0.15-0.2.' % cp)
    if res['baselines']:
        L += ['', 'Same prediction for alternatives (lower is better)', '--------------------------------------------------',
              '  %-78s %.4f' % ('THIS SELECTION (%d controls)' % res['k'], cn)]
        for lab, nr, ns in res['baselines']:
            L.append('  %-78s %.4f' % (lab, nr))
    if res['case_runs']:
        L += ['', 'Clearest CNV-like deviations of the case after peer adjustment (informational)',
              '-------------------------------------------------------------------------------',
              '  Segments are found with a 3-state HMM seeded by the clearest bins, so lengths are close to the real ones',
              '  (edges can be off by a few bins).  Technical waves can appear too; these are not SavvyCNV calls.',
              '  Controls showing the same deviation were excluded.']
        for r in res['case_runs']:
            L.append('  %s:%d-%d  %s  dosage %.2f  (%d informative bins)' % (
                r['chrom'], r['start'] * args.bin_size, r['end'] * args.bin_size, r['type'], r['dosage'], r['bins']))
    if res['warnings']:
        L += ['', 'Warnings', '--------'] + ['  * ' + w for w in res['warnings']]
    L += ['', 'Run SavvyCNV with the selected controls', '----------------------------------------',
          '  java -Xmx30g SavvyCNV -d %d%s%s%s %s -control $(cat %s.selected_controls.txt) > cnv_list.csv 2> log_messages.txt' % (
              args.bin_size, '' if args.sv == 5 else ' -sv %d' % args.sv, '' if args.min_reads == 20 else ' -minReads %d' % args.min_reads,
              ' -female' if args.female else (" -chrRegex '%s'" % args.chr_regex if args.chr_regex != DEFAULT_CHR_REGEX else ''),
              case['path'], prefix),
          '  (the selection assumes exactly these -d / -sv / -minReads / -chrRegex / -female values; add any other SavvyCNV',
          '   options you use, such as -trans or -mosaic, which do not change the choice of controls)', '']
    with open(prefix + '.report.txt', 'w') as f:
        f.write('\n'.join(L))
    return '\n'.join(L)


def expand_paths(items):
    out = []
    for it in items:
        if it.startswith('@'):
            out += [l.strip() for l in open(it[1:]) if l.strip() and not l.startswith('#')]
        elif os.path.isdir(it):
            out += sorted(glob.glob(os.path.join(it, '**', '*.coverageBinner'), recursive=True))
        elif any(ch in it for ch in '*?['):
            out += sorted(glob.glob(it, recursive=True))
        else:
            out.append(it)
    seen, res = set(), []
    for p in out:
        rp = os.path.realpath(p)
        if rp not in seen:
            seen.add(rp)
            res.append(p)
    return res


def parse_args(argv=None):
    ap = argparse.ArgumentParser(
        description='Select the most suitable and reliable control samples for a SavvyCNV analysis.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument('-c', '--case', nargs='+', required=True, help='case .coverageBinner file (several = one run each)')
    ap.add_argument('-p', '--controls', nargs='+', required=True, help='candidate controls: files, directories, globs, or @listfile')
    ap.add_argument('-d', '--bin-size', type=int, default=1000000, help='SavvyCNV -d value you will use')
    ap.add_argument('-o', '--outdir', default='.', help='output directory')
    ap.add_argument('--cache-dir', default=os.path.join(os.path.expanduser('~'), '.cache', 'select_savvycnv_controls'), help='where per-file read results are cached; repeat runs on the same controls skip the slow file reading')
    ap.add_argument('--no-cache', action='store_true', help='do not read or write the cache')
    ap.add_argument('--n-controls', type=int, default=0, help='force this many controls (0 = choose automatically)')
    ap.add_argument('--min-controls', type=int, default=50, help='fewest controls to select (paper: >=50 per batch)')
    ap.add_argument('--max-controls', type=int, default=100, help='most controls to select (SVD time ~ n^2.3)')
    ap.add_argument('--min-reads', type=int, default=20, help='SavvyCNV -minReads')
    ap.add_argument('--sv', type=int, default=5, help='SavvyCNV -sv')
    ap.add_argument('--chr-regex', default=DEFAULT_CHR_REGEX, help='SavvyCNV -chrRegex')
    ap.add_argument('--female', action='store_true', help='same as SavvyCNV -female (exclude chrY)')
    ap.add_argument('--sex', choices=['auto', 'match', 'ignore'], default='auto', help='only use controls of the case\'s sex (auto: when X or Y is analysed)')
    ap.add_argument('--case-sex', choices=['M', 'F'], help='override the inferred sex of the case')
    ap.add_argument('--sex-table', help='two-column file: file/sample name, M or F (overrides inference)')
    ap.add_argument('--exclude', action='append', help='regex; drop controls whose path/name matches (repeatable), e.g. relatives of the case')
    ap.add_argument('--min-depth-frac', type=float, default=0.4, help='drop controls with fewer reads than this x pool median')
    ap.add_argument('--noise-z', type=float, default=4.0, help='drop controls noisier than the pool by this robust z-score ...')
    ap.add_argument('--noise-ratio', type=float, default=1.3, help='... and by at least this factor over both the pool median and the median of its closest technical peers')
    ap.add_argument('--peers', type=int, default=10, help='number of nearest peers each sample is judged against')
    ap.add_argument('--peer-components', type=int, default=10, help='leading singular-vector components used to find peers')
    ap.add_argument('--isolation', type=float, default=1.5, help='samples whose nearest peers are this x further than typical are not judged against peers')
    ap.add_argument('--share-outlier-z', type=float, default=5.0, help='a sharing control must also be this many robust SDs away from the other controls at the locus')
    ap.add_argument('--share-min-bins', type=int, default=3, help='only case deviations spanning this many informative bins are used to look for shared CNVs')
    ap.add_argument('--max-aberrant-frac', type=float, default=0.01, help='drop controls with more of the genome in CNV-like runs')
    ap.add_argument('--share-frac', type=float, default=0.5, help='control shares a case CNV if its dosage change is between this fraction and 2x the case\'s')
    ap.add_argument('--share-z', type=float, default=3.5, help='... and the change is at least this many standard errors')
    ap.add_argument('--share-max-frac', type=float, default=0.15, help='a case deviation shared by more than this fraction of candidates is treated as technical/common')
    ap.add_argument('--noise-tol', type=float, default=0.02, help='choose the largest control set whose predicted noise is within this fraction of the best')
    ap.add_argument('--max-iter', type=int, default=6, help='maximum reliability-check passes')
    ap.add_argument('--svd-subset', type=int, default=200, help='samples used for the similarity SVD (0 = all)')
    ap.add_argument('--dist-components', type=int, default=0, help='singular-vector components used for the distance (0 = all, as SelectControlSamples)')
    ap.add_argument('--threads', type=int, default=min(8, os.cpu_count() or 1), help='parallel file readers')
    ap.add_argument('--seed', type=int, default=1, help='random seed (SVD subset, baselines)')
    ap.add_argument('--no-baselines', action='store_true', help='skip the comparison against alternative control sets')
    return ap.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    if args.female:
        args.chr_regex = r'^chr[0-9]*$|^chrX$|^[0-9]*$|^X$'
    np.seterr(all='ignore')
    cases, ctrls = expand_paths(args.case), expand_paths(args.controls)
    if not cases or not ctrls:
        raise SystemExit('No case or control files found.')
    paths = expand_paths(cases + ctrls)
    log('Reading %d coverageBinner files (bin size %d) ...' % (len(paths), args.bin_size))
    t0 = time.time()
    R = load_all(paths, args.bin_size, args.chr_regex, args.threads, None if args.no_cache else args.cache_dir)
    log('Reading took %.1fs' % (time.time() - t0))
    idx = {os.path.realpath(r['path']): i for i, r in enumerate(R)}
    sex_table = read_table(args.sex_table) if args.sex_table else None
    os.makedirs(args.outdir, exist_ok=True)
    for cp in cases:
        ci = idx[os.path.realpath(cp)]
        if R[ci]['error']:
            raise SystemExit('Cannot use case %s: %s' % (cp, R[ci]['error']))
        others = {idx[os.path.realpath(p)] for p in cases if os.path.realpath(p) != os.path.realpath(cp)}
        log('Case %s' % cp)
        t1 = time.time()
        res = select_for_case(R, ci, others, args, sex_table)
        log('Selection took %.1fs' % (time.time() - t1))
        prefix = os.path.join(args.outdir, re.sub(r'\.coverageBinner$', '', os.path.basename(cp)))
        print(write_outputs(R, ci, res, args, prefix))


if __name__ == '__main__':
    main()