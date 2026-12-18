#!/usr/bin/env python3
# robustness.py <driver> <corpus.tsv|auto> <data_root> <run_dir> [--jobs 1] [--timeout 30] [--max-parts 0]
#
# Geometric & perturbation robustness suite on real STEP parts.
# Corpus TSV: family \t kinds \t rel_path \t volume \t nfaces
# Regimes: baseline, scale_1e-3, scale_1e-3_deftol, scale_1e3, translate_1e6,
#          shift_1e-7, shift_1e-5, shift_tol, random_rigid
import collections, math, os, random, resource, subprocess, sys, threading, time, zlib

OPS = ['intersection', 'union', 'a-b', 'b-a', 'xor']
REGIMES = ['baseline', 'scale_1e-3', 'scale_1e-3_deftol', 'scale_1e3', 'translate_1e6',
           'shift_1e-7', 'shift_1e-5', 'shift_tol', 'random_rigid']


def generate_stratified_corpus(data_root, out_tsv, target=125):
    load_tsv = os.path.join(data_root, 'results', 'load_10x.tsv')
    rows_by_ds = collections.defaultdict(list)
    for l in open(load_tsv):
        w = l.rstrip('\n').split('\t')
        if len(w) <= 9 or w[6] != '1' or w[7] != '1':
            continue
        try:
            nf = int(w[5])
            vol = float(w[9])
        except ValueError:
            continue
        if not math.isfinite(vol) or vol <= 0.0 or nf > 150:
            continue
        rel = w[0]
        ds = rel.split('/')[0]
        kp = [int(x) for x in w[8].split(',')]  # p,s,c,k,t,f
        tag = ''.join(c for c, n in zip('PSCKTF', kp) if n > 0)
        rows_by_ds[ds].append((ds, tag, rel, vol, nf))

    # Also detect Revolution and Extrusion STEP files among valid solids
    rev_paths, ext_paths = [], []
    all_rows = [r for ds in ('hf_brepground', 'nist_edm', 'hf_zero_to_cad', 'hf_brepmfr', 'occt_data') for r in rows_by_ds[ds]]
    for ds, tag, rel, vol, nf in all_rows:
        if 'F' not in tag and nf > 80:
            continue
        p = os.path.join(data_root, rel)
        try:
            txt = open(p, errors='ignore').read()
        except Exception:
            continue
        if 'SURFACE_OF_REVOLUTION' in txt:
            rev_paths.append((ds, tag + '+Rev', rel, vol, nf))
        if 'SURFACE_OF_LINEAR_EXTRUSION' in txt:
            ext_paths.append((ds, tag + '+Ext', rel, vol, nf))

    # Include candidate Extrusion STEP files from bench even if not in load_10x valid set (982c702 added Extrusion fixes)
    for root_ds in ('hf_brepground', 'hf_zero_to_cad', 'nist_edm'):
        ds_dir = os.path.join(data_root, root_ds)
        if not os.path.isdir(ds_dir):
            continue
        for cur, _, fns in os.walk(ds_dir):
            for fn in sorted(fns):
                if not fn.lower().endswith(('.stp', '.step')):
                    continue
                fp = os.path.join(cur, fn)
                rel = os.path.relpath(fp, data_root)
                if any(r[2] == rel for r in ext_paths):
                    continue
                try:
                    if 'SURFACE_OF_LINEAR_EXTRUSION' in open(fp, errors='ignore').read():
                        ext_paths.append((root_ds, 'Ext', rel, 0.0, 0))
                except Exception:
                    pass
                if len(ext_paths) >= 12:
                    break
            if len(ext_paths) >= 12:
                break

    chosen = []
    seen = set()

    def add_row(r):
        if r[2] not in seen:
            seen.add(r[2])
            chosen.append(r)

    # Always include all occt_data and hf_brepmfr (<= 150 faces) + rev + ext candidates
    for ds in ('occt_data', 'hf_brepmfr'):
        for r in sorted(rows_by_ds[ds], key=lambda x: (x[4], x[2])):
            add_row(r)
    for r in sorted(rev_paths, key=lambda x: (x[4], x[2]))[:12]:
        add_row(r)
    for r in sorted(ext_paths, key=lambda x: x[2])[:8]:
        add_row(r)

    # Stratified pick across surface combinations from nist_edm, hf_brepground, hf_zero_to_cad
    rng_pick = random.Random(42)
    per_ds_quota = {'nist_edm': 40, 'hf_brepground': 40, 'hf_zero_to_cad': 30}
    for ds, quota in per_ds_quota.items():
        pool = [r for r in rows_by_ds[ds] if r[2] not in seen]
        by_tag = collections.defaultdict(list)
        for r in pool:
            by_tag[r[1]].append(r)
        tags = sorted(by_tag.keys())
        for t in tags:
            by_tag[t].sort(key=lambda x: (x[4], x[2]))
            rng_pick.shuffle(by_tag[t])
        picked = 0
        idx = 0
        while picked < quota and idx < 200:
            progressed = False
            for t in tags:
                if by_tag[t]:
                    add_row(by_tag[t].pop())
                    picked += 1
                    progressed = True
                    if picked >= quota:
                        break
            if not progressed:
                break
            idx += 1

    with open(out_tsv, 'w') as f:
        for r in chosen:
            f.write('%s\t%s\t%s\t%.12g\t%d\n' % r)
    return out_tsv


def cap():
    resource.setrlimit(resource.RLIMIT_AS, (6 << 30, 6 << 30))
    os.nice(5)


def spawn(drv):
    return subprocess.Popen([drv, 'batch'], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, text=True, bufsize=1, preexec_fn=cap)


def readline_timeout(proc, secs):
    box = [None]
    def reader():
        try:
            box[0] = proc.stdout.readline()
        except Exception:
            box[0] = ''
    th = threading.Thread(target=reader, daemon=True)
    th.start()
    th.join(secs)
    return None if th.is_alive() else box[0]


def send_query(proc, query, timeout):
    try:
        proc.stdin.write(query + '\n')
        proc.stdin.flush()
    except Exception:
        return None, True
    lines = []
    deadline = time.time() + timeout
    while True:
        rem = max(0.05, deadline - time.time())
        if time.time() >= deadline:
            return lines, True
        l = readline_timeout(proc, rem)
        if l is None or l == '':
            return lines, True
        s = l.rstrip('\n')
        if s == 'BATCH_DONE':
            return lines, False
        lines.append(s)


def parse_info(lines):
    for l in lines:
        if l.startswith('INFO\tok'):
            w = l.split('\t')
            return {'ok': True, 'faces': int(w[2]), 'edges': int(w[3]), 'verts': int(w[4]),
                    'vol': float(w[5]), 'closure': float(w[6]), 'max_tol': float(w[7]),
                    'area': float(w[8]), 'diag': float(w[9]),
                    'cx': float(w[10]), 'cy': float(w[11]), 'cz': float(w[12]),
                    'valid': w[13] == '1', 'solid': w[14] == '1',
                    'kinds': w[15] if len(w) > 15 else ''}
        if l.startswith('INFO\tFAIL'):
            return {'ok': False, 'msg': l}
    return {'ok': False, 'msg': 'no INFO line'}


def parse_bool(lines):
    for l in lines:
        if l.startswith('BOOL\tok'):
            w = l.split('\t')
            return {'status': 'ok', 'secs': float(w[2]), 'faces': int(w[3]), 'edges': int(w[4]),
                    'verts': int(w[5]), 'valid': w[6] == '1', 'solid': w[7] == '1',
                    'vol': float(w[8]), 'closure': float(w[9]), 'max_tol': float(w[10]),
                    'notes': w[11] if len(w) > 11 else ''}
        if l.startswith('BOOL\tFAIL'):
            w = l.split('\t')
            return {'status': 'FAIL', 'secs': float(w[2]) if len(w) > 2 else 0.0,
                    'notes': w[-1] if len(w) > 3 else 'unknown'}
    return {'status': 'CRASH', 'secs': 0.0, 'notes': 'no BOOL line'}


def parse_shadow(lines):
    # SHADOW ok J slab lost area face_tol edge_tol vertex_tol: from the driver's own mesh of A, face by face, for B = A moved by s (robust_drv.cpp)
    for l in lines:
        if l.startswith('SHADOW\tok'):
            w = l.split('\t')
            return {'J': float(w[2]), 'slab': float(w[3]), 'lost': float(w[4]), 'area': float(w[5]),
                    'face_tol': float(w[6]), 'edge_tol': float(w[7]), 'vertex_tol': float(w[8])}
    return None


def make_b_xform(info, regime):
    diag = info['diag']
    offset = max(diag * 0.12, 1e-3)
    rot_deg = 5.0
    cx, cy, cz = info['cx'], info['cy'], info['cz']
    base_xform = 't=%.17g,%.17g,%.17g|r=0.5773502691896258,0.5773502691896258,0.5773502691896258,%.4f,%.17g,%.17g,%.17g' % (
        offset, offset * 0.3, -offset * 0.1, rot_deg, cx, cy, cz)
    if regime == 'baseline':
        return base_xform
    if regime in ('scale_1e-3', 'scale_1e-3_deftol'):
        return base_xform + '|s=0.001'
    if regime == 'scale_1e3':
        return base_xform + '|s=1000'
    if regime == 'translate_1e6':
        return base_xform + '|t=1000000,-1000000,1000000'
    return base_xform


def make_rigid_xform(rng_inst, diag):
    ax = [rng_inst.gauss(0, 1) for _ in range(3)]
    n = math.sqrt(sum(x * x for x in ax))
    ax = [1.0, 0.0, 0.0] if n < 1e-12 else [x / n for x in ax]
    ang = rng_inst.uniform(0.0, 360.0)
    tx = [rng_inst.gauss(0, max(diag * 0.3, 1.0)) for _ in range(3)]
    return 'r=%.17g,%.17g,%.17g,%.17g,0,0,0|t=%.17g,%.17g,%.17g' % (
        ax[0], ax[1], ax[2], ang, tx[0], tx[1], tx[2])


def make_a_xform(regime):
    if regime in ('scale_1e-3', 'scale_1e-3_deftol'):
        return 's=0.001'
    if regime == 'scale_1e3':
        return 's=1000'
    if regime == 'translate_1e6':
        return 't=1000000,-1000000,1000000'
    return 'none'


def fuzzy_for_regime(regime):
    if regime == 'scale_1e-3':
        return 1e-10
    if regime == 'scale_1e3':
        return 1e-4
    return 1e-7


def scale_factor_for(regime):
    if regime in ('scale_1e-3', 'scale_1e-3_deftol'):
        return 1e-3
    if regime == 'scale_1e3':
        return 1e3
    return 1.0


def check_results(info, regime, ref_vols, results, delta=0.0, shadow=None):
    issues = []
    vol_a = info['vol']
    area_a = info['area']
    closure_a = info['closure'] if math.isfinite(info['closure']) else 0.0
    s = scale_factor_for(regime)
    s3 = s * s * s
    vol_a_scaled = vol_a * s3
    band_scaled = closure_a * s3

    vol = {}
    for op, r in results.items():
        if r['status'] != 'ok':
            continue
        if r['faces'] > 0 and not r['valid']:
            issues.append('WRONG_SOLID: %s invalid brep_check (faces=%d notes=%s)' % (op, r['faces'], r.get('notes', '')))
        if r['faces'] > 0 and not r['solid']:
            issues.append('WRONG_SOLID: %s not solid (faces=%d notes=%s)' % (op, r['faces'], r.get('notes', '')))
        if r['faces'] == 0 and (r['verts'] > 0 or r['edges'] > 0):
            issues.append('WRONG_SOLID: %s empty faces with %d edges %d verts' % (op, r['edges'], r['verts']))
        if r['faces'] > 0 and not math.isfinite(r['vol']):
            issues.append('WRONG_VOL: %s non-finite volume' % op)
            continue
        if not regime.startswith('shift_') and r['faces'] > 0 and r['vol'] <= 0.0:
            issues.append('WRONG_VOL: %s non-positive volume %.10g' % (op, r['vol']))
        vol[op] = r['vol']

    if regime in ('scale_1e-3', 'scale_1e-3_deftol', 'scale_1e3', 'translate_1e6', 'random_rigid'):
        for op in OPS:
            if op in vol and op in ref_vols and math.isfinite(ref_vols[op]):
                expected = ref_vols[op] * s3
                if abs(expected) > 0.0:
                    tol_v = max(abs(expected) * 1e-3, 2.0 * band_scaled + 1e-12 * s3)
                else:
                    tol_v = max(abs(vol_a_scaled) * 1e-5, 1e-12 * s3)
                if abs(vol[op] - expected) > tol_v:
                    issues.append('WRONG_VOL: %s vol=%.10g expected=%.10g tol=%.3g (%s)' % (op, vol[op], expected, tol_v, regime))

    succ = {k for k, r in results.items() if r['status'] == 'ok'}
    I = vol.get('intersection')
    U = vol.get('union')
    AB = vol.get('a-b')
    BA = vol.get('b-a')
    X = vol.get('xor')

    if regime.startswith('shift_') and delta > 0:
        lip_bound = area_a * delta + 2.0 * closure_a + 1e-5 * abs(vol_a)
        if I is not None and abs(I - vol_a) > lip_bound:
            issues.append('WRONG_VOL: intersection Lipschitz |%.10g - %.10g| > %.10g' % (I, vol_a, lip_bound))
        if U is not None and abs(U - vol_a) > lip_bound:
            issues.append('WRONG_VOL: union Lipschitz |%.10g - %.10g| > %.10g' % (U, vol_a, lip_bound))
        if AB is not None and (AB < -lip_bound or AB > lip_bound):
            issues.append('WRONG_VOL: a-b Lipschitz %.10g outside [-%.10g, %.10g]' % (AB, lip_bound, lip_bound))
        if BA is not None and (BA < -lip_bound or BA > lip_bound):
            issues.append('WRONG_VOL: b-a Lipschitz %.10g outside [-%.10g, %.10g]' % (BA, lip_bound, lip_bound))
        # The bounds above hold as well for a B taken for A, where a-b = b-a = 0 and I = U = |A|. Below them: B is A moved by s, |s| = delta,
        # so to first order a-b and b-a each leave half the slab, the integral of |n.s| over A's boundary (delta times twice A's shadow along s
        # at least), from our own mesh of A. Where a face of A and its copy stand less than twice the face's tolerance and the fuzzy value
        # apart (each at least 1e-7), a boolean may take them for one and lose the slab between them: the driver sums that as lost. A shift that leaves more than
        # that must give a-b and b-a of at least half of what is left, each measured within its closure error, and a-b = b-a, as |A| = |B|,
        # within the slab lost. Where the shift is at most 1e-6 of A's diagonal, what the first order leaves out is far below a tenth of it
        # (821 results of the 147 parts at trial 14: 542 within 3 % of it), so there they must give nine tenths of what is left.
        if shadow is not None and shadow['slab'] > 0.0:
            first = 0.5 * shadow['slab']
            lost = shadow['lost']
            share = 0.9 if delta <= 1e-6 * info['diag'] else 0.5
            need = share * (first - lost)
            closure = {op: r['closure'] if math.isfinite(r.get('closure', float('nan'))) else 0.0 for op, r in results.items() if r['status'] == 'ok'}
            if need > 0.0:
                # What each result leaves or adds, and how far its measure may be off. I and U are weighed against A: where one of them
                # gives |A| to the last digits it is A's own faces, whose closure error is A's and cancels.
                said = []
                if AB is not None:
                    said.append(('a-b', AB, closure['a-b']))
                if BA is not None:
                    said.append(('b-a', BA, closure['b-a']))
                if I is not None:
                    same = abs(I - vol_a) <= 1e-12 * abs(vol_a)
                    said.append(('|A| - intersection', vol_a - I, 0.0 if same else closure_a + closure['intersection']))
                if U is not None:
                    same = abs(U - vol_a) <= 1e-12 * abs(vol_a)
                    said.append(('union - |A|', U - vol_a, 0.0 if same else closure_a + closure['union']))
                if X is not None:
                    said.append(('xor / 2', 0.5 * X, 0.5 * closure['xor']))
                for name, got, err in said:
                    if got + err < need:
                        issues.append('WRONG_VOL: %s %.10g below %.10g, %s of what a shift by %.3g leaves (%.10g to first order, %.3g of it in slabs its tolerances may lose; closure %.3g)' % (name, got, need, 'nine tenths' if share == 0.9 else 'half', delta, first, lost, err))
            if AB is not None and BA is not None and abs(AB - BA) > lost + closure['a-b'] + closure['b-a']:
                issues.append('WRONG_VOL: a-b %.10g and b-a %.10g differ by more than the slab %.3g their tolerances may lose and their closure errors (|A| = |B|)' % (AB, BA, lost))
        id_tol = max(abs(vol_a) * 1e-4, lip_bound)
    else:
        id_tol = max(abs(vol_a_scaled) * 1e-3, 2.0 * band_scaled + 1e-12 * s3)

    if I is not None and AB is not None and 'intersection' in succ and 'a-b' in succ:
        if abs((I + AB) - vol_a_scaled) > id_tol:
            issues.append('IDENTITY: |A| = I + (A-B) failed: %.10g + %.10g = %.10g vs %.10g (tol=%.3g)' % (I, AB, I + AB, vol_a_scaled, id_tol))
    if I is not None and BA is not None and 'intersection' in succ and 'b-a' in succ:
        if abs((I + BA) - vol_a_scaled) > id_tol:
            issues.append('IDENTITY: |B| = I + (B-A) failed: %.10g + %.10g = %.10g vs %.10g (tol=%.3g)' % (I, BA, I + BA, vol_a_scaled, id_tol))
    if U is not None and I is not None and AB is not None and BA is not None and all(o in succ for o in ('union', 'intersection', 'a-b', 'b-a')):
        lhs = I + AB + BA
        if abs(lhs - U) > id_tol:
            issues.append('IDENTITY: U = I + (A-B) + (B-A) failed: %.10g vs %.10g (tol=%.3g)' % (lhs, U, id_tol))
    if X is not None and AB is not None and BA is not None and all(o in succ for o in ('xor', 'a-b', 'b-a')):
        if abs(X - (AB + BA)) > id_tol:
            issues.append('IDENTITY: X = (A-B) + (B-A) failed: %.10g vs %.10g (tol=%.3g)' % (X, AB + BA, id_tol))

    return issues


def main():
    drv = sys.argv[1]
    corpus_arg = sys.argv[2]
    data_root = sys.argv[3]
    run_dir = sys.argv[4]
    opt = dict(zip(sys.argv[5::2], sys.argv[6::2]))
    limit = float(opt.get('--timeout', 30))
    max_parts = int(opt.get('--max-parts', 0))
    active_regimes = opt.get('--regimes', '')
    wanted = set(active_regimes.split(',')) if active_regimes else set(REGIMES)

    os.makedirs(run_dir, exist_ok=True)
    corpus_f = os.path.join(run_dir, 'corpus.tsv') if corpus_arg == 'auto' else corpus_arg
    if corpus_arg == 'auto':
        generate_stratified_corpus(data_root, corpus_f)

    corpus = []
    for l in open(corpus_f):
        if l.startswith('#') or not l.strip():
            continue
        w = l.rstrip('\n').split('\t')
        corpus.append({'family': w[0], 'kinds': w[1], 'path': os.path.join(data_root, w[2]),
                       'vol': float(w[3]), 'nfaces': int(w[4]), 'rel': w[2]})
    if max_parts > 0:
        corpus = corpus[:max_parts]

    res_path = os.path.join(run_dir, 'results.tsv')
    info_path = os.path.join(run_dir, 'info.tsv')
    done = {}
    if os.path.exists(res_path):
        for l in open(res_path):
            if not l.strip():
                continue
            w = l.rstrip('\n').split('\t')
            if len(w) >= 12 and w[2] != 'check':
                done[(w[0], w[1], w[2])] = {
                    'status': w[3], 'secs': float(w[4] or 0), 'faces': int(w[5] or 0),
                    'edges': int(w[6] or 0), 'verts': int(w[7] or 0),
                    'valid': w[8] == 'True' or w[8] == '1', 'solid': w[9] == 'True' or w[9] == '1',
                    'vol': float(w[10]) if w[10] else float('nan'),
                    'closure': float(w[11]) if w[11] else float('nan'),
                    'max_tol': float(w[12]) if len(w) > 12 and w[12] else 0.0,
                    'notes': w[13] if len(w) > 13 else '',
                }

    cols = ['part', 'regime', 'op', 'status', 'secs', 'faces', 'edges', 'verts', 'valid', 'solid',
            'vol', 'closure', 'max_tol', 'notes', 'issue']
    fr = open(res_path, 'a')
    fi = open(info_path, 'a')
    proc = spawn(drv)
    n_parts = len(corpus)

    def run_bool_query(part_rel, sub_regime, op, path, xa, xb, fuzzy, prev_map):
        nonlocal proc
        key = (part_rel, sub_regime, op)
        if key in done:
            prev_map[op] = done[key]
            return []
        query = 'BOOL %s -1 %s %s %s %.17g' % (path, xa, xb, op, fuzzy)
        lines, timed_out = send_query(proc, query, limit)
        if timed_out:
            try:
                proc.kill()
                proc.wait()
            except Exception:
                pass
            proc = spawn(drv)
            r = {'status': 'TIMEOUT', 'secs': limit, 'faces': 0, 'edges': 0, 'verts': 0,
                 'valid': False, 'solid': False, 'vol': float('nan'), 'closure': float('nan'),
                 'max_tol': 0.0, 'notes': ''}
            prev_map[op] = r
            return [{'part': part_rel, 'regime': sub_regime, 'op': op, 'status': 'TIMEOUT', 'secs': limit, 'issue': ''}]
        r = parse_bool(lines)
        prev_map[op] = r
        return [{'part': part_rel, 'regime': sub_regime, 'op': op, 'status': r['status'],
                 'secs': r.get('secs', 0), 'faces': r.get('faces', 0), 'edges': r.get('edges', 0),
                 'verts': r.get('verts', 0), 'valid': r.get('valid', False), 'solid': r.get('solid', False),
                 'vol': r.get('vol', float('nan')), 'closure': r.get('closure', float('nan')),
                 'max_tol': r.get('max_tol', 0), 'notes': r.get('notes', ''), 'issue': ''}]

    for pi, part in enumerate(corpus):
        t0 = time.time()
        path = part['path']
        sys.stderr.write('[%d/%d] %s ...\n' % (pi + 1, n_parts, part['rel']))
        info_lines, timed_out = send_query(proc, 'INFO %s -1' % path, limit)
        if timed_out:
            try:
                proc.kill()
                proc.wait()
            except Exception:
                pass
            proc = spawn(drv)
            fr.write('\t'.join([part['rel'], 'info', '-', 'TIMEOUT', str(limit)] + [''] * 9 + ['info timeout']) + '\n')
            fr.flush()
            continue
        info = parse_info(info_lines)
        if not info['ok'] or not info['valid'] or not info['solid'] or not math.isfinite(info['vol']) or info['vol'] <= 0.0:
            msg = info.get('msg', 'invalid/non-solid operand valid=%s solid=%s vol=%s' % (info.get('valid'), info.get('solid'), info.get('vol')))
            fi.write('%s\tSKIP\t%s\n' % (part['rel'], msg))
            fi.flush()
            continue

        fi.write('%s\tok\t%d\t%d\t%d\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%s\n' % (
            part['rel'], info['faces'], info['edges'], info['verts'], info['vol'],
            info['closure'], info['max_tol'], info['area'], info['diag'], info['kinds']))
        fi.flush()

        part_rng = random.Random(zlib.crc32(part['rel'].encode()) ^ 0xbeef)
        base_b_xform = make_b_xform(info, 'baseline')

        def emit_rows(rows):
            for r in rows:
                fr.write('\t'.join(str(r.get(c, '')) for c in cols) + '\n')
                if r.get('status') == 'WRONG':
                    sys.stderr.write('  WRONG [%s]: %s\n' % (r.get('regime'), r.get('issue', '')))
            if rows:
                fr.flush()

        # Baseline (always needed for ref_vols unless only shift_* regimes are requested)
        baseline_results = {}
        if 'baseline' in wanted or any(r in wanted for r in ('scale_1e-3', 'scale_1e-3_deftol', 'scale_1e3', 'translate_1e6', 'random_rigid')):
            bl_rows = []
            for op in OPS:
                bl_rows.extend(run_bool_query(part['rel'], 'baseline', op, path, 'none', base_b_xform, 1e-7, baseline_results))
            if bl_rows:
                for iss in check_results(info, 'baseline', {}, baseline_results):
                    bl_rows.append({'part': part['rel'], 'regime': 'baseline', 'op': 'check', 'status': 'WRONG', 'issue': iss})
                emit_rows(bl_rows)
        ref_vols = {op: r['vol'] for op, r in baseline_results.items() if r['status'] == 'ok' and math.isfinite(r.get('vol', float('nan')))}

        # Other regimes
        for regime in REGIMES:
            if regime == 'baseline' or regime not in wanted:
                continue
            if regime.startswith('shift_'):
                if regime == 'shift_1e-7':
                    delta = 1e-7
                elif regime == 'shift_1e-5':
                    delta = 1e-5
                else:
                    delta = max(info['max_tol'], 1e-7)
                obl = math.sqrt(1.0 + 0.25 + 0.0625)
                for direction, dx, dy, dz in [
                    ('axis', delta, 0.0, 0.0),
                    ('oblique', delta / obl, 0.5 * delta / obl, -0.25 * delta / obl),
                ]:
                    sub = '%s_%s' % (regime, direction)
                    xb = 't=%.17g,%.17g,%.17g' % (dx, dy, dz)
                    reg_res = {}
                    reg_rows = []
                    for op in OPS:
                        reg_rows.extend(run_bool_query(part['rel'], sub, op, path, 'none', xb, 1e-7, reg_res))
                    if reg_rows:
                        # The slab A's boundary sweeps along this shift, from the driver's mesh of A; a driver without SHADOW gives none, and no lower bound
                        shadow_lines, shadow_timed_out = send_query(proc, 'SHADOW %s -1 %.17g %.17g %.17g %.17g' % (path, dx, dy, dz, 1e-7), limit)
                        if shadow_timed_out:
                            try:
                                proc.kill()
                                proc.wait()
                            except Exception:
                                pass
                            proc = spawn(drv)
                        shadow = None if shadow_timed_out else parse_shadow(shadow_lines)
                        for iss in check_results(info, regime, ref_vols, reg_res, delta, shadow):
                            reg_rows.append({'part': part['rel'], 'regime': sub, 'op': 'check', 'status': 'WRONG', 'issue': iss})
                        emit_rows(reg_rows)
                continue

            if regime == 'random_rigid':
                rigid = make_rigid_xform(part_rng, info['diag'])
                xa = rigid
                xb = base_b_xform + '|' + rigid
            else:
                xa = make_a_xform(regime)
                xb = make_b_xform(info, regime)
            fuzzy = fuzzy_for_regime(regime)
            reg_res = {}
            reg_rows = []
            for op in OPS:
                reg_rows.extend(run_bool_query(part['rel'], regime, op, path, xa, xb, fuzzy, reg_res))
            if reg_rows:
                for iss in check_results(info, regime, ref_vols, reg_res):
                    reg_rows.append({'part': part['rel'], 'regime': regime, 'op': 'check', 'status': 'WRONG', 'issue': iss})
                emit_rows(reg_rows)

        sys.stderr.write('  done in %.1fs\n' % (time.time() - t0))

    try:
        proc.stdin.close()
        proc.wait(timeout=5)
    except Exception:
        try:
            proc.kill()
        except Exception:
            pass
    fr.close()
    fi.close()

    # Summary across full results.tsv
    regime_stats = collections.Counter()
    wrong_lines = []
    for l in open(res_path):
        w = l.rstrip('\n').split('\t')
        if len(w) >= 4:
            regime_stats[(w[1], w[3])] += 1
            if w[3] == 'WRONG':
                wrong_lines.append((w[0], w[1], w[14] if len(w) > 14 else ''))

    tot_ok = sum(v for (_, s), v in regime_stats.items() if s == 'ok')
    tot_fail = sum(v for (_, s), v in regime_stats.items() if s == 'FAIL')
    tot_to = sum(v for (_, s), v in regime_stats.items() if s == 'TIMEOUT')
    tot_wrong = sum(v for (_, s), v in regime_stats.items() if s == 'WRONG')

    sys.stderr.write('\n=== ROBUSTNESS SUMMARY ===\n')
    sys.stderr.write('Parts: %d | OK: %d | FAIL: %d | TIMEOUT: %d | WRONG: %d\n' % (n_parts, tot_ok, tot_fail, tot_to, tot_wrong))
    for reg in sorted(set(k[0] for k in regime_stats)):
        sys.stderr.write('  %-25s ok=%-4d fail=%-4d timeout=%-3d wrong=%d\n' % (
            reg, regime_stats.get((reg, 'ok'), 0), regime_stats.get((reg, 'FAIL'), 0),
            regime_stats.get((reg, 'TIMEOUT'), 0), regime_stats.get((reg, 'WRONG'), 0)))
    if wrong_lines:
        sys.stderr.write('\nFirst 30 WRONG entries:\n')
        for p, r, iss in wrong_lines[:30]:
            sys.stderr.write('  %s [%s] %s\n' % (p, r, iss))
        sys.exit(1)
    if tot_ok == 0:
        sys.stderr.write('\nNOTHING TESTED: no boolean came back ok\n')
        sys.exit(2)
    sys.stderr.write('\n0 wrong solids among %d results\n' % tot_ok)


if __name__ == '__main__':
    main()
