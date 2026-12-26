# judge.py <run dir> [--prev <run dir>] [--data <dir>]: every boolean of <run dir>/results.tsv against OCCT (ref.tsv).
# equal: both valid, face/edge/vertex counts equal, volume within 1e-6 relative, within the operands' tolerance band or within
# |dA| + |dB|, how far our operands' measured volumes are from OCCT's, each no further than our closure error of that
# operand admits (those equals are counted in the summary line), or within
# that bound widened by ours plus OCCT's closure error where either result's faces do not close (how far its volume can move with
# the field's anchor: results.tsv's last column, <data>/occt_closure.tsv by occt_ref.py closure; also counted);
# volume-only: volume within that bound, counts or validity differ; different: volume outside it; fail: no result.
# Counted only where OCCT succeeds with a valid shape and our operands match OCCT's (stepfix/operands.tsv when it
# exists, otherwise operand volumes measured here); the rest is listed apart. Where stepfix finds OCCT's GProp the
# outlier on an operand, a volume within the accuracy of OCCT's mesh volume of the result counts as within the bound.
# A case whose OCCT union is empty or whose OCCT volumes break ∪ = ∩ + A−B + B−A, |A| = ∩ + A−B, |B| = ∩ + B−A,
# ∪ = |A| + |B| − ∩ or xor = A−B + B−A by over 1e-4 relative (|A|, |B|: stepfix's OCCT volume where it has one, else
# occt_operands.tsv; unless GProp is the outlier there) is listed apart, all its booleans, with OCCT failures; the summary
# counts them by identity.
# Failure classes are the messages with numbers and names stripped; results that are not equal are ranked by what is
# wrong (validity, closedness, volume, counts) and, for bop, the first note of its report.
# Second oracle, when <data>/smlib_ref.tsv exists (smlib_ref.py): SMLib's result on the operands OCCT built. It counts
# where SMLib's volumes of the converted operands equal OCCT's (1e-6 or the band) and its own results add up (∩ + A−B = A, ∩ + B−A = B,
# ∪ = ∩ + A−B + B−A within 1e-5); the oracles agree when their volumes are within 1e-5 relative or the band (SMLib
# works on the NURBS form at its tolerance of 1e-5). Booleans where they disagree are listed with the side ours is on
# (oracles.tsv); the one number stays against OCCT.
# Geometry, when <run dir>/geo.tsv exists (geo.py; bounds and measures in its header): "equal by geometry" also needs every
# vertex, every edge over its range and every face's area and centroid to agree with OCCT's within the tolerances the
# two results carry there (what the operands' tolerances became) or 1e-6 of the diagonal; the count-and-volume number stays beside it
# as "equal by counts" (and is what volume-only / different / fail, --prev and the oracle lines are about). "draws
# correctly": the results whose every face the viewer's mesher gives triangles of the right area (a tessellation
# matter, apart from equal). Writes geo_diff.tsv (every measured result that differs, worst first) and mesh.tsv (every
# undrawn or wrongly drawn face with the mesher's reason).
# Operands: stepfix's verdict was made once, so every operand this run measured is also set against OCCT's volume of it
# (stepfix's where it has one, else occt_operands.tsv). operand_volumes.tsv lists the parts that differ by over 1e-6 or the
# band, worst first, with our closure error and whether it admits the difference; the summary counts them and the counted
# booleans that read one our closure error does not admit. The verdicts stay stepfix's. With --prev, operands_moved.tsv
# lists the parts whose measured volume moved by over 1e-9 between the two runs.
# Writes judged.tsv (and changed.tsv, oracles.tsv).
import os, re, sys, json, collections
run = sys.argv[1]
opt = dict(zip(sys.argv[2::2], sys.argv[3::2]))
D = opt.get('--data') or os.environ['SCORE_DATA']
STEPFIX = os.environ.get('SCORE_STEPFIX', D + '/../stepfix/operands.tsv')
CATS = ['equal', 'volume-only', 'different', 'fail']


def num(x):
    try:
        return float(x.split('(')[0])
    except ValueError:
        return float('nan')


def tsv(f):
    return [l.rstrip('\n').split('\t') for l in open(f) if l.strip() and not l.startswith('#')] if os.path.exists(f) else []


def cls(msg):
    m = re.split(r'; | \{|\(|\[|=|, ', msg)[0]
    keep = []
    for seg in m.split(': '):
        if re.search(r'\d{2}|[{}]', seg) or len(': '.join(keep + [seg])) > 120:
            break
        keep.append(seg)
    return re.sub(r'-?\d[\d.e+-]*', 'N', ': '.join(keep) or m[:60]).strip(' :')


family = {(w[0], w[1]): w[2] for w in tsv(D + '/cases.tsv')}
spec = {(w[0], w[1], side): '/'.join(w[4 + i].split('|')[0].split('/')[-2:]) for w in tsv(D + '/cases.tsv') for i, side in enumerate('AB')}
ref = {tuple(w[:3]): w[3:] for w in tsv(D + '/ref.tsv')}
band = collections.defaultdict(float)
occt_op = {}
for w in tsv(D + '/occt_operands.tsv'):
    occt_op[(w[0], w[1], w[2])] = (num(w[3]), num(w[5]) if w[5] != 'nan' else 0.0)
    band[(w[0], w[1])] += occt_op[(w[0], w[1], w[2])][1]
stepfix, outlier, occt_vol, audit = collections.defaultdict(list), set(), {}, {}
for w in tsv(STEPFIX):
    if w[0] != 'bench':
        key = ('cx' if w[0] == 'timber' else w[0], w[1])
        stepfix[key].append((w[7] == 'yes', w[8]))
        audit[key + (w[2],)] = w[8]
        if re.search(r' volume \S+$', w[5]):
            occt_vol[key + (w[2],)] = num(w[5].split()[-1])
        if 'GProp is the outlier' in w[8]:
            outlier.add(key)
IDENTITIES = {'U = I + (A-B) + (B-A)': ('union', ('intersection', 'a-b', 'b-a'), ()), '|A| = I + (A-B)': ('A', ('intersection', 'a-b'), ()),
              '|B| = I + (B-A)': ('B', ('intersection', 'b-a'), ()), 'U = |A| + |B| - I': ('union', ('A', 'B'), ('intersection',)),
              'X = (A-B) + (B-A)': ('xor', ('a-b', 'b-a'), ())}
occt_bad = {}
for key in {k[:2] for k in ref}:
    v = {op: num(ref[key + (op,)][5]) for op in ('intersection', 'union', 'a-b', 'b-a', 'xor') if ref.get(key + (op,), ['x'])[0] == 'ok'}
    v.update({side: occt_vol.get(key + (side,), occt_op[key + (side,)][0]) for side in 'AB' if key + (side,) in occt_op})
    broken = ['U empty'] if v.get('union') == 0 else [] if key in outlier else [
        name for name, (t, plus, minus) in IDENTITIES.items() if all(x in v for x in (t,) + plus + minus)
        and not abs(v[t] - sum(v[x] for x in plus) + sum(v[x] for x in minus)) <= 1e-4 * abs(v[t])]
    if broken:
        occt_bad[key] = broken


occt_closure = {w[0]: num(w[1]) for w in tsv(D + '/occt_closure.tsv') if num(w[1]) == num(w[1])}
sm = {tuple(w[:3]): w[3:] for w in tsv(D + '/smlib_ref.tsv')}
sm_case = {}
for key in {k[:2] for k in sm}:
    r = {op: sm[key + (op,)] for op in ('intersection', 'union', 'a-b', 'b-a', 'xor') if key + (op,) in sm}
    first = next(iter(r.values()))
    va, vb = num(first[6]), num(first[7])
    why = ''
    for side, v in (('A', va), ('B', vb)):
        vc, bc = occt_op.get(key + (side,), (float('nan'), 0.0))
        if first[0] == 'LOADFAIL' or not abs(v - vc) <= max(1e-6 * abs(vc), bc):
            why = why or "SMLib's operand %s differs" % side
    v = {op: num(x[5]) for op, x in r.items() if x[0] == 'ok'}
    sums = [('intersection', 'a-b', None, va), ('intersection', 'b-a', None, vb), ('intersection', 'a-b', 'b-a', v.get('union')), ('a-b', 'b-a', None, v.get('xor'))]
    if not why and any(a in v and b in v and (c is None or c in v) and t is not None and abs(v[a] + v[b] + (v[c] if c else 0) - t) > 1e-5 * abs(t) for a, b, c, t in sums):
        why = 'results do not add up'
    sm_case[key] = why


def oracle(k, o, vol, counts, good):
    # SMLib against OCCT, and ours against SMLib, for one boolean
    r = sm.get(k)
    if r is None:
        return '-', '-'
    if sm_case[k[:2]]:
        return sm_case[k[:2]], '-'
    if r[0] != 'ok':
        return 'fails', '-'
    bound = max(1e-5 * abs(num(r[5])), band[k[:2]])
    ours = '-' if vol is None else ('equal' if good and counts == r[1:4] and r[4] == '1' else 'volume-only') if abs(vol - num(r[5])) <= bound else 'different'
    if not o or o[0] != 'ok':
        return 'OCCT fails', ours
    if abs(num(o[5]) - num(r[5])) > bound:
        return 'disagrees', ours
    return 'agrees' if r[1:4] == o[1:4] and r[4] == '1' and (o[4] == '1' or o[1] == '0') else 'agrees in volume', ours


def operands_match(run_dir, results):
    ours = {(w[0], w[1]): w[2:] for w in tsv(run_dir + '/operands.tsv')}
    loadfail = {k[:2]: r[-1] for k, r in results.items() if r[0] == 'LOADFAIL'}
    out = {}
    for key in {k[:2] for k in results}:
        if key in loadfail:
            out[key] = (False, 'ours fails to load: ' + cls(loadfail[key]))
        elif key in stepfix:
            bad = [why for ok, why in stepfix[key] if not ok]
            out[key] = (not bad, 'stepfix: ' + (bad[0] if bad else 'equal'))
        elif key not in ours:
            out[key] = (True, 'unmeasured')
        else:
            w, why = ours[key], ''
            for i, side in enumerate('AB'):
                vo, valid = num(w[2 * i]), w[2 * i + 1]
                vc, bc = occt_op.get(key + (side,), (float('nan'), 0.0))
                if valid != '1':
                    why = why or 'ours operand %s not a valid solid' % side
                elif not abs(vo - vc) <= max(1e-6 * abs(vc), bc):
                    why = why or 'operand %s volume ours %.9g OCCT %.9g' % (side, vo, vc)
            out[key] = (not why, why)
    return out


def operand_volumes(run_dir):
    # (suite, case, side) -> (volume, closure error) of every operand the run measured
    out = {}
    for w in tsv(run_dir + '/operands.tsv'):
        for i, side in enumerate('AB'):
            leak = num(w[6 + i]) if len(w) > 6 + i else 0.0
            out[(w[0], w[1], side)] = (num(w[2 + 2 * i]), leak if leak == leak else 0.0)
    return out


def by_part(rows, name, head):
    # rows (part, relative, columns...) to <run>/<name>: each part's worst row with the number of its operands, worst part first
    parts = collections.defaultdict(list)
    for r in rows:
        parts[r[0]].append(r[1:])
    with open(run + '/' + name, 'w') as f:
        f.write('#part\toperands\t' + head + '\n')
        for p, v in sorted(parts.items(), key=lambda x: -max(x[1])[0]):
            f.write('\t'.join([p, str(len(v))] + [x if isinstance(x, str) else '%.15g' % x for x in max(v)]) + '\n')
    return parts


widened, leaked = set(), set()


def judge(run_dir):
    results = {tuple(w[:3]): w[3:] for w in tsv(run_dir + '/results.tsv')}
    match = operands_match(run_dir, results)
    # how far our operands' volumes are from OCCT's, each no further than our closure error of it admits: a result may
    # differ from OCCT's by that much (what lies beyond our own error is another solid or a misreading, and excuses nothing)
    gap = collections.defaultdict(float)
    for key, (vo, leak) in operand_volumes(run_dir).items():
        d = min(abs(vo - occt_op.get(key, (float('nan'), 0.0))[0]), leak)
        gap[key[:2]] += d if d == d else 0.0
    out = {}
    for k, r in results.items():
        o = ref.get(k)
        status, faces, valid, solid, vol, msg = r[0], r[3], r[6], r[7], num(r[8]), r[9] if len(r) > 9 else ''
        if r[0] == 'ok':
            bound = max(1e-6 * abs(num(o[5])), band[k[:2]]) if o else 0
            same_v = o is not None and (abs(vol - num(o[5])) <= bound or (k[:2] in outlier and abs(vol - num(o[6])) <= num(o[7])))
            if o is not None and not same_v and abs(vol - num(o[5])) <= gap[k[:2]]:
                same_v = True
                widened.add(k)
            leak = (num(r[10]) if len(r) > 10 and num(r[10]) == num(r[10]) else 0.0) + occt_closure.get('%s__%s__%s' % (k[0], re.sub(r'[^A-Za-z0-9_.-]', '_', k[1]), k[2]), 0.0)
            if o is not None and not same_v and abs(vol - num(o[5])) <= bound + leak:
                same_v = True
                leaked.add(k)
            good = faces == '0' or (valid == '1' and solid == '1')
            cat = 'equal' if same_v and good and r[3:6] == o[1:4] else 'volume-only' if same_v else 'different'
        else:
            cat = 'fail'
        if not o or o[0] != 'ok' or (o[4] != '1' and o[1] != '0') or k[:2] in occt_bad:
            where = 'occt'
        elif not match[k[:2]][0]:
            where = 'operands'
        else:
            where = 'N'
        if cat == 'fail':
            label = cls(msg) if status == 'FAIL' else 'timeout' if status == 'TIMEOUT' else status.lower() + ': ' + cls(msg)
        elif cat == 'equal':
            label = ''
        else:
            label = ('result not valid' if valid != '1' else 'result not a closed solid' if solid != '1' else 'volume differs' if cat == 'different'
                     else 'counts differ') + (', noted: ' + cls(msg.split('; ')[0]) if msg else '')
        out[k] = (cat, where, label, match[k[:2]][1], r) + oracle(k, o, vol if status == 'ok' else None, r[3:6], status == 'ok' and good)
    return out


now = judge(run)
tally = {w: collections.Counter() for w in ('N', 'operands', 'occt')}
classes, reasons, fam = collections.Counter(), collections.Counter(), collections.defaultdict(collections.Counter)
for k, (cat, where, c, why, r, _, _) in now.items():
    tally[where][cat] += 1
    if where == 'N':
        fam[family.get(k[:2], '?')][cat] += 1
        if c:
            (classes if cat == 'fail' else reasons)[c] += 1
t = tally['N']
n = sum(t.values())
wide = sum(1 for k in widened if k in now and now[k][0] == 'equal' and now[k][1] == 'N')
leaks = sum(1 for k in leaked if k in now and now[k][0] == 'equal' and now[k][1] == 'N')
wide_text = ', of which ' + ', '.join('%d %s' % (n, what) for n, what in ((wide, 'within operand difference'), (leaks, 'within closure error')) if n) if wide or leaks else ''
GEO = open(run + '/geo.tsv').readline().lstrip('#').rstrip('\n').split('\t')[3:] if os.path.exists(run + '/geo.tsv') else []
geo = {tuple(w[:3]): collections.defaultdict(lambda: '-', zip(GEO, w[3:])) for w in tsv(run + '/geo.tsv')}  # columns by the file's own header


def geometry(k):
    # '' when vertices, edges and faces agree, else what does not
    g = geo.get(k)
    if g is None or g['status'] != 'ok':
        return 'not measured' + (': ' + g['status'] if g else '')
    return ', '.join(name for name in ('vertices', 'edges', 'faces') if g[name] != '1')


if geo:
    counted = [k for k, v in now.items() if v[1] == 'N']
    n_timeout = sum(1 for k in counted if now[k][4][0] == 'TIMEOUT')
    same = [k for k in counted if now[k][0] == 'equal' and not geometry(k)]
    print('equal by counts %d / %d (%.1f %%)%s, volume-only %d, different %d, fail %d, timeout %d' % (t['equal'], n, 100.0 * t['equal'] / max(n, 1),
          wide_text, t['volume-only'], t['different'], t['fail'], n_timeout))
    drawn = [k for k in counted if geo.get(k, {}).get('draws') == '1']
    print('equal by geometry %d / %d (%.1f %%); draws correctly %d / %d (%.1f %%, %d not measured)' % (len(same), n, 100.0 * len(same) / max(n, 1), len(drawn), n,
          100.0 * len(drawn) / max(n, 1), sum(1 for k in counted if geo.get(k, {}).get('status') != 'ok')))
    why = collections.Counter(geometry(k) for k in counted if now[k][0] == 'equal' and geometry(k))
    if why:
        print('  equal by counts, not by geometry: ' + '; '.join('%s %d' % x for x in why.most_common()))
    split = [k for k in counted if now[k][0] == 'volume-only']
    print('  volume-only with equal geometry (edges and faces split differently, or validity): %d of %d' % (sum(1 for k in split if not geometry(k)), len(split)))
    measured = [k for k in now if geo.get(k, {}).get('status') == 'ok']
    print('  of %d measured results a face undrawn in %d, wrongly drawn in %d (faces: %d undrawn, %d wrong of %d)' % (
        len(measured), sum(1 for k in measured if geo[k]['undrawn'] != '0'), sum(1 for k in measured if geo[k]['wrong'] != '0'),
        sum(int(geo[k]['undrawn']) for k in measured), sum(int(geo[k]['wrong']) for k in measured), sum(int(geo[k]['n_faces']) for k in measured)))
    rows = []
    for k in measured:
        g, bad = geo[k], geometry(k)
        if bad:
            sev = max(num(g['v_over']), num(g['e_over']), num(g['f_over']))
            rows.append((now[k][0] != 'equal', -sev, '\t'.join(list(k) + [now[k][0], now[k][1], bad, '%.3g' % sev,
                         'vertices worst %s (%s x its bound), unmatched ours %s OCCT %s' % (g['v_worst'], g['v_over'], g['v_ours'], g['v_occt']),
                         'edges worst ours %s OCCT %s (%s x its bound), without counterpart ours %s OCCT %s, length ours %s OCCT %s' % (g['e_worst_ours'], g['e_worst_occt'], g['e_over'], g['e_ours'], g['e_occt'], g['len_ours'], g['len_occt']),
                         'faces worst relative area difference %s (%s x its bound), differ %s, unmatched ours %s OCCT %s, area ours %s OCCT %s' % (g['f_worst'], g['f_over'], g['f_differ'], g['f_ours'], g['f_occt'], g['area_ours'], g['area_occt']),
                         'box %s' % g['bbox'], g['note']])))
    with open(run + '/geo_diff.tsv', 'w') as f:
        f.write('#suite\tcase\top\tby counts\twhere\tdiffers in\tworst, times its bound\tvertices\tedges\tfaces\tbox\tnote\n' + ''.join(r[2] + '\n' for r in sorted(rows)))
    with open(run + '/mesh.tsv', 'w') as f:
        f.write('#suite\tcase\top\tface\twhat\tarea\tmesh area\tallowed\ttriangles\treason\n')
        for k in sorted(measured):
            if geo[k]['draws'] != '1':
                d = json.load(open('%s/geo/%s__%s__%s.cmp.json' % (run, k[0], re.sub(r'[^A-Za-z0-9_.-]', '_', k[1]), k[2])))
                for m in d['mesh']:
                    f.write('\t'.join(list(k) + [str(m['face']), m['what'], '%.9g' % m['area'], '%.9g' % m.get('mesh_area', 0), '%.3g' % m.get('allowed', 0), str(m.get('triangles', 0)), m.get('why', '')]) + '\n')
else:
    n_timeout = sum(1 for k, v in now.items() if v[1] == 'N' and v[4][0] == 'TIMEOUT')
    print('equal %d / %d (%.1f %%)%s, volume-only %d, different %d, fail %d, timeout %d' % (t['equal'], n, 100.0 * t['equal'] / max(n, 1), wide_text, t['volume-only'], t['different'], t['fail'], n_timeout))
for w, label in (('operands', 'apart, operands differ from OCCT'), ('occt', 'apart, OCCT fails, invalid or inconsistent')):
    print('  %s: %d (%s)' % (label, sum(tally[w].values()), ', '.join('%s %d' % (c, tally[w][c]) for c in CATS)))
measured = operand_volumes(run)
apart, unadmitted = [], set()
for key, (vo, leak) in sorted(measured.items()):
    vc, bc = occt_vol.get(key, occt_op.get(key, (float('nan'), 0.0))[0]), occt_op.get(key, (0.0, 0.0))[1]
    if abs(vo - vc) > max(1e-6 * abs(vc), bc):
        admitted = abs(vo - vc) <= max(1e-6 * abs(vc), bc) + leak
        apart.append((spec.get(key, key[1] + ' ' + key[2]), abs(vo - vc) / max(abs(vc), 1e-300), vo, vc, leak, 'yes' if admitted else 'no', audit.get(key, '-'), key[1]))
        if not admitted:
            unadmitted.add(key[:2])
if measured:
    parts = by_part(apart, 'operand_volumes.tsv', 'relative difference\tours\tOCCT\tour closure error\tadmits it\tstepfix\tcase')
    print('  operands as measured here: %d parts (%d of %d operands) differ from OCCT\'s volume by over 1e-6 or the band, %d parts beyond our closure error, read by %d counted booleans (operand_volumes.tsv)' % (
        len(parts), len(apart), len(measured), sum(1 for v in parts.values() if any(x[4] == 'no' for x in v)), sum(1 for k, v in now.items() if v[1] == 'N' and k[:2] in unadmitted)))
bad_rows = [k for k in now if k[:2] in occt_bad]
by_identity = collections.Counter(b for k in bad_rows for b in occt_bad.get(k[:2], []))
if by_identity:
    print('    OCCT inconsistent (%d rows across %d cases break a volume identity), booleans by identity broken: ' % (len(bad_rows), len({k[:2] for k in bad_rows})) + ', '.join('%s %d' % x for x in by_identity.most_common()))
speed_pairs = []
for k, (cat, where, c, why, r, _, _) in now.items():
    o = ref.get(k)
    if r[0] == 'ok' and o and o[0] == 'ok' and len(o) >= 11:
        bs, os_ = num(r[2]), num(o[10])
        if bs == bs and os_ == os_ and bs > 0 and os_ > 0:
            speed_pairs.append((bs, os_))
if speed_pairs:
    import math as _m
    gm_u = 1000.0 * _m.exp(sum(_m.log(max(x, 1e-6)) for x, _ in speed_pairs) / len(speed_pairs))
    gm_o = 1000.0 * _m.exp(sum(_m.log(max(y, 1e-6)) for _, y in speed_pairs) / len(speed_pairs))
    sum_u, sum_o = sum(x for x, _ in speed_pairs), sum(y for _, y in speed_pairs)
    print('  speed against OCCT on %d common ok booleans: geomean %.3f ms vs OCCT %.3f ms (%.2fx), bool sum %.2f s vs OCCT %.2f s (%.2fx)' % (
        len(speed_pairs), gm_u, gm_o, gm_o / max(gm_u, 1e-9), sum_u, sum_o, sum_o / max(sum_u, 1e-9)))
unmeasured = sum(1 for v in now.values() if v[3] == 'unmeasured')
if unmeasured:
    print('  operands unmeasured (counted): %d booleans' % unmeasured)
print('  per family%s: ' % (' (by counts)' if geo else '') + '; '.join('%s %d/%d' % (f, c['equal'], sum(c.values())) for f, c in sorted(fam.items())))
print('failure classes:')
for c, k in classes.most_common(15):
    print('  %4d  %s' % (k, c.strip()))
if len(classes) > 15:
    print('  %4d  (%d more classes)' % (sum(classes.values()) - sum(k for _, k in classes.most_common(15)), len(classes) - 15))
print('volume-only and different, by what is wrong:')
for c, k in reasons.most_common(10):
    print('  %4d  %s' % (k, c))
with open(run + '/judged.tsv', 'w') as f:
    for k, (cat, where, c, why, r, smv, smo) in sorted(now.items()):
        f.write('\t'.join(list(k) + [family.get(k[:2], '?'), cat, where, c, why, smv, smo] + ([geometry(k) or 'equal', geo.get(k, {}).get('draws', '-')] if geo else [])) + '\n')
if sm:
    with_sm = {k: v for k, v in now.items() if v[5] != '-'}
    t = collections.Counter(v[5] for v in with_sm.values())
    print('SMLib as second oracle on %d of these booleans: %s' % (len(with_sm), ', '.join('%s %d' % x for x in t.most_common())))
    split = [k for k, v in sorted(with_sm.items()) if v[5] in ('disagrees', 'OCCT fails')]
    side = collections.Counter(('OCCT' if now[k][0] in ('equal', 'volume-only') and now[k][1] != 'occt' else 'SMLib' if now[k][6] in ('equal', 'volume-only') else
                                'neither' if now[k][0] != 'fail' else 'no result') for k in split)
    print('  where OCCT and SMLib disagree or OCCT has no result (%d): ours with %s' % (len(split), ', '.join('%s %d' % x for x in side.most_common()) or '-'))
    both = [v for v in with_sm.values() if v[5] in ('agrees', 'agrees in volume') and v[1] == 'N']
    print('  where both oracles agree (%d counted): %s' % (len(both), ', '.join('%s %d' % (c, sum(1 for v in both if v[0] == c)) for c in CATS)))
    with open(run + '/oracles.tsv', 'w') as f:
        f.write('#suite\tcase\top\tours\tours against SMLib\tOCCT faces edges vertices valid volume\tSMLib faces edges vertices valid volume\tours faces edges vertices volume\n')
        for k in split:
            o, r = ref.get(k, ['-'] * 6), now[k][4]
            f.write('\t'.join(list(k) + [now[k][0], now[k][6], ' '.join(o[1:6]), ' '.join(sm[k][1:6]), ' '.join(r[3:6] + [r[8]])]) + '\n')
if '--prev' in opt:
    before = judge(opt['--prev'])
    common = [k for k in now if k in before]
    moves = collections.Counter((before[k][0], now[k][0]) for k in common if before[k][0] != now[k][0])
    tb = collections.Counter(before[k][0] for k in common if before[k][1] == 'N' and now[k][1] == 'N')
    tn = collections.Counter(now[k][0] for k in common if before[k][1] == 'N' and now[k][1] == 'N')
    print('change against %s on %d common booleans: %s' % (opt['--prev'], len(common), ', '.join('%s %+d' % (c, tn[c] - tb[c]) for c in CATS)))
    for (a, b), k in moves.most_common():
        print('  %4d  %s -> %s' % (k, a, b))
    changed = collections.defaultdict(list)
    for k in common:
        a, b = before[k], now[k]
        if a[0] != b[0] or (a[0] != 'fail' and (a[4][3:6] != b[4][3:6] or abs(num(a[4][8]) - num(b[4][8])) > 1e-6 * abs(num(b[4][8])))):
            changed[k[:2]].append('%s %s->%s' % (k[2], a[0], b[0]))
    with open(run + '/changed.tsv', 'w') as f:
        for k, v in sorted(changed.items()):
            f.write('\t'.join(list(k) + ['; '.join(sorted(v))]) + '\n')
    print('  %d cases changed (changed.tsv)' % len(changed))
    was, moved = operand_volumes(opt['--prev']), []
    for key, (vo, leak) in sorted(measured.items()):
        vb, vc = was.get(key, (vo, 0.0))[0], occt_vol.get(key, occt_op.get(key, (float('nan'), 0.0))[0])
        if abs(vo - vb) > 1e-9 * abs(vo):
            moved.append((spec.get(key, key[1] + ' ' + key[2]), abs(vo - vb) / abs(vo), vb, vo, vc, leak, 'closer' if abs(vo - vc) < abs(vb - vc) else 'further', key[1]))
    parts = by_part(moved, 'operands_moved.tsv', 'relative move\tbefore\tnow\tOCCT\tour closure error\tto OCCT\tcase')
    print('  operand volumes moved over 1e-9 on %d parts (%d operands), %d parts further from OCCT (operands_moved.tsv)' % (
        len(parts), len(moved), sum(1 for v in parts.values() if max(v)[5] == 'further')))
