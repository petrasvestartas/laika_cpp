import json
import math
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def occt_dump(clone, case, out):
    import importlib.util
    from OCP.BRep import BRep_Tool
    from OCP.BRepAdaptor import BRepAdaptor_Curve
    from OCP.BRepCheck import BRepCheck_Analyzer
    from OCP.BRepGProp import BRepGProp
    from OCP.BRepMesh import BRepMesh_IncrementalMesh
    from OCP.Bnd import Bnd_Box
    from OCP.BRepBndLib import BRepBndLib
    from OCP.GProp import GProp_GProps
    from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_REVERSED, TopAbs_SOLID, TopAbs_VERTEX
    from OCP.TopExp import TopExp, TopExp_Explorer
    from OCP.TopLoc import TopLoc_Location
    from OCP.TopoDS import TopoDS
    from OCP.collections import IndexedMap_TopoDS_Shape_TopTools_ShapeMapHasher as ShapeMap

    kdir = os.path.join(clone, 'kernels', 'occt')
    sys.path.insert(0, kdir)
    cat, name = case.split('/')
    spec = importlib.util.spec_from_file_location('c', os.path.join(kdir, 'cases', cat, name.replace('-', '_') + '.py'))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    shape = mod.build()

    def mapped(t):
        m = ShapeMap()
        TopExp.MapShapes_s(shape, t, m)
        return [m.FindKey(i) for i in range(1, m.Extent() + 1)]

    box = Bnd_Box()
    BRepBndLib.Add_s(shape, box)
    lo, hi = box.CornerMin(), box.CornerMax()
    BRepMesh_IncrementalMesh(shape, 2e-3 * lo.Distance(hi), False, 0.2, True)
    faces = []
    for f in mapped(TopAbs_FACE):
        face = TopoDS.Face(f)
        loc = TopLoc_Location()
        t = BRep_Tool.Triangulation_s(face, loc)
        if t is None:
            faces.append({'bad': 1, 'edges': []})
            continue
        tr = loc.Transformation()
        pos = []
        for i in range(1, t.NbNodes() + 1):
            p = t.Node(i).Transformed(tr)
            pos += [p.X(), p.Y(), p.Z()]
        idx = []
        for i in range(1, t.NbTriangles() + 1):
            a, b, c = t.Triangle(i).Get()
            if face.Orientation() == TopAbs_REVERSED:
                b, c = c, b
            idx += [a - 1, b - 1, c - 1]
        faces.append({'pos': pos, 'idx': idx})
    edges = []
    for e in mapped(TopAbs_EDGE):
        edge = TopoDS.Edge(e)
        if BRep_Tool.Degenerated_s(edge):
            continue
        c = BRepAdaptor_Curve(edge)
        t0, t1 = c.FirstParameter(), c.LastParameter()
        pl = []
        for i in range(65):
            p = c.Value(t0 + (t1 - t0) * i / 64)
            pl += [p.X(), p.Y(), p.Z()]
        edges.append(pl)
    verts = []
    for v in mapped(TopAbs_VERTEX):
        p = BRep_Tool.Pnt_s(TopoDS.Vertex(v))
        verts += [p.X(), p.Y(), p.Z()]
    g = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, g, 1e-9)
    ga = GProp_GProps()
    BRepGProp.SurfaceProperties_s(shape, ga, 1e-9)
    closed = len(mapped(TopAbs_SOLID)) > 0 and BRepCheck_Analyzer(shape).IsValid()
    res = {'faces': faces, 'edges': edges, 'verts': verts, 'closed': closed, 'volume': abs(g.Mass()), 'area': ga.Mass(),
           'counts': [len(faces), len(edges), len(verts) // 3]}
    json.dump(res, open(out, 'w'))


if len(sys.argv) > 1 and sys.argv[1] == '--occt-dump':
    occt_dump(*sys.argv[2:5])
    sys.exit(0)

BUILD, CLONE, TSV, OUT = [os.path.abspath(a) for a in sys.argv[1:5]]
opt = dict(zip(sys.argv[5::2], sys.argv[6::2]))
DIST, PB, SHOOT = os.environ['VIEWER_DIST'], os.environ['PANEL_PB'], HERE + '/../score/viewer_shoot.cjs'
OCCT = opt.get('--occt')
WORK = OUT + '/work'
for d in (WORK + '/geo', WORK + '/scene/pb', WORK + '/scene/scenes', WORK + '/json', WORK + '/shots'):
    os.makedirs(d, exist_ok=True)

# ── the cases ──
rows = []
with open(TSV) as f:
    head = f.readline().rstrip('\n').split('\t')
    for line in f:
        r = dict(zip(head, line.rstrip('\n').split('\t')))
        if r['as_is'] == 'wrong' or 'timeout' in r['as_is'] or '--only' in opt:
            rows.append(r)
ONLY = opt['--only'].split(',') if '--only' in opt else None
if ONLY:
    rows = sorted([r for r in rows if r['case'] in ONLY], key=lambda r: ONLY.index(r['case']))


def case_md(case):
    t = open(os.path.join(CLONE, 'cases', case + '.md')).read()
    sec, vals, title = None, {}, case
    for line in t.split('+++')[1].splitlines():
        m = re.match(r'\s*\[(\w+)\]', line)
        if m:
            sec = m.group(1)
        m = re.match(r'\s*title\s*=\s*"(.*)"', line)
        if m and sec is None:
            title = m.group(1)
        m = re.match(r'\s*value\s*=\s*([-+0-9.eE]+)', line)
        if m and sec:
            vals[sec] = float(m.group(1))
    return title, vals.get('volume'), vals.get('area')


# ── build bb_shots against the build (as build.sh does for bb_laika) ──
EXE = WORK + '/bb_shots'
if not os.path.exists(EXE) or os.path.getmtime(EXE) < max(os.path.getmtime(HERE + '/bb_shots.cpp'), os.path.getmtime(HERE + '/bb_laika.cpp')):
    src = open(HERE + '/bb_laika.cpp').read()
    hooks = [('int main(int argc, char** argv) {', 'int bb_laika_main(int argc, char** argv) {'),
             ('    if (!report.failure.empty()) g_failure = report.failure;\n',
              '    if (!report.failure.empty()) g_failure = report.failure;\n    bbs_record(a, b, int(o), r);\n'),
             ('static BRep grown(const BRep& s, double d) {\n',
              'static BRep grown(const BRep& s, double d) {\n    bbs_record(s, BRep(), 5, BRep());\n    if (g_bbs_skip_offset) return BRep();\n')]
    for a, b in hooks:
        assert src.count(a) == 1, 'bb_laika.cpp changed: hook not found: ' + a
        src = src.replace(a, b)
    open(WORK + '/bb_laika_hooked.cpp', 'w').write(src)
    cmds = subprocess.run(['ninja', '-t', 'commands', 'point_minitest'], cwd=BUILD, capture_output=True, text=True, check=True).stdout.splitlines()
    cc = next(c for c in cmds if 'brep_boolean.cpp.o -c' in c)
    cc = re.sub(r' -MD .*', '', cc)
    cc = re.sub(r' -Winvalid-pch -include \S+', '', cc)
    cc = re.sub(r'.*&& ', '', cc)
    subprocess.run('nice %s -w -I%s -c %s/bb_shots.cpp -o %s.o' % (cc, WORK, HERE, EXE), shell=True, cwd=BUILD, check=True)
    link = re.sub(r'^: && ', '', cmds[-1])
    link = re.sub(r' && :$', '', link)
    args = []
    for w in link.split():
        if w.startswith('CMakeFiles/point_minitest.dir/') or w == 'point_minitest':
            continue
        args += ['-o', EXE, EXE + '.o'] if w == '-o' else [w]
    subprocess.run(['nice'] + args, cwd=BUILD, check=True)
    os.remove(EXE + '.o')

# ── geometry of every case: ours, and OCCT's result ──
for r in rows:
    case = r['case']
    n = case.replace('/', '__')
    g = '%s/geo/%s.json' % (WORK, n)
    if not os.path.exists(g):
        skip = ['--skip-offset'] if 'timeout' in r['as_is'] else []
        p = subprocess.run(['timeout', '120', 'prlimit', '--as=6000000000', EXE, case, g] + skip, capture_output=True, text=True)
        if p.returncode or not os.path.exists(g):
            json.dump({'case': case, 'inputs': [], 'result': None, 'error': 'bb_shots exit %d %s' % (p.returncode, p.stderr[-200:])}, open(g, 'w'))
        print('geometry', case, p.returncode, file=sys.stderr)
    o = '%s/geo/%s.occt.json' % (WORK, n)
    if OCCT and not os.path.exists(o):
        p = subprocess.run(['timeout', '120', OCCT, '-I', os.path.abspath(__file__), '--occt-dump', CLONE, case, o], capture_output=True, text=True)
        if p.returncode:
            json.dump({'error': 'occt exit %d %s' % (p.returncode, p.stderr[-200:])}, open(o, 'w'))

# ── rank: relative volume error of a closed result, then no closed result ──
info = []
for r in rows:
    case = r['case']
    n = case.replace('/', '__')
    geo = json.load(open('%s/geo/%s.json' % (WORK, n)))
    title, vexp, aexp = case_md(case)
    res = geo.get('result')
    closed = bool(res and res.get('closed'))
    vol = res.get('volume') if closed else None
    area = res.get('area') if closed else None
    if r.get('vol') and r.get('area'):  # the harness measured the result (from its STEP): its numbers
        vol, area = float(r['vol']), float(r['area'])
    none = 'timeout' if 'timeout' in r['as_is'] else 'not closed'
    err = abs(vol - vexp) / abs(vexp) if vol is not None and vexp else None
    info.append(dict(none=none, case=case, n=n, row=r, geo=geo, title=title, vexp=vexp, aexp=aexp, vol=vol, area=area, err=err))
if not ONLY:
    info.sort(key=lambda i: (i['err'] is None, -(i['err'] or 0), 'timeout' in i['row']['as_is'], i['case']))

# ── scenes ──
BLUE, TAN, GREY, BLACK, RED = [0.55, 0.70, 0.90], [0.91, 0.79, 0.66], [0.79, 0.83, 0.87], [0.07, 0.07, 0.07], [0.88, 0.06, 0.12]
R = 10.0  # every panel is scaled to this radius


def frame(shapes):
    # the score pictures' camera, (1, -1.25, 0.9) about the panel's centre, z up, as a map into the viewer's front view
    lo, hi = [1e300] * 3, [-1e300] * 3
    for s in shapes:
        for arr in [f['pos'] for f in s['faces'] if 'pos' in f] + s['edges'] + [s['verts']]:
            for i in range(0, len(arr) - 2, 3):
                for k in range(3):
                    lo[k], hi[k] = min(lo[k], arr[i + k]), max(hi[k], arr[i + k])
    if lo[0] > hi[0]:
        lo, hi = [0] * 3, [1] * 3
    c = [(a + b) / 2 for a, b in zip(lo, hi)]
    k = R / max(math.dist(lo, hi) / 2, 1e-300)
    nrm = lambda v: [x / math.sqrt(sum(y * y for y in v)) for x in v]
    f = nrm([1.0, -1.25, 0.9])
    x = nrm([-f[1], f[0], 0.0])
    y = [f[1] * x[2] - f[2] * x[1], f[2] * x[0] - f[0] * x[2], f[0] * x[1] - f[1] * x[0]]
    dot = lambda a, b: sum(p * q for p, q in zip(a, b))

    def to(p, o):
        d = [p[0] - c[0], p[1] - c[1], p[2] - c[2]]
        return [round(k * dot(d, x) + o[0], 6), round(-k * dot(d, f), 6), round(k * dot(d, y) + o[1], 6)]
    return to


def fmt(v):
    return 'n/a' if v is None else '%.6g' % v


def build_scene(i):
    n, geo = i['n'], i['geo']
    out = {'name': n, 'meshes': [], 'lines': [], 'points': []}
    texts = []

    def text(t, at, h, color=None):
        t = t.replace('−', '-').replace('∩', 'n').replace('∪', 'u')
        texts.append(dict(text=t, at=at, right=[1, 0, 0], up=[0, 0, 1], height=h, plate=False, **({'color': color} if color else {})))

    def draw(shapes, colors, o, tag):
        if not shapes:
            return
        to = frame(shapes)
        flat = lambda a: [v for j in range(0, len(a) - 2, 3) for v in to(a[j:j + 3], o)]
        for s, col in zip(shapes, colors):
            for fi, fc in enumerate(s['faces']):
                if fc.get('bad'):
                    for e in fc['edges']:
                        out['lines'].append(dict(name='%s face %d does not mesh' % (tag, fi), pts=flat(e), color=RED, width=4))
                elif fc.get('idx'):
                    out['meshes'].append(dict(name='%s face %d' % (tag, fi), pos=flat(fc['pos']), idx=fc['idx'], color=col))
            for e in s['edges']:
                out['lines'].append(dict(name=tag + ' edge', pts=flat(e), color=BLACK, width=1.5))
            for j in range(0, len(s['verts']) - 2, 3):
                out['points'].append(dict(name=tag + ' vertex', p=to(s['verts'][j:j + 3], o), color=RED, width=6))

    cw, ch = 2.6 * R, 2.25 * R
    inputs, res = geo.get('inputs') or [], geo.get('result')
    occt = None
    if OCCT:
        p = '%s/geo/%s.occt.json' % (WORK, n)
        occt = json.load(open(p)) if os.path.exists(p) else {'error': 'no OCCT run'}
    gray, red = [60, 60, 60, 255], [224, 16, 31, 255]
    # row 1: laika_cpp, inputs | result
    draw(inputs, [BLUE if j == 0 else TAN if j % 2 else [0.72, 0.86, 0.66] for j in range(len(inputs))], (0, 0), 'input')
    draw([res] if res else [], [GREY], (cw, 0), 'laika_cpp result')
    text('inputs (A blue, B tan)' if len(inputs) == 2 else 'input' if len(inputs) == 1 else '%d inputs' % len(inputs), [-R, 0, 1.15 * R], 0.07 * R)
    op = geo.get('operation') or ''
    text('laika_cpp: %s' % (op or 'result'), [cw - R, 0, 1.15 * R], 0.07 * R)
    if not res:
        text('no result: ' + ('offset not run (timed out over 60 s)' if geo.get('skipped') else (geo.get('error') or geo.get('declined') or 'empty'))[:60],
             [cw - R, 0, 0], 0.06 * R, red)
    elif not res.get('closed'):
        nb = sum(1 for f in res['faces'] if f.get('bad'))
        text('not closed; %d faces, %d do not mesh (red)' % (len(res['faces']), nb), [cw - R, 0, -1.05 * R], 0.055 * R, red)
    y = -1.25 * R
    if occt is not None:
        oz = -ch
        text('OCCT (reference)', [-R, 0, oz + 0.3 * R], 0.07 * R)
        if occt.get('error'):
            text('OCCT: ' + occt['error'][:60], [-R, 0, oz], 0.055 * R, red)
        else:
            text('volume %s, area %s' % (fmt(occt.get('volume')), fmt(occt.get('area'))), [-R, 0, oz + 0.1 * R], 0.055 * R, gray)
            draw([occt], [GREY], (cw, oz), 'OCCT result')
        y = oz - 1.15 * R
    hl = 0.065 * R
    lines = [(i['title'], 0.075 * R, None),
             ('volume ours / expected: %s / %s' % (i['none'] if i['vol'] is None else fmt(i['vol']), fmt(i['vexp'])), hl, red),
             ('area ours / expected: %s / %s' % (i['none'] if i['area'] is None else fmt(i['area']), fmt(i['aexp'])), hl, red)]
    why = i['row'].get('why', '')
    while why:
        lines.append((why[:80], 0.05 * R, gray))
        why = why[80:]
    for k, (t, h, c) in enumerate(lines):
        text(t, [-R, 0, y - k * 0.11 * R], h, c)
    j = '%s/json/%s.json' % (WORK, n)
    json.dump(out, open(j, 'w'))
    subprocess.run([PB, j, '%s/scene/pb/%s.pb' % (WORK, n)], check=True)
    yml = ['name: %s' % json.dumps(n), 'grid: false', 'view: front', 'items:', '  - file: "pb/%s.pb"' % n, '    name: %s' % json.dumps(n), '    at: [0, 0, 0]', 'texts:']
    yml += ['  - ' + json.dumps(t, ensure_ascii=False) for t in texts]
    open('%s/scene/scenes/%s.yaml' % (WORK, n), 'w').write('\n'.join(yml) + '\n')
    return [n, 760, 980 if OCCT else 700]


def shoot(jobs):
    if not jobs:
        return
    p = subprocess.run(['timeout', '900', 'node', SHOOT, DIST, WORK + '/scene', WORK + '/shots', json.dumps(jobs)], capture_output=True, text=True)
    sys.stderr.write(p.stdout[-1500:] + p.stderr[-1500:])


jobs = [build_scene(i) for i in info]
for j in jobs:
    if os.path.exists('%s/shots/%s.png' % (WORK, j[0])):
        os.remove('%s/shots/%s.png' % (WORK, j[0]))
shoot(jobs)
missing = [j for j in jobs if not os.path.exists('%s/shots/%s.png' % (WORK, j[0]))]
for j in missing:  # one retry each, alone
    shoot([j])
failed = [j[0] for j in jobs if not os.path.exists('%s/shots/%s.png' % (WORK, j[0]))]

# ── outputs ──
for f in os.listdir(OUT):
    if f.endswith('.png'):
        os.remove(os.path.join(OUT, f))
md = ['# brep-bench cases' + ('' if ONLY else ' laika_cpp gets wrong, worst first'), '',
      ('In the order given. ' if ONLY else 'Ranked by relative volume error of a closed result, then the cases with no closed result. ') + 'Left the inputs, right '
      'the result bop returned (red outlines: faces that do not mesh)%s.' % (', below OCCT\'s result' if OCCT else ''), '',
      '| rank | case | volume ours / expected | area ours / expected | status |', '|---|---|---|---|---|']
pngs = []
for k, i in enumerate(info, 1):
    name = '%02d_%s.png' % (k, i['n'])
    src = '%s/shots/%s.png' % (WORK, i['n'])
    if os.path.exists(src):
        shutil.copy(src, os.path.join(OUT, name))
        pngs.append(os.path.join(OUT, name))
    v = i['none'] if i['vol'] is None else fmt(i['vol'])
    a = i['none'] if i['area'] is None else fmt(i['area'])
    md.append('| %d | [%s](%s) | %s / %s | %s / %s | %s |' % (k, i['case'], name, v, fmt(i['vexp']), a, fmt(i['aexp']),
                                                         (i['row']['as_is'] + ': ' + i['row'].get('why', '') if i['row'].get('why') else i['row']['as_is']).replace('|', '/')))
if failed:
    md += ['', 'Not shot by the viewer: ' + ', '.join(failed)]
open(OUT + '/index.md', 'w').write('\n'.join(md) + '\n')
try:
    from PIL import Image
    ims = [Image.open(p) for p in pngs[:9]]
    if ims:
        w, h = max(im.width for im in ims) // 2, max(im.height for im in ims) // 2
        sheet = Image.new('RGB', (3 * w, ((len(ims) + 2) // 3) * h), 'white')
        for k, im in enumerate(ims):
            sheet.paste(im.convert('RGB').resize((w, h)), ((k % 3) * w, (k // 3) * h))
        sheet.save(OUT + '/contact_sheet.png')
except ImportError:
    print('no PIL: no contact sheet', file=sys.stderr)
print('\n'.join(md))
