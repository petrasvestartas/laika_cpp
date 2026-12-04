# dscmp2.py <ours> <occt>: like dscmp.py without the on-count (conventions differ), plus split edges
import sys, re, collections
def faces(f):
    d = {}
    for l in open(f):
        if l.startswith('FACE '):
            m = re.search(r'in (\d+) sc (\d+) vin (\d+)', l); d[l.split()[1]] = tuple(int(x) for x in m.groups())
    return d
def ffs(f):
    d = collections.OrderedDict(); cur = None
    for l in open(f):
        if l.startswith('FF '):
            w = l.split(); cur = (w[1], w[2]); d.setdefault(cur, [0, 0, False])
            if 'tangent' in l: d[cur][2] = True
        elif l.startswith('  CURVE') and cur:
            d[cur][0] += 1; d[cur][1] += len(re.findall(r'\[', l.split('blocks', 1)[1])) if 'blocks' in l else 0
    return d
def splits(f):
    return {l.split()[1]: int(l.split()[2]) for l in open(f) if l.startswith('SPLIT ')}
def boxes(f):
    d = {}
    for l in open(f):
        if l.startswith('FACE '):
            m = re.search(r'box \(([^)]*)\) ?\(([^)]*)\)', l); d[l.split()[1]] = [float(x) for x in (m.group(1) + ',' + m.group(2)).split(',')]
    return d
# OCCT's face names mapped onto ours by nearest box (primitive faces are numbered differently)
ba, bb = boxes(sys.argv[1]), boxes(sys.argv[2]); M = {}
for k, v in bb.items():
    c = [x for x in ba if x[0] == k[0]]
    if not c: continue
    j = min(c, key=lambda x: sum(abs(p - q) for p, q in zip(ba[x], v))); M[k] = j
if len(set(M.values())) != len(M): M = {k: k for k in bb}
a, b = faces(sys.argv[1]), {M.get(k, k): v for k, v in faces(sys.argv[2]).items()}
for k in sorted(set(a) | set(b), key=lambda x: (x[0], int(x[2:]))):
    if a.get(k) != b.get(k): print('FACE', k, 'in/sc/vin ours', a.get(k), 'occt', b.get(k))
a, b = ffs(sys.argv[1]), {(M.get(k[0], k[0]), M.get(k[1], k[1])): v for k, v in ffs(sys.argv[2]).items()}
for k in sorted(set(a) | set(b)):
    x, y = a.get(k), b.get(k)
    if (x is None and y and (y[1] or y[2])) or (y is None and x and (x[1] or x[2])) or (x and y and (x[1] != y[1] or x[2] != y[2])): print('FF', k, 'ours curves/blocks/tangent', x, 'occt', y)
a, b = splits(sys.argv[1]), splits(sys.argv[2])
for k in sorted(set(a) | set(b)):
    if a.get(k, 1) != b.get(k, 1): print('SPLIT', k, 'ours', a.get(k), 'occt', b.get(k))
