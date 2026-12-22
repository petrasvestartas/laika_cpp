# mc.py <case> [n]: Monte Carlo volumes of A∩B, A−B, B−A from OCCT's point classifier on the operands alone (no boolean)
import sys, os, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../score'))
import occt_ref as R
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.TopAbs import TopAbs_IN, TopAbs_ON
from OCP.gp import gp_Pnt
from OCP.Bnd import Bnd_Box
from OCP.BRepBndLib import BRepBndLib
case, n = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 4000
w = next(l.rstrip('\n').split('\t') for l in open(os.environ['SCORE_DATA'] + '/cases.tsv') if l.split('\t')[1] == case)
a, b = R.build(w[6]), R.build(w[7])
bx = Bnd_Box(); BRepBndLib.Add_s(a, bx); BRepBndLib.Add_s(b, bx)
lo, hi = bx.CornerMin(), bx.CornerMax()
V = (hi.X() - lo.X()) * (hi.Y() - lo.Y()) * (hi.Z() - lo.Z())
ca, cb = BRepClass3d_SolidClassifier(a), BRepClass3d_SolidClassifier(b)
rnd = random.Random(1)
k = {'I': 0, 'D': 0, 'R': 0}
for i in range(n):
    p = gp_Pnt(rnd.uniform(lo.X(), hi.X()), rnd.uniform(lo.Y(), hi.Y()), rnd.uniform(lo.Z(), hi.Z()))
    ca.Perform(p, 1e-7); ia = ca.State() in (TopAbs_IN, TopAbs_ON)
    cb.Perform(p, 1e-7); ib = cb.State() in (TopAbs_IN, TopAbs_ON)
    if ia and ib: k['I'] += 1
    elif ia: k['D'] += 1
    elif ib: k['R'] += 1
print(case, 'n', n, ' '.join('%s %.4g ±%.2g' % (x, V * c / n, V * (c * (n - c)) ** 0.5 / n ** 1.5) for x, c in k.items()), 'A %.6g B %.6g' % (R.volume(a), R.volume(b)))
