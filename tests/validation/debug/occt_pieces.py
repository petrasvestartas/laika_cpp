# occt_pieces.py <case>: per face of A and B, how many pieces OCCT keeps inside and outside the other operand
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../score'))
import occt_ref as R
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut
from OCP.TopoDS import TopoDS
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp
case = sys.argv[1]
w = next(l.rstrip('\n').split('\t') for l in open(os.environ['SCORE_DATA'] + '/cases.tsv') if l.split('\t')[1] == case)
a, b = R.build(w[6]), R.build(w[7])
def area(f):
    g = GProp_GProps(); BRepGProp.SurfaceProperties_s(f, g); return g.Mass()
def pieces(api, f):
    if api.IsDeleted(f): return []
    l = api.Modified(f)
    out = [area(x) for x in l]
    return out if out else [area(f)]
com, cab, cba = BRepAlgoAPI_Common(a, b), BRepAlgoAPI_Cut(a, b), BRepAlgoAPI_Cut(b, a)
for side, s, cut in (('A', a, cab), ('B', b, cba)):
    m = R.ShapeMap(); R.TopExp.MapShapes_s(s, R.TopAbs_FACE, m)
    for i in range(1, m.Extent() + 1):
        f = m.FindKey(i)
        pin, pout = pieces(com, f), pieces(cut, f)
        print('%s%d in %d out %d area_in %.6g area_out %.6g' % (side, i - 1, len(pin), len(pout), sum(pin), sum(pout)))
