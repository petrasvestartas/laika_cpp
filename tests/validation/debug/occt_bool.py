# occt_bool.py <case> <op>: OCCT's result: counts, volume, largest tolerances
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../score'))
import occt_ref as R
from OCP.BRep import BRep_Tool
from OCP.TopoDS import TopoDS
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Fuse, BRepAlgoAPI_Cut
case, op = sys.argv[1], sys.argv[2]
w = next(l.rstrip('\n').split('\t') for l in open(os.environ['SCORE_DATA'] + '/cases.tsv') if l.split('\t')[1] == case)
a, b = R.build(w[6]), R.build(w[7])
for nm, s in (('A', a), ('B', b)):
    print(nm, 'max edge tol %.3g' % max(BRep_Tool.Tolerance_s(TopoDS.Edge(e)) for e in R.items(s, R.TopAbs_EDGE)), 'max vertex tol %.3g' % max(BRep_Tool.Tolerance_s(TopoDS.Vertex(e)) for e in R.items(s, R.TopAbs_VERTEX)))
api = {'intersection': BRepAlgoAPI_Common, 'union': BRepAlgoAPI_Fuse, 'a-b': BRepAlgoAPI_Cut}[op](a, b)
api.SetFuzzyValue(float(w[3])) if False else None
r = api.Shape()
et = sorted((BRep_Tool.Tolerance_s(TopoDS.Edge(e)) for e in R.items(r, R.TopAbs_EDGE)), reverse=True)
vt = sorted((BRep_Tool.Tolerance_s(TopoDS.Vertex(e)) for e in R.items(r, R.TopAbs_VERTEX)), reverse=True)
print('result faces', R.count(r, R.TopAbs_FACE), 'edges', R.count(r, R.TopAbs_EDGE), 'vertices', R.count(r, R.TopAbs_VERTEX), 'volume', R.volume(r))
print('edge tols', ['%.3g' % t for t in et[:8]]); print('vertex tols', ['%.3g' % t for t in vt[:8]])
