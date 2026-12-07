# occt_ds.py <specA> <specB> [fuzzy]: OCCT's filled BOPDS_DS, one line per face and per interference
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../score'))
import occt_ref as R
from OCP.BOPAlgo import BOPAlgo_PaveFiller
from OCP.collections import List_TopoDS_Shape as TopTools_ListOfShape
from OCP.TopAbs import TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX
from OCP.TopoDS import TopoDS
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Surface, BRepAdaptor_Curve
from OCP.Bnd import Bnd_Box
from OCP.BRepBndLib import BRepBndLib
from OCP.GeomAdaptor import GeomAdaptor_Curve
from OCP.GCPnts import GCPnts_AbscissaPoint

a, b = R.build(sys.argv[1]), R.build(sys.argv[2])
pf = BOPAlgo_PaveFiller()
l = TopTools_ListOfShape(); l.Append(a); l.Append(b)
pf.SetArguments(l)
if len(sys.argv) > 3: pf.SetFuzzyValue(float(sys.argv[3]))
pf.Perform()
ds = pf.DS()
local = {}
for side, s in enumerate((a, b)):
    for t, k in ((TopAbs_FACE, 'F'), (TopAbs_EDGE, 'E'), (TopAbs_VERTEX, 'V')):
        m = R.ShapeMap(); R.TopExp.MapShapes_s(s, t, m)
        for i in range(1, m.Extent() + 1):
            local[ds.Index(m.FindKey(i))] = 'AB'[side] + k + str(i - 1)
def nm(i): return local.get(i, 'n%d' % i)
def pt(p): return '(%.7g,%.7g,%.7g)' % (p.X(), p.Y(), p.Z())
def vp(i):
    v = TopoDS.Vertex(ds.Shape(i))
    return 'v%d' % i + pt(BRep_Tool.Pnt_s(v))[:-1] + ' tol %.3g)' % BRep_Tool.Tolerance_s(v)
KIND = {0: 'plane', 1: 'cyl', 2: 'cone', 3: 'sphere', 4: 'torus', 5: 'bezier', 6: 'bspline', 7: 'revol', 8: 'extr', 9: 'offset', 10: 'other'}
CK = {0: 'line', 1: 'circle', 2: 'ellipse', 3: 'hyperbola', 4: 'parabola', 5: 'bezier', 6: 'bspline', 7: 'offset', 8: 'other'}
for i, n in sorted(local.items()):
    if n[1] != 'F': continue
    f = TopoDS.Face(ds.Shape(i)); bx = Bnd_Box(); BRepBndLib.Add_s(f, bx)
    lo, hi = bx.CornerMin(), bx.CornerMax()
    fi = ds.FaceInfo(i)
    print('FACE', n, KIND[int(BRepAdaptor_Surface(f).GetType())], 'tol %.3g' % BRep_Tool.Tolerance_s(f), 'box', pt(lo), pt(hi), 'on', fi.PaveBlocksOn().Extent(), 'in', fi.PaveBlocksIn().Extent(), 'sc', fi.PaveBlocksSc().Extent(), 'vin', fi.VerticesIn().Extent())
for i, n in sorted(local.items()):
    if n[1] == 'E': print('EDGE', n, 'tol %.3g' % BRep_Tool.Tolerance_s(TopoDS.Edge(ds.Shape(i))))
def pbs(lst):
    out = []
    for pb in lst:
        e = pb.Edge()
        t0, t1 = pb.Pave1().Parameter(), pb.Pave2().Parameter()
        out.append('[%s %s->%s t %.6g..%.6g%s]' % (nm(pb.OriginalEdge()) if pb.HasEdge() and pb.OriginalEdge() >= 0 else 'e%d' % e, vp(pb.Pave1().Index()), vp(pb.Pave2().Index()), t0, t1, ' CB' if ds.IsCommonBlock(pb) else ''))
    return ' '.join(out)
ffs = ds.InterfFF()
for k in range(ffs.Length()):
    ff = ffs.Value(k)
    cs, ps = ff.Curves(), ff.Points()
    print('FF', nm(ff.Index1()), nm(ff.Index2()), 'tangent' if ff.TangentFaces() else '', 'curves', cs.Length(), 'points', ps.Length())
    for j in range(cs.Length()):
        c = cs.Value(j); ic = c.Curve(); g = GeomAdaptor_Curve(ic.Curve())
        t0, t1 = g.FirstParameter(), g.LastParameter()
        print('  CURVE', CK[int(g.GetType())], 'tol %.3g' % c.Tolerance(), 'range %.6g %.6g' % (t0, t1), 'ends', pt(g.Value(t0)), pt(g.Value(t1)), 'mid', pt(g.Value(0.5*(t0+t1))), 'blocks', c.PaveBlocks().Extent(), pbs(c.PaveBlocks()))
    for j in range(ps.Length()):
        print('  POINT', vp(ps.Value(j).Index()) if ps.Value(j).Index() >= 0 else '-')
for name, v in (('VV', ds.InterfVV()), ('VE', ds.InterfVE()), ('VF', ds.InterfVF()), ('EE', ds.InterfEE()), ('EF', ds.InterfEF())):
    for k in range(v.Length()):
        x = v.Value(k)
        extra = ''
        if name in ('EE', 'EF'):
            cp = x.CommonPart()
            extra = ('vertex ' if int(cp.Type()) == 7 else 'edge ') + (vp(x.IndexNew()) if x.HasIndexNew() and int(cp.Type()) == 7 else 'range ' + str(cp.Range1()))
        elif x.HasIndexNew(): extra = 'new ' + vp(x.IndexNew())
        print(name, nm(x.Index1()), nm(x.Index2()), extra)
for i, n in sorted(local.items()):
    if n[1] != 'E' or not ds.HasPaveBlocks(i): continue
    l = ds.PaveBlocks(i)
    if l.Extent() > 1 or any(ds.IsCommonBlock(pb) for pb in l): print('SPLIT', n, l.Extent(), pbs(l))
for i, n in sorted(local.items()):
    if n[1] != 'F': continue
    fi = ds.FaceInfo(i)
    if fi.PaveBlocksIn().Extent(): print('IN', n, pbs(fi.PaveBlocksIn()))
