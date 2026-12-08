# laika_cpp on brep-bench

Counts are pass / built / refused / wrong / crashed / timeout / missing. OCCT and SMLib from the board (board.json); ours from harness/run.py:
laika_cpp refuses a result bop marks with Report::failure, as-is writes it as the answer.

| cases | n | laika_cpp | laika_cpp as-is | OCCT | SMLib |
|---|---|---|---|---|---|
| all cases | 581 | 325 / 1 / 255 / 0 / 0 / 0 / 0 | 325 / 1 / 255 / 0 / 0 / 0 / 0 | 465 / 0 / 72 / 36 / 6 / 2 / 0 | 86 / 0 / 2 / 18 / 0 / 0 / 475 |
| boolean-tagged | 199 | 145 / 1 / 53 / 0 / 0 / 0 / 0 | 145 / 1 / 53 / 0 / 0 / 0 / 0 | 165 / 0 / 29 / 4 / 1 / 0 / 0 | 44 / 0 / 1 / 13 / 0 / 0 / 141 |
| boolean/ category | 34 | 34 / 0 / 0 / 0 / 0 / 0 / 0 | 34 / 0 / 0 / 0 / 0 / 0 / 0 | 34 / 0 / 0 / 0 / 0 / 0 / 0 | 28 / 0 / 0 / 1 / 0 / 0 / 5 |
| cases built | 414 | 325 / 1 / 88 / 0 / 0 / 0 / 0 | 325 / 1 / 88 / 0 / 0 / 0 / 0 | 362 / 0 / 24 / 25 / 1 / 2 / 0 | 85 / 0 / 2 / 17 / 0 / 0 / 310 |
| cases built, the first runner's | 228 | 217 / 1 / 10 / 0 / 0 / 0 / 0 | 217 / 1 / 10 / 0 / 0 / 0 / 0 | 205 / 0 / 10 / 11 / 1 / 1 / 0 | 78 / 0 / 1 / 17 / 0 / 0 / 132 |

## Wrong and crashed

| case | ours | as-is | OCCT | SMLib | volume (ours / expected) | area (ours / expected) | why | our s | OCCT s |
|---|---|---|---|---|---|---|---|---|---|

## Cases built

| case | ours | as-is | OCCT | SMLib | our s | OCCT s | why |
|---|---|---|---|---|---|---|---|
| boolean/boss-on-a-lobe-of-the-same-radius | pass | pass | pass | missing | 0.0041718 | 0.0126789 |  |
| boolean/box-minus-through-cylinder | pass | pass | pass | pass | 0.00165864 | 0.00504801 |  |
| boolean/boxes-common | pass | pass | pass | pass | 0.00139045 | 0.00555102 |  |
| boolean/boxes-cut | pass | pass | pass | pass | 0.00153338 | 0.00580142 |  |
| boolean/boxes-sharing-a-face | pass | pass | pass | pass | 0.00159726 | 0.0050542 |  |
| boolean/boxes-sharing-part-of-a-face | pass | pass | pass | pass | 0.00158878 | 0.00561552 |  |
| boolean/boxes-union | pass | pass | pass | pass | 0.00184263 | 0.00678749 |  |
| boolean/chain-of-three-balls | pass | pass | pass | missing | 0.0095317 | 0.014687 |  |
| boolean/chain-of-three-balls-halved | pass | pass | pass | missing | 0.0132922 | 0.0196206 |  |
| boolean/countersink-undercutting-a-counterbore | pass | pass | pass | missing | 0.0195719 | 0.020699 |  |
| boolean/cross-drilled-cube | pass | pass | pass | pass | 0.347451 | 0.27491 |  |
| boolean/drilled-plate | pass | pass | pass | pass | 0.0129713 | 0.0249563 |  |
| boolean/elbow-tighter-than-its-tube | pass | pass | pass | missing | 0.0293368 | 0.0324203 |  |
| boolean/golf-ball | pass | pass | pass | pass | 1.30767 | 1.02902 |  |
| boolean/half-cylinder-boss-tangent | pass | pass | pass | pass | 0.00385745 | 0.00711793 |  |
| boolean/half-torus | pass | pass | pass | pass | 0.00304051 | 0.00424222 |  |
| boolean/hemisphere | pass | pass | pass | pass | 0.00093839 | 0.00372374 |  |
| boolean/indexed-pattern | pass | pass | pass | pass | 0.0137869 | 0.0152912 |  |
| boolean/linked-tori | pass | pass | pass | pass | 0.0317442 | 0.00710901 |  |
| boolean/napkin-ring | pass | pass | pass | pass | 0.0015768 | 0.00440614 |  |
| boolean/nested-shells | pass | pass | pass | wrong | 0.00921448 | 0.00547712 |  |
| boolean/offset-hole-sphere | pass | pass | pass | pass | 0.00818092 | 0.0232847 |  |
| boolean/reuleaux-tetrahedron | pass | pass | pass | pass | 0.0338723 | 0.0305482 |  |
| boolean/ring-of-balls | pass | pass | pass | pass | 0.071191 | 0.0689591 |  |
| boolean/sphere-lens | pass | pass | pass | pass | 0.00726644 | 0.00847922 |  |
| boolean/sphere-pocket | pass | pass | pass | pass | 0.00124658 | 0.0047357 |  |
| boolean/spheres-union | pass | pass | pass | pass | 0.00750148 | 0.00936849 |  |
| boolean/steinmetz-common | pass | pass | pass | pass | 0.00673736 | 0.00823576 |  |
| boolean/steinmetz-union | pass | pass | pass | pass | 0.00612376 | 0.0092946 |  |
| boolean/stepped-shaft | pass | pass | pass | pass | 0.00338326 | 0.00409837 |  |
| boolean/tori-common | pass | pass | pass | pass | 0.0301391 | 0.01072 |  |
| boolean/tube | pass | pass | pass | pass | 0.00236515 | 0.00462837 |  |
| boolean/tube-flush-ends | pass | pass | pass | pass | 0.00301846 | 0.00441868 |  |
| boolean/unequal-lens-aslant | pass | pass | pass | pass | 0.0071979 | 0.0127654 |  |
| chamfer/ball-in-conical-seat-distance-1-angle-45 | pass | pass | pass | missing | 0.0290347 | 0.0123883 |  |
| chamfer/ball-in-conical-seat-distance-2-angle-30 | pass | pass | pass | missing | 0.022622 | 0.0123592 |  |
| chamfer/ball-in-conical-seat-distance-3-angle-15 | pass | pass | pass | missing | 0.0236001 | 0.0126044 |  |
| chamfer/ball-on-plate-rim-distance-1-angle-50 | pass | pass | pass | missing | 0.01348 | 0.00994395 |  |
| chamfer/ball-on-plate-rim-distance-2-angle-40 | pass | pass | pass | missing | 0.00908219 | 0.0101155 |  |
| chamfer/ball-on-plate-rim-distance-2-angle-45 | pass | pass | pass | missing | 0.0191895 | 0.0104607 |  |
| chamfer/ball-on-post-two-distances | pass | pass | pass | missing | 0.0105371 | 0.00852926 |  |
| chamfer/ball-segment-rim-chamfered-to-its-center | pass | pass | pass | missing | 0.00973085 | 0.00685233 |  |
| chamfer/ball-segment-rim-two-distances | pass | pass | pass | missing | 0.00877321 | 0.00834188 |  |
| chamfer/block-ridge | pass | pass | refused | pass | 0.00220387 | 0.00120783 |  |
| chamfer/bored-ball-rim-chamfered-through-its-bore | pass | pass | pass | missing | 0.00860926 | 0.00807815 |  |
| chamfer/bored-ball-rim-two-distances | pass | pass | pass | missing | 0.00763312 | 0.00887496 |  |
| chamfer/box-top-asymmetric | pass | pass | pass | pass | 0.00509277 | 0.00526386 |  |
| chamfer/capped-frustum-rim-distance-1-angle-45 | pass | pass | pass | missing | 0.0116895 | 0.0119 |  |
| chamfer/capped-frustum-rim-distance-1-angle-60 | pass | pass | pass | missing | 0.00998089 | 0.011999 |  |
| chamfer/capped-frustum-rim-distance-2-angle-45 | pass | pass | pass | missing | 0.0183985 | 0.0122978 |  |
| chamfer/cube-all-edges | pass | pass | pass | pass | 0.0228934 | 0.00955738 |  |
| chamfer/cube-all-edges-mitered | pass | pass | pass | pass | 0.0117283 | 0.0155859 |  |
| chamfer/cylinder-rim-to-point | pass | pass | pass | refused | 0.00556981 | 0.00328903 |  |
| chamfer/elliptic-cylinder-rim | pass | pass | pass | missing | 0.18676 | 0.0075775 |  |
| chamfer/elliptic-hole-rim | pass | pass | pass | missing | 0.214482 | 0.0351693 |  |
| chamfer/hemisphere-rim-chamfered-to-its-center | pass | pass | pass | missing | 0.0160383 | 0.00714717 |  |
| chamfer/hemisphere-rim-distance-1-angle-45 | pass | pass | pass | missing | 0.00788716 | 0.00735875 |  |
| chamfer/hemisphere-rim-distance-2-angle-45 | pass | pass | pass | missing | 0.00809047 | 0.00762259 |  |
| chamfer/hemisphere-rim-two-distances | pass | pass | pass | missing | 0.0103902 | 0.00839367 |  |
| chamfer/hole-through-post-at-plate-edge | pass | pass | pass | missing | 0.110505 | 0.0104712 |  |
| chamfer/l-block-inside-consumed | pass | pass | refused | pass | 0.00205449 | 0.00463667 |  |
| chamfer/lens-rim-two-distances | pass | pass | pass | missing | 0.00802723 | 0.00861459 |  |
| chamfer/narrow-sector-rim-distance-2-angle-45 | pass | pass | pass | missing | 0.0157089 | 0.00883114 |  |
| chamfer/octahedron-all-edges | pass | pass | refused | pass | 0.0269494 | 0.00939567 |  |
| chamfer/octahedron-all-edges-mitered | pass | pass | pass | pass | 0.0190076 | 0.0371036 |  |
| chamfer/spherical-sector-rim-distance-1-angle-45 | pass | pass | pass | missing | 0.0131825 | 0.008873 |  |
| chamfer/spherical-sector-rim-distance-2-angle-60 | pass | pass | pass | missing | 0.01032 | 0.00883936 |  |
| chamfer/spherical-sector-rim-distance-3-angle-30 | pass | pass | pass | missing | 0.0137599 | 0.00876217 |  |
| chamfer/spherical-sector-rim-two-distances | pass | pass | pass | missing | 0.0122171 | 0.00936755 |  |
| chamfer/spline-boss-rim | pass | pass | pass | missing | 0.306714 | 0.00874903 |  |
| chamfer/variable-distance-edge | pass | pass | pass | missing | 0.00887358 | 0.0157021 |  |
| chamfer/variable-distance-semicircular-rim | pass | pass | refused | missing | 0.0740179 | 2.969e-06 |  |
| chamfer/wide-sector-rim-distance-1-angle-45 | pass | pass | pass | missing | 0.00953899 | 0.00895516 |  |
| chamfer/wide-sector-rim-distance-2-angle-30 | pass | pass | pass | missing | 0.0169474 | 0.00912165 |  |
| chamfer/wide-sector-rim-distance-3-angle-20 | pass | pass | pass | missing | 0.0113274 | 0.00886662 |  |
| draft/boss-on-plate | pass | pass | pass | missing | 0.00202183 | 0.00494992 |  |
| draft/box-about-its-middle | pass | pass | pass | missing | 0.000436837 | 0.00402845 |  |
| draft/box-cross-drilled | pass | pass | pass | missing | 0.00221782 | 0.00701644 |  |
| draft/box-four-sides | pass | pass | pass | missing | 0.000627578 | 0.00394484 |  |
| draft/box-one-side | pass | pass | pass | missing | 0.000646099 | 0.00349022 |  |
| draft/box-outward | pass | pass | pass | missing | 0.000637618 | 0.00397807 |  |
| draft/box-top-drafted-away | refused | refused | refused | missing | 0.000431254 | 0.0011588 | the constructor declined: A solid with faces replaced is not valid: 2 issues: LoopSelfInte |
| draft/cylinder-parted-both-ways | pass | pass | pass | missing | 0.00197959 | 0.00462477 |  |
| draft/hole-tapered | pass | pass | pass | missing | 0.00161543 | 0.00586473 |  |
| draft/l-block-sides | pass | pass | pass | missing | 0.000747461 | 0.00620016 |  |
| draft/l-block-sides-drafted-until-its-arms-close | refused | refused | pass | missing | 0.00108884 | 0.0330118 | the constructor declined: A solid with faces replaced is not valid: 2 issues: LoopSelfInte |
| draft/pocket-walls | pass | pass | pass | missing | 0.00202002 | 0.00767816 |  |
| draft/rounded-box-sides | pass | pass | pass | missing | 0.00245981 | 0.00874188 |  |
| draft/rounded-pocket-walls | pass | pass | pass | missing | 0.00485803 | 0.0148478 |  |
| draft/t-block-sides-drafted-until-its-bar-and-stem-close | refused | refused | pass | missing | 0.00254921 | 0.033912 | the constructor declined: A solid with faces replaced is not valid: 4 issues: LoopSelfInte |
| edit/block-top-moved-up | pass | pass | wrong | missing | 0.0102962 | 0.00756202 |  |
| edit/hole-widened | pass | pass | wrong | missing | 0.0103604 | 0.00738871 |  |
| edit/l-block-riser-moved | pass | pass | pass | missing | 0.00180519 | 0.00602365 |  |
| feature/hole-through-the-upper-arm | pass | pass | pass | missing | 0.00218224 | 0.00649487 |  |
| feature/pad-down-to-cylinder | pass | pass | pass | missing | 0.00864107 | 0.0084208 |  |
| feature/post-up-to-dome | pass | pass | pass | missing | 0.0152849 | 0.00971563 |  |
| feature/rib-revolved-to-a-stop | pass | pass | pass | missing | 0.0171857 | 0.0168359 |  |
| fillet/ball-and-post | pass | pass | pass | pass | 0.0277635 | 0.0100759 |  |
| fillet/bezier-dome-one-edge | refused | refused | wrong | pass | 0.109014 | 0.0477588 | the constructor declined: A rounded solid: a blend ends where its faces go on, and no othe |
| fillet/boss-s-curve | pass | pass | refused | pass | 0.0564729 | 0.00195699 |  |
| fillet/box-all-edges | pass | pass | pass | pass | 0.244457 | 0.0103737 |  |
| fillet/box-one-edge | pass | pass | pass | pass | 0.00320966 | 0.0041328 |  |
| fillet/conic-edge | pass | pass | pass | pass | 0.0121997 | 0.0199088 |  |
| fillet/cylinder-rim | pass | pass | pass | pass | 0.0244243 | 0.00356506 |  |
| fillet/cylinder-rim-to-dome | pass | pass | pass | pass | 0.0059445 | 0.00313302 |  |
| fillet/elliptic-boss-root | pass | pass | pass | missing | 0.407155 | 0.0246344 |  |
| fillet/elliptic-cylinder-rim | pass | pass | pass | missing | 0.400822 | 0.00943756 |  |
| fillet/elliptic-hole-rim | pass | pass | pass | missing | 0.441649 | 0.0368256 |  |
| fillet/elliptic-section-cylinder-rim | pass | pass | pass | missing | 0.0267778 | 0.00295742 |  |
| fillet/eye-across-a-bar | pass | pass | pass | missing | 0.0354427 | 0.0168242 |  |
| fillet/frame-rim-lobe-into-reverse-arc | pass | pass | pass | missing | 0.291747 | 0.0120868 |  |
| fillet/half-cylinder-every-edge-rounded | refused | refused | pass | missing | 0.00562023 | 0.00730635 | the constructor declined: Rounds that meet at a vertex are closed between planar faces |
| fillet/hole-waist | pass | pass | refused | pass | 0.0630795 | 0.00273299 |  |
| fillet/knife-edge | pass | pass | pass | missing | 0.00338375 | 0.00580839 |  |
| fillet/l-block-end-mixed-corner | pass | pass | pass | pass | 0.0594247 | 0.0197869 |  |
| fillet/l-block-inside-consumed | pass | pass | refused | pass | 0.00416965 | 0.00450165 |  |
| fillet/l-pocket-floor-round-as-tight-as-its-corners | pass | pass | pass | missing | 3.19527 | 0.0270322 |  |
| fillet/lobed-plate-rims | pass | pass | pass | missing | 0.877689 | 0.0173031 |  |
| fillet/nearly-flat-ridge | pass | pass | crashed | missing | 0.00373726 | 0.0944405 |  |
| fillet/notched-cube-inside-corner | pass | pass | pass | pass | 0.0378931 | 0.00915542 |  |
| fillet/nurbs-cylinder-rim | pass | pass | pass | pass | 0.451987 | 0.0237241 |  |
| fillet/octahedron-all-edges | pass | pass | pass | wrong | 0.414184 | 0.0163078 |  |
| fillet/parabolic-cylinder-rim | pass | pass | pass | missing | 0.0276536 | 0.00343648 |  |
| fillet/plate-full-round | pass | pass | refused | missing | 0.276698 | 0.00308031 |  |
| fillet/plate-rim-over-a-blended-lug | pass | pass | pass | missing | 0.352132 | 0.0211439 |  |
| fillet/pocket-floor-round-as-tight-as-its-corners | pass | pass | pass | missing | 1.57021 | 0.0141404 |  |
| fillet/rectangular-pyramid-all-edges | refused | refused | pass | wrong | 0.0205416 | 0.0138565 | the constructor declined: No ball of the radius touches every face at a rounded vertex |
| fillet/round-swallowing-a-tiny-face | refused | refused | refused | missing | 0.000717621 | 0.00722808 | the constructor declined: A blend runs off a face of its edge |
| fillet/rounded-block-top-rim | pass | pass | pass | pass | 0.170171 | 0.00874178 |  |
| fillet/slab-half-round | pass | pass | refused | pass | 0.00803935 | 0.00117749 |  |
| fillet/sliver-strip | pass | pass | pass | pass | 0.00667327 | 0.00476431 |  |
| fillet/spline-boss-rim | pass | pass | pass | missing | 0.496207 | 0.0107515 |  |
| fillet/square-boss-root-mixed-corners | pass | pass | pass | pass | 0.819069 | 0.0112314 |  |
| fillet/tee-of-two-cylinders | pass | pass | wrong | pass | 1.73418 | 0.0284055 |  |
| fillet/vane-on-a-spherical-crown | refused | refused | pass | missing | 0.086258 | 0.0476105 | the constructor declined: A rounded solid: a blend ends where its faces go on, and no othe |
| fillet/variable-radius-concave-edge | pass | pass | wrong | missing | 0.014017 | 0.0150129 |  |
| fillet/variable-radius-edge | pass | pass | wrong | pass | 0.0145837 | 0.0133773 |  |
| fillet/variable-radius-obtuse-edge | pass | pass | wrong | missing | 0.0198955 | 0.0149832 |  |
| fillet/variable-radius-semicircular-rim | pass | pass | wrong | missing | 0.14182 | 0.0171058 |  |
| fillet/variable-radius-to-a-point | pass | pass | wrong | missing | 0.0173515 | 0.0108346 |  |
| geometry/ellipsoid | pass | pass | pass | missing | 0.000377623 | 0.00289956 |  |
| geometry/ellipsoid-half | pass | pass | pass | missing | 0.00903987 | 0.0289933 |  |
| geometry/elliptic-cylinder | pass | pass | pass | missing | 0.00063436 | 0.00269779 |  |
| geometry/elliptic-hole | pass | pass | pass | missing | 0.0147793 | 0.024317 |  |
| geometry/high-degree-bezier-dome | pass | pass | pass | missing | 0.0149812 | 0.0643561 |  |
| geometry/horn-torus | pass | pass | pass | missing | 0.000114483 | 0.00218242 |  |
| geometry/hyperboloid | pass | pass | pass | missing | 0.000593626 | 0.00286963 |  |
| geometry/hyperboloid-of-two-sheets | pass | pass | pass | missing | 0.00056769 | 0.00264688 |  |
| geometry/hyperboloid-ruled | pass | pass | pass | missing | 0.00124833 | 0.00342091 |  |
| geometry/lemon | pass | pass | pass | missing | 0.00035474 | 0.0024405 |  |
| geometry/nurbs-cone | pass | pass | pass | missing | 0.00115869 | 0.00928756 |  |
| geometry/nurbs-sphere | pass | pass | pass | missing | 0.0012189 | 0.00275357 |  |
| geometry/oblate-spheroid | pass | pass | pass | missing | 0.000358876 | 0.00250483 |  |
| geometry/paraboloid | pass | pass | pass | missing | 0.000517916 | 0.00271791 |  |
| geometry/periodic-bspline-prism | pass | pass | pass | missing | 0.000423395 | 0.0027053 |  |
| geometry/periodic-bspline-ring | pass | pass | pass | missing | 0.000500656 | 0.0030111 |  |
| geometry/saddle-drum | pass | pass | pass | missing | 0.00693643 | 0.033606 |  |
| geometry/saddle-drum-bored | pass | pass | pass | missing | 0.0201934 | 0.0542482 |  |
| geometry/spindle-torus | pass | pass | pass | missing | 0.000525989 | 0.00247857 |  |
| geometry/torus-nearly-horn | pass | pass | pass | missing | 9.8267e-05 | 0.00219451 |  |
| loft/slab-pinched-on-four-guides | pass | pass | pass | missing | 0.00373853 | 0.073687 |  |
| loft/square-spire-on-four-guides | pass | pass | pass | missing | 0.00297122 | 0.0780986 |  |
| loft/square-to-octagon | pass | pass | pass | missing | 0.00114347 | 0.00509416 |  |
| loft/square-to-round | pass | pass | pass | missing | 0.00262166 | 0.00622812 |  |
| loft/square-to-round-three-times-larger | pass | pass | pass | missing | 0.00402009 | 0.00632722 |  |
| nurbs/bezier-dome | pass | pass | pass | missing | 0.000358403 | 0.0237886 |  |
| nurbs/bspline-dome | pass | pass | pass | missing | 0.000572971 | 0.0389962 |  |
| nurbs/cuspidal-patch-sliced-through-its-cusp | pass | pass | pass | missing | 0.00511628 | 0.0214973 |  |
| nurbs/drilled-dome | pass | pass | pass | missing | 0.0107716 | 0.0396859 |  |
| nurbs/drum-in-a-nurbs-sleeve | pass | pass | pass | missing | 0.0241395 | 0.0384842 |  |
| nurbs/flat-bspline-slabs-united | pass | pass | pass | missing | 0.0403994 | 0.0365284 |  |
| nurbs/folded-patch-notched-at-its-rim | pass | pass | wrong | missing | 0.00547948 | 0.0198213 |  |
| nurbs/groin-vault | pass | pass | wrong | missing | 0.0199373 | 0.349754 |  |
| nurbs/lens-of-two-nurbs-balls | pass | pass | pass | missing | 0.0106164 | 0.0506965 |  |
| nurbs/patch-over-a-near-layer-pierced | pass | pass | pass | missing | 0.00913508 | 0.024921 |  |
| nurbs/pinched-patch-sliced-beside-its-pinch | pass | pass | pass | missing | 0.00647315 | 0.0286546 |  |
| nurbs/sliced-dome | pass | pass | pass | missing | 0.00968877 | 0.0459368 |  |
| nurbs/vault-tangent-plane | pass | pass | pass | missing | 0.0071873 | 0.0254365 |  |
| offset/ball-tipped-cone-shrunk-past-its-tip | refused | refused | pass | missing | 0.0835319 | 0.00243069 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/ball-tipped-cone-shrunk-twice-its-tip | refused | refused | pass | missing | 0.0831823 | 0.00231194 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/barrel-shrunk | refused | refused | pass | missing | 0.0135225 | 0.00379237 | BRep::offset declined: Inward joins require distinct two-face edges without seams or poles |
| offset/blind-bored-block-grown-past-its-bore | refused | refused | refused | missing | 0.00421141 | 0.00477787 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/box-grown | pass | pass | pass | missing | 0.0863531 | 0.0088398 |  |
| offset/box-shrunk | pass | pass | pass | missing | 0.00547617 | 0.00606889 |  |
| offset/box-with-a-spheroidal-cavity-grown | refused | refused | refused | missing | 0.00635222 | 0.00306425 | BRep::offset declined: Native BRep offset requires shell selection for multiple solids or  |
| offset/box-with-a-spheroidal-cavity-shrunk | refused | refused | refused | missing | 0.00627774 | 0.00304009 | BRep::offset declined: Native BRep offset requires shell selection for multiple solids or  |
| offset/cone-grown | refused | refused | pass | missing | 0.0151128 | 0.00308874 | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| offset/cylinder-cut-at-thirty-degrees-grown | refused | refused | pass | missing | 0.136058 | 0.00788822 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/cylinder-grown | pass | pass | pass | missing | 0.0144816 | 0.00314747 |  |
| offset/drilled-plate-grown | refused | refused | pass | missing | 0.125468 | 0.0116303 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/drilled-plate-grown-by-its-hole | refused | refused | refused | missing | 0.007729 | 0.00532219 | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| offset/drilled-plate-grown-past-its-hole | refused | refused | refused | missing | 0.00407031 | 0.00564582 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/dumbbell-split | refused | refused | pass | missing | 0.0701973 | 0.0233615 | BRep::offset declined: Inward arrangement has no single section-only region with the origi |
| offset/elliptic-cylinder-grown | refused | refused | pass | missing | 0.0728122 | 0.00692282 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/elliptic-cylinder-shrunk | refused | refused | pass | missing | 0.0828967 | 0.0281483 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/elliptic-cylinder-shrunk-past-its-curvature | refused | refused | timeout | missing | 0.00407757 | 0.0404206 | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| offset/flanged-drum-shrunk | refused | refused | pass | missing | 0.0120328 | 0.011152 | BRep::offset declined: Inward construction requires one outer wire per source face; inward |
| offset/flat-elliptic-cylinder-grown | refused | refused | pass | missing | 0.0698374 | 0.0084784 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/grooved-drum-grown | refused | refused | wrong | missing | 0.129742 | 0.0132066 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/l-block-grown | refused | refused | pass | missing | 0.00684322 | 0.0135172 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/l-block-shrunk | pass | pass | pass | missing | 0.0464791 | 0.010091 |  |
| offset/napkin-ring-grown | refused | refused | pass | missing | 0.140667 | 0.00537895 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/nurbs-ball-grown | pass | pass | refused | missing | 0.0015635 | 0.00140168 |  |
| offset/oblate-spheroid-grown | refused | refused | wrong | missing | 0.0235265 | 0.00704186 | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| offset/plate-with-a-square-hole-grown | refused | refused | pass | missing | 0.00524469 | 0.0185585 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/plus-shaped-plate-grown | refused | refused | pass | missing | 0.00991004 | 0.0251785 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/plus-shaped-plate-shrunk | pass | pass | pass | missing | 0.108489 | 0.0208589 |  |
| offset/recessed-plate-grown-past-its-recess | refused | refused | pass | missing | 0.00687225 | 0.0213499 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/slant-cut-cylinder-grown | refused | refused | pass | missing | 0.15018 | 0.00825333 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-a-half | refused | refused | pass | missing | 0.142197 | 0.00837964 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-four | refused | refused | pass | missing | 0.146336 | 0.00849262 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-one-and-a-half | refused | refused | pass | missing | 0.141097 | 0.00825734 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-two | refused | refused | pass | missing | 0.148182 | 0.00826372 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-past-its-ellipse-curvature | refused | refused | pass | missing | 0.147167 | 0.00837198 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/square-pocketed-block-grown | refused | refused | pass | missing | 0.00843921 | 0.0178592 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/star-prism-grown | refused | refused | pass | missing | 0.010599 | 0.0281707 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/tetrahedron-grown | pass | pass | pass | missing | 0.0433597 | 0.00756409 |  |
| offset/torus-grown-past-its-hole | refused | refused | wrong | missing | 0.000740423 | 0.00258067 | BRep::offset declined: BRep torus offset collapses or self-intersects |
| offset/torus-grown-to-its-hole | refused | refused | pass | missing | 0.00139948 | 0.0025619 | BRep::offset declined: BRep torus offset collapses or self-intersects |
| offset/torus-shrunk | pass | pass | pass | missing | 0.0023369 | 0.00283378 |  |
| offset/u-shaped-plate-grown | refused | refused | pass | missing | 0.00516492 | 0.017356 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/wide-hole-plate-grown-by-its-hole | refused | refused | refused | missing | 0.0063625 | 0.0560364 | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| parts/flange | pass | pass | pass | missing | 0.021392 | 0.0193339 |  |
| parts/pin-lug | pass | pass | pass | missing | 0.00138865 | 0.00512311 |  |
| parts/pocketed-tray | pass | pass | pass | missing | 0.0225359 | 0.0183391 |  |
| parts/shelf-bracket | pass | pass | pass | missing | 0.000744963 | 0.00402817 |  |
| parts/star-handle | pass | pass | pass | missing | 0.00475152 | 0.00798644 |  |
| parts/turned-shaft | pass | pass | pass | missing | 0.000749356 | 0.00330193 |  |
| parts/v-belt-pulley | pass | pass | pass | missing | 0.00651994 | 0.00725695 |  |
| primitives/box | pass | pass | pass | pass | 0.000235875 | 0.00277618 |  |
| primitives/cone-frustum | pass | pass | pass | pass | 0.000190292 | 0.00238028 |  |
| primitives/cylinder | pass | pass | pass | pass | 0.000189798 | 0.00242932 |  |
| primitives/extruded-l | pass | pass | pass | pass | 0.00114992 | 0.00344014 |  |
| primitives/revolved-sector | pass | pass | pass | pass | 0.00056009 | 0.00338484 |  |
| primitives/revolved-washer | pass | pass | pass | pass | 0.000483253 | 0.00297447 |  |
| primitives/sphere | pass | pass | pass | pass | 9.1306e-05 | 0.00216132 |  |
| primitives/torus | pass | pass | pass | pass | 0.000111002 | 0.00218764 |  |
| scale/ball-screwed-round-a-tight-helix-ten-times-larger | refused | refused | refused | missing | 0.000167904 | 2.147e-06 | the constructor declined: A ball screwed along a helix tighter than itself folds |
| scale/balls-united-a-million-from-the-origin | pass | pass | pass | missing | 0.00834329 | 0.0103857 |  |
| scale/balls-united-tens-of-metres-across | pass | pass | pass | missing | 0.021084 | 0.0133085 |  |
| scale/box-screwed-inside-a-rod-a-hundred-times-larger | pass | pass | pass | missing | 10.328 | 14.3255 |  |
| scale/cylinders-crossed-a-million-from-the-origin | pass | pass | pass | missing | 0.00745309 | 0.0100678 |  |
| scale/micro-cylinder-rim-rounded-unequally | pass | pass | pass | missing | 0.022127 | 0.00296859 |  |
| scale/micron-balls-united | pass | pass | pass | missing | 0.00374663 | 0.00709811 |  |
| scale/micron-cylinders-crossed | pass | pass | pass | missing | 0.00380123 | 0.00644525 |  |
| scale/villarceau-half-torus-ten-thousand-times-larger | pass | pass | pass | missing | 0.0181471 | 0.0785281 |  |
| scale/viviani-common-a-thousand-times-larger | pass | pass | pass | missing | 0.0162689 | 0.0562642 |  |
| scale/viviani-cut-a-thousand-times-larger | pass | pass | pass | missing | 0.0153868 | 0.0571421 |  |
| scale/viviani-union-a-thousand-times-larger | pass | pass | pass | missing | 0.0186486 | 0.0585783 |  |
| shell/ball-tipped-cone-hollowed-past-its-tip | refused | refused | pass | missing | 0.0804919 | 0.008915 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/ball-tipped-cone-shelled-open-past-its-tip | refused | refused | pass | missing | 0.0981557 | 0.00962604 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/bored-frustum-sealed-below-its-opening | refused | refused | pass | missing | 0.015912 | 0.011158 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/bored-frustum-sealed-below-its-opening-at-three-point-one-times-the-size | refused | refused | pass | missing | 0.0120816 | 0.0118375 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/box-five-faces-open | refused | refused | pass | missing | 0.00304895 | 0.00423516 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/box-hairline-cavity | pass | pass | pass | missing | 0.0365254 | 0.0064195 |  |
| shell/box-hollowed | pass | pass | pass | missing | 0.00658134 | 0.00690093 |  |
| shell/box-open-top | pass | pass | pass | missing | 0.0386628 | 0.00645309 |  |
| shell/box-open-top-and-bottom | pass | pass | pass | missing | 0.0450102 | 0.00626877 |  |
| shell/box-open-top-and-front | refused | refused | pass | missing | 0.00290557 | 0.00616426 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/box-open-top-outward | refused | refused | pass | missing | 0.00187704 | 0.00843791 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/box-open-top-outward-sharp | refused | refused | pass | missing | 0.00302173 | 0.00580717 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/box-paper-thin | pass | pass | pass | missing | 0.0435412 | 0.00649922 |  |
| shell/box-walls-meeting | refused | refused | wrong | missing | 0.0194641 | 0.00642162 | BRep::hollow declined: Inward section collapses between triple vertices; inward stage sync |
| shell/capsule-open-at-its-dome | refused | refused | pass | missing | 0.010426 | 0.00627213 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/capsule-open-base | refused | refused | pass | missing | 0.0112913 | 0.00533401 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/cone-open-base | refused | refused | pass | missing | 0.0276055 | 0.00431918 | BRep::hollow declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/cylinder-open-top | refused | refused | pass | missing | 0.00646381 | 0.0040167 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/cylinder-side-open | refused | refused | refused | missing | 0.00279596 | 0.000486047 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/drilled-block-open-at-its-bore | refused | refused | pass | missing | 0.0143529 | 0.00976167 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/drilled-block-open-top | refused | refused | pass | missing | 0.0176607 | 0.00958058 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/dumbbell-neck-filled | refused | refused | pass | missing | 0.106815 | 0.0200789 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/frustum-open-at-both-ends-closing-below-its-top | refused | refused | refused | missing | 0.0894148 | 0.00241654 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/frustum-sealed-below-its-opening | refused | refused | wrong | missing | 0.0842706 | 0.0037969 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/frustum-too-thick-to-hollow | refused | refused | pass | missing | 0.0847365 | 0.00326206 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/half-torus-open-ends | refused | refused | pass | missing | 0.029684 | 0.00505052 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/hemisphere-open | refused | refused | pass | missing | 0.0106249 | 0.00432928 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/hemisphere-shelled-outward-open-at-its-dome | refused | refused | pass | missing | 0.0083253 | 0.00509582 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hemisphere-shelled-outward-open-at-its-dome-by-a-half | refused | refused | pass | missing | 0.00845673 | 0.00475416 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hemisphere-shelled-outward-open-at-its-dome-by-two | refused | refused | pass | missing | 0.00638186 | 0.00481845 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hole-skin-merging-wall | refused | refused | pass | missing | 0.0146103 | 0.0106303 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/l-block-open-at-its-step-outward-sharp | refused | refused | wrong | missing | 0.00529344 | 0.00843496 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/l-block-open-at-its-step-sharp | refused | refused | wrong | missing | 0.0394091 | 0.00802488 | BRep::hollow declined: Inward arrangement has no single section-only region with the origi |
| shell/l-block-open-top | refused | refused | pass | missing | 0.041888 | 0.0101283 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/l-block-open-top-sharp | refused | refused | pass | missing | 0.0354377 | 0.0106851 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/oblate-spheroid-hollowed | refused | refused | wrong | missing | 0.0346428 | 0.00898666 | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/prolate-spheroid-hollowed | refused | refused | wrong | missing | 0.0212428 | 0.0091136 | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/sphere-hollowed | pass | pass | pass | missing | 0.011183 | 0.00235361 |  |
| shell/sphere-open-at-a-cap | refused | refused | pass | missing | 0.01192 | 0.00443512 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/sphere-opening-sealed | refused | refused | wrong | missing | 0.0170289 | 0.00433548 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/sphere-pinhole-opening | refused | refused | pass | missing | 0.0243688 | 0.00487106 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/tall-frustum-sealed-below-its-opening | refused | refused | wrong | missing | 0.0935855 | 0.00376793 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/torus-hollowed | pass | pass | pass | missing | 0.0905276 | 0.00288288 |  |
| singular/ball-cut-aslant-through-a-pole | pass | pass | pass | missing | 0.00173131 | 0.00568872 |  |
| singular/ball-dimpled-a-hair-from-its-cutters-pole | pass | pass | pass | missing | 0.0088212 | 0.0122496 |  |
| singular/ball-halved-through-its-poles | pass | pass | pass | missing | 0.00143611 | 0.00414593 |  |
| singular/balls-meeting-through-a-pole | pass | pass | pass | missing | 0.00408972 | 0.00761864 |  |
| singular/cone-cut-aslant-through-its-apex | pass | pass | pass | missing | 0.00280164 | 0.00406489 |  |
| singular/cone-halved-through-its-apex | pass | pass | pass | missing | 0.00221994 | 0.00435027 |  |
| singular/cylinder-hoof | pass | pass | pass | missing | 0.00262712 | 0.0062026 |  |
| singular/napkin-ring-poles-near-its-rims | pass | pass | pass | missing | 0.0125034 | 0.014065 |  |
| singular/napkin-ring-poles-on-its-rims | pass | pass | pass | missing | 0.00326042 | 0.0069625 |  |
| singular/saddle-drum-cut-level-through-its-saddle | pass | pass | pass | missing | 0.0209806 | 0.0462627 |  |
| singular/sectors-sharing-an-apex | pass | pass | pass | missing | 0.0177507 | 0.0312428 |  |
| singular/sectors-sharing-an-apex-ten-times-larger | pass | pass | wrong | missing | 0.0154119 | 0.0300466 |  |
| spline/peanut-prism | pass | pass | pass | missing | 0.000609433 | 0.00280768 |  |
| spline/pipe-on-planar-cubic | pass | pass | pass | missing | 0.0237921 | 0.00426112 |  |
| spline/pipe-on-twisted-cubic | pass | pass | pass | missing | 0.0273732 | 0.00464486 |  |
| spline/rational-cap | pass | pass | pass | missing | 0.000528531 | 0.00282663 |  |
| spline/rational-spheroid | pass | pass | pass | missing | 0.000351153 | 0.00287058 |  |
| spline/revolved-cubic-dome | pass | pass | pass | missing | 0.000361918 | 0.00281134 |  |
| spline/square-on-planar-cubic | pass | pass | pass | missing | 0.00761419 | 0.00481553 |  |
| sweep/circle-along-a-nearly-full-arc | pass | pass | pass | missing | 0.000911827 | 0.0031001 |  |
| sweep/circle-along-arc | pass | pass | pass | pass | 0.000906443 | 0.00306378 |  |
| sweep/duct-elbow | pass | pass | pass | pass | 0.00159327 | 0.00420713 |  |
| sweep/helical-pipe | pass | pass | pass | wrong | 0.0684514 | 0.00820942 |  |
| sweep/helical-pipe-forty-turns | pass | pass | timeout | missing | 0.920773 | 0.243249 |  |
| sweep/helical-pipe-round-ends | pass | pass | pass | wrong | 0.0762079 | 0.160461 |  |
| sweep/hollow-reducer | pass | pass | pass | pass | 0.00408461 | 0.0330274 |  |
| sweep/mitered-elbow | pass | pass | pass | pass | 0.00163726 | 0.00561627 |  |
| sweep/mitered-picture-frame | pass | pass | pass | pass | 0.00428738 | 0.0160842 |  |
| sweep/mitered-pipe-on-cube-edges | pass | pass | pass | pass | 0.00339027 | 0.0139837 |  |
| sweep/square-along-a-nearly-full-arc | pass | pass | pass | missing | 0.000974506 | 0.00410554 |  |
| sweep/twisted-duct | pass | pass | pass | pass | 0.00306402 | 0.00396642 |  |
| swept/ball-end-mill-screwed-across-ring-sector | pass | pass | pass | missing | 0.913518 | 0.409897 |  |
| swept/ball-screwed-round-a-tight-helix | refused | refused | refused | missing | 0.000146058 | 2.817e-06 | the constructor declined: A ball screwed along a helix tighter than itself folds |
| swept/ball-screwed-round-a-tight-helix-on-a-tilted-axis | refused | refused | refused | missing | 0.000153974 | 2.741e-06 | the constructor declined: A ball screwed along a helix tighter than itself folds |
| swept/ball-swung-across-its-own-center-line | pass | pass | pass | missing | 0.785311 | 0.0658313 |  |
| swept/ball-swung-groove | pass | pass | pass | missing | 0.0213705 | 0.021258 |  |
| swept/ball-thread-groove | pass | pass | pass | missing | 0.313576 | 0.578424 |  |
| swept/bar-plunged-aslant-into-plate | pass | pass | pass | missing | 0.0055497 | 0.0249119 |  |
| swept/bar-turned-facing-the-axis | pass | pass | pass | missing | 0.490888 | 0.218219 |  |
| swept/box-screwed-inside-a-rod | pass | pass | pass | missing | 2.17642 | 10.5529 |  |
| swept/box-screwed-inside-a-tilted-rod | pass | pass | pass | missing | 6.59529 | 10.5604 |  |
| swept/box-slid-along-its-face | pass | pass | pass | missing | 0.00218541 | 0.0116741 |  |
| swept/box-slid-aslant | pass | pass | pass | missing | 0.00378603 | 0.015544 |  |
| swept/coin-turned-about-a-line-through-its-rim | refused | refused | pass | missing | 0.00187594 | 0.198311 | the constructor declined: A face of the solid leads its motion in part, along a contact th |
| swept/core-drill-pushed-aslant-through-plate | pass | pass | pass | missing | 0.0384499 | 0.0151676 |  |
| swept/drill-pushed-through-plate | pass | pass | pass | missing | 0.00874695 | 0.00854244 |  |
| swept/drum-plunged-aslant-into-plate | pass | pass | pass | missing | 0.272673 | 0.134904 |  |
| swept/drum-pushed-through-plate | pass | pass | pass | missing | 0.0182193 | 0.0192043 |  |
| swept/drum-screwed-across-ring-sector | built | built | pass | missing | 0.616438 | 2.07208 |  |
| swept/drum-swung-partway-into-ring-sector | pass | pass | pass | missing | 0.0253036 | 0.016247 |  |
| swept/end-mill-slid-across-block | pass | pass | pass | missing | 0.0209714 | 0.0183667 |  |
| swept/end-mill-turned-about-a-line-through-its-end | pass | pass | pass | missing | 0.0391918 | 0.0195106 |  |
| swept/fine-thread-with-sharp-crests | pass | pass | pass | missing | 16.7428 | 12.3182 |  |
| swept/frustum-screwed-across-ring-sector | pass | pass | pass | missing | 0.913128 | 0.451115 |  |
| swept/rod-spun-about-a-line-through-it | refused | refused | refused | missing | 0.0188828 | 0.209732 | the constructor declined: A face of the solid still leads its motion in part after it is c |
| swept/rounded-block-slid-aslant | pass | pass | wrong | missing | 0.168909 | 0.0224732 |  |
| swept/short-bar-screwed-through-rod | pass | pass | pass | missing | 4.01736 | 2.0851 |  |
| swept/square-bar-on-its-edge-swung | pass | pass | pass | missing | 0.00992837 | 0.0245246 |  |
| swept/square-bar-screwed-partway-up-rod | pass | pass | pass | missing | 2.3183 | 0.592686 |  |
| swept/square-bar-screwed-through-rod | pass | pass | pass | missing | 3.14011 | 1.31124 |  |
| swept/tetrahedron-screwed | pass | pass | pass | missing | 0.495813 | 2.23203 |  |
| swept/tilted-box-pushed-aslant-through-plate | pass | pass | pass | missing | 0.00560164 | 0.020171 |  |
| swept/v-bit-engraving-stopped | pass | pass | pass | missing | 0.0174499 | 0.0220625 |  |
| swept/v-wheel-slid-across-block | pass | pass | pass | missing | 0.0505071 | 0.0180901 |  |
| tangent/ball-in-a-paraboloid-cup | pass | pass | pass | pass | 0.816902 | 0.0221898 |  |
| tangent/ball-in-band | pass | pass | pass | pass | 0.00307676 | 0.0055734 |  |
| tangent/bore-a-micron-from-the-wall | pass | pass | pass | wrong | 0.00248946 | 0.00458295 |  |
| tangent/coaxial-overlap | pass | pass | pass | pass | 0.00194146 | 0.00488888 |  |
| tangent/cone-hollowed-to-a-thousandth-wall | pass | pass | pass | missing | 0.00417466 | 0.0237213 |  |
| tangent/cone-tip-on-face | pass | pass | pass | pass | 0.00158265 | 0.00512563 |  |
| tangent/cube-turned-a-hair | pass | pass | pass | pass | 0.00400265 | 0.0114606 |  |
| tangent/cylinder-bored-to-a-ten-thousandth-wall | pass | pass | pass | missing | 0.00378499 | 0.0202371 |  |
| tangent/cylinder-bored-to-a-thirty-thousandth-wall | pass | pass | pass | missing | 0.00377399 | 0.0146716 |  |
| tangent/cylinder-bored-to-a-thousandth-wall | pass | pass | pass | missing | 0.00667707 | 0.0401356 |  |
| tangent/cylinder-inscribed-through-a-cube | pass | pass | pass | pass | 0.00862864 | 0.0096101 |  |
| tangent/grazing-cylinders | pass | pass | pass | wrong | 0.00334579 | 0.0101461 |  |
| tangent/hairline-slot | pass | pass | pass | wrong | 0.00153593 | 0.00678465 |  |
| tangent/half-balls-overlapping | pass | pass | pass | pass | 0.00349896 | 0.00720539 |  |
| tangent/half-tori-overlapping | pass | pass | pass | pass | 0.0127657 | 0.0139901 |  |
| tangent/ice-cream-cone | pass | pass | pass | pass | 0.00238747 | 0.00618242 |  |
| tangent/inscribed-ball-common | pass | pass | pass | pass | 0.0033826 | 0.0042458 |  |
| tangent/inscribed-ball-union | pass | pass | pass | pass | 0.00356046 | 0.00499528 |  |
| tangent/knife-edge-dish | pass | pass | pass | pass | 0.00311666 | 0.00440073 |  |
| tangent/midsphere-common | pass | pass | pass | pass | 0.0239535 | 0.0328268 |  |
| tangent/paraboloid-tip-a-ten-thousandth-high | pass | pass | pass | wrong | 0.00520837 | 0.0102771 |  |
| tangent/paraboloid-tip-on-face | pass | pass | pass | pass | 0.0148566 | 0.0207364 |  |
| tangent/pole-cap-a-ten-thousandth-high | pass | pass | pass | wrong | 0.000581121 | 0.00363861 |  |
| tangent/small-box-widened-a-hundredth-cut | pass | pass | pass | missing | 0.00165004 | 0.0051781 |  |
| tangent/small-cone-widened-a-hundredth-cut | pass | pass | pass | missing | 0.00450844 | 0.00671665 |  |
| tangent/small-cube-raised-a-hundredth-common | pass | pass | pass | missing | 0.00170062 | 0.00534417 |  |
| tangent/small-cube-raised-a-hundredth-cut | pass | pass | pass | missing | 0.00166055 | 0.00531081 |  |
| tangent/small-cube-raised-a-hundredth-united | pass | pass | pass | missing | 0.00131496 | 0.00641371 |  |
| tangent/small-cube-turned-about-its-edge-common | pass | pass | pass | missing | 0.00175361 | 0.00616829 |  |
| tangent/small-cylinder-raised-a-hundredth-common | pass | pass | pass | missing | 0.00182131 | 0.00394967 |  |
| tangent/small-cylinder-raised-a-hundredth-cut | pass | pass | pass | missing | 0.00183895 | 0.00398337 |  |
| tangent/small-cylinder-raised-a-hundredth-united | pass | pass | pass | missing | 0.00163058 | 0.00436574 |  |
| tangent/small-cylinder-slid-a-fiftieth-common | pass | pass | pass | missing | 0.00661578 | 0.00914203 |  |
| tangent/small-cylinder-slid-a-fiftieth-cut | pass | pass | pass | missing | 0.0105304 | 0.00900702 |  |
| tangent/small-cylinder-slid-a-fiftieth-united | pass | pass | pass | missing | 0.00751153 | 0.00970587 |  |
| tangent/small-cylinder-widened-a-hundredth-cut | pass | pass | pass | missing | 0.00903159 | 0.00548826 |  |
| tangent/tangent-tee-common | pass | pass | pass | wrong | 0.0149854 | 0.0249197 |  |
| tangent/tangent-tee-union | pass | pass | pass | refused | 0.0128589 | 0.0261593 |  |
| tangent/thin-lens | pass | pass | pass | wrong | 0.00382898 | 0.00472665 |  |
| tangent/torus-in-drum | pass | pass | pass | pass | 0.0502163 | 0.0192131 |  |
| tangent/torus-through-a-square-slab | pass | pass | pass | pass | 0.058472 | 0.0155461 |  |
| tangent/villarceau-half-torus | pass | pass | pass | wrong | 0.00799664 | 0.0331582 |  |
| tangent/viviani-common | pass | pass | pass | wrong | 0.0158592 | 0.0304648 |  |
| tangent/viviani-cut | pass | pass | pass | wrong | 0.0123317 | 0.0306036 |  |
| tangent/viviani-union | pass | pass | pass | wrong | 0.0129121 | 0.0322968 |  |
| tangent/wedge-a-millionth-steep | pass | pass | pass | wrong | 0.0011006 | 0.00502042 |  |
| thicken/cone-frustum | refused | refused | pass | missing | 0.072911 | 0.00305223 | brep_thicken::face declined: Surface offset refinement cannot meet sampled tolerance; comp |
| thicken/half-pipe-inward | pass | pass | pass | missing | 0.015499 | 0.00343346 |  |
| thicken/half-pipe-outward | pass | pass | pass | missing | 0.0184431 | 0.00346339 |  |
| thicken/hemisphere-both-sides | pass | pass | pass | missing | 0.215648 | 0.00318151 |  |
| thicken/hemisphere-to-its-center | refused | refused | wrong | missing | 0.0121483 | 0.00370866 | brep_thicken::face declined: BRep normal sweep reaches or crosses an analytic focal collap |
| thicken/parabolic-trough | pass | pass | pass | missing | 0.0933775 | 0.0040359 |  |
| thicken/plate-with-holes | pass | pass | pass | missing | 0.0239627 | 0.00410916 |  |
| thicken/rectangle | pass | pass | pass | missing | 0.00610128 | 0.00357339 |  |
| thicken/sphere-skin | refused | refused | pass | missing | 0.00201417 | 0.00280416 | brep_thicken::face declined: Face thickening requires an open face with a nondegenerate fr |
| thicken/spherical-cap | pass | pass | pass | missing | 0.215908 | 0.00269741 |  |
| thicken/torus-inner-half | pass | pass | pass | missing | 0.428964 | 0.00296444 |  |
| thicken/tube | pass | pass | pass | missing | 0.0188284 | 0.00290485 |  |
