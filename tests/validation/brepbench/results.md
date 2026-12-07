# laika_cpp on brep-bench

Counts are pass / built / refused / wrong / crashed / timeout / missing. OCCT and SMLib from the board (board.json); ours from harness/run.py:
laika_cpp refuses a result bop marks with Report::failure, as-is writes it as the answer.

| cases | n | laika_cpp | laika_cpp as-is | OCCT | SMLib |
|---|---|---|---|---|---|
| all cases | 581 | 303 / 0 / 278 / 0 / 0 / 0 / 0 | 304 / 0 / 276 / 1 / 0 / 0 / 0 | 465 / 0 / 72 / 36 / 6 / 2 / 0 | 86 / 0 / 2 / 18 / 0 / 0 / 475 |
| boolean-tagged | 199 | 131 / 0 / 68 / 0 / 0 / 0 / 0 | 132 / 0 / 66 / 1 / 0 / 0 / 0 | 165 / 0 / 29 / 4 / 1 / 0 / 0 | 44 / 0 / 1 / 13 / 0 / 0 / 141 |
| boolean/ category | 34 | 34 / 0 / 0 / 0 / 0 / 0 / 0 | 34 / 0 / 0 / 0 / 0 / 0 / 0 | 34 / 0 / 0 / 0 / 0 / 0 / 0 | 28 / 0 / 0 / 1 / 0 / 0 / 5 |
| cases built | 393 | 303 / 0 / 90 / 0 / 0 / 0 / 0 | 304 / 0 / 88 / 1 / 0 / 0 / 0 | 345 / 0 / 21 / 25 / 1 / 1 / 0 | 85 / 0 / 2 / 15 / 0 / 0 / 291 |
| cases built, the first runner's | 207 | 196 / 0 / 11 / 0 / 0 / 0 / 0 | 196 / 0 / 10 / 1 / 0 / 0 / 0 | 188 / 0 / 7 / 11 / 1 / 0 / 0 | 78 / 0 / 1 / 15 / 0 / 0 / 113 |

## Wrong and crashed

| case | ours | as-is | OCCT | SMLib | volume (ours / expected) | area (ours / expected) | why | our s | OCCT s |
|---|---|---|---|---|---|---|---|---|---|
| swept/drum-swung-partway-into-ring-sector | refused | wrong | pass | missing |  / 71.733 |  / 177.363 | bop::Report::failure: result fails the check: 2 issues: ToleranceOutOfProportion, edge 4 t | 1.44004 | 0.016247 |

## Cases built

| case | ours | as-is | OCCT | SMLib | our s | OCCT s | why |
|---|---|---|---|---|---|---|---|
| boolean/boss-on-a-lobe-of-the-same-radius | pass | pass | pass | missing | 0.0238345 | 0.0126789 |  |
| boolean/box-minus-through-cylinder | pass | pass | pass | pass | 0.00637762 | 0.00504801 |  |
| boolean/boxes-common | pass | pass | pass | pass | 0.00540039 | 0.00555102 |  |
| boolean/boxes-cut | pass | pass | pass | pass | 0.00472192 | 0.00580142 |  |
| boolean/boxes-sharing-a-face | pass | pass | pass | pass | 0.00603541 | 0.0050542 |  |
| boolean/boxes-sharing-part-of-a-face | pass | pass | pass | pass | 0.0056856 | 0.00561552 |  |
| boolean/boxes-union | pass | pass | pass | pass | 0.00868034 | 0.00678749 |  |
| boolean/chain-of-three-balls | pass | pass | pass | missing | 0.0241895 | 0.014687 |  |
| boolean/chain-of-three-balls-halved | pass | pass | pass | missing | 0.0517037 | 0.0196206 |  |
| boolean/countersink-undercutting-a-counterbore | pass | pass | pass | missing | 0.0393674 | 0.020699 |  |
| boolean/cross-drilled-cube | pass | pass | pass | pass | 1.99429 | 0.27491 |  |
| boolean/drilled-plate | pass | pass | pass | pass | 0.0734557 | 0.0249563 |  |
| boolean/elbow-tighter-than-its-tube | pass | pass | pass | missing | 0.0703227 | 0.0324203 |  |
| boolean/golf-ball | pass | pass | pass | pass | 16.3129 | 1.02902 |  |
| boolean/half-cylinder-boss-tangent | pass | pass | pass | pass | 0.0127137 | 0.00711793 |  |
| boolean/half-torus | pass | pass | pass | pass | 0.00423459 | 0.00424222 |  |
| boolean/hemisphere | pass | pass | pass | pass | 0.00419858 | 0.00372374 |  |
| boolean/indexed-pattern | pass | pass | pass | pass | 0.0430446 | 0.0152912 |  |
| boolean/linked-tori | pass | pass | pass | pass | 0.0338843 | 0.00710901 |  |
| boolean/napkin-ring | pass | pass | pass | pass | 0.00380997 | 0.00440614 |  |
| boolean/nested-shells | pass | pass | pass | wrong | 0.0549132 | 0.00547712 |  |
| boolean/offset-hole-sphere | pass | pass | pass | pass | 0.0162729 | 0.0232847 |  |
| boolean/reuleaux-tetrahedron | pass | pass | pass | pass | 0.0690311 | 0.0305482 |  |
| boolean/ring-of-balls | pass | pass | pass | pass | 0.484197 | 0.0689591 |  |
| boolean/sphere-lens | pass | pass | pass | pass | 0.0119169 | 0.00847922 |  |
| boolean/sphere-pocket | pass | pass | pass | pass | 0.00397018 | 0.0047357 |  |
| boolean/spheres-union | pass | pass | pass | pass | 0.0136012 | 0.00936849 |  |
| boolean/steinmetz-common | pass | pass | pass | pass | 0.0109713 | 0.00823576 |  |
| boolean/steinmetz-union | pass | pass | pass | pass | 0.00989134 | 0.0092946 |  |
| boolean/stepped-shaft | pass | pass | pass | pass | 0.00770216 | 0.00409837 |  |
| boolean/tori-common | pass | pass | pass | pass | 0.029766 | 0.01072 |  |
| boolean/tube | pass | pass | pass | pass | 0.00496402 | 0.00462837 |  |
| boolean/tube-flush-ends | pass | pass | pass | pass | 0.0116241 | 0.00441868 |  |
| boolean/unequal-lens-aslant | pass | pass | pass | pass | 0.00975072 | 0.0127654 |  |
| chamfer/ball-in-conical-seat-distance-1-angle-45 | pass | pass | pass | missing | 0.162161 | 0.0123883 |  |
| chamfer/ball-in-conical-seat-distance-2-angle-30 | pass | pass | pass | missing | 0.160076 | 0.0123592 |  |
| chamfer/ball-in-conical-seat-distance-3-angle-15 | pass | pass | pass | missing | 0.167188 | 0.0126044 |  |
| chamfer/ball-on-plate-rim-distance-1-angle-50 | pass | pass | pass | missing | 0.0883727 | 0.00994395 |  |
| chamfer/ball-on-plate-rim-distance-2-angle-40 | pass | pass | pass | missing | 0.0971024 | 0.0101155 |  |
| chamfer/ball-on-plate-rim-distance-2-angle-45 | pass | pass | pass | missing | 0.0894751 | 0.0104607 |  |
| chamfer/ball-on-post-two-distances | pass | pass | pass | missing | 0.0978486 | 0.00852926 |  |
| chamfer/ball-segment-rim-chamfered-to-its-center | pass | pass | pass | missing | 0.0583499 | 0.00685233 |  |
| chamfer/ball-segment-rim-two-distances | pass | pass | pass | missing | 0.0667151 | 0.00834188 |  |
| chamfer/block-ridge | pass | pass | refused | pass | 0.0262109 | 0.00120783 |  |
| chamfer/bored-ball-rim-chamfered-through-its-bore | pass | pass | pass | missing | 0.065712 | 0.00807815 |  |
| chamfer/bored-ball-rim-two-distances | pass | pass | pass | missing | 0.0840861 | 0.00887496 |  |
| chamfer/box-top-asymmetric | pass | pass | pass | pass | 0.0581299 | 0.00526386 |  |
| chamfer/capped-frustum-rim-distance-1-angle-45 | pass | pass | pass | missing | 0.104256 | 0.0119 |  |
| chamfer/capped-frustum-rim-distance-1-angle-60 | pass | pass | pass | missing | 0.0859367 | 0.011999 |  |
| chamfer/capped-frustum-rim-distance-2-angle-45 | pass | pass | pass | missing | 0.08222 | 0.0122978 |  |
| chamfer/cube-all-edges | pass | pass | pass | pass | 0.320772 | 0.00955738 |  |
| chamfer/cube-all-edges-mitered | pass | pass | pass | pass | 0.174123 | 0.0155859 |  |
| chamfer/cylinder-rim-to-point | pass | pass | pass | refused | 0.0339601 | 0.00328903 |  |
| chamfer/elliptic-cylinder-rim | pass | pass | pass | missing | 0.562436 | 0.0075775 |  |
| chamfer/elliptic-hole-rim | pass | pass | pass | missing | 0.628488 | 0.0351693 |  |
| chamfer/hemisphere-rim-chamfered-to-its-center | pass | pass | pass | missing | 0.0481775 | 0.00714717 |  |
| chamfer/hemisphere-rim-distance-1-angle-45 | pass | pass | pass | missing | 0.056661 | 0.00735875 |  |
| chamfer/hemisphere-rim-distance-2-angle-45 | pass | pass | pass | missing | 0.0274817 | 0.00762259 |  |
| chamfer/hemisphere-rim-two-distances | pass | pass | pass | missing | 0.0432801 | 0.00839367 |  |
| chamfer/hole-through-post-at-plate-edge | pass | pass | pass | missing | 0.560693 | 0.0104712 |  |
| chamfer/l-block-inside-consumed | pass | pass | refused | pass | 0.0248245 | 0.00463667 |  |
| chamfer/lens-rim-two-distances | pass | pass | pass | missing | 0.0676486 | 0.00861459 |  |
| chamfer/narrow-sector-rim-distance-2-angle-45 | pass | pass | pass | missing | 0.0747313 | 0.00883114 |  |
| chamfer/octahedron-all-edges | pass | pass | refused | pass | 0.350243 | 0.00939567 |  |
| chamfer/octahedron-all-edges-mitered | pass | pass | pass | pass | 0.24667 | 0.0371036 |  |
| chamfer/spherical-sector-rim-distance-1-angle-45 | pass | pass | pass | missing | 0.105289 | 0.008873 |  |
| chamfer/spherical-sector-rim-distance-2-angle-60 | pass | pass | pass | missing | 0.0786843 | 0.00883936 |  |
| chamfer/spherical-sector-rim-distance-3-angle-30 | pass | pass | pass | missing | 0.0646246 | 0.00876217 |  |
| chamfer/spherical-sector-rim-two-distances | pass | pass | pass | missing | 0.0784931 | 0.00936755 |  |
| chamfer/spline-boss-rim | pass | pass | pass | missing | 0.593376 | 0.00874903 |  |
| chamfer/variable-distance-edge | pass | pass | pass | missing | 0.0286663 | 0.0157021 |  |
| chamfer/variable-distance-semicircular-rim | pass | pass | refused | missing | 0.184046 | 2.969e-06 |  |
| chamfer/wide-sector-rim-distance-1-angle-45 | pass | pass | pass | missing | 0.102518 | 0.00895516 |  |
| chamfer/wide-sector-rim-distance-2-angle-30 | pass | pass | pass | missing | 0.107039 | 0.00912165 |  |
| chamfer/wide-sector-rim-distance-3-angle-20 | pass | pass | pass | missing | 0.0839472 | 0.00886662 |  |
| draft/boss-on-plate | pass | pass | pass | missing | 0.00937659 | 0.00494992 |  |
| draft/box-about-its-middle | pass | pass | pass | missing | 0.0022429 | 0.00402845 |  |
| draft/box-cross-drilled | pass | pass | pass | missing | 0.0116775 | 0.00701644 |  |
| draft/box-four-sides | pass | pass | pass | missing | 0.0022157 | 0.00394484 |  |
| draft/box-one-side | pass | pass | pass | missing | 0.00216729 | 0.00349022 |  |
| draft/box-outward | pass | pass | pass | missing | 0.00221409 | 0.00397807 |  |
| draft/box-top-drafted-away | refused | refused | refused | missing | 0.0013819 | 0.0011588 | the constructor declined: A solid with faces replaced is not valid: 2 issues: LoopSelfInte |
| draft/cylinder-parted-both-ways | pass | pass | pass | missing | 0.00878628 | 0.00462477 |  |
| draft/hole-tapered | pass | pass | pass | missing | 0.0100656 | 0.00586473 |  |
| draft/l-block-sides | pass | pass | pass | missing | 0.00409793 | 0.00620016 |  |
| draft/l-block-sides-drafted-until-its-arms-close | refused | refused | pass | missing | 0.00390733 | 0.0330118 | the constructor declined: A solid with faces replaced is not valid: 2 issues: LoopSelfInte |
| draft/pocket-walls | pass | pass | pass | missing | 0.0118714 | 0.00767816 |  |
| draft/rounded-box-sides | pass | pass | pass | missing | 0.00741253 | 0.00874188 |  |
| draft/rounded-pocket-walls | pass | pass | pass | missing | 0.0158404 | 0.0148478 |  |
| draft/t-block-sides-drafted-until-its-bar-and-stem-close | refused | refused | pass | missing | 0.00631935 | 0.033912 | the constructor declined: A solid with faces replaced is not valid: 4 issues: LoopSelfInte |
| edit/block-top-moved-up | pass | pass | wrong | missing | 0.0204634 | 0.00756202 |  |
| edit/hole-widened | pass | pass | wrong | missing | 0.0148993 | 0.00738871 |  |
| edit/l-block-riser-moved | pass | pass | pass | missing | 0.00534872 | 0.00602365 |  |
| feature/hole-through-the-upper-arm | pass | pass | pass | missing | 0.00882402 | 0.00649487 |  |
| feature/pad-down-to-cylinder | pass | pass | pass | missing | 0.0237928 | 0.0084208 |  |
| feature/post-up-to-dome | pass | pass | pass | missing | 0.0973119 | 0.00971563 |  |
| feature/rib-revolved-to-a-stop | pass | pass | pass | missing | 0.0702744 | 0.0168359 |  |
| fillet/ball-and-post | pass | pass | pass | pass | 0.0918095 | 0.0100759 |  |
| fillet/bezier-dome-one-edge | refused | refused | wrong | pass | 0.164735 | 0.0477588 | the constructor declined: A rounded solid: a blend ends where its faces go on, and no othe |
| fillet/boss-s-curve | pass | pass | refused | pass | 0.14609 | 0.00195699 |  |
| fillet/box-all-edges | pass | pass | pass | pass | 1.5099 | 0.0103737 |  |
| fillet/box-one-edge | pass | pass | pass | pass | 0.0170167 | 0.0041328 |  |
| fillet/conic-edge | pass | pass | pass | pass | 0.0225883 | 0.0199088 |  |
| fillet/cylinder-rim | pass | pass | pass | pass | 0.069207 | 0.00356506 |  |
| fillet/cylinder-rim-to-dome | pass | pass | pass | pass | 0.0510522 | 0.00313302 |  |
| fillet/elliptic-boss-root | pass | pass | pass | missing | 0.683215 | 0.0246344 |  |
| fillet/elliptic-cylinder-rim | pass | pass | pass | missing | 0.673534 | 0.00943756 |  |
| fillet/elliptic-hole-rim | pass | pass | pass | missing | 0.830545 | 0.0368256 |  |
| fillet/elliptic-section-cylinder-rim | pass | pass | pass | missing | 0.0486576 | 0.00295742 |  |
| fillet/eye-across-a-bar | pass | pass | pass | missing | 0.277886 | 0.0168242 |  |
| fillet/frame-rim-lobe-into-reverse-arc | pass | pass | pass | missing | 1.17295 | 0.0120868 |  |
| fillet/half-cylinder-every-edge-rounded | refused | refused | pass | missing | 0.0200739 | 0.00730635 | the constructor declined: Rounds that meet at a vertex are closed between planar faces |
| fillet/hole-waist | pass | pass | refused | pass | 0.144101 | 0.00273299 |  |
| fillet/knife-edge | pass | pass | pass | missing | 0.0296556 | 0.00580839 |  |
| fillet/l-block-end-mixed-corner | pass | pass | pass | pass | 0.274911 | 0.0197869 |  |
| fillet/l-block-inside-consumed | pass | pass | refused | pass | 0.0341418 | 0.00450165 |  |
| fillet/l-pocket-floor-round-as-tight-as-its-corners | pass | pass | pass | missing | 4.26499 | 0.0270322 |  |
| fillet/lobed-plate-rims | pass | pass | pass | missing | 3.48678 | 0.0173031 |  |
| fillet/nearly-flat-ridge | pass | pass | crashed | missing | 0.0232916 | 0.0944405 |  |
| fillet/notched-cube-inside-corner | pass | pass | pass | pass | 0.193188 | 0.00915542 |  |
| fillet/nurbs-cylinder-rim | pass | pass | pass | pass | 0.477756 | 0.0237241 |  |
| fillet/octahedron-all-edges | pass | pass | pass | wrong | 1.98278 | 0.0163078 |  |
| fillet/parabolic-cylinder-rim | pass | pass | pass | missing | 0.0495985 | 0.00343648 |  |
| fillet/plate-full-round | pass | pass | refused | missing | 1.88769 | 0.00308031 |  |
| fillet/plate-rim-over-a-blended-lug | pass | pass | pass | missing | 1.68734 | 0.0211439 |  |
| fillet/pocket-floor-round-as-tight-as-its-corners | pass | pass | pass | missing | 2.09754 | 0.0141404 |  |
| fillet/rectangular-pyramid-all-edges | refused | refused | pass | wrong | 0.115133 | 0.0138565 | the constructor declined: No ball of the radius touches every face at a rounded vertex |
| fillet/round-swallowing-a-tiny-face | refused | refused | refused | missing | 0.00505616 | 0.00722808 | the constructor declined: A blend runs off a face of its edge |
| fillet/rounded-block-top-rim | pass | pass | pass | pass | 0.64764 | 0.00874178 |  |
| fillet/slab-half-round | pass | pass | refused | pass | 0.0352456 | 0.00117749 |  |
| fillet/sliver-strip | pass | pass | pass | pass | 0.057021 | 0.00476431 |  |
| fillet/spline-boss-rim | pass | pass | pass | missing | 0.77308 | 0.0107515 |  |
| fillet/square-boss-root-mixed-corners | pass | pass | pass | pass | 1.53968 | 0.0112314 |  |
| fillet/tee-of-two-cylinders | pass | pass | wrong | pass | 2.13501 | 0.0284055 |  |
| fillet/vane-on-a-spherical-crown | refused | refused | pass | missing | 0.155751 | 0.0476105 | the constructor declined: A rounded solid: a blend ends where its faces go on, and no othe |
| fillet/variable-radius-concave-edge | pass | pass | wrong | missing | 0.0326933 | 0.0150129 |  |
| fillet/variable-radius-edge | pass | pass | wrong | pass | 0.129432 | 0.0133773 |  |
| fillet/variable-radius-obtuse-edge | pass | pass | wrong | missing | 0.111636 | 0.0149832 |  |
| fillet/variable-radius-semicircular-rim | pass | pass | wrong | missing | 0.437013 | 0.0171058 |  |
| fillet/variable-radius-to-a-point | pass | pass | wrong | missing | 0.0764695 | 0.0108346 |  |
| geometry/ellipsoid | pass | pass | pass | missing | 0.000364306 | 0.00289956 |  |
| geometry/ellipsoid-half | pass | pass | pass | missing | 0.0100142 | 0.0289933 |  |
| geometry/elliptic-cylinder | pass | pass | pass | missing | 0.000612139 | 0.00269779 |  |
| geometry/elliptic-hole | pass | pass | pass | missing | 0.0151363 | 0.024317 |  |
| geometry/high-degree-bezier-dome | pass | pass | pass | missing | 0.0436703 | 0.0643561 |  |
| geometry/horn-torus | pass | pass | pass | missing | 0.000114201 | 0.00218242 |  |
| geometry/hyperboloid | pass | pass | pass | missing | 0.00093551 | 0.00286963 |  |
| geometry/hyperboloid-of-two-sheets | pass | pass | pass | missing | 0.000569813 | 0.00264688 |  |
| geometry/hyperboloid-ruled | pass | pass | pass | missing | 0.00143219 | 0.00342091 |  |
| geometry/lemon | pass | pass | pass | missing | 0.000727025 | 0.0024405 |  |
| geometry/nurbs-cone | pass | pass | pass | missing | 0.00123483 | 0.00928756 |  |
| geometry/nurbs-sphere | pass | pass | pass | missing | 0.00141268 | 0.00275357 |  |
| geometry/oblate-spheroid | pass | pass | pass | missing | 0.000235323 | 0.00250483 |  |
| geometry/paraboloid | pass | pass | pass | missing | 0.000785592 | 0.00271791 |  |
| geometry/periodic-bspline-prism | pass | pass | pass | missing | 0.000695259 | 0.0027053 |  |
| geometry/periodic-bspline-ring | pass | pass | pass | missing | 0.000472515 | 0.0030111 |  |
| geometry/saddle-drum | pass | pass | pass | missing | 0.0128337 | 0.033606 |  |
| geometry/saddle-drum-bored | pass | pass | pass | missing | 0.0337707 | 0.0542482 |  |
| geometry/spindle-torus | pass | pass | pass | missing | 0.000488626 | 0.00247857 |  |
| geometry/torus-nearly-horn | pass | pass | pass | missing | 0.000114007 | 0.00219451 |  |
| loft/slab-pinched-on-four-guides | pass | pass | pass | missing | 0.00489262 | 0.073687 |  |
| loft/square-spire-on-four-guides | pass | pass | pass | missing | 0.00477572 | 0.0780986 |  |
| loft/square-to-octagon | pass | pass | pass | missing | 0.00395092 | 0.00509416 |  |
| loft/square-to-round | pass | pass | pass | missing | 0.00508396 | 0.00622812 |  |
| loft/square-to-round-three-times-larger | pass | pass | pass | missing | 0.00352044 | 0.00632722 |  |
| nurbs/bezier-dome | pass | pass | pass | missing | 0.000353306 | 0.0237886 |  |
| nurbs/bspline-dome | pass | pass | pass | missing | 0.000367937 | 0.0389962 |  |
| nurbs/cuspidal-patch-sliced-through-its-cusp | pass | pass | pass | missing | 0.0115889 | 0.0214973 |  |
| nurbs/drilled-dome | pass | pass | pass | missing | 0.00931562 | 0.0396859 |  |
| nurbs/drum-in-a-nurbs-sleeve | pass | pass | pass | missing | 0.0694783 | 0.0384842 |  |
| nurbs/flat-bspline-slabs-united | pass | pass | pass | missing | 0.0851555 | 0.0365284 |  |
| nurbs/folded-patch-notched-at-its-rim | pass | pass | wrong | missing | 0.0137798 | 0.0198213 |  |
| nurbs/groin-vault | pass | pass | wrong | missing | 0.0475726 | 0.349754 |  |
| nurbs/lens-of-two-nurbs-balls | pass | pass | pass | missing | 0.0106855 | 0.0506965 |  |
| nurbs/patch-over-a-near-layer-pierced | pass | pass | pass | missing | 0.0201091 | 0.024921 |  |
| nurbs/pinched-patch-sliced-beside-its-pinch | pass | pass | pass | missing | 0.0143798 | 0.0286546 |  |
| nurbs/sliced-dome | pass | pass | pass | missing | 0.00862021 | 0.0459368 |  |
| nurbs/vault-tangent-plane | refused | pass | pass | missing | 0.0180064 | 0.0254365 | bop::Report::failure: a piece could not be told inside from outside the other operand |
| offset/ball-tipped-cone-shrunk-past-its-tip | refused | refused | pass | missing | 0.10879 | 0.00243069 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/ball-tipped-cone-shrunk-twice-its-tip | refused | refused | pass | missing | 0.107001 | 0.00231194 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/barrel-shrunk | refused | refused | pass | missing | 0.0512981 | 0.00379237 | BRep::offset declined: Inward joins require distinct two-face edges without seams or poles |
| offset/blind-bored-block-grown-past-its-bore | refused | refused | refused | missing | 0.0534999 | 0.00477787 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/box-grown | pass | pass | pass | missing | 10.6622 | 0.0088398 |  |
| offset/box-shrunk | pass | pass | pass | missing | 0.0427728 | 0.00606889 |  |
| offset/box-with-a-spheroidal-cavity-grown | refused | refused | refused | missing | 0.00762888 | 0.00306425 | BRep::offset declined: Native BRep offset requires shell selection for multiple solids or  |
| offset/box-with-a-spheroidal-cavity-shrunk | refused | refused | refused | missing | 0.00655685 | 0.00304009 | BRep::offset declined: Native BRep offset requires shell selection for multiple solids or  |
| offset/cone-grown | refused | refused | pass | missing | 0.0240539 | 0.00308874 | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| offset/cylinder-cut-at-thirty-degrees-grown | refused | refused | pass | missing | 0.156396 | 0.00788822 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/cylinder-grown | pass | pass | pass | missing | 0.0202129 | 0.00314747 |  |
| offset/drilled-plate-grown | refused | refused | pass | missing | 0.211948 | 0.0116303 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/drilled-plate-grown-by-its-hole | refused | refused | refused | missing | 0.0540479 | 0.00532219 | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| offset/drilled-plate-grown-past-its-hole | refused | refused | refused | missing | 0.055269 | 0.00564582 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/dumbbell-split | refused | refused | pass | missing | 0.317349 | 0.0233615 | BRep::offset declined: Inward arrangement has no single section-only region with the origi |
| offset/elliptic-cylinder-grown | refused | refused | pass | missing | 0.077055 | 0.00692282 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/elliptic-cylinder-shrunk | refused | refused | pass | missing | 0.0822244 | 0.0281483 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/elliptic-cylinder-shrunk-past-its-curvature | refused | refused | timeout | missing | 0.0023931 | 0.0404206 | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| offset/flanged-drum-shrunk | refused | refused | pass | missing | 0.0964075 | 0.011152 | BRep::offset declined: Inward construction requires one outer wire per source face; inward |
| offset/flat-elliptic-cylinder-grown | refused | refused | pass | missing | 0.0765359 | 0.0084784 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/grooved-drum-grown | refused | refused | wrong | missing | 0.242381 | 0.0132066 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/l-block-grown | refused | refused | pass | missing | 0.0818972 | 0.0135172 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/l-block-shrunk | pass | pass | pass | missing | 0.112257 | 0.010091 |  |
| offset/napkin-ring-grown | refused | refused | pass | missing | 0.195634 | 0.00537895 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/nurbs-ball-grown | pass | pass | refused | missing | 0.0327132 | 0.00140168 |  |
| offset/oblate-spheroid-grown | refused | refused | wrong | missing | 0.0315895 | 0.00704186 | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| offset/plate-with-a-square-hole-grown | refused | refused | pass | missing | 0.126218 | 0.0185585 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/plus-shaped-plate-grown | refused | refused | pass | missing | 0.257923 | 0.0251785 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/plus-shaped-plate-shrunk | pass | pass | pass | missing | 0.360318 | 0.0208589 |  |
| offset/recessed-plate-grown-past-its-recess | refused | refused | pass | missing | 0.0556985 | 0.0213499 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/slant-cut-cylinder-grown | refused | refused | pass | missing | 0.160579 | 0.00825333 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-a-half | refused | refused | pass | missing | 0.166739 | 0.00837964 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-four | refused | refused | pass | missing | 0.159514 | 0.00849262 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-one-and-a-half | refused | refused | pass | missing | 0.160837 | 0.00825734 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-two | refused | refused | pass | missing | 0.158977 | 0.00826372 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-past-its-ellipse-curvature | refused | refused | pass | missing | 0.162123 | 0.00837198 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/square-pocketed-block-grown | refused | refused | pass | missing | 0.134539 | 0.0178592 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/star-prism-grown | refused | refused | pass | missing | 0.179831 | 0.0281707 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/tetrahedron-grown | pass | pass | pass | missing | 5.43543 | 0.00756409 |  |
| offset/torus-grown-past-its-hole | refused | refused | wrong | missing | 0.00341553 | 0.00258067 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/torus-grown-to-its-hole | refused | refused | pass | missing | 0.0417905 | 0.0025619 | BRep::offset declined: BRep torus offset collapses or self-intersects |
| offset/torus-shrunk | pass | pass | pass | missing | 0.0475463 | 0.00283378 |  |
| offset/u-shaped-plate-grown | refused | refused | pass | missing | 0.125464 | 0.017356 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/wide-hole-plate-grown-by-its-hole | refused | refused | refused | missing | 0.0619497 | 0.0560364 | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| parts/flange | pass | pass | pass | missing | 0.0688157 | 0.0193339 |  |
| parts/pin-lug | pass | pass | pass | missing | 0.00826002 | 0.00512311 |  |
| parts/pocketed-tray | pass | pass | pass | missing | 0.0660678 | 0.0183391 |  |
| parts/shelf-bracket | pass | pass | pass | missing | 0.00255628 | 0.00402817 |  |
| parts/star-handle | pass | pass | pass | missing | 0.0115433 | 0.00798644 |  |
| parts/turned-shaft | pass | pass | pass | missing | 0.00180054 | 0.00330193 |  |
| parts/v-belt-pulley | pass | pass | pass | missing | 0.0716558 | 0.00725695 |  |
| primitives/box | pass | pass | pass | pass | 0.000230472 | 0.00277618 |  |
| primitives/cone-frustum | pass | pass | pass | pass | 0.000134064 | 0.00238028 |  |
| primitives/cylinder | pass | pass | pass | pass | 0.0001788 | 0.00242932 |  |
| primitives/extruded-l | pass | pass | pass | pass | 0.00111811 | 0.00344014 |  |
| primitives/revolved-sector | pass | pass | pass | pass | 0.00107868 | 0.00338484 |  |
| primitives/revolved-washer | pass | pass | pass | pass | 0.00122816 | 0.00297447 |  |
| primitives/sphere | pass | pass | pass | pass | 0.000119354 | 0.00216132 |  |
| primitives/torus | pass | pass | pass | pass | 0.000113533 | 0.00218764 |  |
| scale/balls-united-a-million-from-the-origin | pass | pass | pass | missing | 0.0124762 | 0.0103857 |  |
| scale/balls-united-tens-of-metres-across | pass | pass | pass | missing | 0.0193089 | 0.0133085 |  |
| scale/cylinders-crossed-a-million-from-the-origin | pass | pass | pass | missing | 0.0507922 | 0.0100678 |  |
| scale/micro-cylinder-rim-rounded-unequally | pass | pass | pass | missing | 0.0522446 | 0.00296859 |  |
| scale/micron-balls-united | pass | pass | pass | missing | 0.00805711 | 0.00709811 |  |
| scale/micron-cylinders-crossed | pass | pass | pass | missing | 0.00956158 | 0.00644525 |  |
| scale/villarceau-half-torus-ten-thousand-times-larger | pass | pass | pass | missing | 0.0247812 | 0.0785281 |  |
| scale/viviani-common-a-thousand-times-larger | pass | pass | pass | missing | 0.023839 | 0.0562642 |  |
| scale/viviani-cut-a-thousand-times-larger | pass | pass | pass | missing | 0.0248597 | 0.0571421 |  |
| scale/viviani-union-a-thousand-times-larger | pass | pass | pass | missing | 0.0226265 | 0.0585783 |  |
| shell/ball-tipped-cone-hollowed-past-its-tip | refused | refused | pass | missing | 0.110138 | 0.008915 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/ball-tipped-cone-shelled-open-past-its-tip | refused | refused | pass | missing | 0.135396 | 0.00962604 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/bored-frustum-sealed-below-its-opening | refused | refused | pass | missing | 0.0285202 | 0.011158 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/bored-frustum-sealed-below-its-opening-at-three-point-one-times-the-size | refused | refused | pass | missing | 0.0350817 | 0.0118375 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/box-five-faces-open | refused | refused | pass | missing | 0.00424439 | 0.00423516 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/box-hairline-cavity | pass | pass | pass | missing | 0.101233 | 0.0064195 |  |
| shell/box-hollowed | pass | pass | pass | missing | 0.049411 | 0.00690093 |  |
| shell/box-open-top | pass | pass | pass | missing | 0.100873 | 0.00645309 |  |
| shell/box-open-top-and-bottom | pass | pass | pass | missing | 0.096179 | 0.00626877 |  |
| shell/box-open-top-and-front | refused | refused | pass | missing | 0.00185744 | 0.00616426 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/box-open-top-outward | refused | refused | pass | missing | 0.00207171 | 0.00843791 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/box-open-top-outward-sharp | refused | refused | pass | missing | 0.00306485 | 0.00580717 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/box-paper-thin | pass | pass | pass | missing | 0.103665 | 0.00649922 |  |
| shell/box-walls-meeting | refused | refused | wrong | missing | 0.0866501 | 0.00642162 | BRep::hollow declined: Inward section collapses between triple vertices; inward stage sync |
| shell/capsule-open-at-its-dome | refused | refused | pass | missing | 0.0131607 | 0.00627213 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/capsule-open-base | refused | refused | pass | missing | 0.117447 | 0.00533401 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/cone-open-base | refused | refused | pass | missing | 0.0368089 | 0.00431918 | BRep::hollow declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/cylinder-open-top | refused | refused | pass | missing | 0.0264901 | 0.0040167 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/cylinder-side-open | refused | refused | refused | missing | 0.00261546 | 0.000486047 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/drilled-block-open-at-its-bore | refused | refused | pass | missing | 0.0183087 | 0.00976167 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/drilled-block-open-top | refused | refused | pass | missing | 0.0155886 | 0.00958058 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/dumbbell-neck-filled | refused | refused | pass | missing | 0.58132 | 0.0200789 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/frustum-open-at-both-ends-closing-below-its-top | refused | refused | refused | missing | 0.0979534 | 0.00241654 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/frustum-sealed-below-its-opening | refused | refused | wrong | missing | 0.0968997 | 0.0037969 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/frustum-too-thick-to-hollow | refused | refused | pass | missing | 0.100443 | 0.00326206 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/half-torus-open-ends | refused | refused | pass | missing | 0.0994339 | 0.00505052 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/hemisphere-open | refused | refused | pass | missing | 0.0426556 | 0.00432928 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/hemisphere-shelled-outward-open-at-its-dome | refused | refused | pass | missing | 0.0132182 | 0.00509582 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hemisphere-shelled-outward-open-at-its-dome-by-a-half | refused | refused | pass | missing | 0.00826064 | 0.00475416 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hemisphere-shelled-outward-open-at-its-dome-by-two | refused | refused | pass | missing | 0.00844927 | 0.00481845 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hole-skin-merging-wall | refused | refused | pass | missing | 0.0171437 | 0.0106303 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/l-block-open-at-its-step-outward-sharp | refused | refused | wrong | missing | 0.00347498 | 0.00843496 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/l-block-open-at-its-step-sharp | refused | refused | wrong | missing | 0.173961 | 0.00802488 | BRep::hollow declined: Inward arrangement has no single section-only region with the origi |
| shell/l-block-open-top | refused | refused | pass | missing | 0.171055 | 0.0101283 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/l-block-open-top-sharp | refused | refused | pass | missing | 0.167723 | 0.0106851 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/oblate-spheroid-hollowed | refused | refused | wrong | missing | 0.0399399 | 0.00898666 | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/prolate-spheroid-hollowed | refused | refused | wrong | missing | 0.0382674 | 0.0091136 | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/sphere-hollowed | pass | pass | pass | missing | 0.0412702 | 0.00235361 |  |
| shell/sphere-open-at-a-cap | refused | refused | pass | missing | 0.0480386 | 0.00443512 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/sphere-opening-sealed | refused | refused | wrong | missing | 0.0533843 | 0.00433548 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/sphere-pinhole-opening | refused | refused | pass | missing | 0.0500589 | 0.00487106 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/tall-frustum-sealed-below-its-opening | refused | refused | wrong | missing | 0.107679 | 0.00376793 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/torus-hollowed | pass | pass | pass | missing | 0.128062 | 0.00288288 |  |
| singular/ball-cut-aslant-through-a-pole | pass | pass | pass | missing | 0.00522225 | 0.00568872 |  |
| singular/ball-dimpled-a-hair-from-its-cutters-pole | pass | pass | pass | missing | 0.0172215 | 0.0122496 |  |
| singular/ball-halved-through-its-poles | pass | pass | pass | missing | 0.0040162 | 0.00414593 |  |
| singular/balls-meeting-through-a-pole | pass | pass | pass | missing | 0.00544125 | 0.00761864 |  |
| singular/cone-cut-aslant-through-its-apex | pass | pass | pass | missing | 0.00689554 | 0.00406489 |  |
| singular/cone-halved-through-its-apex | pass | pass | pass | missing | 0.00352219 | 0.00435027 |  |
| singular/cylinder-hoof | pass | pass | pass | missing | 0.00638433 | 0.0062026 |  |
| singular/napkin-ring-poles-near-its-rims | pass | pass | pass | missing | 0.0229122 | 0.014065 |  |
| singular/napkin-ring-poles-on-its-rims | pass | pass | pass | missing | 0.00987138 | 0.0069625 |  |
| singular/saddle-drum-cut-level-through-its-saddle | pass | pass | pass | missing | 0.0341158 | 0.0462627 |  |
| singular/sectors-sharing-an-apex | pass | pass | pass | missing | 0.0411976 | 0.0312428 |  |
| singular/sectors-sharing-an-apex-ten-times-larger | pass | pass | wrong | missing | 0.0428944 | 0.0300466 |  |
| spline/peanut-prism | pass | pass | pass | missing | 0.000556127 | 0.00280768 |  |
| spline/rational-cap | pass | pass | pass | missing | 0.00078073 | 0.00282663 |  |
| spline/rational-spheroid | pass | pass | pass | missing | 0.000667227 | 0.00287058 |  |
| spline/revolved-cubic-dome | pass | pass | pass | missing | 0.000726464 | 0.00281134 |  |
| sweep/circle-along-a-nearly-full-arc | pass | pass | pass | missing | 0.00156946 | 0.0031001 |  |
| sweep/circle-along-arc | pass | pass | pass | pass | 0.00151613 | 0.00306378 |  |
| sweep/duct-elbow | pass | pass | pass | pass | 0.00508284 | 0.00420713 |  |
| sweep/hollow-reducer | pass | pass | pass | pass | 0.0191089 | 0.0330274 |  |
| sweep/mitered-elbow | pass | pass | pass | pass | 0.00540461 | 0.00561627 |  |
| sweep/mitered-picture-frame | pass | pass | pass | pass | 0.0201202 | 0.0160842 |  |
| sweep/mitered-pipe-on-cube-edges | pass | pass | pass | pass | 0.00317661 | 0.0139837 |  |
| sweep/square-along-a-nearly-full-arc | pass | pass | pass | missing | 0.00364256 | 0.00410554 |  |
| sweep/twisted-duct | pass | pass | pass | pass | 0.00221522 | 0.00396642 |  |
| swept/ball-swung-across-its-own-center-line | refused | refused | pass | missing | 0.0891869 | 0.0658313 | the constructor declined: What a face sweeps could not be united with the solid: a piece c |
| swept/ball-swung-groove | pass | pass | pass | missing | 0.0412759 | 0.021258 |  |
| swept/bar-plunged-aslant-into-plate | pass | pass | pass | missing | 0.0390623 | 0.0249119 |  |
| swept/bar-turned-facing-the-axis | refused | refused | pass | missing | 0.797174 | 0.218219 | the constructor declined: What a face sweeps could not be united with the solid: result is |
| swept/box-slid-along-its-face | pass | pass | pass | missing | 0.0212151 | 0.0116741 |  |
| swept/box-slid-aslant | pass | pass | pass | missing | 0.0229962 | 0.015544 |  |
| swept/coin-turned-about-a-line-through-its-rim | refused | refused | pass | missing | 0.00229088 | 0.198311 | the constructor declined: A face of the solid leads its motion in part, along a contact th |
| swept/core-drill-pushed-aslant-through-plate | pass | pass | pass | missing | 0.0523199 | 0.0151676 |  |
| swept/drill-pushed-through-plate | pass | pass | pass | missing | 0.0295069 | 0.00854244 |  |
| swept/drum-plunged-aslant-into-plate | pass | pass | pass | missing | 0.603719 | 0.134904 |  |
| swept/drum-pushed-through-plate | pass | pass | pass | missing | 0.0458597 | 0.0192043 |  |
| swept/drum-swung-partway-into-ring-sector | refused | wrong | pass | missing | 1.44004 | 0.016247 | bop::Report::failure: result fails the check: 2 issues: ToleranceOutOfProportion, edge 4 t |
| swept/end-mill-slid-across-block | pass | pass | pass | missing | 0.0668549 | 0.0183667 |  |
| swept/end-mill-turned-about-a-line-through-its-end | pass | pass | pass | missing | 0.0752728 | 0.0195106 |  |
| swept/rod-spun-about-a-line-through-it | refused | refused | refused | missing | 0.0198415 | 0.209732 | the constructor declined: A face of the solid still leads its motion in part after it is c |
| swept/rounded-block-slid-aslant | pass | pass | wrong | missing | 14.337 | 0.0224732 |  |
| swept/square-bar-on-its-edge-swung | pass | pass | pass | missing | 0.105545 | 0.0245246 |  |
| swept/tilted-box-pushed-aslant-through-plate | pass | pass | pass | missing | 0.049416 | 0.020171 |  |
| swept/v-bit-engraving-stopped | refused | refused | pass | missing | 0.0487337 | 0.0220625 | the constructor declined: What a face sweeps could not be united with the solid: result is |
| swept/v-wheel-slid-across-block | pass | pass | pass | missing | 0.171727 | 0.0180901 |  |
| tangent/ball-in-a-paraboloid-cup | pass | pass | pass | pass | 0.811136 | 0.0221898 |  |
| tangent/ball-in-band | pass | pass | pass | pass | 0.0149018 | 0.0055734 |  |
| tangent/bore-a-micron-from-the-wall | pass | pass | pass | wrong | 0.007797 | 0.00458295 |  |
| tangent/coaxial-overlap | pass | pass | pass | pass | 0.004594 | 0.00488888 |  |
| tangent/cone-hollowed-to-a-thousandth-wall | pass | pass | pass | missing | 0.0112816 | 0.0237213 |  |
| tangent/cone-tip-on-face | pass | pass | pass | pass | 0.00412091 | 0.00512563 |  |
| tangent/cube-turned-a-hair | pass | pass | pass | pass | 0.0136322 | 0.0114606 |  |
| tangent/cylinder-bored-to-a-ten-thousandth-wall | pass | pass | pass | missing | 0.0144136 | 0.0202371 |  |
| tangent/cylinder-bored-to-a-thirty-thousandth-wall | pass | pass | pass | missing | 0.0106634 | 0.0146716 |  |
| tangent/cylinder-bored-to-a-thousandth-wall | pass | pass | pass | missing | 0.014696 | 0.0401356 |  |
| tangent/cylinder-inscribed-through-a-cube | pass | pass | pass | pass | 0.0186066 | 0.0096101 |  |
| tangent/grazing-cylinders | pass | pass | pass | wrong | 0.00316566 | 0.0101461 |  |
| tangent/hairline-slot | pass | pass | pass | wrong | 0.00650311 | 0.00678465 |  |
| tangent/half-balls-overlapping | pass | pass | pass | pass | 0.0167302 | 0.00720539 |  |
| tangent/half-tori-overlapping | pass | pass | pass | pass | 0.0188459 | 0.0139901 |  |
| tangent/ice-cream-cone | pass | pass | pass | pass | 0.0106539 | 0.00618242 |  |
| tangent/inscribed-ball-common | pass | pass | pass | pass | 0.0286233 | 0.0042458 |  |
| tangent/inscribed-ball-union | pass | pass | pass | pass | 0.0283248 | 0.00499528 |  |
| tangent/knife-edge-dish | pass | pass | pass | pass | 0.00713679 | 0.00440073 |  |
| tangent/midsphere-common | pass | pass | pass | pass | 0.0464567 | 0.0328268 |  |
| tangent/paraboloid-tip-a-ten-thousandth-high | pass | pass | pass | wrong | 0.00798997 | 0.0102771 |  |
| tangent/paraboloid-tip-on-face | pass | pass | pass | pass | 0.0125366 | 0.0207364 |  |
| tangent/pole-cap-a-ten-thousandth-high | pass | pass | pass | wrong | 0.00522591 | 0.00363861 |  |
| tangent/small-box-widened-a-hundredth-cut | pass | pass | pass | missing | 0.00601085 | 0.0051781 |  |
| tangent/small-cone-widened-a-hundredth-cut | pass | pass | pass | missing | 0.0208191 | 0.00671665 |  |
| tangent/small-cube-raised-a-hundredth-common | pass | pass | pass | missing | 0.00452223 | 0.00534417 |  |
| tangent/small-cube-raised-a-hundredth-cut | pass | pass | pass | missing | 0.00735497 | 0.00531081 |  |
| tangent/small-cube-raised-a-hundredth-united | pass | pass | pass | missing | 0.0102887 | 0.00641371 |  |
| tangent/small-cube-turned-about-its-edge-common | pass | pass | pass | missing | 0.00645267 | 0.00616829 |  |
| tangent/small-cylinder-raised-a-hundredth-common | pass | pass | pass | missing | 0.0210843 | 0.00394967 |  |
| tangent/small-cylinder-raised-a-hundredth-cut | pass | pass | pass | missing | 0.0157009 | 0.00398337 |  |
| tangent/small-cylinder-raised-a-hundredth-united | pass | pass | pass | missing | 0.0234035 | 0.00436574 |  |
| tangent/small-cylinder-slid-a-fiftieth-common | pass | pass | pass | missing | 0.0203467 | 0.00914203 |  |
| tangent/small-cylinder-slid-a-fiftieth-cut | pass | pass | pass | missing | 0.0154691 | 0.00900702 |  |
| tangent/small-cylinder-slid-a-fiftieth-united | pass | pass | pass | missing | 0.0209505 | 0.00970587 |  |
| tangent/small-cylinder-widened-a-hundredth-cut | pass | pass | pass | missing | 0.0181448 | 0.00548826 |  |
| tangent/tangent-tee-common | pass | pass | pass | wrong | 0.0227821 | 0.0249197 |  |
| tangent/tangent-tee-union | pass | pass | pass | refused | 0.0166112 | 0.0261593 |  |
| tangent/thin-lens | pass | pass | pass | wrong | 0.00735299 | 0.00472665 |  |
| tangent/torus-in-drum | pass | pass | pass | pass | 0.0507324 | 0.0192131 |  |
| tangent/torus-through-a-square-slab | pass | pass | pass | pass | 0.0662512 | 0.0155461 |  |
| tangent/villarceau-half-torus | pass | pass | pass | wrong | 0.0154524 | 0.0331582 |  |
| tangent/viviani-common | pass | pass | pass | wrong | 0.0217351 | 0.0304648 |  |
| tangent/viviani-cut | pass | pass | pass | wrong | 0.0162109 | 0.0306036 |  |
| tangent/viviani-union | pass | pass | pass | wrong | 0.0223625 | 0.0322968 |  |
| tangent/wedge-a-millionth-steep | pass | pass | pass | wrong | 0.00642673 | 0.00502042 |  |
| thicken/cone-frustum | refused | refused | pass | missing | 0.0722905 | 0.00305223 | brep_thicken::face declined: Surface offset refinement cannot meet sampled tolerance; comp |
| thicken/half-pipe-inward | pass | pass | pass | missing | 0.0189921 | 0.00343346 |  |
| thicken/half-pipe-outward | pass | pass | pass | missing | 0.0215615 | 0.00346339 |  |
| thicken/hemisphere-both-sides | pass | pass | pass | missing | 0.250513 | 0.00318151 |  |
| thicken/hemisphere-to-its-center | refused | refused | wrong | missing | 0.00914921 | 0.00370866 | brep_thicken::face declined: BRep normal sweep reaches or crosses an analytic focal collap |
| thicken/parabolic-trough | pass | pass | pass | missing | 0.0970227 | 0.0040359 |  |
| thicken/plate-with-holes | pass | pass | pass | missing | 0.0298299 | 0.00410916 |  |
| thicken/rectangle | pass | pass | pass | missing | 0.00593726 | 0.00357339 |  |
| thicken/sphere-skin | refused | refused | pass | missing | 0.0228757 | 0.00280416 | brep_thicken::face declined: Face thickening requires an open face with a nondegenerate fr |
| thicken/spherical-cap | pass | pass | pass | missing | 0.236583 | 0.00269741 |  |
| thicken/torus-inner-half | pass | pass | pass | missing | 0.422949 | 0.00296444 |  |
| thicken/tube | pass | pass | pass | missing | 0.01803 | 0.00290485 |  |
