# laika_cpp on brep-bench

Counts are pass / built / refused / wrong / crashed / timeout / missing. OCCT and SMLib from the board (board.json); ours from harness/run.py:
laika_cpp refuses a result bop marks with Report::failure, as-is writes it as the answer.

| cases | n | laika_cpp | laika_cpp as-is | OCCT | SMLib |
|---|---|---|---|---|---|
| all cases | 581 | 301 / 0 / 280 / 0 / 0 / 0 / 0 | 302 / 0 / 277 / 2 / 0 / 0 / 0 | 432 / 3 / 58 / 35 / 9 / 1 / 43 | 85 / 1 / 2 / 18 / 0 / 0 / 475 |
| boolean-tagged | 199 | 130 / 0 / 69 / 0 / 0 / 0 / 0 | 131 / 0 / 66 / 2 / 0 / 0 / 0 | 157 / 1 / 27 / 3 / 1 / 0 / 10 | 44 / 0 / 1 / 13 / 0 / 0 / 141 |
| boolean/ category | 34 | 34 / 0 / 0 / 0 / 0 / 0 / 0 | 34 / 0 / 0 / 0 / 0 / 0 / 0 | 34 / 0 / 0 / 0 / 0 / 0 / 0 | 28 / 0 / 0 / 1 / 0 / 0 / 5 |
| cases built | 393 | 301 / 0 / 92 / 0 / 0 / 0 / 0 | 302 / 0 / 89 / 2 / 0 / 0 / 0 | 319 / 2 / 15 / 23 / 3 / 1 / 30 | 84 / 1 / 2 / 15 / 0 / 0 / 291 |
| cases built, the first runner's | 207 | 195 / 0 / 12 / 0 / 0 / 0 / 0 | 195 / 0 / 11 / 1 / 0 / 0 / 0 | 176 / 2 / 7 / 9 / 1 / 0 / 12 | 77 / 1 / 1 / 15 / 0 / 0 / 113 |

## Wrong and crashed

| case | ours | as-is | OCCT | SMLib | volume (ours / expected) | area (ours / expected) | why | our s | OCCT s |
|---|---|---|---|---|---|---|---|---|---|
| nurbs/drum-in-a-nurbs-sleeve | refused | wrong | pass | missing |  / 1237.79 |  / 697.434 | bop::Report::failure: result is not a closed solid | 1.30954 | 0.0483421 |
| swept/drum-swung-partway-into-ring-sector | refused | wrong | pass | missing |  / 71.733 |  / 177.363 | bop::Report::failure: result fails the check: 2 issues: ToleranceOutOfProportion, edge 4 t | 2.33711 | 0.0183388 |

## Cases built

| case | ours | as-is | OCCT | SMLib | our s | OCCT s | why |
|---|---|---|---|---|---|---|---|
| boolean/boss-on-a-lobe-of-the-same-radius | pass | pass | pass | missing | 0.0409079 | 0.0146815 |  |
| boolean/box-minus-through-cylinder | pass | pass | pass | pass | 0.00783245 | 0.00565663 |  |
| boolean/boxes-common | pass | pass | pass | pass | 0.00509464 | 0.00590275 |  |
| boolean/boxes-cut | pass | pass | pass | pass | 0.00780546 | 0.00618175 |  |
| boolean/boxes-sharing-a-face | pass | pass | pass | pass | 0.00644938 | 0.00542334 |  |
| boolean/boxes-sharing-part-of-a-face | pass | pass | pass | pass | 0.0090388 | 0.00607635 |  |
| boolean/boxes-union | pass | pass | pass | pass | 0.01026 | 0.00725952 |  |
| boolean/chain-of-three-balls | pass | pass | pass | missing | 0.0372765 | 0.0176422 |  |
| boolean/chain-of-three-balls-halved | pass | pass | pass | missing | 0.0818326 | 0.0230288 |  |
| boolean/countersink-undercutting-a-counterbore | pass | pass | pass | missing | 0.0604564 | 0.0249992 |  |
| boolean/cross-drilled-cube | pass | pass | pass | pass | 3.27753 | 0.324606 |  |
| boolean/drilled-plate | pass | pass | pass | pass | 0.125646 | 0.0276078 |  |
| boolean/elbow-tighter-than-its-tube | pass | pass | pass | missing | 0.115959 | 0.0419481 |  |
| boolean/golf-ball | pass | pass | pass | pass | 26.4253 | 1.26487 |  |
| boolean/half-cylinder-boss-tangent | pass | pass | pass | pass | 0.0167503 | 0.00789092 |  |
| boolean/half-torus | pass | pass | pass | pass | 0.00624106 | 0.00475227 |  |
| boolean/hemisphere | pass | pass | pass | pass | 0.00422162 | 0.0041331 |  |
| boolean/indexed-pattern | pass | pass | pass | pass | 0.0699175 | 0.0170396 |  |
| boolean/linked-tori | pass | pass | pass | pass | 0.0634879 | 0.00807058 |  |
| boolean/napkin-ring | pass | pass | pass | pass | 0.0069441 | 0.00508802 |  |
| boolean/nested-shells | pass | pass | pass | wrong | 0.0874484 | 0.00620291 |  |
| boolean/offset-hole-sphere | pass | pass | pass | pass | 0.0155035 | 0.0292291 |  |
| boolean/reuleaux-tetrahedron | pass | pass | pass | pass | 0.115942 | 0.039363 |  |
| boolean/ring-of-balls | pass | pass | pass | pass | 0.822683 | 0.0844742 |  |
| boolean/sphere-lens | pass | pass | pass | pass | 0.0113369 | 0.0104631 |  |
| boolean/sphere-pocket | pass | pass | pass | pass | 0.00598903 | 0.00518163 |  |
| boolean/spheres-union | pass | pass | pass | pass | 0.0133057 | 0.0108662 |  |
| boolean/steinmetz-common | pass | pass | pass | pass | 0.0202044 | 0.00986423 |  |
| boolean/steinmetz-union | pass | pass | pass | pass | 0.0163578 | 0.0111454 |  |
| boolean/stepped-shaft | pass | pass | pass | pass | 0.0116729 | 0.00444961 |  |
| boolean/tori-common | pass | pass | pass | pass | 0.0621849 | 0.0130418 |  |
| boolean/tube | pass | pass | pass | pass | 0.00783339 | 0.0051207 |  |
| boolean/tube-flush-ends | pass | pass | pass | pass | 0.0103527 | 0.00508279 |  |
| boolean/unequal-lens-aslant | pass | pass | pass | pass | 0.0125574 | 0.0152104 |  |
| chamfer/ball-in-conical-seat-distance-1-angle-45 | pass | pass | pass | missing | 0.228677 | 0.0141085 |  |
| chamfer/ball-in-conical-seat-distance-2-angle-30 | pass | pass | pass | missing | 0.222604 | 0.0144223 |  |
| chamfer/ball-in-conical-seat-distance-3-angle-15 | pass | pass | pass | missing | 0.291824 | 0.0146967 |  |
| chamfer/ball-on-plate-rim-distance-1-angle-50 | pass | pass | pass | missing | 0.206947 | 0.0114822 |  |
| chamfer/ball-on-plate-rim-distance-2-angle-40 | pass | pass | pass | missing | 0.185148 | 0.0116288 |  |
| chamfer/ball-on-plate-rim-distance-2-angle-45 | pass | pass | pass | missing | 0.138584 | 0.011863 |  |
| chamfer/ball-on-post-two-distances | pass | pass | pass | missing | 0.14868 | 0.00931504 |  |
| chamfer/ball-segment-rim-chamfered-to-its-center | pass | pass | pass | missing | 0.0976159 | 0.00771973 |  |
| chamfer/ball-segment-rim-two-distances | pass | pass | pass | missing | 0.107585 | 0.00917305 |  |
| chamfer/block-ridge | pass | pass | refused | pass | 0.0389857 | 0.00124065 |  |
| chamfer/bored-ball-rim-chamfered-through-its-bore | pass | pass | pass | missing | 0.0980455 | 0.00900324 |  |
| chamfer/bored-ball-rim-two-distances | pass | pass | pass | missing | 0.142616 | 0.00944904 |  |
| chamfer/box-top-asymmetric | pass | pass | pass | pass | 0.081846 | 0.00563919 |  |
| chamfer/capped-frustum-rim-distance-1-angle-45 | pass | pass | pass | missing | 0.178365 | 0.013635 |  |
| chamfer/capped-frustum-rim-distance-1-angle-60 | pass | pass | pass | missing | 0.139226 | 0.0138636 |  |
| chamfer/capped-frustum-rim-distance-2-angle-45 | pass | pass | pass | missing | 0.141589 | 0.0142955 |  |
| chamfer/cube-all-edges | pass | pass | pass | pass | 0.511873 | 0.00995379 |  |
| chamfer/cube-all-edges-mitered | pass | pass | pass | pass | 0.283197 | 0.016494 |  |
| chamfer/cylinder-rim-to-point | pass | pass | pass | refused | 0.0570132 | 0.00356065 |  |
| chamfer/elliptic-cylinder-rim | pass | pass | pass | missing | 1.07909 | 0.00830604 |  |
| chamfer/elliptic-hole-rim | pass | pass | pass | missing | 1.09598 | 0.0437601 |  |
| chamfer/hemisphere-rim-chamfered-to-its-center | pass | pass | pass | missing | 0.0828942 | 0.00799815 |  |
| chamfer/hemisphere-rim-distance-1-angle-45 | pass | pass | pass | missing | 0.0981019 | 0.00824994 |  |
| chamfer/hemisphere-rim-distance-2-angle-45 | pass | pass | pass | missing | 0.0502595 | 0.00858329 |  |
| chamfer/hemisphere-rim-two-distances | pass | pass | pass | missing | 0.0856075 | 0.00888451 |  |
| chamfer/hole-through-post-at-plate-edge | pass | pass | pass | missing | 0.949465 | 0.0112271 |  |
| chamfer/l-block-inside-consumed | pass | pass | refused | pass | 0.039984 | 0.00458701 |  |
| chamfer/lens-rim-two-distances | pass | pass | pass | missing | 0.107403 | 0.00915637 |  |
| chamfer/narrow-sector-rim-distance-2-angle-45 | pass | pass | pass | missing | 0.101495 | 0.0102999 |  |
| chamfer/octahedron-all-edges | pass | pass | refused | pass | 0.672512 | 0.0102753 |  |
| chamfer/octahedron-all-edges-mitered | pass | pass | pass | pass | 0.41045 | 0.0382019 |  |
| chamfer/spherical-sector-rim-distance-1-angle-45 | pass | pass | pass | missing | 0.177073 | 0.0103186 |  |
| chamfer/spherical-sector-rim-distance-2-angle-60 | pass | pass | pass | missing | 0.133561 | 0.0102504 |  |
| chamfer/spherical-sector-rim-distance-3-angle-30 | pass | pass | pass | missing | 0.1135 | 0.0103296 |  |
| chamfer/spherical-sector-rim-two-distances | pass | pass | pass | missing | 0.120813 | 0.0105297 |  |
| chamfer/spline-boss-rim | pass | pass | pass | missing | 1.1578 | 0.0101978 |  |
| chamfer/variable-distance-edge | pass | pass | pass | missing | 0.0431623 | 0.01825 |  |
| chamfer/variable-distance-semicircular-rim | pass | pass | refused | missing | 0.380922 | 2.444e-06 |  |
| chamfer/wide-sector-rim-distance-1-angle-45 | pass | pass | pass | missing | 0.136882 | 0.0105915 |  |
| chamfer/wide-sector-rim-distance-2-angle-30 | pass | pass | pass | missing | 0.174671 | 0.010727 |  |
| chamfer/wide-sector-rim-distance-3-angle-20 | pass | pass | pass | missing | 0.136486 | 0.0102404 |  |
| draft/boss-on-plate | pass | pass | pass | missing | 0.0100676 | 0.00529801 |  |
| draft/box-about-its-middle | pass | pass | pass | missing | 0.00241113 | 0.00439282 |  |
| draft/box-cross-drilled | pass | pass | pass | missing | 0.013705 | 0.00800364 |  |
| draft/box-four-sides | pass | pass | pass | missing | 0.00262606 | 0.0044405 |  |
| draft/box-one-side | pass | pass | pass | missing | 0.00277653 | 0.0038231 |  |
| draft/box-outward | pass | pass | pass | missing | 0.0024976 | 0.00430375 |  |
| draft/box-top-drafted-away | refused | refused | refused | missing | 0.00308329 | 0.00123568 | the constructor declined: A solid with faces replaced is not valid: 2 issues: LoopSelfInte |
| draft/cylinder-parted-both-ways | pass | pass | pass | missing | 0.00897209 | 0.00507883 |  |
| draft/hole-tapered | pass | pass | pass | missing | 0.0112402 | 0.00633704 |  |
| draft/l-block-sides | pass | pass | pass | missing | 0.00712431 | 0.00646351 |  |
| draft/l-block-sides-drafted-until-its-arms-close | refused | refused | pass | missing | 0.00666829 | 0.0347854 | the constructor declined: A solid with faces replaced is not valid: 2 issues: LoopSelfInte |
| draft/pocket-walls | pass | pass | pass | missing | 0.0159272 | 0.00828798 |  |
| draft/rounded-box-sides | pass | pass | pass | missing | 0.0115224 | 0.00960401 |  |
| draft/rounded-pocket-walls | pass | pass | pass | missing | 0.0339249 | 0.0160058 |  |
| draft/t-block-sides-drafted-until-its-bar-and-stem-close | refused | refused | pass | missing | 0.00752683 | 0.0357119 | the constructor declined: A solid with faces replaced is not valid: 4 issues: LoopSelfInte |
| edit/block-top-moved-up | pass | pass | wrong | missing | 0.0248022 | 0.00821677 |  |
| edit/hole-widened | pass | pass | wrong | missing | 0.0355863 | 0.00820851 |  |
| edit/l-block-riser-moved | pass | pass | pass | missing | 0.00645818 | 0.00654207 |  |
| feature/hole-through-the-upper-arm | pass | pass | pass | missing | 0.0131989 | 0.00723381 |  |
| feature/pad-down-to-cylinder | pass | pass | pass | missing | 0.039183 | 0.00920118 |  |
| feature/post-up-to-dome | pass | pass | pass | missing | 0.171723 | 0.0120184 |  |
| feature/rib-revolved-to-a-stop | pass | pass | pass | missing | 0.125574 | 0.0190035 |  |
| fillet/ball-and-post | pass | pass | pass | pass | 0.135736 | 0.0117783 |  |
| fillet/bezier-dome-one-edge | refused | refused | built | built | 0.342319 | 0.0558978 | the constructor declined: A rounded solid: a blend ends where its faces go on, and no othe |
| fillet/boss-s-curve | pass | pass | refused | pass | 0.250227 | 0.00228723 |  |
| fillet/box-all-edges | pass | pass | pass | pass | 2.50001 | 0.0108968 |  |
| fillet/box-one-edge | pass | pass | pass | pass | 0.0267048 | 0.00468092 |  |
| fillet/conic-edge | pass | pass | pass | pass | 0.0445237 | 0.0234567 |  |
| fillet/cylinder-rim | pass | pass | pass | pass | 0.118918 | 0.00368605 |  |
| fillet/cylinder-rim-to-dome | pass | pass | pass | pass | 0.0882786 | 0.00353441 |  |
| fillet/elliptic-boss-root | pass | pass | pass | missing | 1.26289 | 0.0302736 |  |
| fillet/elliptic-cylinder-rim | pass | pass | pass | missing | 1.14687 | 0.0100194 |  |
| fillet/elliptic-hole-rim | pass | pass | pass | missing | 1.66744 | 0.04645 |  |
| fillet/elliptic-section-cylinder-rim | pass | pass | pass | missing | 0.0900446 | 0.00332024 |  |
| fillet/eye-across-a-bar | pass | pass | pass | missing | 0.449878 | 0.0184702 |  |
| fillet/frame-rim-lobe-into-reverse-arc | pass | pass | pass | missing | 1.84006 | 0.0130436 |  |
| fillet/half-cylinder-every-edge-rounded | refused | refused | missing | missing | 0.033455 |  | the constructor declined: Rounds that meet at a vertex are closed between planar faces |
| fillet/hole-waist | pass | pass | refused | pass | 0.218182 | 0.00307725 |  |
| fillet/knife-edge | pass | pass | pass | missing | 0.0710118 | 0.00627301 |  |
| fillet/l-block-end-mixed-corner | pass | pass | pass | pass | 0.421512 | 0.02092 |  |
| fillet/l-block-inside-consumed | pass | pass | refused | pass | 0.0517004 | 0.00460471 |  |
| fillet/l-pocket-floor-round-as-tight-as-its-corners | pass | pass | pass | missing | 6.97146 | 0.0281411 |  |
| fillet/lobed-plate-rims | pass | pass | pass | missing | 5.77163 | 0.0191368 |  |
| fillet/nearly-flat-ridge | pass | pass | crashed | missing | 0.0324583 | 0.142978 |  |
| fillet/notched-cube-inside-corner | pass | pass | pass | pass | 0.304844 | 0.00986095 |  |
| fillet/nurbs-cylinder-rim | pass | pass | pass | pass | 0.899805 | 0.0307088 |  |
| fillet/octahedron-all-edges | pass | pass | pass | wrong | 3.34287 | 0.0184078 |  |
| fillet/parabolic-cylinder-rim | pass | pass | pass | missing | 0.0886469 | 0.00374868 |  |
| fillet/plate-full-round | pass | pass | refused | missing | 3.28442 | 0.00312607 |  |
| fillet/plate-rim-over-a-blended-lug | pass | pass | pass | missing | 2.88962 | 0.0227959 |  |
| fillet/pocket-floor-round-as-tight-as-its-corners | pass | pass | pass | missing | 4.04817 | 0.0150759 |  |
| fillet/rectangular-pyramid-all-edges | refused | refused | pass | wrong | 0.16341 | 0.0160724 | the constructor declined: No ball of the radius touches every face at a rounded vertex |
| fillet/round-swallowing-a-tiny-face | refused | refused | refused | missing | 0.00610476 | 0.00719602 | the constructor declined: A blend runs off a face of its edge |
| fillet/rounded-block-top-rim | pass | pass | pass | pass | 1.11218 | 0.00960507 |  |
| fillet/slab-half-round | pass | pass | refused | pass | 0.0463682 | 0.00131377 |  |
| fillet/sliver-strip | refused | refused | pass | pass | 0.11032 | 0.00529025 | the constructor declined: A rounded solid: a wedge is not cut: result fails the check: 1 i |
| fillet/spline-boss-rim | pass | pass | pass | missing | 1.32336 | 0.01171 |  |
| fillet/square-boss-root-mixed-corners | pass | pass | pass | pass | 2.73674 | 0.0121149 |  |
| fillet/tee-of-two-cylinders | pass | pass | wrong | pass | 3.02749 | 0.0328561 |  |
| fillet/vane-on-a-spherical-crown | refused | refused | built | missing | 0.251026 | 0.0550732 | the constructor declined: A rounded solid: a blend ends where its faces go on, and no othe |
| fillet/variable-radius-concave-edge | pass | pass | wrong | missing | 0.0604922 | 0.0174043 |  |
| fillet/variable-radius-edge | pass | pass | wrong | pass | 0.278172 | 0.0151578 |  |
| fillet/variable-radius-obtuse-edge | pass | pass | wrong | missing | 0.192909 | 0.0166356 |  |
| fillet/variable-radius-semicircular-rim | pass | pass | wrong | missing | 0.786115 | 0.0195707 |  |
| fillet/variable-radius-to-a-point | pass | pass | wrong | missing | 11.2694 | 0.0119641 |  |
| geometry/ellipsoid | pass | pass | pass | missing | 0.00042056 | 0.00329442 |  |
| geometry/ellipsoid-half | pass | pass | pass | missing | 0.010304 | 0.0348826 |  |
| geometry/elliptic-cylinder | pass | pass | pass | missing | 0.000691576 | 0.00301824 |  |
| geometry/elliptic-hole | pass | pass | pass | missing | 0.0176413 | 0.030778 |  |
| geometry/high-degree-bezier-dome | pass | pass | pass | missing | 0.0721989 | 0.0815542 |  |
| geometry/horn-torus | pass | pass | pass | missing | 0.000210397 | 0.00260759 |  |
| geometry/hyperboloid | pass | pass | pass | missing | 0.00097047 | 0.00344826 |  |
| geometry/hyperboloid-of-two-sheets | pass | pass | pass | missing | 0.000976953 | 0.00297593 |  |
| geometry/hyperboloid-ruled | pass | pass | pass | missing | 0.00228891 | 0.00383772 |  |
| geometry/lemon | pass | pass | pass | missing | 0.000851777 | 0.00273479 |  |
| geometry/nurbs-cone | pass | pass | pass | missing | 0.00131705 | 0.0121807 |  |
| geometry/nurbs-sphere | pass | pass | pass | missing | 0.0020401 | 0.00307437 |  |
| geometry/oblate-spheroid | pass | pass | pass | missing | 0.00044752 | 0.00274079 |  |
| geometry/paraboloid | pass | pass | pass | missing | 0.000827125 | 0.00296834 |  |
| geometry/periodic-bspline-prism | pass | pass | pass | missing | 0.00070227 | 0.00306246 |  |
| geometry/periodic-bspline-ring | pass | pass | pass | missing | 0.0013071 | 0.00343786 |  |
| geometry/saddle-drum | pass | pass | pass | missing | 0.016079 | 0.0425208 |  |
| geometry/saddle-drum-bored | pass | pass | pass | missing | 0.0484421 | 0.0661636 |  |
| geometry/spindle-torus | pass | pass | pass | missing | 0.000780621 | 0.00275406 |  |
| geometry/torus-nearly-horn | pass | pass | pass | missing | 0.000206001 | 0.00260414 |  |
| loft/slab-pinched-on-four-guides | pass | pass | pass | missing | 0.00769581 | 0.0887291 |  |
| loft/square-spire-on-four-guides | pass | pass | pass | missing | 0.0052777 | 0.0947078 |  |
| loft/square-to-octagon | pass | pass | pass | missing | 0.00527282 | 0.00563727 |  |
| loft/square-to-round | pass | pass | pass | missing | 0.00486034 | 0.00706414 |  |
| loft/square-to-round-three-times-larger | pass | pass | missing | missing | 0.00480024 |  |  |
| nurbs/bezier-dome | pass | pass | pass | missing | 0.000709383 | 0.0277561 |  |
| nurbs/bspline-dome | pass | pass | pass | missing | 0.000388227 | 0.0479677 |  |
| nurbs/cuspidal-patch-sliced-through-its-cusp | pass | pass | pass | missing | 0.0146236 | 0.0247997 |  |
| nurbs/drilled-dome | pass | pass | pass | missing | 0.013134 | 0.0468755 |  |
| nurbs/drum-in-a-nurbs-sleeve | refused | wrong | pass | missing | 1.30954 | 0.0483421 | bop::Report::failure: result is not a closed solid |
| nurbs/flat-bspline-slabs-united | pass | pass | pass | missing | 0.893762 | 0.0438125 |  |
| nurbs/folded-patch-notched-at-its-rim | pass | pass | wrong | missing | 0.0175822 | 0.0231487 |  |
| nurbs/groin-vault | pass | pass | wrong | missing | 0.0702627 | 0.426553 |  |
| nurbs/lens-of-two-nurbs-balls | pass | pass | pass | missing | 0.0194251 | 0.0613701 |  |
| nurbs/patch-over-a-near-layer-pierced | pass | pass | pass | missing | 0.0190015 | 0.0296284 |  |
| nurbs/pinched-patch-sliced-beside-its-pinch | pass | pass | pass | missing | 0.0163702 | 0.0342745 |  |
| nurbs/sliced-dome | pass | pass | pass | missing | 0.0130377 | 0.0557698 |  |
| nurbs/vault-tangent-plane | refused | pass | pass | missing | 0.0243839 | 0.0310183 | bop::Report::failure: a piece could not be told inside from outside the other operand |
| offset/ball-tipped-cone-shrunk-past-its-tip | refused | refused | pass | missing | 0.189236 | 0.00268094 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/ball-tipped-cone-shrunk-twice-its-tip | refused | refused | pass | missing | 0.188897 | 0.00266644 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/barrel-shrunk | refused | refused | missing | missing | 0.0971829 |  | BRep::offset declined: Inward joins require distinct two-face edges without seams or poles |
| offset/blind-bored-block-grown-past-its-bore | refused | refused | missing | missing | 0.0864872 |  | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/box-grown | pass | pass | pass | missing | 20.156 | 0.00995222 |  |
| offset/box-shrunk | pass | pass | pass | missing | 0.0635297 | 0.00704567 |  |
| offset/box-with-a-spheroidal-cavity-grown | refused | refused | missing | missing | 0.00937493 |  | BRep::offset declined: Native BRep offset requires shell selection for multiple solids or  |
| offset/box-with-a-spheroidal-cavity-shrunk | refused | refused | missing | missing | 0.00914055 |  | BRep::offset declined: Native BRep offset requires shell selection for multiple solids or  |
| offset/cone-grown | refused | refused | pass | missing | 0.035105 | 0.00348233 | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| offset/cylinder-cut-at-thirty-degrees-grown | refused | refused | pass | missing | 0.271135 | 0.00882734 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/cylinder-grown | pass | pass | pass | missing | 0.0376621 | 0.00360823 |  |
| offset/drilled-plate-grown | refused | refused | wrong | missing | 0.343273 | 0.0128624 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/drilled-plate-grown-by-its-hole | refused | refused | crashed | missing | 0.088276 | 0.124654 | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| offset/drilled-plate-grown-past-its-hole | refused | refused | crashed | missing | 0.0886995 | 0.153516 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/dumbbell-split | refused | refused | pass | missing | 0.444163 | 0.0267867 | BRep::offset declined: Inward arrangement has no single section-only region with the origi |
| offset/elliptic-cylinder-grown | refused | refused | pass | missing | 0.111737 | 0.00771384 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/elliptic-cylinder-shrunk | refused | refused | pass | missing | 0.199218 | 0.0357099 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/elliptic-cylinder-shrunk-past-its-curvature | refused | refused | timeout | missing | 0.0055056 | 0.0522166 | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| offset/flanged-drum-shrunk | refused | refused | wrong | missing | 0.229942 | 0.0127092 | BRep::offset declined: Inward construction requires one outer wire per source face; inward |
| offset/flat-elliptic-cylinder-grown | refused | refused | missing | missing | 0.13216 |  | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/grooved-drum-grown | refused | refused | wrong | missing | 0.452603 | 0.0147699 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/l-block-grown | refused | refused | pass | missing | 0.100931 | 0.0152893 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/l-block-shrunk | pass | pass | pass | missing | 0.174338 | 0.0114311 |  |
| offset/napkin-ring-grown | refused | refused | wrong | missing | 0.339591 | 0.00595238 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/nurbs-ball-grown | pass | pass | refused | missing | 0.0684484 | 0.00167104 |  |
| offset/oblate-spheroid-grown | refused | refused | missing | missing | 0.0666447 |  | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| offset/plate-with-a-square-hole-grown | refused | refused | missing | missing | 0.238559 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/plus-shaped-plate-grown | refused | refused | missing | missing | 0.403161 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/plus-shaped-plate-shrunk | pass | pass | missing | missing | 0.483277 |  |  |
| offset/recessed-plate-grown-past-its-recess | refused | refused | missing | missing | 0.090682 |  | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/slant-cut-cylinder-grown | refused | refused | pass | missing | 0.264628 | 0.0091969 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-a-half | refused | refused | pass | missing | 0.255583 | 0.00925443 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-four | refused | refused | pass | missing | 0.273844 | 0.00925917 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-one-and-a-half | refused | refused | pass | missing | 0.269966 | 0.00946009 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-two | refused | refused | pass | missing | 0.273523 | 0.00891505 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-past-its-ellipse-curvature | refused | refused | pass | missing | 0.261767 | 0.00915937 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/square-pocketed-block-grown | refused | refused | missing | missing | 0.192079 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/star-prism-grown | refused | refused | missing | missing | 0.269871 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/tetrahedron-grown | pass | pass | pass | missing | 10.1756 | 0.00822553 |  |
| offset/torus-grown-past-its-hole | refused | refused | wrong | missing | 0.00655542 | 0.00279571 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/torus-grown-to-its-hole | refused | refused | missing | missing | 0.0626741 |  | BRep::offset declined: BRep torus offset collapses or self-intersects |
| offset/torus-shrunk | pass | pass | pass | missing | 0.0962853 | 0.00278546 |  |
| offset/u-shaped-plate-grown | refused | refused | missing | missing | 0.155078 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/wide-hole-plate-grown-by-its-hole | refused | refused | missing | missing | 0.0741423 |  | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| parts/flange | pass | pass | pass | missing | 0.103018 | 0.021096 |  |
| parts/pin-lug | pass | pass | pass | missing | 0.00634571 | 0.0055671 |  |
| parts/pocketed-tray | pass | pass | pass | missing | 0.10112 | 0.0198256 |  |
| parts/shelf-bracket | pass | pass | pass | missing | 0.00251146 | 0.00432622 |  |
| parts/star-handle | pass | pass | pass | missing | 0.0175552 | 0.00871204 |  |
| parts/turned-shaft | pass | pass | pass | missing | 0.00204884 | 0.00364319 |  |
| parts/v-belt-pulley | pass | pass | pass | missing | 0.114089 | 0.00841948 |  |
| primitives/box | pass | pass | pass | pass | 0.000360683 | 0.00336998 |  |
| primitives/cone-frustum | pass | pass | pass | pass | 0.00028164 | 0.00275344 |  |
| primitives/cylinder | pass | pass | pass | pass | 0.000284006 | 0.00265502 |  |
| primitives/extruded-l | pass | pass | pass | pass | 0.00111692 | 0.00391702 |  |
| primitives/revolved-sector | pass | pass | pass | pass | 0.00161635 | 0.00393166 |  |
| primitives/revolved-washer | pass | pass | pass | pass | 0.00124527 | 0.0033394 |  |
| primitives/sphere | pass | pass | pass | pass | 0.00017065 | 0.00239663 |  |
| primitives/torus | pass | pass | pass | pass | 0.000217369 | 0.002528 |  |
| scale/balls-united-a-million-from-the-origin | pass | pass | pass | missing | 0.0185767 | 0.0125188 |  |
| scale/balls-united-tens-of-metres-across | pass | pass | pass | missing | 0.032708 | 0.016149 |  |
| scale/cylinders-crossed-a-million-from-the-origin | pass | pass | pass | missing | 0.0779302 | 0.0115613 |  |
| scale/micro-cylinder-rim-rounded-unequally | pass | pass | missing | missing | 0.0693372 |  |  |
| scale/micron-balls-united | pass | pass | pass | missing | 0.011246 | 0.00834762 |  |
| scale/micron-cylinders-crossed | pass | pass | pass | missing | 0.0122036 | 0.00725074 |  |
| scale/villarceau-half-torus-ten-thousand-times-larger | pass | pass | missing | missing | 0.0257666 |  |  |
| scale/viviani-common-a-thousand-times-larger | pass | pass | missing | missing | 0.0321097 |  |  |
| scale/viviani-cut-a-thousand-times-larger | pass | pass | missing | missing | 0.0300504 |  |  |
| scale/viviani-union-a-thousand-times-larger | pass | pass | missing | missing | 0.0310269 |  |  |
| shell/ball-tipped-cone-hollowed-past-its-tip | refused | refused | pass | missing | 0.154493 | 0.0102166 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/ball-tipped-cone-shelled-open-past-its-tip | refused | refused | pass | missing | 0.206712 | 0.011304 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/bored-frustum-sealed-below-its-opening | refused | refused | pass | missing | 0.03844 | 0.0128383 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/bored-frustum-sealed-below-its-opening-at-three-point-one-times-the-size | refused | refused | missing | missing | 0.0389453 |  | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/box-five-faces-open | refused | refused | pass | missing | 0.00334577 | 0.00469904 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/box-hairline-cavity | pass | pass | pass | missing | 0.156896 | 0.00721211 |  |
| shell/box-hollowed | pass | pass | pass | missing | 0.0710009 | 0.00786109 |  |
| shell/box-open-top | pass | pass | pass | missing | 0.166632 | 0.00729028 |  |
| shell/box-open-top-and-bottom | pass | pass | pass | missing | 0.150629 | 0.00697443 |  |
| shell/box-open-top-and-front | refused | refused | pass | missing | 0.00312419 | 0.00669942 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/box-open-top-outward | refused | refused | pass | missing | 0.00271543 | 0.00924483 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/box-open-top-outward-sharp | refused | refused | pass | missing | 0.00231086 | 0.00624614 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/box-paper-thin | pass | pass | pass | missing | 0.134536 | 0.00725912 |  |
| shell/box-walls-meeting | refused | refused | wrong | missing | 0.122345 | 0.00754813 | BRep::hollow declined: Inward section collapses between triple vertices; inward stage sync |
| shell/capsule-open-at-its-dome | refused | refused | pass | missing | 0.0235966 | 0.00708704 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/capsule-open-base | refused | refused | pass | missing | 0.234825 | 0.00630046 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/cone-open-base | refused | refused | pass | missing | 0.0713007 | 0.00494779 | BRep::hollow declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/cylinder-open-top | refused | refused | pass | missing | 0.0410922 | 0.00456726 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/cylinder-side-open | refused | refused | refused | missing | 0.00287188 | 0.000579232 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/drilled-block-open-at-its-bore | refused | refused | pass | missing | 0.0227166 | 0.0108143 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/drilled-block-open-top | refused | refused | pass | missing | 0.0253089 | 0.0106027 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/dumbbell-neck-filled | refused | refused | pass | missing | 1.06171 | 0.0226844 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/frustum-open-at-both-ends-closing-below-its-top | refused | refused | refused | missing | 0.165599 | 0.00279864 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/frustum-sealed-below-its-opening | refused | refused | wrong | missing | 0.200043 | 0.00414126 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/frustum-too-thick-to-hollow | refused | refused | pass | missing | 0.174159 | 0.00369041 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/half-torus-open-ends | refused | refused | pass | missing | 0.213095 | 0.00554096 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/hemisphere-open | refused | refused | pass | missing | 0.0794284 | 0.00482878 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/hemisphere-shelled-outward-open-at-its-dome | refused | refused | pass | missing | 0.0113093 | 0.00527918 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hemisphere-shelled-outward-open-at-its-dome-by-a-half | refused | refused | pass | missing | 0.011255 | 0.00530118 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hemisphere-shelled-outward-open-at-its-dome-by-two | refused | refused | pass | missing | 0.0137115 | 0.00530153 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hole-skin-merging-wall | refused | refused | pass | missing | 0.0264567 | 0.0118619 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/l-block-open-at-its-step-outward-sharp | refused | refused | wrong | missing | 0.0038684 | 0.00863444 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/l-block-open-at-its-step-sharp | refused | refused | wrong | missing | 0.34356 | 0.00872379 | BRep::hollow declined: Inward arrangement has no single section-only region with the origi |
| shell/l-block-open-top | refused | refused | pass | missing | 0.388038 | 0.0114148 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/l-block-open-top-sharp | refused | refused | pass | missing | 0.210371 | 0.0116567 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/oblate-spheroid-hollowed | refused | refused | missing | missing | 0.0680454 |  | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/prolate-spheroid-hollowed | refused | refused | missing | missing | 0.0669541 |  | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/sphere-hollowed | pass | pass | pass | missing | 0.0757108 | 0.00291357 |  |
| shell/sphere-open-at-a-cap | refused | refused | pass | missing | 0.0729478 | 0.0051257 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/sphere-opening-sealed | refused | refused | wrong | missing | 0.106631 | 0.00499491 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/sphere-pinhole-opening | refused | refused | pass | missing | 0.114859 | 0.005143 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/tall-frustum-sealed-below-its-opening | refused | refused | wrong | missing | 0.185556 | 0.00431452 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/torus-hollowed | pass | pass | pass | missing | 0.249416 | 0.00312384 |  |
| singular/ball-cut-aslant-through-a-pole | pass | pass | pass | missing | 0.00683907 | 0.00685678 |  |
| singular/ball-dimpled-a-hair-from-its-cutters-pole | pass | pass | missing | missing | 0.0191801 |  |  |
| singular/ball-halved-through-its-poles | pass | pass | pass | missing | 0.00450532 | 0.00460652 |  |
| singular/balls-meeting-through-a-pole | pass | pass | pass | missing | 0.00906525 | 0.0092022 |  |
| singular/cone-cut-aslant-through-its-apex | pass | pass | pass | missing | 0.00626933 | 0.00481455 |  |
| singular/cone-halved-through-its-apex | pass | pass | pass | missing | 0.00485552 | 0.00481005 |  |
| singular/cylinder-hoof | pass | pass | pass | missing | 0.00898632 | 0.00709641 |  |
| singular/napkin-ring-poles-near-its-rims | pass | pass | pass | missing | 0.0231051 | 0.0167078 |  |
| singular/napkin-ring-poles-on-its-rims | pass | pass | pass | missing | 0.0114668 | 0.00828319 |  |
| singular/saddle-drum-cut-level-through-its-saddle | pass | pass | pass | missing | 0.0461999 | 0.0591251 |  |
| singular/sectors-sharing-an-apex | pass | pass | pass | missing | 0.0593727 | 0.0383963 |  |
| singular/sectors-sharing-an-apex-ten-times-larger | pass | pass | missing | missing | 0.0692328 |  |  |
| spline/peanut-prism | pass | pass | pass | missing | 0.000878334 | 0.00323342 |  |
| spline/rational-cap | pass | pass | pass | missing | 0.000895239 | 0.00335384 |  |
| spline/rational-spheroid | pass | pass | pass | missing | 0.000947323 | 0.00340072 |  |
| spline/revolved-cubic-dome | pass | pass | pass | missing | 0.0010015 | 0.00328401 |  |
| sweep/circle-along-a-nearly-full-arc | pass | pass | missing | missing | 0.00164313 |  |  |
| sweep/circle-along-arc | pass | pass | pass | pass | 0.00158651 | 0.00358105 |  |
| sweep/duct-elbow | pass | pass | pass | pass | 0.00781073 | 0.00475151 |  |
| sweep/hollow-reducer | pass | pass | pass | pass | 0.0299964 | 0.0394625 |  |
| sweep/mitered-elbow | pass | pass | pass | pass | 0.00644653 | 0.00615652 |  |
| sweep/mitered-picture-frame | pass | pass | pass | pass | 0.0351242 | 0.017123 |  |
| sweep/mitered-pipe-on-cube-edges | pass | pass | pass | pass | 0.00376464 | 0.0177485 |  |
| sweep/square-along-a-nearly-full-arc | pass | pass | missing | missing | 0.00456299 |  |  |
| sweep/twisted-duct | pass | pass | pass | pass | 0.00335382 | 0.00460607 |  |
| swept/ball-swung-across-its-own-center-line | refused | refused | pass | missing | 0.128802 | 0.0853891 | the constructor declined: What a face sweeps could not be united with the solid: a piece c |
| swept/ball-swung-groove | pass | pass | pass | missing | 0.0566396 | 0.0261901 |  |
| swept/bar-plunged-aslant-into-plate | pass | pass | pass | missing | 0.0635868 | 0.0265979 |  |
| swept/bar-turned-facing-the-axis | refused | refused | pass | missing | 1.99194 | 0.266379 | the constructor declined: What a face sweeps could not be united with the solid: result is |
| swept/box-slid-along-its-face | pass | pass | missing | missing | 0.0203216 |  |  |
| swept/box-slid-aslant | pass | pass | pass | missing | 0.0296792 | 0.0161996 |  |
| swept/coin-turned-about-a-line-through-its-rim | refused | refused | pass | missing | 0.0024764 | 0.259255 | the constructor declined: A face of the solid leads its motion in part, along a contact th |
| swept/core-drill-pushed-aslant-through-plate | pass | pass | pass | missing | 0.0859091 | 0.017407 |  |
| swept/drill-pushed-through-plate | pass | pass | pass | missing | 0.0476501 | 0.00940199 |  |
| swept/drum-plunged-aslant-into-plate | pass | pass | pass | missing | 1.00043 | 0.164531 |  |
| swept/drum-pushed-through-plate | pass | pass | pass | missing | 0.0541671 | 0.0212033 |  |
| swept/drum-swung-partway-into-ring-sector | refused | wrong | pass | missing | 2.33711 | 0.0183388 | bop::Report::failure: result fails the check: 2 issues: ToleranceOutOfProportion, edge 4 t |
| swept/end-mill-slid-across-block | pass | pass | pass | missing | 0.137601 | 0.0201651 |  |
| swept/end-mill-turned-about-a-line-through-its-end | pass | pass | pass | missing | 0.144757 | 0.0223467 |  |
| swept/rod-spun-about-a-line-through-it | refused | refused | refused | missing | 0.028935 | 0.275995 | the constructor declined: A face of the solid still leads its motion in part after it is c |
| swept/rounded-block-slid-aslant | pass | pass | wrong | missing | 28.6346 | 0.0245606 |  |
| swept/square-bar-on-its-edge-swung | pass | pass | pass | missing | 0.180349 | 0.0265979 |  |
| swept/tilted-box-pushed-aslant-through-plate | pass | pass | pass | missing | 0.0809197 | 0.0215864 |  |
| swept/v-bit-engraving-stopped | refused | refused | pass | missing | 0.107941 | 0.0246047 | the constructor declined: What a face sweeps could not be united with the solid: result is |
| swept/v-wheel-slid-across-block | pass | pass | pass | missing | 0.22889 | 0.0195009 |  |
| tangent/ball-in-a-paraboloid-cup | pass | pass | pass | pass | 1.25463 | 0.0304622 |  |
| tangent/ball-in-band | pass | pass | pass | pass | 0.0190067 | 0.00628635 |  |
| tangent/bore-a-micron-from-the-wall | pass | pass | pass | wrong | 0.0103063 | 0.00507604 |  |
| tangent/coaxial-overlap | pass | pass | pass | pass | 0.00616612 | 0.00534341 |  |
| tangent/cone-hollowed-to-a-thousandth-wall | pass | pass | pass | missing | 0.0166648 | 0.0299512 |  |
| tangent/cone-tip-on-face | pass | pass | pass | pass | 0.00654439 | 0.00559642 |  |
| tangent/cube-turned-a-hair | pass | pass | pass | pass | 0.0222677 | 0.0121684 |  |
| tangent/cylinder-bored-to-a-ten-thousandth-wall | pass | pass | pass | missing | 0.0177655 | 0.0249821 |  |
| tangent/cylinder-bored-to-a-thirty-thousandth-wall | pass | pass | pass | missing | 0.0176121 | 0.01738 |  |
| tangent/cylinder-bored-to-a-thousandth-wall | pass | pass | pass | missing | 0.028398 | 0.050914 |  |
| tangent/cylinder-inscribed-through-a-cube | pass | pass | pass | pass | 0.0266016 | 0.0109463 |  |
| tangent/grazing-cylinders | pass | pass | pass | wrong | 0.00563471 | 0.0124386 |  |
| tangent/hairline-slot | pass | pass | pass | wrong | 0.00707849 | 0.00744461 |  |
| tangent/half-balls-overlapping | pass | pass | pass | pass | 0.0143308 | 0.00811876 |  |
| tangent/half-tori-overlapping | pass | pass | pass | pass | 0.0364393 | 0.0162207 |  |
| tangent/ice-cream-cone | pass | pass | pass | pass | 0.0177985 | 0.00713306 |  |
| tangent/inscribed-ball-common | pass | pass | pass | pass | 0.044524 | 0.00485108 |  |
| tangent/inscribed-ball-union | pass | pass | pass | pass | 0.0436938 | 0.00556965 |  |
| tangent/knife-edge-dish | pass | pass | pass | pass | 0.0118215 | 0.00491352 |  |
| tangent/midsphere-common | pass | pass | pass | pass | 0.0681074 | 0.0410376 |  |
| tangent/paraboloid-tip-a-ten-thousandth-high | pass | pass | pass | wrong | 0.00747141 | 0.0126314 |  |
| tangent/paraboloid-tip-on-face | pass | pass | pass | pass | 0.0173728 | 0.0267155 |  |
| tangent/pole-cap-a-ten-thousandth-high | pass | pass | pass | wrong | 0.00401988 | 0.00408358 |  |
| tangent/small-box-widened-a-hundredth-cut | pass | pass | pass | missing | 0.00924217 | 0.00594035 |  |
| tangent/small-cone-widened-a-hundredth-cut | pass | pass | pass | missing | 0.0276085 | 0.00870083 |  |
| tangent/small-cube-raised-a-hundredth-common | pass | pass | pass | missing | 0.00753487 | 0.00628075 |  |
| tangent/small-cube-raised-a-hundredth-cut | pass | pass | pass | missing | 0.00779416 | 0.00577047 |  |
| tangent/small-cube-raised-a-hundredth-united | pass | pass | pass | missing | 0.00977406 | 0.00696103 |  |
| tangent/small-cube-turned-about-its-edge-common | pass | pass | pass | missing | 0.00886537 | 0.00664143 |  |
| tangent/small-cylinder-raised-a-hundredth-common | pass | pass | pass | missing | 0.025047 | 0.00459453 |  |
| tangent/small-cylinder-raised-a-hundredth-cut | pass | pass | pass | missing | 0.0256267 | 0.00442547 |  |
| tangent/small-cylinder-raised-a-hundredth-united | pass | pass | pass | missing | 0.0223186 | 0.00475298 |  |
| tangent/small-cylinder-slid-a-fiftieth-common | pass | pass | pass | missing | 0.02696 | 0.0109941 |  |
| tangent/small-cylinder-slid-a-fiftieth-cut | pass | pass | pass | missing | 0.0217054 | 0.0107947 |  |
| tangent/small-cylinder-slid-a-fiftieth-united | pass | pass | pass | missing | 0.0226155 | 0.0118052 |  |
| tangent/small-cylinder-widened-a-hundredth-cut | pass | pass | pass | missing | 0.0216615 | 0.00644196 |  |
| tangent/tangent-tee-common | pass | pass | pass | wrong | 0.0263192 | 0.0309219 |  |
| tangent/tangent-tee-union | pass | pass | pass | refused | 0.0270726 | 0.0329574 |  |
| tangent/thin-lens | pass | pass | pass | wrong | 0.00763627 | 0.00568397 |  |
| tangent/torus-in-drum | pass | pass | pass | pass | 0.0967073 | 0.0238308 |  |
| tangent/torus-through-a-square-slab | pass | pass | pass | pass | 0.105731 | 0.0185564 |  |
| tangent/villarceau-half-torus | pass | pass | pass | wrong | 0.0127636 | 0.0393456 |  |
| tangent/viviani-common | pass | pass | pass | wrong | 0.0353473 | 0.0364323 |  |
| tangent/viviani-cut | pass | pass | pass | wrong | 0.0373239 | 0.0372925 |  |
| tangent/viviani-union | pass | pass | pass | wrong | 0.0294785 | 0.0386091 |  |
| tangent/wedge-a-millionth-steep | pass | pass | pass | wrong | 0.00616487 | 0.00544417 |  |
| thicken/cone-frustum | refused | refused | pass | missing | 0.180839 | 0.0034293 | brep_thicken::face declined: Surface offset refinement cannot meet sampled tolerance; comp |
| thicken/half-pipe-inward | pass | pass | pass | missing | 0.0328028 | 0.00420537 |  |
| thicken/half-pipe-outward | pass | pass | pass | missing | 0.02937 | 0.00429978 |  |
| thicken/hemisphere-both-sides | pass | pass | pass | missing | 0.503408 | 0.00370083 |  |
| thicken/hemisphere-to-its-center | refused | refused | wrong | missing | 0.0140572 | 0.00443148 | brep_thicken::face declined: BRep normal sweep reaches or crosses an analytic focal collap |
| thicken/parabolic-trough | pass | pass | pass | missing | 0.2334 | 0.0047295 |  |
| thicken/plate-with-holes | pass | pass | pass | missing | 0.0461479 | 0.00436785 |  |
| thicken/rectangle | pass | pass | pass | missing | 0.00854687 | 0.00371555 |  |
| thicken/sphere-skin | refused | refused | pass | missing | 0.0367158 | 0.00319298 | brep_thicken::face declined: Face thickening requires an open face with a nondegenerate fr |
| thicken/spherical-cap | pass | pass | pass | missing | 0.416433 | 0.0031768 |  |
| thicken/torus-inner-half | pass | pass | pass | missing | 0.854699 | 0.0033097 |  |
| thicken/tube | pass | pass | pass | missing | 0.0190528 | 0.00336008 |  |
