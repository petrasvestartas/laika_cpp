# laika_cpp on brep-bench

Counts are pass / built / refused / wrong / crashed / timeout / missing. OCCT and SMLib from the board (board.json); ours from harness/run.py:
laika_cpp refuses a result bop marks with Report::failure, as-is writes it as the answer.

| cases | n | laika_cpp | laika_cpp as-is | OCCT | SMLib |
|---|---|---|---|---|---|
| all cases | 581 | 208 / 0 / 373 / 0 / 0 / 0 / 0 | 209 / 0 / 370 / 2 / 0 / 0 / 0 | 432 / 3 / 58 / 35 / 9 / 1 / 43 | 85 / 1 / 2 / 18 / 0 / 0 / 475 |
| boolean-tagged | 199 | 130 / 0 / 69 / 0 / 0 / 0 / 0 | 131 / 0 / 66 / 2 / 0 / 0 / 0 | 157 / 1 / 27 / 3 / 1 / 0 / 10 | 44 / 0 / 1 / 13 / 0 / 0 / 141 |
| boolean/ category | 34 | 34 / 0 / 0 / 0 / 0 / 0 / 0 | 34 / 0 / 0 / 0 / 0 / 0 / 0 | 34 / 0 / 0 / 0 / 0 / 0 / 0 | 28 / 0 / 0 / 1 / 0 / 0 / 5 |
| cases built | 291 | 208 / 0 / 83 / 0 / 0 / 0 / 0 | 209 / 0 / 80 / 2 / 0 / 0 / 0 | 241 / 0 / 4 / 15 / 2 / 1 / 28 | 59 / 0 / 1 / 13 / 0 / 0 / 218 |
| cases built, the first runner's | 159 | 153 / 0 / 6 / 0 / 0 / 0 / 0 | 153 / 0 / 5 / 1 / 0 / 0 / 0 | 147 / 0 / 1 / 1 / 0 / 0 / 10 | 59 / 0 / 1 / 13 / 0 / 0 / 86 |

## Wrong and crashed

| case | ours | as-is | OCCT | SMLib | volume (ours / expected) | area (ours / expected) | why | our s | OCCT s |
|---|---|---|---|---|---|---|---|---|---|
| nurbs/drum-in-a-nurbs-sleeve | refused | wrong | pass | missing |  / 1237.79 |  / 697.434 | bop::Report::failure: result is not a closed solid | 1.68552 | 0.0483421 |
| swept/drum-swung-partway-into-ring-sector | refused | wrong | pass | missing |  / 71.733 |  / 177.363 | bop::Report::failure: result fails the check: 2 issues: ToleranceOutOfProportion, edge 4 t | 2.34068 | 0.0183388 |

## Cases built

| case | ours | as-is | OCCT | SMLib | our s | OCCT s | why |
|---|---|---|---|---|---|---|---|
| boolean/boss-on-a-lobe-of-the-same-radius | pass | pass | pass | missing | 0.0411894 | 0.0146815 |  |
| boolean/box-minus-through-cylinder | pass | pass | pass | pass | 0.0103992 | 0.00565663 |  |
| boolean/boxes-common | pass | pass | pass | pass | 0.00934584 | 0.00590275 |  |
| boolean/boxes-cut | pass | pass | pass | pass | 0.0106192 | 0.00618175 |  |
| boolean/boxes-sharing-a-face | pass | pass | pass | pass | 0.00970971 | 0.00542334 |  |
| boolean/boxes-sharing-part-of-a-face | pass | pass | pass | pass | 0.00696155 | 0.00607635 |  |
| boolean/boxes-union | pass | pass | pass | pass | 0.00825158 | 0.00725952 |  |
| boolean/chain-of-three-balls | pass | pass | pass | missing | 0.0307124 | 0.0176422 |  |
| boolean/chain-of-three-balls-halved | pass | pass | pass | missing | 0.069006 | 0.0230288 |  |
| boolean/countersink-undercutting-a-counterbore | pass | pass | pass | missing | 0.0513654 | 0.0249992 |  |
| boolean/cross-drilled-cube | pass | pass | pass | pass | 3.12645 | 0.324606 |  |
| boolean/drilled-plate | pass | pass | pass | pass | 0.141306 | 0.0276078 |  |
| boolean/elbow-tighter-than-its-tube | pass | pass | pass | missing | 0.165524 | 0.0419481 |  |
| boolean/golf-ball | pass | pass | pass | pass | 27.9817 | 1.26487 |  |
| boolean/half-cylinder-boss-tangent | pass | pass | pass | pass | 0.0166365 | 0.00789092 |  |
| boolean/half-torus | pass | pass | pass | pass | 0.00607875 | 0.00475227 |  |
| boolean/hemisphere | pass | pass | pass | pass | 0.00505826 | 0.0041331 |  |
| boolean/indexed-pattern | pass | pass | pass | pass | 0.0831531 | 0.0170396 |  |
| boolean/linked-tori | pass | pass | pass | pass | 0.0526098 | 0.00807058 |  |
| boolean/napkin-ring | pass | pass | pass | pass | 0.00718486 | 0.00508802 |  |
| boolean/nested-shells | pass | pass | pass | wrong | 0.0908887 | 0.00620291 |  |
| boolean/offset-hole-sphere | pass | pass | pass | pass | 0.0152444 | 0.0292291 |  |
| boolean/reuleaux-tetrahedron | pass | pass | pass | pass | 0.100617 | 0.039363 |  |
| boolean/ring-of-balls | pass | pass | pass | pass | 0.767138 | 0.0844742 |  |
| boolean/sphere-lens | pass | pass | pass | pass | 0.00974886 | 0.0104631 |  |
| boolean/sphere-pocket | pass | pass | pass | pass | 0.00916802 | 0.00518163 |  |
| boolean/spheres-union | pass | pass | pass | pass | 0.0187588 | 0.0108662 |  |
| boolean/steinmetz-common | pass | pass | pass | pass | 0.0185658 | 0.00986423 |  |
| boolean/steinmetz-union | pass | pass | pass | pass | 0.0215648 | 0.0111454 |  |
| boolean/stepped-shaft | pass | pass | pass | pass | 0.0123362 | 0.00444961 |  |
| boolean/tori-common | pass | pass | pass | pass | 0.0603124 | 0.0130418 |  |
| boolean/tube | pass | pass | pass | pass | 0.0120236 | 0.0051207 |  |
| boolean/tube-flush-ends | pass | pass | pass | pass | 0.0159765 | 0.00508279 |  |
| boolean/unequal-lens-aslant | pass | pass | pass | pass | 0.0133859 | 0.0152104 |  |
| chamfer/hole-through-post-at-plate-edge | pass | pass | pass | missing | 0.147358 | 0.0112271 |  |
| draft/boss-on-plate | pass | pass | pass | missing | 0.00552174 | 0.00529801 |  |
| feature/hole-through-the-upper-arm | pass | pass | pass | missing | 0.0190796 | 0.00723381 |  |
| feature/pad-down-to-cylinder | pass | pass | pass | missing | 0.0559869 | 0.00920118 |  |
| feature/post-up-to-dome | pass | pass | pass | missing | 0.185597 | 0.0120184 |  |
| feature/rib-revolved-to-a-stop | pass | pass | pass | missing | 0.108577 | 0.0190035 |  |
| geometry/ellipsoid | pass | pass | pass | missing | 0.000726965 | 0.00329442 |  |
| geometry/ellipsoid-half | pass | pass | pass | missing | 0.0187702 | 0.0348826 |  |
| geometry/elliptic-cylinder | pass | pass | pass | missing | 0.000981146 | 0.00301824 |  |
| geometry/elliptic-hole | pass | pass | pass | missing | 0.0353876 | 0.030778 |  |
| geometry/high-degree-bezier-dome | pass | pass | pass | missing | 0.0753702 | 0.0815542 |  |
| geometry/horn-torus | pass | pass | pass | missing | 0.000185153 | 0.00260759 |  |
| geometry/hyperboloid | pass | pass | pass | missing | 0.00119243 | 0.00344826 |  |
| geometry/hyperboloid-of-two-sheets | pass | pass | pass | missing | 0.00100254 | 0.00297593 |  |
| geometry/hyperboloid-ruled | pass | pass | pass | missing | 0.00138778 | 0.00383772 |  |
| geometry/lemon | pass | pass | pass | missing | 0.000809101 | 0.00273479 |  |
| geometry/nurbs-cone | pass | pass | pass | missing | 0.00114868 | 0.0121807 |  |
| geometry/nurbs-sphere | pass | pass | pass | missing | 0.00147489 | 0.00307437 |  |
| geometry/oblate-spheroid | pass | pass | pass | missing | 0.000432873 | 0.00274079 |  |
| geometry/paraboloid | pass | pass | pass | missing | 0.00105685 | 0.00296834 |  |
| geometry/periodic-bspline-prism | pass | pass | pass | missing | 0.000855067 | 0.00306246 |  |
| geometry/periodic-bspline-ring | pass | pass | pass | missing | 0.000721086 | 0.00343786 |  |
| geometry/saddle-drum | pass | pass | pass | missing | 0.0172357 | 0.0425208 |  |
| geometry/saddle-drum-bored | pass | pass | pass | missing | 0.0495889 | 0.0661636 |  |
| geometry/spindle-torus | pass | pass | pass | missing | 0.000814656 | 0.00275406 |  |
| geometry/torus-nearly-horn | pass | pass | pass | missing | 0.000152187 | 0.00260414 |  |
| loft/slab-pinched-on-four-guides | pass | pass | pass | missing | 0.00657422 | 0.0887291 |  |
| loft/square-spire-on-four-guides | pass | pass | pass | missing | 0.0156056 | 0.0947078 |  |
| loft/square-to-octagon | pass | pass | pass | missing | 0.016705 | 0.00563727 |  |
| loft/square-to-round | pass | pass | pass | missing | 0.00789834 | 0.00706414 |  |
| loft/square-to-round-three-times-larger | pass | pass | missing | missing | 0.00614185 |  |  |
| nurbs/bezier-dome | pass | pass | pass | missing | 0.00058512 | 0.0277561 |  |
| nurbs/bspline-dome | pass | pass | pass | missing | 0.000807007 | 0.0479677 |  |
| nurbs/cuspidal-patch-sliced-through-its-cusp | pass | pass | pass | missing | 0.0334357 | 0.0247997 |  |
| nurbs/drilled-dome | pass | pass | pass | missing | 0.0234867 | 0.0468755 |  |
| nurbs/drum-in-a-nurbs-sleeve | refused | wrong | pass | missing | 1.68552 | 0.0483421 | bop::Report::failure: result is not a closed solid |
| nurbs/flat-bspline-slabs-united | pass | pass | pass | missing | 0.848843 | 0.0438125 |  |
| nurbs/folded-patch-notched-at-its-rim | pass | pass | wrong | missing | 0.0179386 | 0.0231487 |  |
| nurbs/groin-vault | pass | pass | wrong | missing | 0.0570679 | 0.426553 |  |
| nurbs/lens-of-two-nurbs-balls | pass | pass | pass | missing | 0.0202238 | 0.0613701 |  |
| nurbs/patch-over-a-near-layer-pierced | pass | pass | pass | missing | 0.0263304 | 0.0296284 |  |
| nurbs/pinched-patch-sliced-beside-its-pinch | pass | pass | pass | missing | 0.0212527 | 0.0342745 |  |
| nurbs/sliced-dome | pass | pass | pass | missing | 0.0209195 | 0.0557698 |  |
| nurbs/vault-tangent-plane | refused | pass | pass | missing | 0.0447711 | 0.0310183 | bop::Report::failure: a piece could not be told inside from outside the other operand |
| offset/ball-tipped-cone-shrunk-past-its-tip | refused | refused | pass | missing | 0.216915 | 0.00268094 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/ball-tipped-cone-shrunk-twice-its-tip | refused | refused | pass | missing | 0.198059 | 0.00266644 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/barrel-shrunk | refused | refused | missing | missing | 0.133114 |  | BRep::offset declined: Inward joins require distinct two-face edges without seams or poles |
| offset/blind-bored-block-grown-past-its-bore | refused | refused | missing | missing | 0.0770004 |  | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/box-grown | pass | pass | pass | missing | 22.8614 | 0.00995222 |  |
| offset/box-shrunk | pass | pass | pass | missing | 0.069705 | 0.00704567 |  |
| offset/box-with-a-spheroidal-cavity-grown | refused | refused | missing | missing | 0.00985047 |  | BRep::offset declined: Native BRep offset requires shell selection for multiple solids or  |
| offset/box-with-a-spheroidal-cavity-shrunk | refused | refused | missing | missing | 0.0100654 |  | BRep::offset declined: Native BRep offset requires shell selection for multiple solids or  |
| offset/cone-grown | refused | refused | pass | missing | 0.0370601 | 0.00348233 | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| offset/cylinder-cut-at-thirty-degrees-grown | refused | refused | pass | missing | 0.24746 | 0.00882734 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/cylinder-grown | pass | pass | pass | missing | 0.0404717 | 0.00360823 |  |
| offset/drilled-plate-grown | refused | refused | wrong | missing | 0.350143 | 0.0128624 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/drilled-plate-grown-by-its-hole | refused | refused | crashed | missing | 0.0938524 | 0.124654 | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| offset/drilled-plate-grown-past-its-hole | refused | refused | crashed | missing | 0.101892 | 0.153516 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/dumbbell-split | refused | refused | pass | missing | 0.559097 | 0.0267867 | BRep::offset declined: Inward arrangement has no single section-only region with the origi |
| offset/elliptic-cylinder-grown | refused | refused | pass | missing | 0.152786 | 0.00771384 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/elliptic-cylinder-shrunk | refused | refused | pass | missing | 0.157908 | 0.0357099 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/elliptic-cylinder-shrunk-past-its-curvature | refused | refused | timeout | missing | 0.00553744 | 0.0522166 | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| offset/flanged-drum-shrunk | refused | refused | wrong | missing | 0.189265 | 0.0127092 | BRep::offset declined: Inward construction requires one outer wire per source face; inward |
| offset/flat-elliptic-cylinder-grown | refused | refused | missing | missing | 0.146721 |  | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/grooved-drum-grown | refused | refused | wrong | missing | 0.467522 | 0.0147699 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/l-block-grown | refused | refused | pass | missing | 0.161485 | 0.0152893 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/l-block-shrunk | pass | pass | pass | missing | 0.15989 | 0.0114311 |  |
| offset/napkin-ring-grown | refused | refused | wrong | missing | 0.368911 | 0.00595238 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/nurbs-ball-grown | pass | pass | refused | missing | 0.0731017 | 0.00167104 |  |
| offset/oblate-spheroid-grown | refused | refused | missing | missing | 0.0715324 |  | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| offset/plate-with-a-square-hole-grown | refused | refused | missing | missing | 0.179253 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/plus-shaped-plate-grown | refused | refused | missing | missing | 0.450288 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/plus-shaped-plate-shrunk | pass | pass | missing | missing | 0.448992 |  |  |
| offset/recessed-plate-grown-past-its-recess | refused | refused | missing | missing | 0.0977056 |  | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/slant-cut-cylinder-grown | refused | refused | pass | missing | 0.255691 | 0.0091969 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-a-half | refused | refused | pass | missing | 0.286595 | 0.00925443 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-four | refused | refused | pass | missing | 0.306585 | 0.00925917 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-one-and-a-half | refused | refused | pass | missing | 0.317998 | 0.00946009 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-two | refused | refused | pass | missing | 0.31942 | 0.00891505 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-past-its-ellipse-curvature | refused | refused | pass | missing | 0.320948 | 0.00915937 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/square-pocketed-block-grown | refused | refused | missing | missing | 0.188077 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/star-prism-grown | refused | refused | missing | missing | 0.228526 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/tetrahedron-grown | pass | pass | pass | missing | 10.4862 | 0.00822553 |  |
| offset/torus-grown-past-its-hole | refused | refused | wrong | missing | 0.00855521 | 0.00279571 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/torus-grown-to-its-hole | refused | refused | missing | missing | 0.14494 |  | BRep::offset declined: BRep torus offset collapses or self-intersects |
| offset/torus-shrunk | pass | pass | pass | missing | 0.136901 | 0.00278546 |  |
| offset/u-shaped-plate-grown | refused | refused | missing | missing | 0.235206 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/wide-hole-plate-grown-by-its-hole | refused | refused | missing | missing | 0.0953791 |  | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| parts/flange | pass | pass | pass | missing | 0.11897 | 0.021096 |  |
| parts/pin-lug | pass | pass | pass | missing | 0.00809215 | 0.0055671 |  |
| parts/pocketed-tray | pass | pass | pass | missing | 0.120364 | 0.0198256 |  |
| parts/shelf-bracket | pass | pass | pass | missing | 0.00309018 | 0.00432622 |  |
| parts/turned-shaft | pass | pass | pass | missing | 0.00213393 | 0.00364319 |  |
| parts/v-belt-pulley | pass | pass | pass | missing | 0.130465 | 0.00841948 |  |
| primitives/box | pass | pass | pass | pass | 0.000373991 | 0.00336998 |  |
| primitives/cone-frustum | pass | pass | pass | pass | 0.000332917 | 0.00275344 |  |
| primitives/cylinder | pass | pass | pass | pass | 0.000274004 | 0.00265502 |  |
| primitives/extruded-l | pass | pass | pass | pass | 0.00171535 | 0.00391702 |  |
| primitives/revolved-sector | pass | pass | pass | pass | 0.00285469 | 0.00393166 |  |
| primitives/revolved-washer | pass | pass | pass | pass | 0.00119257 | 0.0033394 |  |
| primitives/sphere | pass | pass | pass | pass | 0.000207724 | 0.00239663 |  |
| primitives/torus | pass | pass | pass | pass | 0.00017932 | 0.002528 |  |
| scale/balls-united-a-million-from-the-origin | pass | pass | pass | missing | 0.0179519 | 0.0125188 |  |
| scale/balls-united-tens-of-metres-across | pass | pass | pass | missing | 0.0334024 | 0.016149 |  |
| scale/cylinders-crossed-a-million-from-the-origin | pass | pass | pass | missing | 0.0626024 | 0.0115613 |  |
| scale/micron-balls-united | pass | pass | pass | missing | 0.0111321 | 0.00834762 |  |
| scale/micron-cylinders-crossed | pass | pass | pass | missing | 0.0094131 | 0.00725074 |  |
| scale/villarceau-half-torus-ten-thousand-times-larger | pass | pass | missing | missing | 0.0253569 |  |  |
| scale/viviani-common-a-thousand-times-larger | pass | pass | missing | missing | 0.0307154 |  |  |
| scale/viviani-cut-a-thousand-times-larger | pass | pass | missing | missing | 0.0291802 |  |  |
| scale/viviani-union-a-thousand-times-larger | pass | pass | missing | missing | 0.0304544 |  |  |
| shell/ball-tipped-cone-hollowed-past-its-tip | refused | refused | pass | missing | 0.186994 | 0.0102166 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/ball-tipped-cone-shelled-open-past-its-tip | refused | refused | pass | missing | 0.197634 | 0.011304 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/bored-frustum-sealed-below-its-opening | refused | refused | pass | missing | 0.0389874 | 0.0128383 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/bored-frustum-sealed-below-its-opening-at-three-point-one-times-the-size | refused | refused | missing | missing | 0.0369193 |  | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/box-five-faces-open | refused | refused | pass | missing | 0.00428212 | 0.00469904 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/box-hairline-cavity | pass | pass | pass | missing | 0.163162 | 0.00721211 |  |
| shell/box-hollowed | pass | pass | pass | missing | 0.0787108 | 0.00786109 |  |
| shell/box-open-top | pass | pass | pass | missing | 0.128804 | 0.00729028 |  |
| shell/box-open-top-and-bottom | pass | pass | pass | missing | 0.154039 | 0.00697443 |  |
| shell/box-open-top-and-front | refused | refused | pass | missing | 0.00321548 | 0.00669942 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/box-open-top-outward | refused | refused | pass | missing | 0.00293551 | 0.00924483 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/box-open-top-outward-sharp | refused | refused | pass | missing | 0.00279508 | 0.00624614 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/box-paper-thin | pass | pass | pass | missing | 0.170657 | 0.00725912 |  |
| shell/box-walls-meeting | refused | refused | wrong | missing | 0.0999872 | 0.00754813 | BRep::hollow declined: Inward section collapses between triple vertices; inward stage sync |
| shell/capsule-open-at-its-dome | refused | refused | pass | missing | 0.0236798 | 0.00708704 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/capsule-open-base | refused | refused | pass | missing | 0.281477 | 0.00630046 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/cone-open-base | refused | refused | pass | missing | 0.0787218 | 0.00494779 | BRep::hollow declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/cylinder-open-top | refused | refused | pass | missing | 0.0513946 | 0.00456726 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/cylinder-side-open | refused | refused | refused | missing | 0.00318375 | 0.000579232 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/drilled-block-open-at-its-bore | refused | refused | pass | missing | 0.0315293 | 0.0108143 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/drilled-block-open-top | refused | refused | pass | missing | 0.0303683 | 0.0106027 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/dumbbell-neck-filled | refused | refused | pass | missing | 0.97221 | 0.0226844 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/frustum-open-at-both-ends-closing-below-its-top | refused | refused | refused | missing | 0.330452 | 0.00279864 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/frustum-sealed-below-its-opening | refused | refused | wrong | missing | 0.281095 | 0.00414126 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/frustum-too-thick-to-hollow | refused | refused | pass | missing | 0.174492 | 0.00369041 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/half-torus-open-ends | refused | refused | pass | missing | 0.215164 | 0.00554096 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/hemisphere-open | refused | refused | pass | missing | 0.0979351 | 0.00482878 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/hemisphere-shelled-outward-open-at-its-dome | refused | refused | pass | missing | 0.0273011 | 0.00527918 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hemisphere-shelled-outward-open-at-its-dome-by-a-half | refused | refused | pass | missing | 0.0147733 | 0.00530118 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hemisphere-shelled-outward-open-at-its-dome-by-two | refused | refused | pass | missing | 0.0292672 | 0.00530153 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hole-skin-merging-wall | refused | refused | pass | missing | 0.0259465 | 0.0118619 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/l-block-open-at-its-step-outward-sharp | refused | refused | wrong | missing | 0.00884737 | 0.00863444 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/l-block-open-at-its-step-sharp | refused | refused | wrong | missing | 0.213207 | 0.00872379 | BRep::hollow declined: Inward arrangement has no single section-only region with the origi |
| shell/l-block-open-top | refused | refused | pass | missing | 0.289542 | 0.0114148 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/l-block-open-top-sharp | refused | refused | pass | missing | 0.274292 | 0.0116567 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/oblate-spheroid-hollowed | refused | refused | missing | missing | 0.0719946 |  | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/prolate-spheroid-hollowed | refused | refused | missing | missing | 0.0750041 |  | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/sphere-hollowed | pass | pass | pass | missing | 0.114745 | 0.00291357 |  |
| shell/sphere-open-at-a-cap | refused | refused | pass | missing | 0.100588 | 0.0051257 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/sphere-opening-sealed | refused | refused | wrong | missing | 0.116293 | 0.00499491 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/sphere-pinhole-opening | refused | refused | pass | missing | 0.125774 | 0.005143 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/tall-frustum-sealed-below-its-opening | refused | refused | wrong | missing | 0.232571 | 0.00431452 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/torus-hollowed | pass | pass | pass | missing | 0.264698 | 0.00312384 |  |
| singular/ball-cut-aslant-through-a-pole | pass | pass | pass | missing | 0.00761507 | 0.00685678 |  |
| singular/ball-dimpled-a-hair-from-its-cutters-pole | pass | pass | missing | missing | 0.0191918 |  |  |
| singular/ball-halved-through-its-poles | pass | pass | pass | missing | 0.00434324 | 0.00460652 |  |
| singular/balls-meeting-through-a-pole | pass | pass | pass | missing | 0.0377239 | 0.0092022 |  |
| singular/cone-cut-aslant-through-its-apex | pass | pass | pass | missing | 0.00664878 | 0.00481455 |  |
| singular/cone-halved-through-its-apex | pass | pass | pass | missing | 0.00629302 | 0.00481005 |  |
| singular/cylinder-hoof | pass | pass | pass | missing | 0.0109325 | 0.00709641 |  |
| singular/napkin-ring-poles-near-its-rims | pass | pass | pass | missing | 0.019868 | 0.0167078 |  |
| singular/napkin-ring-poles-on-its-rims | pass | pass | pass | missing | 0.0099312 | 0.00828319 |  |
| singular/saddle-drum-cut-level-through-its-saddle | pass | pass | pass | missing | 0.0552604 | 0.0591251 |  |
| singular/sectors-sharing-an-apex | pass | pass | pass | missing | 0.0736696 | 0.0383963 |  |
| singular/sectors-sharing-an-apex-ten-times-larger | pass | pass | missing | missing | 0.0896328 |  |  |
| spline/peanut-prism | pass | pass | pass | missing | 0.000922476 | 0.00323342 |  |
| spline/rational-cap | pass | pass | pass | missing | 0.000868631 | 0.00335384 |  |
| spline/rational-spheroid | pass | pass | pass | missing | 0.000858819 | 0.00340072 |  |
| spline/revolved-cubic-dome | pass | pass | pass | missing | 0.00155084 | 0.00328401 |  |
| sweep/circle-along-a-nearly-full-arc | pass | pass | missing | missing | 0.00184351 |  |  |
| sweep/circle-along-arc | pass | pass | pass | pass | 0.00137693 | 0.00358105 |  |
| sweep/duct-elbow | pass | pass | pass | pass | 0.0139176 | 0.00475151 |  |
| sweep/hollow-reducer | pass | pass | pass | pass | 0.0437505 | 0.0394625 |  |
| sweep/mitered-elbow | pass | pass | pass | pass | 0.00649655 | 0.00615652 |  |
| sweep/mitered-picture-frame | pass | pass | pass | pass | 0.0353778 | 0.017123 |  |
| sweep/mitered-pipe-on-cube-edges | pass | pass | pass | pass | 0.0077699 | 0.0177485 |  |
| sweep/square-along-a-nearly-full-arc | pass | pass | missing | missing | 0.00511435 |  |  |
| sweep/twisted-duct | pass | pass | pass | pass | 0.00816793 | 0.00460607 |  |
| swept/ball-swung-across-its-own-center-line | refused | refused | pass | missing | 0.153342 | 0.0853891 | the constructor declined: What a face sweeps could not be united with the solid: a piece c |
| swept/ball-swung-groove | pass | pass | pass | missing | 0.0534331 | 0.0261901 |  |
| swept/bar-plunged-aslant-into-plate | pass | pass | pass | missing | 0.0632363 | 0.0265979 |  |
| swept/bar-turned-facing-the-axis | refused | refused | pass | missing | 2.48056 | 0.266379 | the constructor declined: What a face sweeps could not be united with the solid: result is |
| swept/box-slid-along-its-face | pass | pass | missing | missing | 0.0255543 |  |  |
| swept/box-slid-aslant | pass | pass | pass | missing | 0.0400008 | 0.0161996 |  |
| swept/coin-turned-about-a-line-through-its-rim | refused | refused | pass | missing | 0.00234374 | 0.259255 | the constructor declined: A face of the solid leads its motion in part, along a contact th |
| swept/core-drill-pushed-aslant-through-plate | pass | pass | pass | missing | 0.0751941 | 0.017407 |  |
| swept/drill-pushed-through-plate | pass | pass | pass | missing | 0.0677925 | 0.00940199 |  |
| swept/drum-plunged-aslant-into-plate | pass | pass | pass | missing | 0.968953 | 0.164531 |  |
| swept/drum-pushed-through-plate | pass | pass | pass | missing | 0.0824739 | 0.0212033 |  |
| swept/drum-swung-partway-into-ring-sector | refused | wrong | pass | missing | 2.34068 | 0.0183388 | bop::Report::failure: result fails the check: 2 issues: ToleranceOutOfProportion, edge 4 t |
| swept/end-mill-slid-across-block | pass | pass | pass | missing | 0.156305 | 0.0201651 |  |
| swept/end-mill-turned-about-a-line-through-its-end | pass | pass | pass | missing | 0.121306 | 0.0223467 |  |
| swept/rod-spun-about-a-line-through-it | refused | refused | refused | missing | 0.0388986 | 0.275995 | the constructor declined: A face of the solid still leads its motion in part after it is c |
| swept/rounded-block-slid-aslant | pass | pass | wrong | missing | 30.0995 | 0.0245606 |  |
| swept/square-bar-on-its-edge-swung | pass | pass | pass | missing | 0.178902 | 0.0265979 |  |
| swept/tilted-box-pushed-aslant-through-plate | pass | pass | pass | missing | 0.0899003 | 0.0215864 |  |
| swept/v-bit-engraving-stopped | refused | refused | pass | missing | 0.061492 | 0.0246047 | the constructor declined: What a face sweeps could not be united with the solid: result is |
| swept/v-wheel-slid-across-block | pass | pass | pass | missing | 0.292579 | 0.0195009 |  |
| tangent/ball-in-a-paraboloid-cup | pass | pass | pass | pass | 1.44199 | 0.0304622 |  |
| tangent/ball-in-band | pass | pass | pass | pass | 0.0186271 | 0.00628635 |  |
| tangent/bore-a-micron-from-the-wall | pass | pass | pass | wrong | 0.0125173 | 0.00507604 |  |
| tangent/coaxial-overlap | pass | pass | pass | pass | 0.00605793 | 0.00534341 |  |
| tangent/cone-hollowed-to-a-thousandth-wall | pass | pass | pass | missing | 0.0181321 | 0.0299512 |  |
| tangent/cone-tip-on-face | pass | pass | pass | pass | 0.0143082 | 0.00559642 |  |
| tangent/cube-turned-a-hair | pass | pass | pass | pass | 0.0237215 | 0.0121684 |  |
| tangent/cylinder-bored-to-a-ten-thousandth-wall | pass | pass | pass | missing | 0.0151618 | 0.0249821 |  |
| tangent/cylinder-bored-to-a-thirty-thousandth-wall | pass | pass | pass | missing | 0.0212498 | 0.01738 |  |
| tangent/cylinder-bored-to-a-thousandth-wall | pass | pass | pass | missing | 0.0188889 | 0.050914 |  |
| tangent/cylinder-inscribed-through-a-cube | pass | pass | pass | pass | 0.0350432 | 0.0109463 |  |
| tangent/grazing-cylinders | pass | pass | pass | wrong | 0.00550018 | 0.0124386 |  |
| tangent/hairline-slot | pass | pass | pass | wrong | 0.00990825 | 0.00744461 |  |
| tangent/half-balls-overlapping | pass | pass | pass | pass | 0.0162094 | 0.00811876 |  |
| tangent/half-tori-overlapping | pass | pass | pass | pass | 0.0323815 | 0.0162207 |  |
| tangent/ice-cream-cone | pass | pass | pass | pass | 0.0202145 | 0.00713306 |  |
| tangent/inscribed-ball-common | pass | pass | pass | pass | 0.0444279 | 0.00485108 |  |
| tangent/inscribed-ball-union | pass | pass | pass | pass | 0.0534606 | 0.00556965 |  |
| tangent/knife-edge-dish | pass | pass | pass | pass | 0.0141554 | 0.00491352 |  |
| tangent/midsphere-common | pass | pass | pass | pass | 0.0876216 | 0.0410376 |  |
| tangent/paraboloid-tip-a-ten-thousandth-high | pass | pass | pass | wrong | 0.00929215 | 0.0126314 |  |
| tangent/paraboloid-tip-on-face | pass | pass | pass | pass | 0.0216497 | 0.0267155 |  |
| tangent/pole-cap-a-ten-thousandth-high | pass | pass | pass | wrong | 0.00719291 | 0.00408358 |  |
| tangent/small-box-widened-a-hundredth-cut | pass | pass | pass | missing | 0.0148405 | 0.00594035 |  |
| tangent/small-cone-widened-a-hundredth-cut | pass | pass | pass | missing | 0.0432114 | 0.00870083 |  |
| tangent/small-cube-raised-a-hundredth-common | pass | pass | pass | missing | 0.00855919 | 0.00628075 |  |
| tangent/small-cube-raised-a-hundredth-cut | pass | pass | pass | missing | 0.00738891 | 0.00577047 |  |
| tangent/small-cube-raised-a-hundredth-united | pass | pass | pass | missing | 0.0103534 | 0.00696103 |  |
| tangent/small-cube-turned-about-its-edge-common | pass | pass | pass | missing | 0.00936601 | 0.00664143 |  |
| tangent/small-cylinder-raised-a-hundredth-common | pass | pass | pass | missing | 0.026074 | 0.00459453 |  |
| tangent/small-cylinder-raised-a-hundredth-cut | pass | pass | pass | missing | 0.0266152 | 0.00442547 |  |
| tangent/small-cylinder-raised-a-hundredth-united | pass | pass | pass | missing | 0.0275761 | 0.00475298 |  |
| tangent/small-cylinder-slid-a-fiftieth-common | pass | pass | pass | missing | 0.037291 | 0.0109941 |  |
| tangent/small-cylinder-slid-a-fiftieth-cut | pass | pass | pass | missing | 0.0328152 | 0.0107947 |  |
| tangent/small-cylinder-slid-a-fiftieth-united | pass | pass | pass | missing | 0.034572 | 0.0118052 |  |
| tangent/small-cylinder-widened-a-hundredth-cut | pass | pass | pass | missing | 0.0298891 | 0.00644196 |  |
| tangent/tangent-tee-common | pass | pass | pass | wrong | 0.0360748 | 0.0309219 |  |
| tangent/tangent-tee-union | pass | pass | pass | refused | 0.0425068 | 0.0329574 |  |
| tangent/thin-lens | pass | pass | pass | wrong | 0.00817348 | 0.00568397 |  |
| tangent/torus-in-drum | pass | pass | pass | pass | 0.0844171 | 0.0238308 |  |
| tangent/torus-through-a-square-slab | pass | pass | pass | pass | 0.101577 | 0.0185564 |  |
| tangent/villarceau-half-torus | pass | pass | pass | wrong | 0.0129085 | 0.0393456 |  |
| tangent/viviani-common | pass | pass | pass | wrong | 0.0300711 | 0.0364323 |  |
| tangent/viviani-cut | pass | pass | pass | wrong | 0.0287066 | 0.0372925 |  |
| tangent/viviani-union | pass | pass | pass | wrong | 0.0302563 | 0.0386091 |  |
| tangent/wedge-a-millionth-steep | pass | pass | pass | wrong | 0.00614087 | 0.00544417 |  |
| thicken/cone-frustum | refused | refused | pass | missing | 0.100517 | 0.0034293 | brep_thicken::face declined: Surface offset refinement cannot meet sampled tolerance; comp |
| thicken/half-pipe-inward | pass | pass | pass | missing | 0.0266155 | 0.00420537 |  |
| thicken/half-pipe-outward | pass | pass | pass | missing | 0.0237477 | 0.00429978 |  |
| thicken/hemisphere-both-sides | pass | pass | pass | missing | 0.500343 | 0.00370083 |  |
| thicken/hemisphere-to-its-center | refused | refused | wrong | missing | 0.0142574 | 0.00443148 | brep_thicken::face declined: BRep normal sweep reaches or crosses an analytic focal collap |
| thicken/parabolic-trough | pass | pass | pass | missing | 0.217439 | 0.0047295 |  |
| thicken/plate-with-holes | pass | pass | pass | missing | 0.0488228 | 0.00436785 |  |
| thicken/rectangle | pass | pass | pass | missing | 0.00889846 | 0.00371555 |  |
| thicken/sphere-skin | refused | refused | pass | missing | 0.0451364 | 0.00319298 | brep_thicken::face declined: Face thickening requires an open face with a nondegenerate fr |
| thicken/spherical-cap | pass | pass | pass | missing | 0.529346 | 0.0031768 |  |
| thicken/torus-inner-half | pass | pass | pass | missing | 0.864169 | 0.0033097 |  |
| thicken/tube | pass | pass | pass | missing | 0.023212 | 0.00336008 |  |
