# laika_cpp on brep-bench

Counts are pass / built / refused / wrong / crashed / timeout / missing. OCCT and SMLib from the board (board.json); ours from harness/run.py:
laika_cpp refuses a result bop marks with Report::failure, as-is writes it as the answer.

| cases | n | laika_cpp | laika_cpp as-is | OCCT | SMLib |
|---|---|---|---|---|---|
| all cases | 581 | 146 / 0 / 435 / 0 / 0 / 0 / 0 | 146 / 0 / 435 / 0 / 0 / 0 / 0 | 432 / 3 / 58 / 35 / 9 / 1 / 43 | 85 / 1 / 2 / 18 / 0 / 0 / 475 |
| boolean-tagged | 199 | 108 / 0 / 91 / 0 / 0 / 0 / 0 | 108 / 0 / 91 / 0 / 0 / 0 / 0 | 157 / 1 / 27 / 3 / 1 / 0 / 10 | 44 / 0 / 1 / 13 / 0 / 0 / 141 |
| boolean/ category | 34 | 33 / 0 / 1 / 0 / 0 / 0 / 0 | 33 / 0 / 1 / 0 / 0 / 0 / 0 | 34 / 0 / 0 / 0 / 0 / 0 / 0 | 28 / 0 / 0 / 1 / 0 / 0 / 5 |
| cases built | 221 | 146 / 0 / 75 / 0 / 0 / 0 / 0 | 146 / 0 / 75 / 0 / 0 / 0 / 0 | 180 / 0 / 2 / 12 / 2 / 1 / 24 | 50 / 0 / 1 / 12 / 0 / 0 / 158 |
| cases built, the first runner's | 111 | 111 / 0 / 0 / 0 / 0 / 0 / 0 | 111 / 0 / 0 / 0 / 0 / 0 / 0 | 105 / 0 / 0 / 0 / 0 / 0 / 6 | 50 / 0 / 1 / 12 / 0 / 0 / 48 |

## Wrong and crashed

| case | ours | as-is | OCCT | SMLib | volume (ours / expected) | area (ours / expected) | why | our s | OCCT s |
|---|---|---|---|---|---|---|---|---|---|

## Cases built

| case | ours | as-is | OCCT | SMLib | our s | OCCT s | why |
|---|---|---|---|---|---|---|---|
| boolean/boss-on-a-lobe-of-the-same-radius | pass | pass | pass | missing | 0.327246 | 0.0146815 |  |
| boolean/box-minus-through-cylinder | pass | pass | pass | pass | 0.00754607 | 0.00565663 |  |
| boolean/boxes-common | pass | pass | pass | pass | 0.00649338 | 0.00590275 |  |
| boolean/boxes-cut | pass | pass | pass | pass | 0.0115471 | 0.00618175 |  |
| boolean/boxes-sharing-a-face | pass | pass | pass | pass | 0.0119979 | 0.00542334 |  |
| boolean/boxes-sharing-part-of-a-face | pass | pass | pass | pass | 0.0133368 | 0.00607635 |  |
| boolean/boxes-union | pass | pass | pass | pass | 0.014753 | 0.00725952 |  |
| boolean/chain-of-three-balls | pass | pass | pass | missing | 0.0368092 | 0.0176422 |  |
| boolean/chain-of-three-balls-halved | pass | pass | pass | missing | 0.0854047 | 0.0230288 |  |
| boolean/countersink-undercutting-a-counterbore | pass | pass | pass | missing | 0.0795737 | 0.0249992 |  |
| boolean/cross-drilled-cube | pass | pass | pass | pass | 3.35606 | 0.324606 |  |
| boolean/drilled-plate | pass | pass | pass | pass | 0.133077 | 0.0276078 |  |
| boolean/golf-ball | pass | pass | pass | pass | 29.4564 | 1.26487 |  |
| boolean/half-cylinder-boss-tangent | pass | pass | pass | pass | 0.0167935 | 0.00789092 |  |
| boolean/half-torus | pass | pass | pass | pass | 0.00775861 | 0.00475227 |  |
| boolean/hemisphere | pass | pass | pass | pass | 0.00444894 | 0.0041331 |  |
| boolean/indexed-pattern | pass | pass | pass | pass | 0.115362 | 0.0170396 |  |
| boolean/linked-tori | pass | pass | pass | pass | 0.101511 | 0.00807058 |  |
| boolean/napkin-ring | pass | pass | pass | pass | 0.00685425 | 0.00508802 |  |
| boolean/nested-shells | pass | pass | pass | wrong | 0.103043 | 0.00620291 |  |
| boolean/offset-hole-sphere | pass | pass | pass | pass | 0.0186117 | 0.0292291 |  |
| boolean/reuleaux-tetrahedron | pass | pass | pass | pass | 0.126949 | 0.039363 |  |
| boolean/ring-of-balls | pass | pass | pass | pass | 0.910777 | 0.0844742 |  |
| boolean/sphere-lens | pass | pass | pass | pass | 0.0113547 | 0.0104631 |  |
| boolean/sphere-pocket | pass | pass | pass | pass | 0.00503429 | 0.00518163 |  |
| boolean/spheres-union | pass | pass | pass | pass | 0.0101207 | 0.0108662 |  |
| boolean/steinmetz-common | pass | pass | pass | pass | 0.0110315 | 0.00986423 |  |
| boolean/steinmetz-union | pass | pass | pass | pass | 0.0139785 | 0.0111454 |  |
| boolean/stepped-shaft | pass | pass | pass | pass | 0.00661866 | 0.00444961 |  |
| boolean/tori-common | pass | pass | pass | pass | 0.0535395 | 0.0130418 |  |
| boolean/tube | pass | pass | pass | pass | 0.00755149 | 0.0051207 |  |
| boolean/tube-flush-ends | pass | pass | pass | pass | 0.00917866 | 0.00508279 |  |
| boolean/unequal-lens-aslant | pass | pass | pass | pass | 0.0128219 | 0.0152104 |  |
| chamfer/hole-through-post-at-plate-edge | pass | pass | pass | missing | 0.227381 | 0.0112271 |  |
| draft/boss-on-plate | pass | pass | pass | missing | 0.0068119 | 0.00529801 |  |
| feature/hole-through-the-upper-arm | pass | pass | pass | missing | 0.0138365 | 0.00723381 |  |
| geometry/ellipsoid | pass | pass | pass | missing | 0.000580597 | 0.00329442 |  |
| geometry/ellipsoid-half | pass | pass | pass | missing | 0.0136583 | 0.0348826 |  |
| geometry/elliptic-cylinder | pass | pass | pass | missing | 0.000951759 | 0.00301824 |  |
| geometry/elliptic-hole | pass | pass | pass | missing | 0.0230327 | 0.030778 |  |
| geometry/horn-torus | pass | pass | pass | missing | 0.000190883 | 0.00260759 |  |
| geometry/oblate-spheroid | pass | pass | pass | missing | 0.000526201 | 0.00274079 |  |
| geometry/saddle-drum | pass | pass | pass | missing | 0.0163285 | 0.0425208 |  |
| geometry/saddle-drum-bored | pass | pass | pass | missing | 0.0522899 | 0.0661636 |  |
| geometry/torus-nearly-horn | pass | pass | pass | missing | 0.000230841 | 0.00260414 |  |
| nurbs/bezier-dome | pass | pass | pass | missing | 0.000534933 | 0.0277561 |  |
| nurbs/bspline-dome | pass | pass | pass | missing | 0.000698875 | 0.0479677 |  |
| nurbs/drilled-dome | pass | pass | pass | missing | 0.0217274 | 0.0468755 |  |
| nurbs/sliced-dome | pass | pass | pass | missing | 0.0129091 | 0.0557698 |  |
| offset/ball-tipped-cone-shrunk-past-its-tip | refused | refused | pass | missing | 0.283752 | 0.00268094 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/ball-tipped-cone-shrunk-twice-its-tip | refused | refused | pass | missing | 0.258726 | 0.00266644 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/barrel-shrunk | refused | refused | missing | missing | 0.0840271 |  | BRep::offset declined: Inward joins require distinct two-face edges without seams or poles |
| offset/blind-bored-block-grown-past-its-bore | refused | refused | missing | missing | 0.129574 |  | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/box-grown | pass | pass | pass | missing | 24.6626 | 0.00995222 |  |
| offset/box-shrunk | pass | pass | pass | missing | 0.0711813 | 0.00704567 |  |
| offset/box-with-a-spheroidal-cavity-grown | refused | refused | missing | missing | 0.0112311 |  | BRep::offset declined: Native BRep offset requires shell selection for multiple solids or  |
| offset/box-with-a-spheroidal-cavity-shrunk | refused | refused | missing | missing | 0.010024 |  | BRep::offset declined: Native BRep offset requires shell selection for multiple solids or  |
| offset/cone-grown | refused | refused | pass | missing | 0.0360751 | 0.00348233 | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| offset/cylinder-cut-at-thirty-degrees-grown | refused | refused | pass | missing | 0.272424 | 0.00882734 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/cylinder-grown | pass | pass | pass | missing | 0.0426747 | 0.00360823 |  |
| offset/drilled-plate-grown | refused | refused | wrong | missing | 0.396849 | 0.0128624 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/drilled-plate-grown-by-its-hole | refused | refused | crashed | missing | 0.101822 | 0.124654 | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| offset/drilled-plate-grown-past-its-hole | refused | refused | crashed | missing | 0.0941783 | 0.153516 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/dumbbell-split | refused | refused | pass | missing | 0.807114 | 0.0267867 | BRep::offset declined: Inward arrangement has no single section-only region with the origi |
| offset/elliptic-cylinder-grown | refused | refused | pass | missing | 0.165427 | 0.00771384 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/elliptic-cylinder-shrunk | refused | refused | pass | missing | 0.16852 | 0.0357099 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/elliptic-cylinder-shrunk-past-its-curvature | refused | refused | timeout | missing | 0.00499295 | 0.0522166 | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| offset/flanged-drum-shrunk | refused | refused | wrong | missing | 0.183695 | 0.0127092 | BRep::offset declined: Inward construction requires one outer wire per source face; inward |
| offset/flat-elliptic-cylinder-grown | refused | refused | missing | missing | 0.152201 |  | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/grooved-drum-grown | refused | refused | wrong | missing | 0.473452 | 0.0147699 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/l-block-grown | refused | refused | pass | missing | 0.209389 | 0.0152893 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/l-block-shrunk | pass | pass | pass | missing | 0.249882 | 0.0114311 |  |
| offset/napkin-ring-grown | refused | refused | wrong | missing | 0.479971 | 0.00595238 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/oblate-spheroid-grown | refused | refused | missing | missing | 0.0766365 |  | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| offset/plate-with-a-square-hole-grown | refused | refused | missing | missing | 0.232856 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/plus-shaped-plate-grown | refused | refused | missing | missing | 0.60636 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/plus-shaped-plate-shrunk | pass | pass | missing | missing | 0.629247 |  |  |
| offset/recessed-plate-grown-past-its-recess | refused | refused | missing | missing | 0.143339 |  | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/slant-cut-cylinder-grown | refused | refused | pass | missing | 0.289424 | 0.0091969 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-a-half | refused | refused | pass | missing | 0.326011 | 0.00925443 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-four | refused | refused | pass | missing | 0.370697 | 0.00925917 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-one-and-a-half | refused | refused | pass | missing | 0.357943 | 0.00946009 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-two | refused | refused | pass | missing | 0.293623 | 0.00891505 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-past-its-ellipse-curvature | refused | refused | pass | missing | 0.294103 | 0.00915937 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/square-pocketed-block-grown | refused | refused | missing | missing | 0.362724 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/star-prism-grown | refused | refused | missing | missing | 0.305322 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/tetrahedron-grown | pass | pass | pass | missing | 12.0318 | 0.00822553 |  |
| offset/torus-grown-past-its-hole | refused | refused | wrong | missing | 0.00859178 | 0.00279571 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/torus-grown-to-its-hole | refused | refused | missing | missing | 0.0720913 |  | BRep::offset declined: BRep torus offset collapses or self-intersects |
| offset/torus-shrunk | pass | pass | pass | missing | 0.110784 | 0.00278546 |  |
| offset/u-shaped-plate-grown | refused | refused | missing | missing | 0.228579 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/wide-hole-plate-grown-by-its-hole | refused | refused | missing | missing | 0.144219 |  | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| parts/flange | pass | pass | pass | missing | 0.168647 | 0.021096 |  |
| parts/pin-lug | pass | pass | pass | missing | 0.0086352 | 0.0055671 |  |
| parts/pocketed-tray | pass | pass | pass | missing | 0.120266 | 0.0198256 |  |
| parts/v-belt-pulley | pass | pass | pass | missing | 0.201326 | 0.00841948 |  |
| primitives/box | pass | pass | pass | pass | 0.000490748 | 0.00336998 |  |
| primitives/cone-frustum | pass | pass | pass | pass | 0.000334945 | 0.00275344 |  |
| primitives/cylinder | pass | pass | pass | pass | 0.000291637 | 0.00265502 |  |
| primitives/extruded-l | pass | pass | pass | pass | 0.00142023 | 0.00391702 |  |
| primitives/revolved-sector | pass | pass | pass | pass | 0.0532593 | 0.00393166 |  |
| primitives/revolved-washer | pass | pass | pass | pass | 0.0131675 | 0.0033394 |  |
| primitives/sphere | pass | pass | pass | pass | 0.000285566 | 0.00239663 |  |
| primitives/torus | pass | pass | pass | pass | 0.000301547 | 0.002528 |  |
| scale/balls-united-a-million-from-the-origin | pass | pass | pass | missing | 0.021205 | 0.0125188 |  |
| scale/balls-united-tens-of-metres-across | pass | pass | pass | missing | 0.032759 | 0.016149 |  |
| scale/cylinders-crossed-a-million-from-the-origin | pass | pass | pass | missing | 0.0857139 | 0.0115613 |  |
| scale/micron-balls-united | pass | pass | pass | missing | 0.0122926 | 0.00834762 |  |
| scale/micron-cylinders-crossed | pass | pass | pass | missing | 0.0132626 | 0.00725074 |  |
| scale/villarceau-half-torus-ten-thousand-times-larger | pass | pass | missing | missing | 0.0359547 |  |  |
| scale/viviani-common-a-thousand-times-larger | pass | pass | missing | missing | 0.039437 |  |  |
| scale/viviani-cut-a-thousand-times-larger | pass | pass | missing | missing | 0.040383 |  |  |
| scale/viviani-union-a-thousand-times-larger | pass | pass | missing | missing | 0.0446284 |  |  |
| shell/ball-tipped-cone-hollowed-past-its-tip | refused | refused | pass | missing | 0.23031 | 0.0102166 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/ball-tipped-cone-shelled-open-past-its-tip | refused | refused | pass | missing | 0.308261 | 0.011304 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/bored-frustum-sealed-below-its-opening | refused | refused | pass | missing | 0.0539636 | 0.0128383 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/bored-frustum-sealed-below-its-opening-at-three-point-one-times-the-size | refused | refused | missing | missing | 0.0497116 |  | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/box-five-faces-open | refused | refused | pass | missing | 0.00429568 | 0.00469904 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/box-hairline-cavity | pass | pass | pass | missing | 0.184172 | 0.00721211 |  |
| shell/box-hollowed | pass | pass | pass | missing | 0.115048 | 0.00786109 |  |
| shell/box-open-top | pass | pass | pass | missing | 0.189087 | 0.00729028 |  |
| shell/box-open-top-and-bottom | pass | pass | pass | missing | 0.219062 | 0.00697443 |  |
| shell/box-open-top-and-front | refused | refused | pass | missing | 0.00693746 | 0.00669942 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/box-open-top-outward | refused | refused | pass | missing | 0.00341357 | 0.00924483 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/box-open-top-outward-sharp | refused | refused | pass | missing | 0.00631987 | 0.00624614 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/box-paper-thin | pass | pass | pass | missing | 0.192019 | 0.00725912 |  |
| shell/box-walls-meeting | refused | refused | wrong | missing | 0.158465 | 0.00754813 | BRep::hollow declined: Inward section collapses between triple vertices; inward stage sync |
| shell/capsule-open-at-its-dome | refused | refused | pass | missing | 0.0289327 | 0.00708704 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/capsule-open-base | refused | refused | pass | missing | 0.313636 | 0.00630046 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/cone-open-base | refused | refused | pass | missing | 0.0968304 | 0.00494779 | BRep::hollow declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/cylinder-open-top | refused | refused | pass | missing | 0.0521421 | 0.00456726 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/cylinder-side-open | refused | refused | refused | missing | 0.00292558 | 0.000579232 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/drilled-block-open-at-its-bore | refused | refused | pass | missing | 0.0267303 | 0.0108143 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/drilled-block-open-top | refused | refused | pass | missing | 0.0289199 | 0.0106027 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/dumbbell-neck-filled | refused | refused | pass | missing | 1.38733 | 0.0226844 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/frustum-open-at-both-ends-closing-below-its-top | refused | refused | refused | missing | 0.178105 | 0.00279864 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/frustum-sealed-below-its-opening | refused | refused | wrong | missing | 0.187969 | 0.00414126 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/frustum-too-thick-to-hollow | refused | refused | pass | missing | 0.206041 | 0.00369041 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/half-torus-open-ends | refused | refused | pass | missing | 0.216599 | 0.00554096 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/hemisphere-open | refused | refused | pass | missing | 0.0773119 | 0.00482878 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/hemisphere-shelled-outward-open-at-its-dome | refused | refused | pass | missing | 0.0136681 | 0.00527918 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hemisphere-shelled-outward-open-at-its-dome-by-a-half | refused | refused | pass | missing | 0.0174808 | 0.00530118 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hemisphere-shelled-outward-open-at-its-dome-by-two | refused | refused | pass | missing | 0.016629 | 0.00530153 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hole-skin-merging-wall | refused | refused | pass | missing | 0.028128 | 0.0118619 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/l-block-open-at-its-step-outward-sharp | refused | refused | wrong | missing | 0.00518649 | 0.00863444 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/l-block-open-at-its-step-sharp | refused | refused | wrong | missing | 0.478514 | 0.00872379 | BRep::hollow declined: Inward arrangement has no single section-only region with the origi |
| shell/l-block-open-top | refused | refused | pass | missing | 0.347883 | 0.0114148 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/l-block-open-top-sharp | refused | refused | pass | missing | 0.289518 | 0.0116567 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/oblate-spheroid-hollowed | refused | refused | missing | missing | 0.0925661 |  | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/prolate-spheroid-hollowed | refused | refused | missing | missing | 0.0753699 |  | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/sphere-hollowed | pass | pass | pass | missing | 0.0848333 | 0.00291357 |  |
| shell/sphere-open-at-a-cap | refused | refused | pass | missing | 0.11171 | 0.0051257 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/sphere-opening-sealed | refused | refused | wrong | missing | 0.163159 | 0.00499491 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/sphere-pinhole-opening | refused | refused | pass | missing | 0.103767 | 0.005143 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/tall-frustum-sealed-below-its-opening | refused | refused | wrong | missing | 0.198475 | 0.00431452 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/torus-hollowed | pass | pass | pass | missing | 0.300333 | 0.00312384 |  |
| singular/ball-cut-aslant-through-a-pole | pass | pass | pass | missing | 0.0102882 | 0.00685678 |  |
| singular/ball-dimpled-a-hair-from-its-cutters-pole | pass | pass | missing | missing | 0.0204266 |  |  |
| singular/ball-halved-through-its-poles | pass | pass | pass | missing | 0.00875836 | 0.00460652 |  |
| singular/balls-meeting-through-a-pole | pass | pass | pass | missing | 0.0131443 | 0.0092022 |  |
| singular/cone-cut-aslant-through-its-apex | pass | pass | pass | missing | 0.00830032 | 0.00481455 |  |
| singular/cone-halved-through-its-apex | pass | pass | pass | missing | 0.00688684 | 0.00481005 |  |
| singular/cylinder-hoof | pass | pass | pass | missing | 0.0116596 | 0.00709641 |  |
| singular/napkin-ring-poles-near-its-rims | pass | pass | pass | missing | 0.0248167 | 0.0167078 |  |
| singular/napkin-ring-poles-on-its-rims | pass | pass | pass | missing | 0.0194122 | 0.00828319 |  |
| singular/sectors-sharing-an-apex | pass | pass | pass | missing | 0.0719899 | 0.0383963 |  |
| singular/sectors-sharing-an-apex-ten-times-larger | pass | pass | missing | missing | 0.0905561 |  |  |
| tangent/ball-in-band | pass | pass | pass | pass | 0.0483704 | 0.00628635 |  |
| tangent/bore-a-micron-from-the-wall | pass | pass | pass | wrong | 0.0259866 | 0.00507604 |  |
| tangent/coaxial-overlap | pass | pass | pass | pass | 0.0121201 | 0.00534341 |  |
| tangent/cone-hollowed-to-a-thousandth-wall | pass | pass | pass | missing | 0.0181273 | 0.0299512 |  |
| tangent/cone-tip-on-face | pass | pass | pass | pass | 0.00992324 | 0.00559642 |  |
| tangent/cube-turned-a-hair | pass | pass | pass | pass | 0.0227928 | 0.0121684 |  |
| tangent/cylinder-bored-to-a-ten-thousandth-wall | pass | pass | pass | missing | 0.0186864 | 0.0249821 |  |
| tangent/cylinder-bored-to-a-thirty-thousandth-wall | pass | pass | pass | missing | 0.0188814 | 0.01738 |  |
| tangent/cylinder-bored-to-a-thousandth-wall | pass | pass | pass | missing | 0.0192697 | 0.050914 |  |
| tangent/cylinder-inscribed-through-a-cube | pass | pass | pass | pass | 0.0321675 | 0.0109463 |  |
| tangent/grazing-cylinders | pass | pass | pass | wrong | 0.00652551 | 0.0124386 |  |
| tangent/hairline-slot | pass | pass | pass | wrong | 0.00817208 | 0.00744461 |  |
| tangent/half-balls-overlapping | pass | pass | pass | pass | 0.0271763 | 0.00811876 |  |
| tangent/half-tori-overlapping | pass | pass | pass | pass | 0.0529363 | 0.0162207 |  |
| tangent/ice-cream-cone | pass | pass | pass | pass | 0.03084 | 0.00713306 |  |
| tangent/inscribed-ball-common | pass | pass | pass | pass | 0.0720995 | 0.00485108 |  |
| tangent/inscribed-ball-union | pass | pass | pass | pass | 0.0719343 | 0.00556965 |  |
| tangent/knife-edge-dish | pass | pass | pass | pass | 0.0190559 | 0.00491352 |  |
| tangent/midsphere-common | pass | pass | pass | pass | 0.0996268 | 0.0410376 |  |
| tangent/pole-cap-a-ten-thousandth-high | pass | pass | pass | wrong | 0.00628259 | 0.00408358 |  |
| tangent/small-box-widened-a-hundredth-cut | pass | pass | pass | missing | 0.00903507 | 0.00594035 |  |
| tangent/small-cone-widened-a-hundredth-cut | pass | pass | pass | missing | 0.0412811 | 0.00870083 |  |
| tangent/small-cube-raised-a-hundredth-common | pass | pass | pass | missing | 0.00736734 | 0.00628075 |  |
| tangent/small-cube-raised-a-hundredth-cut | pass | pass | pass | missing | 0.00683046 | 0.00577047 |  |
| tangent/small-cube-raised-a-hundredth-united | pass | pass | pass | missing | 0.0102036 | 0.00696103 |  |
| tangent/small-cube-turned-about-its-edge-common | pass | pass | pass | missing | 0.0122673 | 0.00664143 |  |
| tangent/small-cylinder-raised-a-hundredth-common | pass | pass | pass | missing | 0.0411155 | 0.00459453 |  |
| tangent/small-cylinder-raised-a-hundredth-cut | pass | pass | pass | missing | 0.0262145 | 0.00442547 |  |
| tangent/small-cylinder-raised-a-hundredth-united | pass | pass | pass | missing | 0.028444 | 0.00475298 |  |
| tangent/small-cylinder-slid-a-fiftieth-common | pass | pass | pass | missing | 0.0308034 | 0.0109941 |  |
| tangent/small-cylinder-slid-a-fiftieth-cut | pass | pass | pass | missing | 0.027543 | 0.0107947 |  |
| tangent/small-cylinder-slid-a-fiftieth-united | pass | pass | pass | missing | 0.0303006 | 0.0118052 |  |
| tangent/small-cylinder-widened-a-hundredth-cut | pass | pass | pass | missing | 0.022107 | 0.00644196 |  |
| tangent/tangent-tee-common | pass | pass | pass | wrong | 0.0240937 | 0.0309219 |  |
| tangent/tangent-tee-union | pass | pass | pass | refused | 0.027385 | 0.0329574 |  |
| tangent/thin-lens | pass | pass | pass | wrong | 0.00769936 | 0.00568397 |  |
| tangent/torus-in-drum | pass | pass | pass | pass | 0.100022 | 0.0238308 |  |
| tangent/torus-through-a-square-slab | pass | pass | pass | pass | 0.0477378 | 0.0185564 |  |
| tangent/villarceau-half-torus | pass | pass | pass | wrong | 0.0181832 | 0.0393456 |  |
| tangent/viviani-common | pass | pass | pass | wrong | 0.0284699 | 0.0364323 |  |
| tangent/viviani-cut | pass | pass | pass | wrong | 0.0291903 | 0.0372925 |  |
| tangent/viviani-union | pass | pass | pass | wrong | 0.0307152 | 0.0386091 |  |
| tangent/wedge-a-millionth-steep | pass | pass | pass | wrong | 0.00706301 | 0.00544417 |  |
| thicken/cone-frustum | refused | refused | pass | missing | 0.132457 | 0.0034293 | brep_thicken::face declined: Surface offset refinement cannot meet sampled tolerance; comp |
| thicken/half-pipe-inward | pass | pass | pass | missing | 0.0336071 | 0.00420537 |  |
| thicken/half-pipe-outward | pass | pass | pass | missing | 0.0447054 | 0.00429978 |  |
| thicken/hemisphere-both-sides | pass | pass | pass | missing | 0.605805 | 0.00370083 |  |
| thicken/hemisphere-to-its-center | refused | refused | wrong | missing | 0.0160208 | 0.00443148 | brep_thicken::face declined: BRep normal sweep reaches or crosses an analytic focal collap |
| thicken/plate-with-holes | pass | pass | pass | missing | 0.0510421 | 0.00436785 |  |
| thicken/rectangle | pass | pass | pass | missing | 0.00968893 | 0.00371555 |  |
| thicken/sphere-skin | refused | refused | pass | missing | 0.0450719 | 0.00319298 | brep_thicken::face declined: Face thickening requires an open face with a nondegenerate fr |
| thicken/spherical-cap | pass | pass | pass | missing | 0.519109 | 0.0031768 |  |
| thicken/torus-inner-half | pass | pass | pass | missing | 1.08235 | 0.0033097 |  |
| thicken/tube | pass | pass | pass | missing | 0.0215437 | 0.00336008 |  |
