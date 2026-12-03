# laika_cpp on brep-bench

Counts are pass / built / refused / wrong / crashed / timeout / missing. OCCT and SMLib from the board (board.json); ours from harness/run.py:
laika_cpp refuses a result bop marks with Report::failure, as-is writes it as the answer.

| cases | n | laika_cpp | laika_cpp as-is | OCCT | SMLib |
|---|---|---|---|---|---|
| all cases | 581 | 103 / 0 / 467 / 9 / 0 / 2 / 0 | 105 / 0 / 446 / 28 / 0 / 2 / 0 | 432 / 3 / 58 / 35 / 9 / 1 / 43 | 85 / 1 / 2 / 18 / 0 / 0 / 475 |
| boolean-tagged | 199 | 73 / 0 / 120 / 6 / 0 / 0 / 0 | 75 / 0 / 99 / 25 / 0 / 0 / 0 | 157 / 1 / 27 / 3 / 1 / 0 / 10 | 44 / 0 / 1 / 13 / 0 / 0 / 141 |
| boolean/ category | 34 | 28 / 0 / 5 / 1 / 0 / 0 / 0 | 29 / 0 / 2 / 3 / 0 / 0 / 0 | 34 / 0 / 0 / 0 / 0 / 0 / 0 | 28 / 0 / 0 / 1 / 0 / 0 / 5 |
| cases built | 204 | 103 / 0 / 90 / 9 / 0 / 2 / 0 | 105 / 0 / 69 / 28 / 0 / 2 / 0 | 170 / 0 / 2 / 12 / 2 / 0 / 18 | 50 / 0 / 1 / 12 / 0 / 0 / 141 |
| cases built, first runner's (no offset, shell, thicken, draft, nurbs) | 111 | 81 / 0 / 24 / 6 / 0 / 0 / 0 | 83 / 0 / 3 / 25 / 0 / 0 / 0 | 105 / 0 / 0 / 0 / 0 / 0 / 6 | 50 / 0 / 1 / 12 / 0 / 0 / 48 |

## Wrong and crashed

| case | ours | as-is | OCCT | SMLib | volume (ours / expected) | area (ours / expected) | why | our s | OCCT s |
|---|---|---|---|---|---|---|---|---|---|
| boolean/reuleaux-tetrahedron | refused | wrong | pass | pass |  / 422.158 |  / 297.547 | bop::Report::failure: result is not a closed solid | 0.300594 | 0.039363 |
| boolean/steinmetz-common | refused | wrong | pass | pass |  / 666.667 |  / 400 | bop::Report::failure: result is not a closed solid | 0.0232306 | 0.00986423 |
| boolean/steinmetz-union | wrong | wrong | pass | pass | 2356.19 / 4045.72 | 1099.56 / 1799.11 | volume 2356.19449019 against 4045.72231372 (its STEP's); area 1099.55742876 against 1799.1 | 0.0163197 | 0.0111454 |
| offset/box-grown | timeout | timeout | pass | missing |  / 935.587 |  / 539.363 | over 60.0 s | 60.0016 | 0.00995222 |
| offset/tetrahedron-grown | timeout | timeout | pass | missing |  / 249.533 |  / 234.548 | over 60.0 s | 60.0022 | 0.00822553 |
| scale/micron-cylinders-crossed | refused | wrong | pass | missing |  / 1.44e-07 |  / 0.000144 | bop::Report::failure: result is not a closed solid | 0.0339246 | 0.00725074 |
| scale/viviani-common-a-thousand-times-larger | refused | wrong | missing | missing |  / 1.20551e+12 |  / 6.28319e+08 | bop::Report::failure: result is not a closed solid | 0.204194 |  |
| scale/viviani-cut-a-thousand-times-larger | refused | wrong | missing | missing |  / 2.98328e+12 |  / 1.42832e+09 | bop::Report::failure: result is not a closed solid | 0.166076 |  |
| scale/viviani-union-a-thousand-times-larger | refused | wrong | missing | missing |  / 4.86824e+12 |  / 1.53938e+09 | bop::Report::failure: result is not a closed solid | 0.196454 |  |
| shell/box-hollowed | wrong | wrong | pass | missing | 192 / 288 | 208 / 584 | volume 192 against 288 (its STEP's); area 208 against 584 (its STEP's) | 0.103195 | 0.00786109 |
| shell/sphere-hollowed | wrong | wrong | pass | missing | 268.083 / 255.516 | 201.062 / 515.221 | volume 268.082573106 against 255.516202492 (its STEP's); area 201.06192983 against 515.221 | 0.0977733 | 0.00291357 |
| shell/torus-hollowed | wrong | wrong | pass | missing | 266.479 / 207.262 | 355.306 / 829.047 | volume 266.479318829 against 207.261692423 (its STEP's); area 355.305758439 against 829.04 | 0.117972 | 0.00312384 |
| singular/ball-halved-through-its-poles | refused | wrong | pass | missing |  / 261.799 |  / 235.619 | bop::Report::failure: result is not a closed solid | 0.0298093 | 0.00460652 |
| singular/balls-meeting-through-a-pole | wrong | wrong | pass | missing | 523.599 / 938.289 | 314.159 / 502.655 | volume 523.598775598 against 938.289005872 (its STEP's); area 314.159265359 against 502.65 | 0.0124466 | 0.0092022 |
| singular/cone-cut-aslant-through-its-apex | refused | wrong | pass | missing |  / 210.617 |  / 224.899 | bop::Report::failure: result is not a closed solid | 0.0211646 | 0.00481455 |
| singular/cone-halved-through-its-apex | refused | wrong | pass | missing |  / 130.9 |  / 177.08 | bop::Report::failure: result is not a closed solid | 0.00856272 | 0.00481005 |
| singular/napkin-ring-poles-on-its-rims | refused | wrong | pass | missing |  / 268.083 |  / 402.124 | bop::Report::failure: result is not a closed solid | 0.071608 | 0.00828319 |
| singular/sectors-sharing-an-apex | refused | wrong | pass | missing |  / 146.516 |  / 179.057 | bop::Report::failure: result is not a closed solid | 0.174643 | 0.0383963 |
| singular/sectors-sharing-an-apex-ten-times-larger | refused | wrong | missing | missing |  / 146516 |  / 17905.7 | bop::Report::failure: result is not a closed solid | 0.192331 |  |
| tangent/ball-in-band | refused | wrong | pass | pass |  / 580.147 |  / 370.708 | bop::Report::failure: result is not a closed solid | 0.0451166 | 0.00628635 |
| tangent/cylinder-inscribed-through-a-cube | wrong | wrong | pass | pass | 1570.8 / 1785.4 | 785.398 / 914.159 | volume 1570.79632679 against 1785.3981634 (its STEP's); area 785.398163397 against 914.159 | 0.0394827 | 0.0109463 |
| tangent/half-balls-overlapping | refused | wrong | pass | pass |  / 392.699 |  / 314.159 | bop::Report::failure: result is not a closed solid | 0.0407199 | 0.00811876 |
| tangent/midsphere-common | wrong | wrong | pass | pass | 1000 / 965.069 | 600 / 547.467 | volume 1000 against 965.068858215 (its STEP's); area 600 against 547.46671805 (its STEP's) | 0.113528 | 0.0410376 |
| tangent/small-cylinder-slid-a-fiftieth-common | wrong | wrong | pass | missing | 2.65072e-09 / 2.61697e-09 | 1.06029e-05 / 1.05129e-05 | volume 2.65071880147e-09 against 2.61696936397e-09 (its STEP's); area 1.06028752059e-05 ag | 0.0469566 | 0.0109941 |
| tangent/small-cylinder-slid-a-fiftieth-united | refused | wrong | pass | missing |  / 2.68447e-09 |  / 1.06929e-05 | bop::Report::failure: result fails the check: 2 issues: ToleranceOutOfProportion, edge 1 t | 0.130054 | 0.0118052 |
| tangent/torus-through-a-square-slab | wrong | wrong | pass | pass | 1352 / 2388.75 | 1560 / 1777.26 | volume 1352 against 2388.75166741 (its STEP's); area 1560 against 1777.26026487 (its STEP' | 0.0529814 | 0.0185564 |
| tangent/villarceau-half-torus | refused | wrong | pass | wrong |  / 444.132 |  / 408.438 | bop::Report::failure: result is not a closed solid | 0.0549278 | 0.0393456 |
| tangent/viviani-common | refused | wrong | pass | wrong |  / 1205.51 |  / 628.319 | bop::Report::failure: result is not a closed solid | 0.07422 | 0.0364323 |
| tangent/viviani-cut | refused | wrong | pass | wrong |  / 2983.28 |  / 1428.32 | bop::Report::failure: result is not a closed solid | 0.0699236 | 0.0372925 |
| tangent/viviani-union | refused | wrong | pass | wrong |  / 4868.24 |  / 1539.38 | bop::Report::failure: result is not a closed solid | 0.0778217 | 0.0386091 |

## Cases built

| case | ours | as-is | OCCT | SMLib | our s | OCCT s | why |
|---|---|---|---|---|---|---|---|
| boolean/boss-on-a-lobe-of-the-same-radius | pass | pass | pass | missing | 0.355743 | 0.0146815 |  |
| boolean/box-minus-through-cylinder | pass | pass | pass | pass | 0.00853808 | 0.00565663 |  |
| boolean/boxes-common | pass | pass | pass | pass | 0.00642985 | 0.00590275 |  |
| boolean/boxes-cut | pass | pass | pass | pass | 0.00707339 | 0.00618175 |  |
| boolean/boxes-sharing-a-face | pass | pass | pass | pass | 0.00806657 | 0.00542334 |  |
| boolean/boxes-sharing-part-of-a-face | pass | pass | pass | pass | 0.00942812 | 0.00607635 |  |
| boolean/boxes-union | pass | pass | pass | pass | 0.00961496 | 0.00725952 |  |
| boolean/chain-of-three-balls | pass | pass | pass | missing | 0.057746 | 0.0176422 |  |
| boolean/chain-of-three-balls-halved | pass | pass | pass | missing | 0.126781 | 0.0230288 |  |
| boolean/countersink-undercutting-a-counterbore | pass | pass | pass | missing | 0.0835676 | 0.0249992 |  |
| boolean/cross-drilled-cube | refused | refused | pass | pass | 1.2914 | 0.324606 | bop::Report::failure: result is not a closed solid |
| boolean/drilled-plate | pass | pass | pass | pass | 0.230613 | 0.0276078 |  |
| boolean/golf-ball | pass | pass | pass | pass | 31.4162 | 1.26487 |  |
| boolean/half-cylinder-boss-tangent | pass | pass | pass | pass | 0.0153575 | 0.00789092 |  |
| boolean/half-torus | pass | pass | pass | pass | 0.0061707 | 0.00475227 |  |
| boolean/hemisphere | pass | pass | pass | pass | 0.00420348 | 0.0041331 |  |
| boolean/indexed-pattern | pass | pass | pass | pass | 0.0658434 | 0.0170396 |  |
| boolean/linked-tori | pass | pass | pass | pass | 0.0758706 | 0.00807058 |  |
| boolean/napkin-ring | pass | pass | pass | pass | 0.00703896 | 0.00508802 |  |
| boolean/nested-shells | refused | pass | pass | wrong | 0.115517 | 0.00620291 | bop::Report::failure: result fails the check: 1 issue: SolidInsideOut, solid 2 encloses a  |
| boolean/offset-hole-sphere | pass | pass | pass | pass | 0.0137968 | 0.0292291 |  |
| boolean/reuleaux-tetrahedron | refused | wrong | pass | pass | 0.300594 | 0.039363 | bop::Report::failure: result is not a closed solid |
| boolean/ring-of-balls | pass | pass | pass | pass | 1.21336 | 0.0844742 |  |
| boolean/sphere-lens | pass | pass | pass | pass | 0.0182617 | 0.0104631 |  |
| boolean/sphere-pocket | pass | pass | pass | pass | 0.00635869 | 0.00518163 |  |
| boolean/spheres-union | pass | pass | pass | pass | 0.0127303 | 0.0108662 |  |
| boolean/steinmetz-common | refused | wrong | pass | pass | 0.0232306 | 0.00986423 | bop::Report::failure: result is not a closed solid |
| boolean/steinmetz-union | wrong | wrong | pass | pass | 0.0163197 | 0.0111454 | volume 2356.19449019 against 4045.72231372 (its STEP's); area 1099.55742876 against 1799.1 |
| boolean/stepped-shaft | pass | pass | pass | pass | 0.0115368 | 0.00444961 |  |
| boolean/tori-common | pass | pass | pass | pass | 0.07677 | 0.0130418 |  |
| boolean/tube | pass | pass | pass | pass | 0.0114186 | 0.0051207 |  |
| boolean/tube-flush-ends | pass | pass | pass | pass | 0.0153213 | 0.00508279 |  |
| boolean/unequal-lens-aslant | pass | pass | pass | pass | 0.0166633 | 0.0152104 |  |
| draft/boss-on-plate | pass | pass | pass | missing | 0.0102393 | 0.00529801 |  |
| feature/hole-through-the-upper-arm | pass | pass | pass | missing | 0.0257535 | 0.00723381 |  |
| geometry/horn-torus | pass | pass | pass | missing | 0.000234274 | 0.00260759 |  |
| geometry/torus-nearly-horn | pass | pass | pass | missing | 0.000508368 | 0.00260414 |  |
| nurbs/bezier-dome | pass | pass | pass | missing | 0.00132446 | 0.0277561 |  |
| nurbs/bspline-dome | pass | pass | pass | missing | 0.00134048 | 0.0479677 |  |
| nurbs/drilled-dome | pass | pass | pass | missing | 0.0294579 | 0.0468755 |  |
| nurbs/sliced-dome | pass | pass | pass | missing | 0.0282255 | 0.0557698 |  |
| offset/ball-tipped-cone-shrunk-past-its-tip | refused | refused | pass | missing | 0.342547 | 0.00268094 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/ball-tipped-cone-shrunk-twice-its-tip | refused | refused | pass | missing | 0.237506 | 0.00266644 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/barrel-shrunk | refused | refused | missing | missing | 0.100152 |  | BRep::offset declined: Inward joins require distinct two-face edges without seams or poles |
| offset/blind-bored-block-grown-past-its-bore | refused | refused | missing | missing | 0.0918315 |  | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/box-grown | timeout | timeout | pass | missing | 60.0016 | 0.00995222 | over 60.0 s |
| offset/box-shrunk | pass | pass | pass | missing | 0.0704689 | 0.00704567 |  |
| offset/cone-grown | refused | refused | pass | missing | 0.0431594 | 0.00348233 | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| offset/cylinder-cut-at-thirty-degrees-grown | refused | refused | pass | missing | 10.6843 | 0.00882734 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/cylinder-grown | pass | pass | pass | missing | 0.0572256 | 0.00360823 |  |
| offset/drilled-plate-grown | refused | refused | wrong | missing | 10.6158 | 0.0128624 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/drilled-plate-grown-by-its-hole | refused | refused | crashed | missing | 0.118049 | 0.124654 | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| offset/drilled-plate-grown-past-its-hole | refused | refused | crashed | missing | 0.119347 | 0.153516 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/dumbbell-split | refused | refused | pass | missing | 0.611036 | 0.0267867 | BRep::offset declined: Inward arrangement has no single section-only region with the origi |
| offset/flanged-drum-shrunk | refused | refused | wrong | missing | 0.219254 | 0.0127092 | BRep::offset declined: Inward construction requires one outer wire per source face; inward |
| offset/grooved-drum-grown | refused | refused | wrong | missing | 10.9874 | 0.0147699 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/l-block-grown | refused | refused | pass | missing | 0.179522 | 0.0152893 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/l-block-shrunk | pass | pass | pass | missing | 0.187399 | 0.0114311 |  |
| offset/napkin-ring-grown | refused | refused | wrong | missing | 10.8976 | 0.00595238 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/plate-with-a-square-hole-grown | refused | refused | missing | missing | 0.207031 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/plus-shaped-plate-grown | refused | refused | missing | missing | 0.490394 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/plus-shaped-plate-shrunk | pass | pass | missing | missing | 0.566629 |  |  |
| offset/recessed-plate-grown-past-its-recess | refused | refused | missing | missing | 0.104334 |  | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/slant-cut-cylinder-grown | refused | refused | pass | missing | 10.3393 | 0.0091969 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-a-half | refused | refused | pass | missing | 10.3467 | 0.00925443 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-four | refused | refused | pass | missing | 10.3205 | 0.00925917 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-one-and-a-half | refused | refused | pass | missing | 10.7055 | 0.00946009 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-two | refused | refused | pass | missing | 11.3004 | 0.00891505 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-past-its-ellipse-curvature | refused | refused | pass | missing | 10.7296 | 0.00915937 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/square-pocketed-block-grown | refused | refused | missing | missing | 0.461129 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/star-prism-grown | refused | refused | missing | missing | 0.329932 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/tetrahedron-grown | timeout | timeout | pass | missing | 60.0022 | 0.00822553 | over 60.0 s |
| offset/torus-grown-past-its-hole | refused | refused | wrong | missing | 0.00959661 | 0.00279571 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/torus-grown-to-its-hole | refused | refused | missing | missing | 0.104774 |  | BRep::offset declined: BRep torus offset collapses or self-intersects |
| offset/torus-shrunk | pass | pass | pass | missing | 0.136282 | 0.00278546 |  |
| offset/u-shaped-plate-grown | refused | refused | missing | missing | 0.23988 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/wide-hole-plate-grown-by-its-hole | refused | refused | missing | missing | 0.0923118 |  | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| parts/flange | pass | pass | pass | missing | 0.207045 | 0.021096 |  |
| parts/pin-lug | pass | pass | pass | missing | 0.011694 | 0.0055671 |  |
| parts/pocketed-tray | pass | pass | pass | missing | 0.16189 | 0.0198256 |  |
| parts/v-belt-pulley | pass | pass | pass | missing | 0.272677 | 0.00841948 |  |
| primitives/box | pass | pass | pass | pass | 0.000506996 | 0.00336998 |  |
| primitives/cone-frustum | pass | pass | pass | pass | 0.000444408 | 0.00275344 |  |
| primitives/cylinder | pass | pass | pass | pass | 0.000314113 | 0.00265502 |  |
| primitives/extruded-l | pass | pass | pass | pass | 0.00142456 | 0.00391702 |  |
| primitives/revolved-sector | pass | pass | pass | pass | 0.0624513 | 0.00393166 |  |
| primitives/revolved-washer | pass | pass | pass | pass | 0.0126242 | 0.0033394 |  |
| primitives/sphere | pass | pass | pass | pass | 0.000290237 | 0.00239663 |  |
| primitives/torus | pass | pass | pass | pass | 0.000277902 | 0.002528 |  |
| scale/balls-united-a-million-from-the-origin | pass | pass | pass | missing | 0.0195745 | 0.0125188 |  |
| scale/balls-united-tens-of-metres-across | pass | pass | pass | missing | 0.0514952 | 0.016149 |  |
| scale/cylinders-crossed-a-million-from-the-origin | pass | pass | pass | missing | 0.112925 | 0.0115613 |  |
| scale/micron-balls-united | pass | pass | pass | missing | 0.0184331 | 0.00834762 |  |
| scale/micron-cylinders-crossed | refused | wrong | pass | missing | 0.0339246 | 0.00725074 | bop::Report::failure: result is not a closed solid |
| scale/villarceau-half-torus-ten-thousand-times-larger | pass | pass | missing | missing | 0.177332 |  |  |
| scale/viviani-common-a-thousand-times-larger | refused | wrong | missing | missing | 0.204194 |  | bop::Report::failure: result is not a closed solid |
| scale/viviani-cut-a-thousand-times-larger | refused | wrong | missing | missing | 0.166076 |  | bop::Report::failure: result is not a closed solid |
| scale/viviani-union-a-thousand-times-larger | refused | wrong | missing | missing | 0.196454 |  | bop::Report::failure: result is not a closed solid |
| shell/ball-tipped-cone-hollowed-past-its-tip | refused | refused | pass | missing | 0.209277 | 0.0102166 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/ball-tipped-cone-shelled-open-past-its-tip | refused | refused | pass | missing | 0.364188 | 0.011304 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/bored-frustum-sealed-below-its-opening | refused | refused | pass | missing | 0.0558869 | 0.0128383 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/bored-frustum-sealed-below-its-opening-at-three-point-one-times-the-size | refused | refused | missing | missing | 0.063489 |  | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/box-five-faces-open | refused | refused | pass | missing | 0.00422661 | 0.00469904 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/box-hairline-cavity | pass | pass | pass | missing | 0.225121 | 0.00721211 |  |
| shell/box-hollowed | wrong | wrong | pass | missing | 0.103195 | 0.00786109 | volume 192 against 288 (its STEP's); area 208 against 584 (its STEP's) |
| shell/box-open-top | pass | pass | pass | missing | 0.229581 | 0.00729028 |  |
| shell/box-open-top-and-bottom | pass | pass | pass | missing | 0.233447 | 0.00697443 |  |
| shell/box-open-top-and-front | refused | refused | pass | missing | 0.00341256 | 0.00669942 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/box-open-top-outward | refused | refused | pass | missing | 0.00303514 | 0.00924483 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/box-open-top-outward-sharp | refused | refused | pass | missing | 0.00454339 | 0.00624614 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/box-paper-thin | pass | pass | pass | missing | 0.173674 | 0.00725912 |  |
| shell/box-walls-meeting | refused | refused | wrong | missing | 0.155062 | 0.00754813 | BRep::hollow declined: Inward section collapses between triple vertices; inward stage sync |
| shell/capsule-open-at-its-dome | refused | refused | pass | missing | 0.0255534 | 0.00708704 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/capsule-open-base | refused | refused | pass | missing | 0.257439 | 0.00630046 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/cone-open-base | refused | refused | pass | missing | 0.0750488 | 0.00494779 | BRep::hollow declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/cylinder-open-top | refused | refused | pass | missing | 0.0490275 | 0.00456726 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/cylinder-side-open | refused | refused | refused | missing | 0.00349905 | 0.000579232 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/drilled-block-open-at-its-bore | refused | refused | pass | missing | 0.0260744 | 0.0108143 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/drilled-block-open-top | refused | refused | pass | missing | 0.0404102 | 0.0106027 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/dumbbell-neck-filled | refused | refused | pass | missing | 0.969169 | 0.0226844 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/frustum-open-at-both-ends-closing-below-its-top | refused | refused | refused | missing | 0.196366 | 0.00279864 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/frustum-sealed-below-its-opening | refused | refused | wrong | missing | 0.233003 | 0.00414126 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/frustum-too-thick-to-hollow | refused | refused | pass | missing | 0.236529 | 0.00369041 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/half-torus-open-ends | refused | refused | pass | missing | 0.323373 | 0.00554096 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/hemisphere-open | refused | refused | pass | missing | 0.127299 | 0.00482878 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/hemisphere-shelled-outward-open-at-its-dome | refused | refused | pass | missing | 0.0236136 | 0.00527918 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hemisphere-shelled-outward-open-at-its-dome-by-a-half | refused | refused | pass | missing | 0.0212565 | 0.00530118 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hemisphere-shelled-outward-open-at-its-dome-by-two | refused | refused | pass | missing | 0.0211439 | 0.00530153 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hole-skin-merging-wall | refused | refused | pass | missing | 0.0405398 | 0.0118619 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/l-block-open-at-its-step-outward-sharp | refused | refused | wrong | missing | 0.00789646 | 0.00863444 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/l-block-open-at-its-step-sharp | refused | refused | wrong | missing | 0.273474 | 0.00872379 | BRep::hollow declined: Inward arrangement has no single section-only region with the origi |
| shell/l-block-open-top | refused | refused | pass | missing | 0.526168 | 0.0114148 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/l-block-open-top-sharp | refused | refused | pass | missing | 0.461958 | 0.0116567 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/sphere-hollowed | wrong | wrong | pass | missing | 0.0977733 | 0.00291357 | volume 268.082573106 against 255.516202492 (its STEP's); area 201.06192983 against 515.221 |
| shell/sphere-open-at-a-cap | refused | refused | pass | missing | 0.0852335 | 0.0051257 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/sphere-opening-sealed | refused | refused | wrong | missing | 0.114169 | 0.00499491 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/sphere-pinhole-opening | refused | refused | pass | missing | 0.110196 | 0.005143 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/tall-frustum-sealed-below-its-opening | refused | refused | wrong | missing | 0.27574 | 0.00431452 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/torus-hollowed | wrong | wrong | pass | missing | 0.117972 | 0.00312384 | volume 266.479318829 against 207.261692423 (its STEP's); area 355.305758439 against 829.04 |
| singular/ball-cut-aslant-through-a-pole | pass | pass | pass | missing | 0.0606808 | 0.00685678 |  |
| singular/ball-dimpled-a-hair-from-its-cutters-pole | pass | pass | missing | missing | 0.0291346 |  |  |
| singular/ball-halved-through-its-poles | refused | wrong | pass | missing | 0.0298093 | 0.00460652 | bop::Report::failure: result is not a closed solid |
| singular/balls-meeting-through-a-pole | wrong | wrong | pass | missing | 0.0124466 | 0.0092022 | volume 523.598775598 against 938.289005872 (its STEP's); area 314.159265359 against 502.65 |
| singular/cone-cut-aslant-through-its-apex | refused | wrong | pass | missing | 0.0211646 | 0.00481455 | bop::Report::failure: result is not a closed solid |
| singular/cone-halved-through-its-apex | refused | wrong | pass | missing | 0.00856272 | 0.00481005 | bop::Report::failure: result is not a closed solid |
| singular/cylinder-hoof | pass | pass | pass | missing | 0.0137618 | 0.00709641 |  |
| singular/napkin-ring-poles-near-its-rims | pass | pass | pass | missing | 0.0371694 | 0.0167078 |  |
| singular/napkin-ring-poles-on-its-rims | refused | wrong | pass | missing | 0.071608 | 0.00828319 | bop::Report::failure: result is not a closed solid |
| singular/sectors-sharing-an-apex | refused | wrong | pass | missing | 0.174643 | 0.0383963 | bop::Report::failure: result is not a closed solid |
| singular/sectors-sharing-an-apex-ten-times-larger | refused | wrong | missing | missing | 0.192331 |  | bop::Report::failure: result is not a closed solid |
| tangent/ball-in-band | refused | wrong | pass | pass | 0.0451166 | 0.00628635 | bop::Report::failure: result is not a closed solid |
| tangent/bore-a-micron-from-the-wall | pass | pass | pass | wrong | 0.0135464 | 0.00507604 |  |
| tangent/coaxial-overlap | pass | pass | pass | pass | 0.00728628 | 0.00534341 |  |
| tangent/cone-hollowed-to-a-thousandth-wall | pass | pass | pass | missing | 0.0196665 | 0.0299512 |  |
| tangent/cone-tip-on-face | pass | pass | pass | pass | 0.00787333 | 0.00559642 |  |
| tangent/cube-turned-a-hair | refused | pass | pass | pass | 0.0419243 | 0.0121684 | bop::Report::failure: result fails the check: 4 issues: ToleranceOutOfProportion, edge 35  |
| tangent/cylinder-bored-to-a-ten-thousandth-wall | pass | pass | pass | missing | 0.0203121 | 0.0249821 |  |
| tangent/cylinder-bored-to-a-thirty-thousandth-wall | pass | pass | pass | missing | 0.033483 | 0.01738 |  |
| tangent/cylinder-bored-to-a-thousandth-wall | pass | pass | pass | missing | 0.0330515 | 0.050914 |  |
| tangent/cylinder-inscribed-through-a-cube | wrong | wrong | pass | pass | 0.0394827 | 0.0109463 | volume 1570.79632679 against 1785.3981634 (its STEP's); area 785.398163397 against 914.159 |
| tangent/grazing-cylinders | pass | pass | pass | wrong | 0.00963141 | 0.0124386 |  |
| tangent/hairline-slot | pass | pass | pass | wrong | 0.0140673 | 0.00744461 |  |
| tangent/half-balls-overlapping | refused | wrong | pass | pass | 0.0407199 | 0.00811876 | bop::Report::failure: result is not a closed solid |
| tangent/half-tori-overlapping | pass | pass | pass | pass | 0.0581333 | 0.0162207 |  |
| tangent/ice-cream-cone | pass | pass | pass | pass | 0.0341945 | 0.00713306 |  |
| tangent/inscribed-ball-common | pass | pass | pass | pass | 0.0836702 | 0.00485108 |  |
| tangent/inscribed-ball-union | pass | pass | pass | pass | 0.0851906 | 0.00556965 |  |
| tangent/knife-edge-dish | pass | pass | pass | pass | 0.0213684 | 0.00491352 |  |
| tangent/midsphere-common | wrong | wrong | pass | pass | 0.113528 | 0.0410376 | volume 1000 against 965.068858215 (its STEP's); area 600 against 547.46671805 (its STEP's) |
| tangent/pole-cap-a-ten-thousandth-high | pass | pass | pass | wrong | 0.00927761 | 0.00408358 |  |
| tangent/small-box-widened-a-hundredth-cut | pass | pass | pass | missing | 0.016732 | 0.00594035 |  |
| tangent/small-cone-widened-a-hundredth-cut | pass | pass | pass | missing | 0.0515964 | 0.00870083 |  |
| tangent/small-cube-raised-a-hundredth-common | pass | pass | pass | missing | 0.0133395 | 0.00628075 |  |
| tangent/small-cube-raised-a-hundredth-cut | pass | pass | pass | missing | 0.0111367 | 0.00577047 |  |
| tangent/small-cube-raised-a-hundredth-united | pass | pass | pass | missing | 0.0166895 | 0.00696103 |  |
| tangent/small-cube-turned-about-its-edge-common | pass | pass | pass | missing | 0.0145592 | 0.00664143 |  |
| tangent/small-cylinder-raised-a-hundredth-common | pass | pass | pass | missing | 0.0465084 | 0.00459453 |  |
| tangent/small-cylinder-raised-a-hundredth-cut | pass | pass | pass | missing | 0.0462487 | 0.00442547 |  |
| tangent/small-cylinder-raised-a-hundredth-united | pass | pass | pass | missing | 0.0547376 | 0.00475298 |  |
| tangent/small-cylinder-slid-a-fiftieth-common | wrong | wrong | pass | missing | 0.0469566 | 0.0109941 | volume 2.65071880147e-09 against 2.61696936397e-09 (its STEP's); area 1.06028752059e-05 ag |
| tangent/small-cylinder-slid-a-fiftieth-cut | refused | refused | pass | missing | 0.0411522 | 0.0107947 | bop::apply returned an empty result |
| tangent/small-cylinder-slid-a-fiftieth-united | refused | wrong | pass | missing | 0.130054 | 0.0118052 | bop::Report::failure: result fails the check: 2 issues: ToleranceOutOfProportion, edge 1 t |
| tangent/small-cylinder-widened-a-hundredth-cut | pass | pass | pass | missing | 0.0327196 | 0.00644196 |  |
| tangent/tangent-tee-common | pass | pass | pass | wrong | 0.0414327 | 0.0309219 |  |
| tangent/tangent-tee-union | pass | pass | pass | refused | 0.044478 | 0.0329574 |  |
| tangent/thin-lens | pass | pass | pass | wrong | 0.0124093 | 0.00568397 |  |
| tangent/torus-in-drum | pass | pass | pass | pass | 0.117576 | 0.0238308 |  |
| tangent/torus-through-a-square-slab | wrong | wrong | pass | pass | 0.0529814 | 0.0185564 | volume 1352 against 2388.75166741 (its STEP's); area 1560 against 1777.26026487 (its STEP' |
| tangent/villarceau-half-torus | refused | wrong | pass | wrong | 0.0549278 | 0.0393456 | bop::Report::failure: result is not a closed solid |
| tangent/viviani-common | refused | wrong | pass | wrong | 0.07422 | 0.0364323 | bop::Report::failure: result is not a closed solid |
| tangent/viviani-cut | refused | wrong | pass | wrong | 0.0699236 | 0.0372925 | bop::Report::failure: result is not a closed solid |
| tangent/viviani-union | refused | wrong | pass | wrong | 0.0778217 | 0.0386091 | bop::Report::failure: result is not a closed solid |
| tangent/wedge-a-millionth-steep | refused | refused | pass | wrong | 0.00523417 | 0.00544417 | bop::apply returned an empty result |
| thicken/cone-frustum | refused | refused | pass | missing | 0.111329 | 0.0034293 | brep_thicken::face declined: Surface offset refinement cannot meet sampled tolerance; comp |
| thicken/half-pipe-inward | pass | pass | pass | missing | 0.0317763 | 0.00420537 |  |
| thicken/half-pipe-outward | pass | pass | pass | missing | 0.0269091 | 0.00429978 |  |
| thicken/hemisphere-both-sides | pass | pass | pass | missing | 0.560614 | 0.00370083 |  |
| thicken/hemisphere-to-its-center | refused | refused | wrong | missing | 0.0160549 | 0.00443148 | brep_thicken::face declined: BRep normal sweep reaches or crosses an analytic focal collap |
| thicken/plate-with-holes | pass | pass | pass | missing | 0.0806196 | 0.00436785 |  |
| thicken/rectangle | pass | pass | pass | missing | 0.0113914 | 0.00371555 |  |
| thicken/sphere-skin | refused | refused | pass | missing | 0.0447692 | 0.00319298 | brep_thicken::face declined: Face thickening requires an open face with a nondegenerate fr |
| thicken/spherical-cap | pass | pass | pass | missing | 0.503269 | 0.0031768 |  |
| thicken/torus-inner-half | pass | pass | pass | missing | 0.915481 | 0.0033097 |  |
| thicken/tube | pass | pass | pass | missing | 0.0370526 | 0.00336008 |  |
