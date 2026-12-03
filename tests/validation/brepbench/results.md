# laika_cpp on brep-bench

Counts are pass / built / refused / wrong / crashed / timeout / missing. OCCT and SMLib from the board (board.json); ours from harness/run.py:
laika_cpp refuses a result bop marks with Report::failure, as-is writes it as the answer.

| cases | n | laika_cpp | laika_cpp as-is | OCCT | SMLib |
|---|---|---|---|---|---|
| all cases | 581 | 114 / 0 / 459 / 6 / 0 / 2 / 0 | 116 / 0 / 438 / 25 / 0 / 2 / 0 | 432 / 3 / 58 / 35 / 9 / 1 / 43 | 85 / 1 / 2 / 18 / 0 / 0 / 475 |
| boolean-tagged | 199 | 78 / 0 / 115 / 6 / 0 / 0 / 0 | 80 / 0 / 94 / 25 / 0 / 0 / 0 | 157 / 1 / 27 / 3 / 1 / 0 / 10 | 44 / 0 / 1 / 13 / 0 / 0 / 141 |
| boolean/ category | 34 | 28 / 0 / 5 / 1 / 0 / 0 / 0 | 29 / 0 / 2 / 3 / 0 / 0 / 0 | 34 / 0 / 0 / 0 / 0 / 0 / 0 | 28 / 0 / 0 / 1 / 0 / 0 / 5 |
| cases built | 221 | 114 / 0 / 99 / 6 / 0 / 2 / 0 | 116 / 0 / 78 / 25 / 0 / 2 / 0 | 180 / 0 / 2 / 12 / 2 / 1 / 24 | 50 / 0 / 1 / 12 / 0 / 0 / 158 |
| cases built, the first runner's | 111 | 81 / 0 / 24 / 6 / 0 / 0 / 0 | 83 / 0 / 3 / 25 / 0 / 0 / 0 | 105 / 0 / 0 / 0 / 0 / 0 / 6 | 50 / 0 / 1 / 12 / 0 / 0 / 48 |

## Wrong and crashed

| case | ours | as-is | OCCT | SMLib | volume (ours / expected) | area (ours / expected) | why | our s | OCCT s |
|---|---|---|---|---|---|---|---|---|---|
| boolean/reuleaux-tetrahedron | refused | wrong | pass | pass |  / 422.158 |  / 297.547 | bop::Report::failure: result is not a closed solid | 0.396001 | 0.039363 |
| boolean/steinmetz-common | refused | wrong | pass | pass |  / 666.667 |  / 400 | bop::Report::failure: result is not a closed solid | 0.0234233 | 0.00986423 |
| boolean/steinmetz-union | wrong | wrong | pass | pass | 2356.19 / 4045.72 | 1099.56 / 1799.11 | volume 2356.19449019 against 4045.72231372 (its STEP's); area 1099.55742876 against 1799.1 | 0.00957055 | 0.0111454 |
| offset/box-grown | timeout | timeout | pass | missing |  / 935.587 |  / 539.363 | over 60.0 s | 60.0019 | 0.00995222 |
| offset/tetrahedron-grown | timeout | timeout | pass | missing |  / 249.533 |  / 234.548 | over 60.0 s | 60.0013 | 0.00822553 |
| scale/micron-cylinders-crossed | refused | wrong | pass | missing |  / 1.44e-07 |  / 0.000144 | bop::Report::failure: result is not a closed solid | 0.0267417 | 0.00725074 |
| scale/viviani-common-a-thousand-times-larger | refused | wrong | missing | missing |  / 1.20551e+12 |  / 6.28319e+08 | bop::Report::failure: result is not a closed solid | 0.140923 |  |
| scale/viviani-cut-a-thousand-times-larger | refused | wrong | missing | missing |  / 2.98328e+12 |  / 1.42832e+09 | bop::Report::failure: result is not a closed solid | 0.143039 |  |
| scale/viviani-union-a-thousand-times-larger | refused | wrong | missing | missing |  / 4.86824e+12 |  / 1.53938e+09 | bop::Report::failure: result is not a closed solid | 0.137823 |  |
| singular/ball-halved-through-its-poles | refused | wrong | pass | missing |  / 261.799 |  / 235.619 | bop::Report::failure: result is not a closed solid | 0.0186105 | 0.00460652 |
| singular/balls-meeting-through-a-pole | wrong | wrong | pass | missing | 523.599 / 938.289 | 314.159 / 502.655 | volume 523.598775598 against 938.289005872 (its STEP's); area 314.159265359 against 502.65 | 0.0083873 | 0.0092022 |
| singular/cone-cut-aslant-through-its-apex | refused | wrong | pass | missing |  / 210.617 |  / 224.899 | bop::Report::failure: result is not a closed solid | 0.014934 | 0.00481455 |
| singular/cone-halved-through-its-apex | refused | wrong | pass | missing |  / 130.9 |  / 177.08 | bop::Report::failure: result is not a closed solid | 0.00791755 | 0.00481005 |
| singular/napkin-ring-poles-on-its-rims | refused | wrong | pass | missing |  / 268.083 |  / 402.124 | bop::Report::failure: result is not a closed solid | 0.0434794 | 0.00828319 |
| singular/sectors-sharing-an-apex | refused | wrong | pass | missing |  / 146.516 |  / 179.057 | bop::Report::failure: result is not a closed solid | 0.208716 | 0.0383963 |
| singular/sectors-sharing-an-apex-ten-times-larger | refused | wrong | missing | missing |  / 146516 |  / 17905.7 | bop::Report::failure: result is not a closed solid | 0.199272 |  |
| tangent/ball-in-band | refused | wrong | pass | pass |  / 580.147 |  / 370.708 | bop::Report::failure: result is not a closed solid | 0.0475526 | 0.00628635 |
| tangent/cylinder-inscribed-through-a-cube | wrong | wrong | pass | pass | 1570.8 / 1785.4 | 785.398 / 914.159 | volume 1570.79632679 against 1785.3981634 (its STEP's); area 785.398163397 against 914.159 | 0.0307367 | 0.0109463 |
| tangent/half-balls-overlapping | refused | wrong | pass | pass |  / 392.699 |  / 314.159 | bop::Report::failure: result is not a closed solid | 0.0492096 | 0.00811876 |
| tangent/midsphere-common | wrong | wrong | pass | pass | 1000 / 965.069 | 600 / 547.467 | volume 1000 against 965.068858215 (its STEP's); area 600 against 547.46671805 (its STEP's) | 0.0690343 | 0.0410376 |
| tangent/small-cylinder-slid-a-fiftieth-common | wrong | wrong | pass | missing | 2.65072e-09 / 2.61697e-09 | 1.06029e-05 / 1.05129e-05 | volume 2.65071880147e-09 against 2.61696936397e-09 (its STEP's); area 1.06028752059e-05 ag | 0.0241826 | 0.0109941 |
| tangent/small-cylinder-slid-a-fiftieth-united | refused | wrong | pass | missing |  / 2.68447e-09 |  / 1.06929e-05 | bop::Report::failure: result fails the check: 2 issues: ToleranceOutOfProportion, edge 1 t | 0.0764476 | 0.0118052 |
| tangent/torus-through-a-square-slab | wrong | wrong | pass | pass | 1352 / 2388.75 | 1560 / 1777.26 | volume 1352 against 2388.75166741 (its STEP's); area 1560 against 1777.26026487 (its STEP' | 0.0728355 | 0.0185564 |
| tangent/villarceau-half-torus | refused | wrong | pass | wrong |  / 444.132 |  / 408.438 | bop::Report::failure: result is not a closed solid | 0.0829996 | 0.0393456 |
| tangent/viviani-common | refused | wrong | pass | wrong |  / 1205.51 |  / 628.319 | bop::Report::failure: result is not a closed solid | 0.0712679 | 0.0364323 |
| tangent/viviani-cut | refused | wrong | pass | wrong |  / 2983.28 |  / 1428.32 | bop::Report::failure: result is not a closed solid | 0.0734501 | 0.0372925 |
| tangent/viviani-union | refused | wrong | pass | wrong |  / 4868.24 |  / 1539.38 | bop::Report::failure: result is not a closed solid | 0.072852 | 0.0386091 |

## Cases built

| case | ours | as-is | OCCT | SMLib | our s | OCCT s | why |
|---|---|---|---|---|---|---|---|
| boolean/boss-on-a-lobe-of-the-same-radius | pass | pass | pass | missing | 0.302483 | 0.0146815 |  |
| boolean/box-minus-through-cylinder | pass | pass | pass | pass | 0.00766487 | 0.00565663 |  |
| boolean/boxes-common | pass | pass | pass | pass | 0.0061158 | 0.00590275 |  |
| boolean/boxes-cut | pass | pass | pass | pass | 0.0113914 | 0.00618175 |  |
| boolean/boxes-sharing-a-face | pass | pass | pass | pass | 0.0121427 | 0.00542334 |  |
| boolean/boxes-sharing-part-of-a-face | pass | pass | pass | pass | 0.00875398 | 0.00607635 |  |
| boolean/boxes-union | pass | pass | pass | pass | 0.0091244 | 0.00725952 |  |
| boolean/chain-of-three-balls | pass | pass | pass | missing | 0.0410334 | 0.0176422 |  |
| boolean/chain-of-three-balls-halved | pass | pass | pass | missing | 0.103417 | 0.0230288 |  |
| boolean/countersink-undercutting-a-counterbore | pass | pass | pass | missing | 0.0698588 | 0.0249992 |  |
| boolean/cross-drilled-cube | refused | refused | pass | pass | 1.47022 | 0.324606 | bop::Report::failure: result is not a closed solid |
| boolean/drilled-plate | pass | pass | pass | pass | 0.25895 | 0.0276078 |  |
| boolean/golf-ball | pass | pass | pass | pass | 31.5014 | 1.26487 |  |
| boolean/half-cylinder-boss-tangent | pass | pass | pass | pass | 0.0203494 | 0.00789092 |  |
| boolean/half-torus | pass | pass | pass | pass | 0.00590334 | 0.00475227 |  |
| boolean/hemisphere | pass | pass | pass | pass | 0.00386162 | 0.0041331 |  |
| boolean/indexed-pattern | pass | pass | pass | pass | 0.105628 | 0.0170396 |  |
| boolean/linked-tori | pass | pass | pass | pass | 0.0859526 | 0.00807058 |  |
| boolean/napkin-ring | pass | pass | pass | pass | 0.0101801 | 0.00508802 |  |
| boolean/nested-shells | refused | pass | pass | wrong | 0.190389 | 0.00620291 | bop::Report::failure: result fails the check: 1 issue: SolidInsideOut, solid 2 encloses a  |
| boolean/offset-hole-sphere | pass | pass | pass | pass | 0.0301189 | 0.0292291 |  |
| boolean/reuleaux-tetrahedron | refused | wrong | pass | pass | 0.396001 | 0.039363 | bop::Report::failure: result is not a closed solid |
| boolean/ring-of-balls | pass | pass | pass | pass | 0.836061 | 0.0844742 |  |
| boolean/sphere-lens | pass | pass | pass | pass | 0.0104491 | 0.0104631 |  |
| boolean/sphere-pocket | pass | pass | pass | pass | 0.00597398 | 0.00518163 |  |
| boolean/spheres-union | pass | pass | pass | pass | 0.0198105 | 0.0108662 |  |
| boolean/steinmetz-common | refused | wrong | pass | pass | 0.0234233 | 0.00986423 | bop::Report::failure: result is not a closed solid |
| boolean/steinmetz-union | wrong | wrong | pass | pass | 0.00957055 | 0.0111454 | volume 2356.19449019 against 4045.72231372 (its STEP's); area 1099.55742876 against 1799.1 |
| boolean/stepped-shaft | pass | pass | pass | pass | 0.0151401 | 0.00444961 |  |
| boolean/tori-common | pass | pass | pass | pass | 0.0677698 | 0.0130418 |  |
| boolean/tube | pass | pass | pass | pass | 0.00840154 | 0.0051207 |  |
| boolean/tube-flush-ends | pass | pass | pass | pass | 0.0162468 | 0.00508279 |  |
| boolean/unequal-lens-aslant | pass | pass | pass | pass | 0.0183511 | 0.0152104 |  |
| chamfer/hole-through-post-at-plate-edge | pass | pass | pass | missing | 0.218929 | 0.0112271 |  |
| draft/boss-on-plate | pass | pass | pass | missing | 0.00679341 | 0.00529801 |  |
| feature/hole-through-the-upper-arm | pass | pass | pass | missing | 0.019579 | 0.00723381 |  |
| geometry/ellipsoid | pass | pass | pass | missing | 0.000685832 | 0.00329442 |  |
| geometry/ellipsoid-half | pass | pass | pass | missing | 0.0165909 | 0.0348826 |  |
| geometry/elliptic-cylinder | pass | pass | pass | missing | 0.000662115 | 0.00301824 |  |
| geometry/elliptic-hole | pass | pass | pass | missing | 0.0368727 | 0.030778 |  |
| geometry/horn-torus | pass | pass | pass | missing | 0.00031367 | 0.00260759 |  |
| geometry/oblate-spheroid | pass | pass | pass | missing | 0.000534092 | 0.00274079 |  |
| geometry/saddle-drum | pass | pass | pass | missing | 0.0256471 | 0.0425208 |  |
| geometry/saddle-drum-bored | pass | pass | pass | missing | 0.07542 | 0.0661636 |  |
| geometry/torus-nearly-horn | pass | pass | pass | missing | 0.000273162 | 0.00260414 |  |
| nurbs/bezier-dome | pass | pass | pass | missing | 0.000616833 | 0.0277561 |  |
| nurbs/bspline-dome | pass | pass | pass | missing | 0.000620892 | 0.0479677 |  |
| nurbs/drilled-dome | pass | pass | pass | missing | 0.0226594 | 0.0468755 |  |
| nurbs/sliced-dome | pass | pass | pass | missing | 0.0207103 | 0.0557698 |  |
| offset/ball-tipped-cone-shrunk-past-its-tip | refused | refused | pass | missing | 0.19106 | 0.00268094 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/ball-tipped-cone-shrunk-twice-its-tip | refused | refused | pass | missing | 0.279016 | 0.00266644 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/barrel-shrunk | refused | refused | missing | missing | 0.144998 |  | BRep::offset declined: Inward joins require distinct two-face edges without seams or poles |
| offset/blind-bored-block-grown-past-its-bore | refused | refused | missing | missing | 0.117474 |  | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/box-grown | timeout | timeout | pass | missing | 60.0019 | 0.00995222 | over 60.0 s |
| offset/box-shrunk | pass | pass | pass | missing | 0.0690097 | 0.00704567 |  |
| offset/box-with-a-spheroidal-cavity-grown | refused | refused | missing | missing | 0.0204999 |  | BRep::offset declined: Native BRep offset requires shell selection for multiple solids or  |
| offset/box-with-a-spheroidal-cavity-shrunk | refused | refused | missing | missing | 0.0194644 |  | BRep::offset declined: Native BRep offset requires shell selection for multiple solids or  |
| offset/cone-grown | refused | refused | pass | missing | 0.0615915 | 0.00348233 | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| offset/cylinder-cut-at-thirty-degrees-grown | refused | refused | pass | missing | 11.0572 | 0.00882734 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/cylinder-grown | pass | pass | pass | missing | 0.0380292 | 0.00360823 |  |
| offset/drilled-plate-grown | refused | refused | wrong | missing | 11.1228 | 0.0128624 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/drilled-plate-grown-by-its-hole | refused | refused | crashed | missing | 0.160683 | 0.124654 | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| offset/drilled-plate-grown-past-its-hole | refused | refused | crashed | missing | 0.136516 | 0.153516 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/dumbbell-split | refused | refused | pass | missing | 0.773561 | 0.0267867 | BRep::offset declined: Inward arrangement has no single section-only region with the origi |
| offset/elliptic-cylinder-grown | refused | refused | pass | missing | 0.191762 | 0.00771384 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/elliptic-cylinder-shrunk | refused | refused | pass | missing | 0.200901 | 0.0357099 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/elliptic-cylinder-shrunk-past-its-curvature | refused | refused | timeout | missing | 0.00620525 | 0.0522166 | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| offset/flanged-drum-shrunk | refused | refused | wrong | missing | 0.226846 | 0.0127092 | BRep::offset declined: Inward construction requires one outer wire per source face; inward |
| offset/flat-elliptic-cylinder-grown | refused | refused | missing | missing | 0.139649 |  | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/grooved-drum-grown | refused | refused | wrong | missing | 11.447 | 0.0147699 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/l-block-grown | refused | refused | pass | missing | 0.157071 | 0.0152893 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/l-block-shrunk | pass | pass | pass | missing | 0.268413 | 0.0114311 |  |
| offset/napkin-ring-grown | refused | refused | wrong | missing | 11.6037 | 0.00595238 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/oblate-spheroid-grown | refused | refused | missing | missing | 0.0740199 |  | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| offset/plate-with-a-square-hole-grown | refused | refused | missing | missing | 0.341481 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/plus-shaped-plate-grown | refused | refused | missing | missing | 0.438443 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/plus-shaped-plate-shrunk | pass | pass | missing | missing | 0.779886 |  |  |
| offset/recessed-plate-grown-past-its-recess | refused | refused | missing | missing | 0.0893616 |  | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/slant-cut-cylinder-grown | refused | refused | pass | missing | 10.8124 | 0.0091969 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-a-half | refused | refused | pass | missing | 11.534 | 0.00925443 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-four | refused | refused | pass | missing | 10.954 | 0.00925917 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-one-and-a-half | refused | refused | pass | missing | 10.023 | 0.00946009 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-two | refused | refused | pass | missing | 10.9177 | 0.00891505 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-past-its-ellipse-curvature | refused | refused | pass | missing | 10.4575 | 0.00915937 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/square-pocketed-block-grown | refused | refused | missing | missing | 0.235592 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/star-prism-grown | refused | refused | missing | missing | 0.424252 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/tetrahedron-grown | timeout | timeout | pass | missing | 60.0013 | 0.00822553 | over 60.0 s |
| offset/torus-grown-past-its-hole | refused | refused | wrong | missing | 0.00715413 | 0.00279571 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/torus-grown-to-its-hole | refused | refused | missing | missing | 0.0734174 |  | BRep::offset declined: BRep torus offset collapses or self-intersects |
| offset/torus-shrunk | pass | pass | pass | missing | 0.109853 | 0.00278546 |  |
| offset/u-shaped-plate-grown | refused | refused | missing | missing | 0.348631 |  | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/wide-hole-plate-grown-by-its-hole | refused | refused | missing | missing | 0.0969189 |  | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| parts/flange | pass | pass | pass | missing | 0.230345 | 0.021096 |  |
| parts/pin-lug | pass | pass | pass | missing | 0.0134978 | 0.0055671 |  |
| parts/pocketed-tray | pass | pass | pass | missing | 0.108191 | 0.0198256 |  |
| parts/v-belt-pulley | pass | pass | pass | missing | 0.205654 | 0.00841948 |  |
| primitives/box | pass | pass | pass | pass | 0.000397797 | 0.00336998 |  |
| primitives/cone-frustum | pass | pass | pass | pass | 0.000313582 | 0.00275344 |  |
| primitives/cylinder | pass | pass | pass | pass | 0.000423137 | 0.00265502 |  |
| primitives/extruded-l | pass | pass | pass | pass | 0.00214185 | 0.00391702 |  |
| primitives/revolved-sector | pass | pass | pass | pass | 0.0751719 | 0.00393166 |  |
| primitives/revolved-washer | pass | pass | pass | pass | 0.00798136 | 0.0033394 |  |
| primitives/sphere | pass | pass | pass | pass | 0.000210626 | 0.00239663 |  |
| primitives/torus | pass | pass | pass | pass | 0.000186986 | 0.002528 |  |
| scale/balls-united-a-million-from-the-origin | pass | pass | pass | missing | 0.0190965 | 0.0125188 |  |
| scale/balls-united-tens-of-metres-across | pass | pass | pass | missing | 0.0330519 | 0.016149 |  |
| scale/cylinders-crossed-a-million-from-the-origin | pass | pass | pass | missing | 0.0786138 | 0.0115613 |  |
| scale/micron-balls-united | pass | pass | pass | missing | 0.0110582 | 0.00834762 |  |
| scale/micron-cylinders-crossed | refused | wrong | pass | missing | 0.0267417 | 0.00725074 | bop::Report::failure: result is not a closed solid |
| scale/villarceau-half-torus-ten-thousand-times-larger | pass | pass | missing | missing | 0.161494 |  |  |
| scale/viviani-common-a-thousand-times-larger | refused | wrong | missing | missing | 0.140923 |  | bop::Report::failure: result is not a closed solid |
| scale/viviani-cut-a-thousand-times-larger | refused | wrong | missing | missing | 0.143039 |  | bop::Report::failure: result is not a closed solid |
| scale/viviani-union-a-thousand-times-larger | refused | wrong | missing | missing | 0.137823 |  | bop::Report::failure: result is not a closed solid |
| shell/ball-tipped-cone-hollowed-past-its-tip | refused | refused | pass | missing | 0.227373 | 0.0102166 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/ball-tipped-cone-shelled-open-past-its-tip | refused | refused | pass | missing | 0.270727 | 0.011304 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/bored-frustum-sealed-below-its-opening | refused | refused | pass | missing | 0.0720642 | 0.0128383 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/bored-frustum-sealed-below-its-opening-at-three-point-one-times-the-size | refused | refused | missing | missing | 0.0468585 |  | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/box-five-faces-open | refused | refused | pass | missing | 0.00635261 | 0.00469904 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/box-hairline-cavity | pass | pass | pass | missing | 0.218124 | 0.00721211 |  |
| shell/box-hollowed | pass | pass | pass | missing | 0.128241 | 0.00786109 |  |
| shell/box-open-top | pass | pass | pass | missing | 0.199249 | 0.00729028 |  |
| shell/box-open-top-and-bottom | pass | pass | pass | missing | 0.183191 | 0.00697443 |  |
| shell/box-open-top-and-front | refused | refused | pass | missing | 0.00332449 | 0.00669942 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/box-open-top-outward | refused | refused | pass | missing | 0.00465743 | 0.00924483 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/box-open-top-outward-sharp | refused | refused | pass | missing | 0.00285305 | 0.00624614 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/box-paper-thin | pass | pass | pass | missing | 0.191955 | 0.00725912 |  |
| shell/box-walls-meeting | refused | refused | wrong | missing | 0.170674 | 0.00754813 | BRep::hollow declined: Inward section collapses between triple vertices; inward stage sync |
| shell/capsule-open-at-its-dome | refused | refused | pass | missing | 0.0248242 | 0.00708704 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/capsule-open-base | refused | refused | pass | missing | 0.252591 | 0.00630046 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/cone-open-base | refused | refused | pass | missing | 0.0692398 | 0.00494779 | BRep::hollow declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/cylinder-open-top | refused | refused | pass | missing | 0.0510084 | 0.00456726 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/cylinder-side-open | refused | refused | refused | missing | 0.00294667 | 0.000579232 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/drilled-block-open-at-its-bore | refused | refused | pass | missing | 0.0283276 | 0.0108143 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/drilled-block-open-top | refused | refused | pass | missing | 0.0264107 | 0.0106027 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/dumbbell-neck-filled | refused | refused | pass | missing | 1.06186 | 0.0226844 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/frustum-open-at-both-ends-closing-below-its-top | refused | refused | refused | missing | 0.240462 | 0.00279864 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/frustum-sealed-below-its-opening | refused | refused | wrong | missing | 0.190367 | 0.00414126 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/frustum-too-thick-to-hollow | refused | refused | pass | missing | 0.172179 | 0.00369041 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/half-torus-open-ends | refused | refused | pass | missing | 0.230082 | 0.00554096 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/hemisphere-open | refused | refused | pass | missing | 0.0839449 | 0.00482878 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/hemisphere-shelled-outward-open-at-its-dome | refused | refused | pass | missing | 0.014554 | 0.00527918 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hemisphere-shelled-outward-open-at-its-dome-by-a-half | refused | refused | pass | missing | 0.0153622 | 0.00530118 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hemisphere-shelled-outward-open-at-its-dome-by-two | refused | refused | pass | missing | 0.0216842 | 0.00530153 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hole-skin-merging-wall | refused | refused | pass | missing | 0.039435 | 0.0118619 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/l-block-open-at-its-step-outward-sharp | refused | refused | wrong | missing | 0.00534153 | 0.00863444 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/l-block-open-at-its-step-sharp | refused | refused | wrong | missing | 0.300056 | 0.00872379 | BRep::hollow declined: Inward arrangement has no single section-only region with the origi |
| shell/l-block-open-top | refused | refused | pass | missing | 0.280136 | 0.0114148 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/l-block-open-top-sharp | refused | refused | pass | missing | 0.332401 | 0.0116567 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/oblate-spheroid-hollowed | refused | refused | missing | missing | 0.072255 |  | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/prolate-spheroid-hollowed | refused | refused | missing | missing | 0.066995 |  | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/sphere-hollowed | pass | pass | pass | missing | 0.0824862 | 0.00291357 |  |
| shell/sphere-open-at-a-cap | refused | refused | pass | missing | 0.0884193 | 0.0051257 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/sphere-opening-sealed | refused | refused | wrong | missing | 0.10001 | 0.00499491 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/sphere-pinhole-opening | refused | refused | pass | missing | 0.097114 | 0.005143 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/tall-frustum-sealed-below-its-opening | refused | refused | wrong | missing | 0.302321 | 0.00431452 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/torus-hollowed | pass | pass | pass | missing | 0.312808 | 0.00312384 |  |
| singular/ball-cut-aslant-through-a-pole | pass | pass | pass | missing | 0.0362415 | 0.00685678 |  |
| singular/ball-dimpled-a-hair-from-its-cutters-pole | pass | pass | missing | missing | 0.0205177 |  |  |
| singular/ball-halved-through-its-poles | refused | wrong | pass | missing | 0.0186105 | 0.00460652 | bop::Report::failure: result is not a closed solid |
| singular/balls-meeting-through-a-pole | wrong | wrong | pass | missing | 0.0083873 | 0.0092022 | volume 523.598775598 against 938.289005872 (its STEP's); area 314.159265359 against 502.65 |
| singular/cone-cut-aslant-through-its-apex | refused | wrong | pass | missing | 0.014934 | 0.00481455 | bop::Report::failure: result is not a closed solid |
| singular/cone-halved-through-its-apex | refused | wrong | pass | missing | 0.00791755 | 0.00481005 | bop::Report::failure: result is not a closed solid |
| singular/cylinder-hoof | pass | pass | pass | missing | 0.0117051 | 0.00709641 |  |
| singular/napkin-ring-poles-near-its-rims | pass | pass | pass | missing | 0.0245929 | 0.0167078 |  |
| singular/napkin-ring-poles-on-its-rims | refused | wrong | pass | missing | 0.0434794 | 0.00828319 | bop::Report::failure: result is not a closed solid |
| singular/sectors-sharing-an-apex | refused | wrong | pass | missing | 0.208716 | 0.0383963 | bop::Report::failure: result is not a closed solid |
| singular/sectors-sharing-an-apex-ten-times-larger | refused | wrong | missing | missing | 0.199272 |  | bop::Report::failure: result is not a closed solid |
| tangent/ball-in-band | refused | wrong | pass | pass | 0.0475526 | 0.00628635 | bop::Report::failure: result is not a closed solid |
| tangent/bore-a-micron-from-the-wall | pass | pass | pass | wrong | 0.0168404 | 0.00507604 |  |
| tangent/coaxial-overlap | pass | pass | pass | pass | 0.0100312 | 0.00534341 |  |
| tangent/cone-hollowed-to-a-thousandth-wall | pass | pass | pass | missing | 0.0182906 | 0.0299512 |  |
| tangent/cone-tip-on-face | pass | pass | pass | pass | 0.00653294 | 0.00559642 |  |
| tangent/cube-turned-a-hair | refused | pass | pass | pass | 0.0404268 | 0.0121684 | bop::Report::failure: result fails the check: 4 issues: ToleranceOutOfProportion, edge 35  |
| tangent/cylinder-bored-to-a-ten-thousandth-wall | pass | pass | pass | missing | 0.0184798 | 0.0249821 |  |
| tangent/cylinder-bored-to-a-thirty-thousandth-wall | pass | pass | pass | missing | 0.0187636 | 0.01738 |  |
| tangent/cylinder-bored-to-a-thousandth-wall | pass | pass | pass | missing | 0.0220519 | 0.050914 |  |
| tangent/cylinder-inscribed-through-a-cube | wrong | wrong | pass | pass | 0.0307367 | 0.0109463 | volume 1570.79632679 against 1785.3981634 (its STEP's); area 785.398163397 against 914.159 |
| tangent/grazing-cylinders | pass | pass | pass | wrong | 0.00634171 | 0.0124386 |  |
| tangent/hairline-slot | pass | pass | pass | wrong | 0.0091904 | 0.00744461 |  |
| tangent/half-balls-overlapping | refused | wrong | pass | pass | 0.0492096 | 0.00811876 | bop::Report::failure: result is not a closed solid |
| tangent/half-tori-overlapping | pass | pass | pass | pass | 0.0326993 | 0.0162207 |  |
| tangent/ice-cream-cone | pass | pass | pass | pass | 0.0193257 | 0.00713306 |  |
| tangent/inscribed-ball-common | pass | pass | pass | pass | 0.0472086 | 0.00485108 |  |
| tangent/inscribed-ball-union | pass | pass | pass | pass | 0.059075 | 0.00556965 |  |
| tangent/knife-edge-dish | pass | pass | pass | pass | 0.0122111 | 0.00491352 |  |
| tangent/midsphere-common | wrong | wrong | pass | pass | 0.0690343 | 0.0410376 | volume 1000 against 965.068858215 (its STEP's); area 600 against 547.46671805 (its STEP's) |
| tangent/pole-cap-a-ten-thousandth-high | pass | pass | pass | wrong | 0.00558485 | 0.00408358 |  |
| tangent/small-box-widened-a-hundredth-cut | pass | pass | pass | missing | 0.012621 | 0.00594035 |  |
| tangent/small-cone-widened-a-hundredth-cut | pass | pass | pass | missing | 0.0402784 | 0.00870083 |  |
| tangent/small-cube-raised-a-hundredth-common | pass | pass | pass | missing | 0.0106596 | 0.00628075 |  |
| tangent/small-cube-raised-a-hundredth-cut | pass | pass | pass | missing | 0.00804474 | 0.00577047 |  |
| tangent/small-cube-raised-a-hundredth-united | pass | pass | pass | missing | 0.0147442 | 0.00696103 |  |
| tangent/small-cube-turned-about-its-edge-common | pass | pass | pass | missing | 0.014156 | 0.00664143 |  |
| tangent/small-cylinder-raised-a-hundredth-common | pass | pass | pass | missing | 0.0243917 | 0.00459453 |  |
| tangent/small-cylinder-raised-a-hundredth-cut | pass | pass | pass | missing | 0.025348 | 0.00442547 |  |
| tangent/small-cylinder-raised-a-hundredth-united | pass | pass | pass | missing | 0.027502 | 0.00475298 |  |
| tangent/small-cylinder-slid-a-fiftieth-common | wrong | wrong | pass | missing | 0.0241826 | 0.0109941 | volume 2.65071880147e-09 against 2.61696936397e-09 (its STEP's); area 1.06028752059e-05 ag |
| tangent/small-cylinder-slid-a-fiftieth-cut | refused | refused | pass | missing | 0.0219451 | 0.0107947 | bop::apply returned an empty result |
| tangent/small-cylinder-slid-a-fiftieth-united | refused | wrong | pass | missing | 0.0764476 | 0.0118052 | bop::Report::failure: result fails the check: 2 issues: ToleranceOutOfProportion, edge 1 t |
| tangent/small-cylinder-widened-a-hundredth-cut | pass | pass | pass | missing | 0.0217835 | 0.00644196 |  |
| tangent/tangent-tee-common | pass | pass | pass | wrong | 0.0253573 | 0.0309219 |  |
| tangent/tangent-tee-union | pass | pass | pass | refused | 0.0423703 | 0.0329574 |  |
| tangent/thin-lens | pass | pass | pass | wrong | 0.00780056 | 0.00568397 |  |
| tangent/torus-in-drum | pass | pass | pass | pass | 0.105023 | 0.0238308 |  |
| tangent/torus-through-a-square-slab | wrong | wrong | pass | pass | 0.0728355 | 0.0185564 | volume 1352 against 2388.75166741 (its STEP's); area 1560 against 1777.26026487 (its STEP' |
| tangent/villarceau-half-torus | refused | wrong | pass | wrong | 0.0829996 | 0.0393456 | bop::Report::failure: result is not a closed solid |
| tangent/viviani-common | refused | wrong | pass | wrong | 0.0712679 | 0.0364323 | bop::Report::failure: result is not a closed solid |
| tangent/viviani-cut | refused | wrong | pass | wrong | 0.0734501 | 0.0372925 | bop::Report::failure: result is not a closed solid |
| tangent/viviani-union | refused | wrong | pass | wrong | 0.072852 | 0.0386091 | bop::Report::failure: result is not a closed solid |
| tangent/wedge-a-millionth-steep | refused | refused | pass | wrong | 0.00439053 | 0.00544417 | bop::apply returned an empty result |
| thicken/cone-frustum | refused | refused | pass | missing | 0.126171 | 0.0034293 | brep_thicken::face declined: Surface offset refinement cannot meet sampled tolerance; comp |
| thicken/half-pipe-inward | pass | pass | pass | missing | 0.033403 | 0.00420537 |  |
| thicken/half-pipe-outward | pass | pass | pass | missing | 0.0293524 | 0.00429978 |  |
| thicken/hemisphere-both-sides | pass | pass | pass | missing | 0.531038 | 0.00370083 |  |
| thicken/hemisphere-to-its-center | refused | refused | wrong | missing | 0.0186749 | 0.00443148 | brep_thicken::face declined: BRep normal sweep reaches or crosses an analytic focal collap |
| thicken/plate-with-holes | pass | pass | pass | missing | 0.0759091 | 0.00436785 |  |
| thicken/rectangle | pass | pass | pass | missing | 0.0179115 | 0.00371555 |  |
| thicken/sphere-skin | refused | refused | pass | missing | 0.0459884 | 0.00319298 | brep_thicken::face declined: Face thickening requires an open face with a nondegenerate fr |
| thicken/spherical-cap | pass | pass | pass | missing | 0.516915 | 0.0031768 |  |
| thicken/torus-inner-half | pass | pass | pass | missing | 1.09734 | 0.0033097 |  |
| thicken/tube | pass | pass | pass | missing | 0.0224238 | 0.00336008 |  |
