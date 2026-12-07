# laika_cpp on brep-bench

Counts are pass / built / refused / wrong / crashed / timeout / missing. OCCT and SMLib from the board (board.json); ours from harness/run.py:
laika_cpp refuses a result bop marks with Report::failure, as-is writes it as the answer.

| cases | n | laika_cpp | laika_cpp as-is | OCCT | SMLib |
|---|---|---|---|---|---|
| all cases | 581 | 321 / 1 / 259 / 0 / 0 / 0 / 0 | 322 / 1 / 258 / 0 / 0 / 0 / 0 | 465 / 0 / 72 / 36 / 6 / 2 / 0 | 86 / 0 / 2 / 18 / 0 / 0 / 475 |
| boolean-tagged | 199 | 142 / 1 / 56 / 0 / 0 / 0 / 0 | 143 / 1 / 55 / 0 / 0 / 0 / 0 | 165 / 0 / 29 / 4 / 1 / 0 / 0 | 44 / 0 / 1 / 13 / 0 / 0 / 141 |
| boolean/ category | 34 | 34 / 0 / 0 / 0 / 0 / 0 / 0 | 34 / 0 / 0 / 0 / 0 / 0 / 0 | 34 / 0 / 0 / 0 / 0 / 0 / 0 | 28 / 0 / 0 / 1 / 0 / 0 / 5 |
| cases built | 414 | 321 / 1 / 92 / 0 / 0 / 0 / 0 | 322 / 1 / 91 / 0 / 0 / 0 / 0 | 362 / 0 / 24 / 25 / 1 / 2 / 0 | 85 / 0 / 2 / 17 / 0 / 0 / 310 |
| cases built, the first runner's | 228 | 214 / 1 / 13 / 0 / 0 / 0 / 0 | 214 / 1 / 13 / 0 / 0 / 0 / 0 | 205 / 0 / 10 / 11 / 1 / 1 / 0 | 78 / 0 / 1 / 17 / 0 / 0 / 132 |

## Wrong and crashed

| case | ours | as-is | OCCT | SMLib | volume (ours / expected) | area (ours / expected) | why | our s | OCCT s |
|---|---|---|---|---|---|---|---|---|---|

## Cases built

| case | ours | as-is | OCCT | SMLib | our s | OCCT s | why |
|---|---|---|---|---|---|---|---|
| boolean/boss-on-a-lobe-of-the-same-radius | pass | pass | pass | missing | 0.00630313 | 0.0126789 |  |
| boolean/box-minus-through-cylinder | pass | pass | pass | pass | 0.00160896 | 0.00504801 |  |
| boolean/boxes-common | pass | pass | pass | pass | 0.00136849 | 0.00555102 |  |
| boolean/boxes-cut | pass | pass | pass | pass | 0.00150058 | 0.00580142 |  |
| boolean/boxes-sharing-a-face | pass | pass | pass | pass | 0.00158532 | 0.0050542 |  |
| boolean/boxes-sharing-part-of-a-face | pass | pass | pass | pass | 0.00155885 | 0.00561552 |  |
| boolean/boxes-union | pass | pass | pass | pass | 0.00167507 | 0.00678749 |  |
| boolean/chain-of-three-balls | pass | pass | pass | missing | 0.0126339 | 0.014687 |  |
| boolean/chain-of-three-balls-halved | pass | pass | pass | missing | 0.0141029 | 0.0196206 |  |
| boolean/countersink-undercutting-a-counterbore | pass | pass | pass | missing | 0.0206195 | 0.020699 |  |
| boolean/cross-drilled-cube | pass | pass | pass | pass | 0.340716 | 0.27491 |  |
| boolean/drilled-plate | pass | pass | pass | pass | 0.0117553 | 0.0249563 |  |
| boolean/elbow-tighter-than-its-tube | pass | pass | pass | missing | 0.0353389 | 0.0324203 |  |
| boolean/golf-ball | pass | pass | pass | pass | 1.35863 | 1.02902 |  |
| boolean/half-cylinder-boss-tangent | pass | pass | pass | pass | 0.00427279 | 0.00711793 |  |
| boolean/half-torus | pass | pass | pass | pass | 0.00298181 | 0.00424222 |  |
| boolean/hemisphere | pass | pass | pass | pass | 0.000915148 | 0.00372374 |  |
| boolean/indexed-pattern | pass | pass | pass | pass | 0.00947347 | 0.0152912 |  |
| boolean/linked-tori | pass | pass | pass | pass | 0.0322167 | 0.00710901 |  |
| boolean/napkin-ring | pass | pass | pass | pass | 0.00162378 | 0.00440614 |  |
| boolean/nested-shells | pass | pass | pass | wrong | 0.00934976 | 0.00547712 |  |
| boolean/offset-hole-sphere | pass | pass | pass | pass | 0.00723279 | 0.0232847 |  |
| boolean/reuleaux-tetrahedron | pass | pass | pass | pass | 0.0355099 | 0.0305482 |  |
| boolean/ring-of-balls | pass | pass | pass | pass | 0.0684513 | 0.0689591 |  |
| boolean/sphere-lens | pass | pass | pass | pass | 0.00717769 | 0.00847922 |  |
| boolean/sphere-pocket | pass | pass | pass | pass | 0.00125422 | 0.0047357 |  |
| boolean/spheres-union | pass | pass | pass | pass | 0.00467859 | 0.00936849 |  |
| boolean/steinmetz-common | pass | pass | pass | pass | 0.00340385 | 0.00823576 |  |
| boolean/steinmetz-union | pass | pass | pass | pass | 0.00625121 | 0.0092946 |  |
| boolean/stepped-shaft | pass | pass | pass | pass | 0.00236008 | 0.00409837 |  |
| boolean/tori-common | pass | pass | pass | pass | 0.0307264 | 0.01072 |  |
| boolean/tube | pass | pass | pass | pass | 0.00217359 | 0.00462837 |  |
| boolean/tube-flush-ends | pass | pass | pass | pass | 0.00533387 | 0.00441868 |  |
| boolean/unequal-lens-aslant | pass | pass | pass | pass | 0.00721874 | 0.0127654 |  |
| chamfer/ball-in-conical-seat-distance-1-angle-45 | pass | pass | pass | missing | 0.0307747 | 0.0123883 |  |
| chamfer/ball-in-conical-seat-distance-2-angle-30 | pass | pass | pass | missing | 0.028115 | 0.0123592 |  |
| chamfer/ball-in-conical-seat-distance-3-angle-15 | pass | pass | pass | missing | 0.0259622 | 0.0126044 |  |
| chamfer/ball-on-plate-rim-distance-1-angle-50 | pass | pass | pass | missing | 0.012369 | 0.00994395 |  |
| chamfer/ball-on-plate-rim-distance-2-angle-40 | pass | pass | pass | missing | 0.010835 | 0.0101155 |  |
| chamfer/ball-on-plate-rim-distance-2-angle-45 | pass | pass | pass | missing | 0.0143208 | 0.0104607 |  |
| chamfer/ball-on-post-two-distances | pass | pass | pass | missing | 0.010376 | 0.00852926 |  |
| chamfer/ball-segment-rim-chamfered-to-its-center | pass | pass | pass | missing | 0.0133321 | 0.00685233 |  |
| chamfer/ball-segment-rim-two-distances | pass | pass | pass | missing | 0.010492 | 0.00834188 |  |
| chamfer/block-ridge | pass | pass | refused | pass | 0.00174007 | 0.00120783 |  |
| chamfer/bored-ball-rim-chamfered-through-its-bore | pass | pass | pass | missing | 0.00858673 | 0.00807815 |  |
| chamfer/bored-ball-rim-two-distances | pass | pass | pass | missing | 0.0090432 | 0.00887496 |  |
| chamfer/box-top-asymmetric | pass | pass | pass | pass | 0.00531812 | 0.00526386 |  |
| chamfer/capped-frustum-rim-distance-1-angle-45 | pass | pass | pass | missing | 0.0185247 | 0.0119 |  |
| chamfer/capped-frustum-rim-distance-1-angle-60 | pass | pass | pass | missing | 0.0155068 | 0.011999 |  |
| chamfer/capped-frustum-rim-distance-2-angle-45 | pass | pass | pass | missing | 0.0123206 | 0.0122978 |  |
| chamfer/cube-all-edges | pass | pass | pass | pass | 0.0251301 | 0.00955738 |  |
| chamfer/cube-all-edges-mitered | pass | pass | pass | pass | 0.0114228 | 0.0155859 |  |
| chamfer/cylinder-rim-to-point | pass | pass | pass | refused | 0.00679881 | 0.00328903 |  |
| chamfer/elliptic-cylinder-rim | pass | pass | pass | missing | 0.411517 | 0.0075775 |  |
| chamfer/elliptic-hole-rim | pass | pass | pass | missing | 0.471176 | 0.0351693 |  |
| chamfer/hemisphere-rim-chamfered-to-its-center | pass | pass | pass | missing | 0.0102414 | 0.00714717 |  |
| chamfer/hemisphere-rim-distance-1-angle-45 | pass | pass | pass | missing | 0.0068815 | 0.00735875 |  |
| chamfer/hemisphere-rim-distance-2-angle-45 | pass | pass | pass | missing | 0.00756714 | 0.00762259 |  |
| chamfer/hemisphere-rim-two-distances | pass | pass | pass | missing | 0.0127873 | 0.00839367 |  |
| chamfer/hole-through-post-at-plate-edge | pass | pass | pass | missing | 0.115824 | 0.0104712 |  |
| chamfer/l-block-inside-consumed | pass | pass | refused | pass | 0.00209383 | 0.00463667 |  |
| chamfer/lens-rim-two-distances | pass | pass | pass | missing | 0.0116111 | 0.00861459 |  |
| chamfer/narrow-sector-rim-distance-2-angle-45 | pass | pass | pass | missing | 0.0119397 | 0.00883114 |  |
| chamfer/octahedron-all-edges | pass | pass | refused | pass | 0.0305684 | 0.00939567 |  |
| chamfer/octahedron-all-edges-mitered | pass | pass | pass | pass | 0.0197218 | 0.0371036 |  |
| chamfer/spherical-sector-rim-distance-1-angle-45 | pass | pass | pass | missing | 0.0204022 | 0.008873 |  |
| chamfer/spherical-sector-rim-distance-2-angle-60 | pass | pass | pass | missing | 0.0133433 | 0.00883936 |  |
| chamfer/spherical-sector-rim-distance-3-angle-30 | pass | pass | pass | missing | 0.0118037 | 0.00876217 |  |
| chamfer/spherical-sector-rim-two-distances | pass | pass | pass | missing | 0.0135489 | 0.00936755 |  |
| chamfer/spline-boss-rim | pass | pass | pass | missing | 0.428424 | 0.00874903 |  |
| chamfer/variable-distance-edge | pass | pass | pass | missing | 0.00859397 | 0.0157021 |  |
| chamfer/variable-distance-semicircular-rim | pass | pass | refused | missing | 0.132575 | 2.969e-06 |  |
| chamfer/wide-sector-rim-distance-1-angle-45 | pass | pass | pass | missing | 0.0115639 | 0.00895516 |  |
| chamfer/wide-sector-rim-distance-2-angle-30 | pass | pass | pass | missing | 0.0142315 | 0.00912165 |  |
| chamfer/wide-sector-rim-distance-3-angle-20 | pass | pass | pass | missing | 0.0135707 | 0.00886662 |  |
| draft/boss-on-plate | pass | pass | pass | missing | 0.00217906 | 0.00494992 |  |
| draft/box-about-its-middle | pass | pass | pass | missing | 0.0008282 | 0.00402845 |  |
| draft/box-cross-drilled | pass | pass | pass | missing | 0.00202749 | 0.00701644 |  |
| draft/box-four-sides | pass | pass | pass | missing | 0.000660013 | 0.00394484 |  |
| draft/box-one-side | pass | pass | pass | missing | 0.000643643 | 0.00349022 |  |
| draft/box-outward | pass | pass | pass | missing | 0.000651013 | 0.00397807 |  |
| draft/box-top-drafted-away | refused | refused | refused | missing | 0.000633762 | 0.0011588 | the constructor declined: A solid with faces replaced is not valid: 2 issues: LoopSelfInte |
| draft/cylinder-parted-both-ways | pass | pass | pass | missing | 0.00269602 | 0.00462477 |  |
| draft/hole-tapered | pass | pass | pass | missing | 0.00195837 | 0.00586473 |  |
| draft/l-block-sides | pass | pass | pass | missing | 0.000743274 | 0.00620016 |  |
| draft/l-block-sides-drafted-until-its-arms-close | refused | refused | pass | missing | 0.00110119 | 0.0330118 | the constructor declined: A solid with faces replaced is not valid: 2 issues: LoopSelfInte |
| draft/pocket-walls | pass | pass | pass | missing | 0.00202633 | 0.00767816 |  |
| draft/rounded-box-sides | pass | pass | pass | missing | 0.00153534 | 0.00874188 |  |
| draft/rounded-pocket-walls | pass | pass | pass | missing | 0.00670609 | 0.0148478 |  |
| draft/t-block-sides-drafted-until-its-bar-and-stem-close | refused | refused | pass | missing | 0.00164538 | 0.033912 | the constructor declined: A solid with faces replaced is not valid: 4 issues: LoopSelfInte |
| edit/block-top-moved-up | pass | pass | wrong | missing | 0.0146079 | 0.00756202 |  |
| edit/hole-widened | pass | pass | wrong | missing | 0.0123965 | 0.00738871 |  |
| edit/l-block-riser-moved | pass | pass | pass | missing | 0.00178599 | 0.00602365 |  |
| feature/hole-through-the-upper-arm | pass | pass | pass | missing | 0.00352576 | 0.00649487 |  |
| feature/pad-down-to-cylinder | pass | pass | pass | missing | 0.00826661 | 0.0084208 |  |
| feature/post-up-to-dome | pass | pass | pass | missing | 0.0159662 | 0.00971563 |  |
| feature/rib-revolved-to-a-stop | pass | pass | pass | missing | 0.0170599 | 0.0168359 |  |
| fillet/ball-and-post | pass | pass | pass | pass | 0.0294781 | 0.0100759 |  |
| fillet/bezier-dome-one-edge | refused | refused | wrong | pass | 0.176387 | 0.0477588 | the constructor declined: A rounded solid: a blend ends where its faces go on, and no othe |
| fillet/boss-s-curve | pass | pass | refused | pass | 0.0646803 | 0.00195699 |  |
| fillet/box-all-edges | pass | pass | pass | pass | 0.270311 | 0.0103737 |  |
| fillet/box-one-edge | pass | pass | pass | pass | 0.00358274 | 0.0041328 |  |
| fillet/conic-edge | pass | pass | pass | pass | 0.0114721 | 0.0199088 |  |
| fillet/cylinder-rim | pass | pass | pass | pass | 0.0309789 | 0.00356506 |  |
| fillet/cylinder-rim-to-dome | pass | pass | pass | pass | 0.0106981 | 0.00313302 |  |
| fillet/elliptic-boss-root | pass | pass | pass | missing | 0.807719 | 0.0246344 |  |
| fillet/elliptic-cylinder-rim | pass | pass | pass | missing | 0.812748 | 0.00943756 |  |
| fillet/elliptic-hole-rim | pass | pass | pass | missing | 0.874905 | 0.0368256 |  |
| fillet/elliptic-section-cylinder-rim | pass | pass | pass | missing | 0.0196842 | 0.00295742 |  |
| fillet/eye-across-a-bar | pass | pass | pass | missing | 0.0369571 | 0.0168242 |  |
| fillet/frame-rim-lobe-into-reverse-arc | pass | pass | pass | missing | 0.278788 | 0.0120868 |  |
| fillet/half-cylinder-every-edge-rounded | refused | refused | pass | missing | 0.00571649 | 0.00730635 | the constructor declined: Rounds that meet at a vertex are closed between planar faces |
| fillet/hole-waist | pass | pass | refused | pass | 0.0627245 | 0.00273299 |  |
| fillet/knife-edge | pass | pass | pass | missing | 0.00331383 | 0.00580839 |  |
| fillet/l-block-end-mixed-corner | pass | pass | pass | pass | 0.060377 | 0.0197869 |  |
| fillet/l-block-inside-consumed | pass | pass | refused | pass | 0.00639141 | 0.00450165 |  |
| fillet/l-pocket-floor-round-as-tight-as-its-corners | pass | pass | pass | missing | 3.26558 | 0.0270322 |  |
| fillet/lobed-plate-rims | pass | pass | pass | missing | 0.921908 | 0.0173031 |  |
| fillet/nearly-flat-ridge | pass | pass | crashed | missing | 0.00399866 | 0.0944405 |  |
| fillet/notched-cube-inside-corner | pass | pass | pass | pass | 0.0330009 | 0.00915542 |  |
| fillet/nurbs-cylinder-rim | pass | pass | pass | pass | 0.450404 | 0.0237241 |  |
| fillet/octahedron-all-edges | pass | pass | pass | wrong | 0.472435 | 0.0163078 |  |
| fillet/parabolic-cylinder-rim | pass | pass | pass | missing | 0.0311126 | 0.00343648 |  |
| fillet/plate-full-round | pass | pass | refused | missing | 0.295446 | 0.00308031 |  |
| fillet/plate-rim-over-a-blended-lug | pass | pass | pass | missing | 0.358872 | 0.0211439 |  |
| fillet/pocket-floor-round-as-tight-as-its-corners | pass | pass | pass | missing | 1.62583 | 0.0141404 |  |
| fillet/rectangular-pyramid-all-edges | refused | refused | pass | wrong | 0.0228422 | 0.0138565 | the constructor declined: No ball of the radius touches every face at a rounded vertex |
| fillet/round-swallowing-a-tiny-face | refused | refused | refused | missing | 0.00094592 | 0.00722808 | the constructor declined: A blend runs off a face of its edge |
| fillet/rounded-block-top-rim | pass | pass | pass | pass | 0.192277 | 0.00874178 |  |
| fillet/slab-half-round | pass | pass | refused | pass | 0.00811599 | 0.00117749 |  |
| fillet/sliver-strip | pass | pass | pass | pass | 0.00838874 | 0.00476431 |  |
| fillet/spline-boss-rim | pass | pass | pass | missing | 0.727348 | 0.0107515 |  |
| fillet/square-boss-root-mixed-corners | pass | pass | pass | pass | 0.854538 | 0.0112314 |  |
| fillet/tee-of-two-cylinders | pass | pass | wrong | pass | 1.99935 | 0.0284055 |  |
| fillet/vane-on-a-spherical-crown | refused | refused | pass | missing | 0.107709 | 0.0476105 | the constructor declined: A rounded solid: a blend ends where its faces go on, and no othe |
| fillet/variable-radius-concave-edge | pass | pass | wrong | missing | 0.0142999 | 0.0150129 |  |
| fillet/variable-radius-edge | pass | pass | wrong | pass | 0.117424 | 0.0133773 |  |
| fillet/variable-radius-obtuse-edge | pass | pass | wrong | missing | 0.0934667 | 0.0149832 |  |
| fillet/variable-radius-semicircular-rim | pass | pass | wrong | missing | 0.264435 | 0.0171058 |  |
| fillet/variable-radius-to-a-point | pass | pass | wrong | missing | 0.0733622 | 0.0108346 |  |
| geometry/ellipsoid | pass | pass | pass | missing | 0.000372863 | 0.00289956 |  |
| geometry/ellipsoid-half | pass | pass | pass | missing | 0.00561646 | 0.0289933 |  |
| geometry/elliptic-cylinder | pass | pass | pass | missing | 0.000629006 | 0.00269779 |  |
| geometry/elliptic-hole | pass | pass | pass | missing | 0.0141319 | 0.024317 |  |
| geometry/high-degree-bezier-dome | pass | pass | pass | missing | 0.0100694 | 0.0643561 |  |
| geometry/horn-torus | pass | pass | pass | missing | 0.000123555 | 0.00218242 |  |
| geometry/hyperboloid | pass | pass | pass | missing | 0.000621599 | 0.00286963 |  |
| geometry/hyperboloid-of-two-sheets | pass | pass | pass | missing | 0.000557122 | 0.00264688 |  |
| geometry/hyperboloid-ruled | pass | pass | pass | missing | 0.00125644 | 0.00342091 |  |
| geometry/lemon | pass | pass | pass | missing | 0.00038487 | 0.0024405 |  |
| geometry/nurbs-cone | pass | pass | pass | missing | 0.00115924 | 0.00928756 |  |
| geometry/nurbs-sphere | pass | pass | pass | missing | 0.00123523 | 0.00275357 |  |
| geometry/oblate-spheroid | pass | pass | pass | missing | 0.000378068 | 0.00250483 |  |
| geometry/paraboloid | pass | pass | pass | missing | 0.000520668 | 0.00271791 |  |
| geometry/periodic-bspline-prism | pass | pass | pass | missing | 0.000506183 | 0.0027053 |  |
| geometry/periodic-bspline-ring | pass | pass | pass | missing | 0.000524083 | 0.0030111 |  |
| geometry/saddle-drum | pass | pass | pass | missing | 0.00866495 | 0.033606 |  |
| geometry/saddle-drum-bored | pass | pass | pass | missing | 0.0170771 | 0.0542482 |  |
| geometry/spindle-torus | pass | pass | pass | missing | 0.000583464 | 0.00247857 |  |
| geometry/torus-nearly-horn | pass | pass | pass | missing | 0.000144206 | 0.00219451 |  |
| loft/slab-pinched-on-four-guides | pass | pass | pass | missing | 0.00403614 | 0.073687 |  |
| loft/square-spire-on-four-guides | pass | pass | pass | missing | 0.00299101 | 0.0780986 |  |
| loft/square-to-octagon | pass | pass | pass | missing | 0.00159823 | 0.00509416 |  |
| loft/square-to-round | pass | pass | pass | missing | 0.00402382 | 0.00622812 |  |
| loft/square-to-round-three-times-larger | pass | pass | pass | missing | 0.00266463 | 0.00632722 |  |
| nurbs/bezier-dome | pass | pass | pass | missing | 0.00025767 | 0.0237886 |  |
| nurbs/bspline-dome | pass | pass | pass | missing | 0.000361161 | 0.0389962 |  |
| nurbs/cuspidal-patch-sliced-through-its-cusp | pass | pass | pass | missing | 0.00758982 | 0.0214973 |  |
| nurbs/drilled-dome | pass | pass | pass | missing | 0.00809064 | 0.0396859 |  |
| nurbs/drum-in-a-nurbs-sleeve | pass | pass | pass | missing | 0.0719614 | 0.0384842 |  |
| nurbs/flat-bspline-slabs-united | pass | pass | pass | missing | 0.0847879 | 0.0365284 |  |
| nurbs/folded-patch-notched-at-its-rim | pass | pass | wrong | missing | 0.00577211 | 0.0198213 |  |
| nurbs/groin-vault | pass | pass | wrong | missing | 0.0272988 | 0.349754 |  |
| nurbs/lens-of-two-nurbs-balls | pass | pass | pass | missing | 0.0160118 | 0.0506965 |  |
| nurbs/patch-over-a-near-layer-pierced | pass | pass | pass | missing | 0.0119504 | 0.024921 |  |
| nurbs/pinched-patch-sliced-beside-its-pinch | pass | pass | pass | missing | 0.00941949 | 0.0286546 |  |
| nurbs/sliced-dome | pass | pass | pass | missing | 0.00962756 | 0.0459368 |  |
| nurbs/vault-tangent-plane | refused | pass | pass | missing | 0.0127461 | 0.0254365 | bop::Report::failure: a piece could not be told inside from outside the other operand |
| offset/ball-tipped-cone-shrunk-past-its-tip | refused | refused | pass | missing | 0.0981428 | 0.00243069 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/ball-tipped-cone-shrunk-twice-its-tip | refused | refused | pass | missing | 0.108133 | 0.00231194 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/barrel-shrunk | refused | refused | pass | missing | 0.0511426 | 0.00379237 | BRep::offset declined: Inward joins require distinct two-face edges without seams or poles |
| offset/blind-bored-block-grown-past-its-bore | refused | refused | refused | missing | 0.0543501 | 0.00477787 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/box-grown | pass | pass | pass | missing | 0.12328 | 0.0088398 |  |
| offset/box-shrunk | pass | pass | pass | missing | 0.0477679 | 0.00606889 |  |
| offset/box-with-a-spheroidal-cavity-grown | refused | refused | refused | missing | 0.00756217 | 0.00306425 | BRep::offset declined: Native BRep offset requires shell selection for multiple solids or  |
| offset/box-with-a-spheroidal-cavity-shrunk | refused | refused | refused | missing | 0.00625162 | 0.00304009 | BRep::offset declined: Native BRep offset requires shell selection for multiple solids or  |
| offset/cone-grown | refused | refused | pass | missing | 0.0230098 | 0.00308874 | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| offset/cylinder-cut-at-thirty-degrees-grown | refused | refused | pass | missing | 0.160367 | 0.00788822 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/cylinder-grown | pass | pass | pass | missing | 0.0255244 | 0.00314747 |  |
| offset/drilled-plate-grown | refused | refused | pass | missing | 0.216873 | 0.0116303 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/drilled-plate-grown-by-its-hole | refused | refused | refused | missing | 0.0537674 | 0.00532219 | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| offset/drilled-plate-grown-past-its-hole | refused | refused | refused | missing | 0.0578091 | 0.00564582 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/dumbbell-split | refused | refused | pass | missing | 0.347053 | 0.0233615 | BRep::offset declined: Inward arrangement has no single section-only region with the origi |
| offset/elliptic-cylinder-grown | refused | refused | pass | missing | 0.0819958 | 0.00692282 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/elliptic-cylinder-shrunk | refused | refused | pass | missing | 0.100562 | 0.0281483 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/elliptic-cylinder-shrunk-past-its-curvature | refused | refused | timeout | missing | 0.0040843 | 0.0404206 | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| offset/flanged-drum-shrunk | refused | refused | pass | missing | 0.10299 | 0.011152 | BRep::offset declined: Inward construction requires one outer wire per source face; inward |
| offset/flat-elliptic-cylinder-grown | refused | refused | pass | missing | 0.0788976 | 0.0084784 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/grooved-drum-grown | refused | refused | wrong | missing | 0.224149 | 0.0132066 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/l-block-grown | refused | refused | pass | missing | 0.0858972 | 0.0135172 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/l-block-shrunk | pass | pass | pass | missing | 0.121465 | 0.010091 |  |
| offset/napkin-ring-grown | refused | refused | pass | missing | 0.216011 | 0.00537895 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/nurbs-ball-grown | pass | pass | refused | missing | 0.0330842 | 0.00140168 |  |
| offset/oblate-spheroid-grown | refused | refused | wrong | missing | 0.0355239 | 0.00704186 | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| offset/plate-with-a-square-hole-grown | refused | refused | pass | missing | 0.126808 | 0.0185585 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/plus-shaped-plate-grown | refused | refused | pass | missing | 0.281792 | 0.0251785 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/plus-shaped-plate-shrunk | pass | pass | pass | missing | 0.40411 | 0.0208589 |  |
| offset/recessed-plate-grown-past-its-recess | refused | refused | pass | missing | 0.0635254 | 0.0213499 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/slant-cut-cylinder-grown | refused | refused | pass | missing | 0.16655 | 0.00825333 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-a-half | refused | refused | pass | missing | 0.163473 | 0.00837964 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-four | refused | refused | pass | missing | 0.158804 | 0.00849262 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-one-and-a-half | refused | refused | pass | missing | 0.168572 | 0.00825734 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-two | refused | refused | pass | missing | 0.167879 | 0.00826372 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-past-its-ellipse-curvature | refused | refused | pass | missing | 0.1647 | 0.00837198 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/square-pocketed-block-grown | refused | refused | pass | missing | 0.145399 | 0.0178592 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/star-prism-grown | refused | refused | pass | missing | 0.201427 | 0.0281707 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/tetrahedron-grown | pass | pass | pass | missing | 0.0662329 | 0.00756409 |  |
| offset/torus-grown-past-its-hole | refused | refused | wrong | missing | 0.00593032 | 0.00258067 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/torus-grown-to-its-hole | refused | refused | pass | missing | 0.0316506 | 0.0025619 | BRep::offset declined: BRep torus offset collapses or self-intersects |
| offset/torus-shrunk | pass | pass | pass | missing | 0.0550908 | 0.00283378 |  |
| offset/u-shaped-plate-grown | refused | refused | pass | missing | 0.130487 | 0.017356 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/wide-hole-plate-grown-by-its-hole | refused | refused | refused | missing | 0.0536729 | 0.0560364 | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| parts/flange | pass | pass | pass | missing | 0.0231997 | 0.0193339 |  |
| parts/pin-lug | pass | pass | pass | missing | 0.00151188 | 0.00512311 |  |
| parts/pocketed-tray | pass | pass | pass | missing | 0.0270092 | 0.0183391 |  |
| parts/shelf-bracket | pass | pass | pass | missing | 0.00071262 | 0.00402817 |  |
| parts/star-handle | pass | pass | pass | missing | 0.00472157 | 0.00798644 |  |
| parts/turned-shaft | pass | pass | pass | missing | 0.000723116 | 0.00330193 |  |
| parts/v-belt-pulley | pass | pass | pass | missing | 0.00692801 | 0.00725695 |  |
| primitives/box | pass | pass | pass | pass | 0.000248634 | 0.00277618 |  |
| primitives/cone-frustum | pass | pass | pass | pass | 0.000199104 | 0.00238028 |  |
| primitives/cylinder | pass | pass | pass | pass | 0.00018608 | 0.00242932 |  |
| primitives/extruded-l | pass | pass | pass | pass | 0.00109911 | 0.00344014 |  |
| primitives/revolved-sector | pass | pass | pass | pass | 0.000564248 | 0.00338484 |  |
| primitives/revolved-washer | pass | pass | pass | pass | 0.000496129 | 0.00297447 |  |
| primitives/sphere | pass | pass | pass | pass | 0.000133391 | 0.00216132 |  |
| primitives/torus | pass | pass | pass | pass | 0.000157622 | 0.00218764 |  |
| scale/ball-screwed-round-a-tight-helix-ten-times-larger | refused | refused | refused | missing | 0.000192464 | 2.147e-06 | the constructor declined: A ball screwed along a helix tighter than itself folds |
| scale/balls-united-a-million-from-the-origin | pass | pass | pass | missing | 0.0105394 | 0.0103857 |  |
| scale/balls-united-tens-of-metres-across | pass | pass | pass | missing | 0.0203519 | 0.0133085 |  |
| scale/box-screwed-inside-a-rod-a-hundred-times-larger | refused | refused | pass | missing | 16.5415 | 14.3255 | the constructor declined: What a face sweeps could not be united with the solid: result is |
| scale/cylinders-crossed-a-million-from-the-origin | pass | pass | pass | missing | 0.00519064 | 0.0100678 |  |
| scale/micro-cylinder-rim-rounded-unequally | pass | pass | pass | missing | 0.0328712 | 0.00296859 |  |
| scale/micron-balls-united | pass | pass | pass | missing | 0.00482061 | 0.00709811 |  |
| scale/micron-cylinders-crossed | pass | pass | pass | missing | 0.00466921 | 0.00644525 |  |
| scale/villarceau-half-torus-ten-thousand-times-larger | pass | pass | pass | missing | 0.0183908 | 0.0785281 |  |
| scale/viviani-common-a-thousand-times-larger | pass | pass | pass | missing | 0.0178296 | 0.0562642 |  |
| scale/viviani-cut-a-thousand-times-larger | pass | pass | pass | missing | 0.0224806 | 0.0571421 |  |
| scale/viviani-union-a-thousand-times-larger | pass | pass | pass | missing | 0.0209254 | 0.0585783 |  |
| shell/ball-tipped-cone-hollowed-past-its-tip | refused | refused | pass | missing | 0.100511 | 0.008915 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/ball-tipped-cone-shelled-open-past-its-tip | refused | refused | pass | missing | 0.127151 | 0.00962604 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/bored-frustum-sealed-below-its-opening | refused | refused | pass | missing | 0.0129766 | 0.011158 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/bored-frustum-sealed-below-its-opening-at-three-point-one-times-the-size | refused | refused | pass | missing | 0.0169819 | 0.0118375 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/box-five-faces-open | refused | refused | pass | missing | 0.00434555 | 0.00423516 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/box-hairline-cavity | pass | pass | pass | missing | 0.107717 | 0.0064195 |  |
| shell/box-hollowed | pass | pass | pass | missing | 0.0430753 | 0.00690093 |  |
| shell/box-open-top | pass | pass | pass | missing | 0.11253 | 0.00645309 |  |
| shell/box-open-top-and-bottom | pass | pass | pass | missing | 0.103912 | 0.00626877 |  |
| shell/box-open-top-and-front | refused | refused | pass | missing | 0.00337927 | 0.00616426 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/box-open-top-outward | refused | refused | pass | missing | 0.00309555 | 0.00843791 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/box-open-top-outward-sharp | refused | refused | pass | missing | 0.00305298 | 0.00580717 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/box-paper-thin | pass | pass | pass | missing | 0.109347 | 0.00649922 |  |
| shell/box-walls-meeting | refused | refused | wrong | missing | 0.0913221 | 0.00642162 | BRep::hollow declined: Inward section collapses between triple vertices; inward stage sync |
| shell/capsule-open-at-its-dome | refused | refused | pass | missing | 0.0142877 | 0.00627213 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/capsule-open-base | refused | refused | pass | missing | 0.116918 | 0.00533401 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/cone-open-base | refused | refused | pass | missing | 0.0417954 | 0.00431918 | BRep::hollow declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/cylinder-open-top | refused | refused | pass | missing | 0.0280863 | 0.0040167 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/cylinder-side-open | refused | refused | refused | missing | 0.00274526 | 0.000486047 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/drilled-block-open-at-its-bore | refused | refused | pass | missing | 0.0128368 | 0.00976167 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/drilled-block-open-top | refused | refused | pass | missing | 0.0178493 | 0.00958058 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/dumbbell-neck-filled | refused | refused | pass | missing | 0.615114 | 0.0200789 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/frustum-open-at-both-ends-closing-below-its-top | refused | refused | refused | missing | 0.114025 | 0.00241654 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/frustum-sealed-below-its-opening | refused | refused | wrong | missing | 0.108904 | 0.0037969 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/frustum-too-thick-to-hollow | refused | refused | pass | missing | 0.107319 | 0.00326206 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/half-torus-open-ends | refused | refused | pass | missing | 0.10215 | 0.00505052 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/hemisphere-open | refused | refused | pass | missing | 0.0488413 | 0.00432928 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/hemisphere-shelled-outward-open-at-its-dome | refused | refused | pass | missing | 0.0067058 | 0.00509582 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hemisphere-shelled-outward-open-at-its-dome-by-a-half | refused | refused | pass | missing | 0.00655671 | 0.00475416 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hemisphere-shelled-outward-open-at-its-dome-by-two | refused | refused | pass | missing | 0.0106825 | 0.00481845 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hole-skin-merging-wall | refused | refused | pass | missing | 0.0121479 | 0.0106303 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/l-block-open-at-its-step-outward-sharp | refused | refused | wrong | missing | 0.00531912 | 0.00843496 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/l-block-open-at-its-step-sharp | refused | refused | wrong | missing | 0.187195 | 0.00802488 | BRep::hollow declined: Inward arrangement has no single section-only region with the origi |
| shell/l-block-open-top | refused | refused | pass | missing | 0.182626 | 0.0101283 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/l-block-open-top-sharp | refused | refused | pass | missing | 0.191208 | 0.0106851 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/oblate-spheroid-hollowed | refused | refused | wrong | missing | 0.0372349 | 0.00898666 | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/prolate-spheroid-hollowed | refused | refused | wrong | missing | 0.0390379 | 0.0091136 | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/sphere-hollowed | pass | pass | pass | missing | 0.0509167 | 0.00235361 |  |
| shell/sphere-open-at-a-cap | refused | refused | pass | missing | 0.0604482 | 0.00443512 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/sphere-opening-sealed | refused | refused | wrong | missing | 0.053746 | 0.00433548 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/sphere-pinhole-opening | refused | refused | pass | missing | 0.0506658 | 0.00487106 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/tall-frustum-sealed-below-its-opening | refused | refused | wrong | missing | 0.115716 | 0.00376793 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/torus-hollowed | pass | pass | pass | missing | 0.131674 | 0.00288288 |  |
| singular/ball-cut-aslant-through-a-pole | pass | pass | pass | missing | 0.00229135 | 0.00568872 |  |
| singular/ball-dimpled-a-hair-from-its-cutters-pole | pass | pass | pass | missing | 0.00781534 | 0.0122496 |  |
| singular/ball-halved-through-its-poles | pass | pass | pass | missing | 0.000914456 | 0.00414593 |  |
| singular/balls-meeting-through-a-pole | pass | pass | pass | missing | 0.00301197 | 0.00761864 |  |
| singular/cone-cut-aslant-through-its-apex | pass | pass | pass | missing | 0.00280498 | 0.00406489 |  |
| singular/cone-halved-through-its-apex | pass | pass | pass | missing | 0.00175093 | 0.00435027 |  |
| singular/cylinder-hoof | pass | pass | pass | missing | 0.00309208 | 0.0062026 |  |
| singular/napkin-ring-poles-near-its-rims | pass | pass | pass | missing | 0.00887903 | 0.014065 |  |
| singular/napkin-ring-poles-on-its-rims | pass | pass | pass | missing | 0.00346778 | 0.0069625 |  |
| singular/saddle-drum-cut-level-through-its-saddle | pass | pass | pass | missing | 0.0196596 | 0.0462627 |  |
| singular/sectors-sharing-an-apex | pass | pass | pass | missing | 0.0173296 | 0.0312428 |  |
| singular/sectors-sharing-an-apex-ten-times-larger | pass | pass | wrong | missing | 0.0182939 | 0.0300466 |  |
| spline/peanut-prism | pass | pass | pass | missing | 0.0005879 | 0.00280768 |  |
| spline/pipe-on-planar-cubic | pass | pass | pass | missing | 0.0243344 | 0.00426112 |  |
| spline/pipe-on-twisted-cubic | pass | pass | pass | missing | 0.024978 | 0.00464486 |  |
| spline/rational-cap | pass | pass | pass | missing | 0.00062727 | 0.00282663 |  |
| spline/rational-spheroid | pass | pass | pass | missing | 0.000564773 | 0.00287058 |  |
| spline/revolved-cubic-dome | pass | pass | pass | missing | 0.00059025 | 0.00281134 |  |
| spline/square-on-planar-cubic | pass | pass | pass | missing | 0.0112265 | 0.00481553 |  |
| sweep/circle-along-a-nearly-full-arc | pass | pass | pass | missing | 0.0009727 | 0.0031001 |  |
| sweep/circle-along-arc | pass | pass | pass | pass | 0.000567295 | 0.00306378 |  |
| sweep/duct-elbow | pass | pass | pass | pass | 0.00157791 | 0.00420713 |  |
| sweep/helical-pipe | pass | pass | pass | wrong | 0.0730242 | 0.00820942 |  |
| sweep/helical-pipe-forty-turns | pass | pass | timeout | missing | 0.945325 | 0.243249 |  |
| sweep/helical-pipe-round-ends | pass | pass | pass | wrong | 0.0730353 | 0.160461 |  |
| sweep/hollow-reducer | pass | pass | pass | pass | 0.00269743 | 0.0330274 |  |
| sweep/mitered-elbow | pass | pass | pass | pass | 0.00132131 | 0.00561627 |  |
| sweep/mitered-picture-frame | pass | pass | pass | pass | 0.00685076 | 0.0160842 |  |
| sweep/mitered-pipe-on-cube-edges | pass | pass | pass | pass | 0.00197864 | 0.0139837 |  |
| sweep/square-along-a-nearly-full-arc | pass | pass | pass | missing | 0.000998338 | 0.00410554 |  |
| sweep/twisted-duct | pass | pass | pass | pass | 0.00174219 | 0.00396642 |  |
| swept/ball-end-mill-screwed-across-ring-sector | pass | pass | pass | missing | 0.977315 | 0.409897 |  |
| swept/ball-screwed-round-a-tight-helix | refused | refused | refused | missing | 0.000133856 | 2.817e-06 | the constructor declined: A ball screwed along a helix tighter than itself folds |
| swept/ball-screwed-round-a-tight-helix-on-a-tilted-axis | refused | refused | refused | missing | 0.000154986 | 2.741e-06 | the constructor declined: A ball screwed along a helix tighter than itself folds |
| swept/ball-swung-across-its-own-center-line | refused | refused | pass | missing | 0.0780824 | 0.0658313 | the constructor declined: What a face sweeps could not be united with the solid: a piece c |
| swept/ball-swung-groove | pass | pass | pass | missing | 0.025217 | 0.021258 |  |
| swept/ball-thread-groove | pass | pass | pass | missing | 0.320625 | 0.578424 |  |
| swept/bar-plunged-aslant-into-plate | pass | pass | pass | missing | 0.00552622 | 0.0249119 |  |
| swept/bar-turned-facing-the-axis | pass | pass | pass | missing | 0.498648 | 0.218219 |  |
| swept/box-screwed-inside-a-rod | pass | pass | pass | missing | 2.27095 | 10.5529 |  |
| swept/box-screwed-inside-a-tilted-rod | pass | pass | pass | missing | 7.50996 | 10.5604 |  |
| swept/box-slid-along-its-face | pass | pass | pass | missing | 0.00343088 | 0.0116741 |  |
| swept/box-slid-aslant | pass | pass | pass | missing | 0.00370495 | 0.015544 |  |
| swept/coin-turned-about-a-line-through-its-rim | refused | refused | pass | missing | 0.00188556 | 0.198311 | the constructor declined: A face of the solid leads its motion in part, along a contact th |
| swept/core-drill-pushed-aslant-through-plate | pass | pass | pass | missing | 0.0370238 | 0.0151676 |  |
| swept/drill-pushed-through-plate | pass | pass | pass | missing | 0.0100203 | 0.00854244 |  |
| swept/drum-plunged-aslant-into-plate | pass | pass | pass | missing | 0.283704 | 0.134904 |  |
| swept/drum-pushed-through-plate | pass | pass | pass | missing | 0.0195108 | 0.0192043 |  |
| swept/drum-screwed-across-ring-sector | built | built | pass | missing | 0.688763 | 2.07208 |  |
| swept/drum-swung-partway-into-ring-sector | pass | pass | pass | missing | 0.0264557 | 0.016247 |  |
| swept/end-mill-slid-across-block | pass | pass | pass | missing | 0.0210127 | 0.0183667 |  |
| swept/end-mill-turned-about-a-line-through-its-end | pass | pass | pass | missing | 0.0200151 | 0.0195106 |  |
| swept/fine-thread-with-sharp-crests | pass | pass | pass | missing | 18.5053 | 12.3182 |  |
| swept/frustum-screwed-across-ring-sector | pass | pass | pass | missing | 1.0145 | 0.451115 |  |
| swept/rod-spun-about-a-line-through-it | refused | refused | refused | missing | 0.0177746 | 0.209732 | the constructor declined: A face of the solid still leads its motion in part after it is c |
| swept/rounded-block-slid-aslant | pass | pass | wrong | missing | 0.315187 | 0.0224732 |  |
| swept/short-bar-screwed-through-rod | refused | refused | pass | missing | 1.49086 | 2.0851 | the constructor declined: What a face sweeps could not be united with the solid: result is |
| swept/square-bar-on-its-edge-swung | pass | pass | pass | missing | 0.00734452 | 0.0245246 |  |
| swept/square-bar-screwed-partway-up-rod | pass | pass | pass | missing | 2.71742 | 0.592686 |  |
| swept/square-bar-screwed-through-rod | pass | pass | pass | missing | 3.53903 | 1.31124 |  |
| swept/tetrahedron-screwed | pass | pass | pass | missing | 0.587002 | 2.23203 |  |
| swept/tilted-box-pushed-aslant-through-plate | pass | pass | pass | missing | 0.00351613 | 0.020171 |  |
| swept/v-bit-engraving-stopped | pass | pass | pass | missing | 0.0238971 | 0.0220625 |  |
| swept/v-wheel-slid-across-block | pass | pass | pass | missing | 0.0530344 | 0.0180901 |  |
| tangent/ball-in-a-paraboloid-cup | pass | pass | pass | pass | 0.858972 | 0.0221898 |  |
| tangent/ball-in-band | pass | pass | pass | pass | 0.00347145 | 0.0055734 |  |
| tangent/bore-a-micron-from-the-wall | pass | pass | pass | wrong | 0.0024972 | 0.00458295 |  |
| tangent/coaxial-overlap | pass | pass | pass | pass | 0.00194851 | 0.00488888 |  |
| tangent/cone-hollowed-to-a-thousandth-wall | pass | pass | pass | missing | 0.00417597 | 0.0237213 |  |
| tangent/cone-tip-on-face | pass | pass | pass | pass | 0.00159782 | 0.00512563 |  |
| tangent/cube-turned-a-hair | pass | pass | pass | pass | 0.00411253 | 0.0114606 |  |
| tangent/cylinder-bored-to-a-ten-thousandth-wall | pass | pass | pass | missing | 0.00677019 | 0.0202371 |  |
| tangent/cylinder-bored-to-a-thirty-thousandth-wall | pass | pass | pass | missing | 0.00396544 | 0.0146716 |  |
| tangent/cylinder-bored-to-a-thousandth-wall | pass | pass | pass | missing | 0.00680996 | 0.0401356 |  |
| tangent/cylinder-inscribed-through-a-cube | pass | pass | pass | pass | 0.00785761 | 0.0096101 |  |
| tangent/grazing-cylinders | pass | pass | pass | wrong | 0.00254303 | 0.0101461 |  |
| tangent/hairline-slot | pass | pass | pass | wrong | 0.00153736 | 0.00678465 |  |
| tangent/half-balls-overlapping | pass | pass | pass | pass | 0.00462636 | 0.00720539 |  |
| tangent/half-tori-overlapping | pass | pass | pass | pass | 0.0129203 | 0.0139901 |  |
| tangent/ice-cream-cone | pass | pass | pass | pass | 0.00246141 | 0.00618242 |  |
| tangent/inscribed-ball-common | pass | pass | pass | pass | 0.00343646 | 0.0042458 |  |
| tangent/inscribed-ball-union | pass | pass | pass | pass | 0.0035363 | 0.00499528 |  |
| tangent/knife-edge-dish | pass | pass | pass | pass | 0.00303174 | 0.00440073 |  |
| tangent/midsphere-common | pass | pass | pass | pass | 0.0156081 | 0.0328268 |  |
| tangent/paraboloid-tip-a-ten-thousandth-high | pass | pass | pass | wrong | 0.00532626 | 0.0102771 |  |
| tangent/paraboloid-tip-on-face | pass | pass | pass | pass | 0.0108324 | 0.0207364 |  |
| tangent/pole-cap-a-ten-thousandth-high | pass | pass | pass | wrong | 0.000878054 | 0.00363861 |  |
| tangent/small-box-widened-a-hundredth-cut | pass | pass | pass | missing | 0.00169451 | 0.0051781 |  |
| tangent/small-cone-widened-a-hundredth-cut | pass | pass | pass | missing | 0.00530745 | 0.00671665 |  |
| tangent/small-cube-raised-a-hundredth-common | pass | pass | pass | missing | 0.0013082 | 0.00534417 |  |
| tangent/small-cube-raised-a-hundredth-cut | pass | pass | pass | missing | 0.00167471 | 0.00531081 |  |
| tangent/small-cube-raised-a-hundredth-united | pass | pass | pass | missing | 0.00210484 | 0.00641371 |  |
| tangent/small-cube-turned-about-its-edge-common | pass | pass | pass | missing | 0.00174723 | 0.00616829 |  |
| tangent/small-cylinder-raised-a-hundredth-common | pass | pass | pass | missing | 0.00183666 | 0.00394967 |  |
| tangent/small-cylinder-raised-a-hundredth-cut | pass | pass | pass | missing | 0.00185606 | 0.00398337 |  |
| tangent/small-cylinder-raised-a-hundredth-united | pass | pass | pass | missing | 0.00118241 | 0.00436574 |  |
| tangent/small-cylinder-slid-a-fiftieth-common | pass | pass | pass | missing | 0.0111843 | 0.00914203 |  |
| tangent/small-cylinder-slid-a-fiftieth-cut | pass | pass | pass | missing | 0.0086296 | 0.00900702 |  |
| tangent/small-cylinder-slid-a-fiftieth-united | pass | pass | pass | missing | 0.0086587 | 0.00970587 |  |
| tangent/small-cylinder-widened-a-hundredth-cut | pass | pass | pass | missing | 0.00898078 | 0.00548826 |  |
| tangent/tangent-tee-common | pass | pass | pass | wrong | 0.0136967 | 0.0249197 |  |
| tangent/tangent-tee-union | pass | pass | pass | refused | 0.0173012 | 0.0261593 |  |
| tangent/thin-lens | pass | pass | pass | wrong | 0.00276607 | 0.00472665 |  |
| tangent/torus-in-drum | pass | pass | pass | pass | 0.0579396 | 0.0192131 |  |
| tangent/torus-through-a-square-slab | pass | pass | pass | pass | 0.0703833 | 0.0155461 |  |
| tangent/villarceau-half-torus | pass | pass | pass | wrong | 0.0144615 | 0.0331582 |  |
| tangent/viviani-common | pass | pass | pass | wrong | 0.0106012 | 0.0304648 |  |
| tangent/viviani-cut | pass | pass | pass | wrong | 0.0170374 | 0.0306036 |  |
| tangent/viviani-union | pass | pass | pass | wrong | 0.0112319 | 0.0322968 |  |
| tangent/wedge-a-millionth-steep | pass | pass | pass | wrong | 0.0010598 | 0.00502042 |  |
| thicken/cone-frustum | refused | refused | pass | missing | 0.0850066 | 0.00305223 | brep_thicken::face declined: Surface offset refinement cannot meet sampled tolerance; comp |
| thicken/half-pipe-inward | pass | pass | pass | missing | 0.0170969 | 0.00343346 |  |
| thicken/half-pipe-outward | pass | pass | pass | missing | 0.0176771 | 0.00346339 |  |
| thicken/hemisphere-both-sides | pass | pass | pass | missing | 0.249022 | 0.00318151 |  |
| thicken/hemisphere-to-its-center | refused | refused | wrong | missing | 0.0104597 | 0.00370866 | brep_thicken::face declined: BRep normal sweep reaches or crosses an analytic focal collap |
| thicken/parabolic-trough | pass | pass | pass | missing | 0.0993082 | 0.0040359 |  |
| thicken/plate-with-holes | pass | pass | pass | missing | 0.0260862 | 0.00410916 |  |
| thicken/rectangle | pass | pass | pass | missing | 0.0105253 | 0.00357339 |  |
| thicken/sphere-skin | refused | refused | pass | missing | 0.0236758 | 0.00280416 | brep_thicken::face declined: Face thickening requires an open face with a nondegenerate fr |
| thicken/spherical-cap | pass | pass | pass | missing | 0.23347 | 0.00269741 |  |
| thicken/torus-inner-half | pass | pass | pass | missing | 0.441992 | 0.00296444 |  |
| thicken/tube | pass | pass | pass | missing | 0.0164807 | 0.00290485 |  |
