# laika_cpp on brep-bench

Counts are pass / built / refused / wrong / crashed / timeout / missing. OCCT and SMLib from the board (board.json); ours from harness/run.py:
laika_cpp refuses a result bop marks with Report::failure, as-is writes it as the answer.

| cases | n | laika_cpp | laika_cpp as-is | OCCT | SMLib |
|---|---|---|---|---|---|
| all cases | 581 | 322 / 1 / 258 / 0 / 0 / 0 / 0 | 322 / 1 / 258 / 0 / 0 / 0 / 0 | 465 / 0 / 72 / 36 / 6 / 2 / 0 | 86 / 0 / 2 / 18 / 0 / 0 / 475 |
| boolean-tagged | 199 | 143 / 1 / 55 / 0 / 0 / 0 / 0 | 143 / 1 / 55 / 0 / 0 / 0 / 0 | 165 / 0 / 29 / 4 / 1 / 0 / 0 | 44 / 0 / 1 / 13 / 0 / 0 / 141 |
| boolean/ category | 34 | 34 / 0 / 0 / 0 / 0 / 0 / 0 | 34 / 0 / 0 / 0 / 0 / 0 / 0 | 34 / 0 / 0 / 0 / 0 / 0 / 0 | 28 / 0 / 0 / 1 / 0 / 0 / 5 |
| cases built | 414 | 322 / 1 / 91 / 0 / 0 / 0 / 0 | 322 / 1 / 91 / 0 / 0 / 0 / 0 | 362 / 0 / 24 / 25 / 1 / 2 / 0 | 85 / 0 / 2 / 17 / 0 / 0 / 310 |
| cases built, the first runner's | 228 | 214 / 1 / 13 / 0 / 0 / 0 / 0 | 214 / 1 / 13 / 0 / 0 / 0 / 0 | 205 / 0 / 10 / 11 / 1 / 1 / 0 | 78 / 0 / 1 / 17 / 0 / 0 / 132 |

## Wrong and crashed

| case | ours | as-is | OCCT | SMLib | volume (ours / expected) | area (ours / expected) | why | our s | OCCT s |
|---|---|---|---|---|---|---|---|---|---|

## Cases built

| case | ours | as-is | OCCT | SMLib | our s | OCCT s | why |
|---|---|---|---|---|---|---|---|
| boolean/boss-on-a-lobe-of-the-same-radius | pass | pass | pass | missing | 0.00525932 | 0.0126789 |  |
| boolean/box-minus-through-cylinder | pass | pass | pass | pass | 0.00167565 | 0.00504801 |  |
| boolean/boxes-common | pass | pass | pass | pass | 0.0014508 | 0.00555102 |  |
| boolean/boxes-cut | pass | pass | pass | pass | 0.00168568 | 0.00580142 |  |
| boolean/boxes-sharing-a-face | pass | pass | pass | pass | 0.00161558 | 0.0050542 |  |
| boolean/boxes-sharing-part-of-a-face | pass | pass | pass | pass | 0.00164291 | 0.00561552 |  |
| boolean/boxes-union | pass | pass | pass | pass | 0.00120173 | 0.00678749 |  |
| boolean/chain-of-three-balls | pass | pass | pass | missing | 0.00901924 | 0.014687 |  |
| boolean/chain-of-three-balls-halved | pass | pass | pass | missing | 0.0109895 | 0.0196206 |  |
| boolean/countersink-undercutting-a-counterbore | pass | pass | pass | missing | 0.0164951 | 0.020699 |  |
| boolean/cross-drilled-cube | pass | pass | pass | pass | 0.34075 | 0.27491 |  |
| boolean/drilled-plate | pass | pass | pass | pass | 0.0145198 | 0.0249563 |  |
| boolean/elbow-tighter-than-its-tube | pass | pass | pass | missing | 0.0282045 | 0.0324203 |  |
| boolean/golf-ball | pass | pass | pass | pass | 1.31761 | 1.02902 |  |
| boolean/half-cylinder-boss-tangent | pass | pass | pass | pass | 0.00426665 | 0.00711793 |  |
| boolean/half-torus | pass | pass | pass | pass | 0.00305684 | 0.00424222 |  |
| boolean/hemisphere | pass | pass | pass | pass | 0.000936428 | 0.00372374 |  |
| boolean/indexed-pattern | pass | pass | pass | pass | 0.0122257 | 0.0152912 |  |
| boolean/linked-tori | pass | pass | pass | pass | 0.047076 | 0.00710901 |  |
| boolean/napkin-ring | pass | pass | pass | pass | 0.00157014 | 0.00440614 |  |
| boolean/nested-shells | pass | pass | pass | wrong | 0.0109394 | 0.00547712 |  |
| boolean/offset-hole-sphere | pass | pass | pass | pass | 0.0093212 | 0.0232847 |  |
| boolean/reuleaux-tetrahedron | pass | pass | pass | pass | 0.0375805 | 0.0305482 |  |
| boolean/ring-of-balls | pass | pass | pass | pass | 0.0619682 | 0.0689591 |  |
| boolean/sphere-lens | pass | pass | pass | pass | 0.00419052 | 0.00847922 |  |
| boolean/sphere-pocket | pass | pass | pass | pass | 0.00121834 | 0.0047357 |  |
| boolean/spheres-union | pass | pass | pass | pass | 0.00737924 | 0.00936849 |  |
| boolean/steinmetz-common | pass | pass | pass | pass | 0.00577109 | 0.00823576 |  |
| boolean/steinmetz-union | pass | pass | pass | pass | 0.0035143 | 0.0092946 |  |
| boolean/stepped-shaft | pass | pass | pass | pass | 0.00336754 | 0.00409837 |  |
| boolean/tori-common | pass | pass | pass | pass | 0.0335224 | 0.01072 |  |
| boolean/tube | pass | pass | pass | pass | 0.00333697 | 0.00462837 |  |
| boolean/tube-flush-ends | pass | pass | pass | pass | 0.00429448 | 0.00441868 |  |
| boolean/unequal-lens-aslant | pass | pass | pass | pass | 0.0072193 | 0.0127654 |  |
| chamfer/ball-in-conical-seat-distance-1-angle-45 | pass | pass | pass | missing | 0.0298085 | 0.0123883 |  |
| chamfer/ball-in-conical-seat-distance-2-angle-30 | pass | pass | pass | missing | 0.0243729 | 0.0123592 |  |
| chamfer/ball-in-conical-seat-distance-3-angle-15 | pass | pass | pass | missing | 0.0244781 | 0.0126044 |  |
| chamfer/ball-on-plate-rim-distance-1-angle-50 | pass | pass | pass | missing | 0.0152717 | 0.00994395 |  |
| chamfer/ball-on-plate-rim-distance-2-angle-40 | pass | pass | pass | missing | 0.0125965 | 0.0101155 |  |
| chamfer/ball-on-plate-rim-distance-2-angle-45 | pass | pass | pass | missing | 0.0162663 | 0.0104607 |  |
| chamfer/ball-on-post-two-distances | pass | pass | pass | missing | 0.0109741 | 0.00852926 |  |
| chamfer/ball-segment-rim-chamfered-to-its-center | pass | pass | pass | missing | 0.0113475 | 0.00685233 |  |
| chamfer/ball-segment-rim-two-distances | pass | pass | pass | missing | 0.0104291 | 0.00834188 |  |
| chamfer/block-ridge | pass | pass | refused | pass | 0.00276448 | 0.00120783 |  |
| chamfer/bored-ball-rim-chamfered-through-its-bore | pass | pass | pass | missing | 0.00745089 | 0.00807815 |  |
| chamfer/bored-ball-rim-two-distances | pass | pass | pass | missing | 0.00786474 | 0.00887496 |  |
| chamfer/box-top-asymmetric | pass | pass | pass | pass | 0.00421604 | 0.00526386 |  |
| chamfer/capped-frustum-rim-distance-1-angle-45 | pass | pass | pass | missing | 0.0206482 | 0.0119 |  |
| chamfer/capped-frustum-rim-distance-1-angle-60 | pass | pass | pass | missing | 0.0112579 | 0.011999 |  |
| chamfer/capped-frustum-rim-distance-2-angle-45 | pass | pass | pass | missing | 0.0171128 | 0.0122978 |  |
| chamfer/cube-all-edges | pass | pass | pass | pass | 0.0207381 | 0.00955738 |  |
| chamfer/cube-all-edges-mitered | pass | pass | pass | pass | 0.0110108 | 0.0155859 |  |
| chamfer/cylinder-rim-to-point | pass | pass | pass | refused | 0.00508238 | 0.00328903 |  |
| chamfer/elliptic-cylinder-rim | pass | pass | pass | missing | 0.189519 | 0.0075775 |  |
| chamfer/elliptic-hole-rim | pass | pass | pass | missing | 0.214385 | 0.0351693 |  |
| chamfer/hemisphere-rim-chamfered-to-its-center | pass | pass | pass | missing | 0.0117451 | 0.00714717 |  |
| chamfer/hemisphere-rim-distance-1-angle-45 | pass | pass | pass | missing | 0.0126828 | 0.00735875 |  |
| chamfer/hemisphere-rim-distance-2-angle-45 | pass | pass | pass | missing | 0.00805426 | 0.00762259 |  |
| chamfer/hemisphere-rim-two-distances | pass | pass | pass | missing | 0.00977158 | 0.00839367 |  |
| chamfer/hole-through-post-at-plate-edge | pass | pass | pass | missing | 0.112663 | 0.0104712 |  |
| chamfer/l-block-inside-consumed | pass | pass | refused | pass | 0.00201197 | 0.00463667 |  |
| chamfer/lens-rim-two-distances | pass | pass | pass | missing | 0.0114351 | 0.00861459 |  |
| chamfer/narrow-sector-rim-distance-2-angle-45 | pass | pass | pass | missing | 0.0110794 | 0.00883114 |  |
| chamfer/octahedron-all-edges | pass | pass | refused | pass | 0.0243438 | 0.00939567 |  |
| chamfer/octahedron-all-edges-mitered | pass | pass | pass | pass | 0.0163254 | 0.0371036 |  |
| chamfer/spherical-sector-rim-distance-1-angle-45 | pass | pass | pass | missing | 0.0192674 | 0.008873 |  |
| chamfer/spherical-sector-rim-distance-2-angle-60 | pass | pass | pass | missing | 0.0163141 | 0.00883936 |  |
| chamfer/spherical-sector-rim-distance-3-angle-30 | pass | pass | pass | missing | 0.00858225 | 0.00876217 |  |
| chamfer/spherical-sector-rim-two-distances | pass | pass | pass | missing | 0.0123838 | 0.00936755 |  |
| chamfer/spline-boss-rim | pass | pass | pass | missing | 0.288169 | 0.00874903 |  |
| chamfer/variable-distance-edge | pass | pass | pass | missing | 0.0063778 | 0.0157021 |  |
| chamfer/variable-distance-semicircular-rim | pass | pass | refused | missing | 0.071142 | 2.969e-06 |  |
| chamfer/wide-sector-rim-distance-1-angle-45 | pass | pass | pass | missing | 0.00945205 | 0.00895516 |  |
| chamfer/wide-sector-rim-distance-2-angle-30 | pass | pass | pass | missing | 0.012334 | 0.00912165 |  |
| chamfer/wide-sector-rim-distance-3-angle-20 | pass | pass | pass | missing | 0.0151671 | 0.00886662 |  |
| draft/boss-on-plate | pass | pass | pass | missing | 0.00123359 | 0.00494992 |  |
| draft/box-about-its-middle | pass | pass | pass | missing | 0.000647089 | 0.00402845 |  |
| draft/box-cross-drilled | pass | pass | pass | missing | 0.00310225 | 0.00701644 |  |
| draft/box-four-sides | pass | pass | pass | missing | 0.0006697 | 0.00394484 |  |
| draft/box-one-side | pass | pass | pass | missing | 0.000641466 | 0.00349022 |  |
| draft/box-outward | pass | pass | pass | missing | 0.000655088 | 0.00397807 |  |
| draft/box-top-drafted-away | refused | refused | refused | missing | 0.000680749 | 0.0011588 | the constructor declined: A solid with faces replaced is not valid: 2 issues: LoopSelfInte |
| draft/cylinder-parted-both-ways | pass | pass | pass | missing | 0.00267153 | 0.00462477 |  |
| draft/hole-tapered | pass | pass | pass | missing | 0.00144736 | 0.00586473 |  |
| draft/l-block-sides | pass | pass | pass | missing | 0.00112914 | 0.00620016 |  |
| draft/l-block-sides-drafted-until-its-arms-close | refused | refused | pass | missing | 0.00110624 | 0.0330118 | the constructor declined: A solid with faces replaced is not valid: 2 issues: LoopSelfInte |
| draft/pocket-walls | pass | pass | pass | missing | 0.00132025 | 0.00767816 |  |
| draft/rounded-box-sides | pass | pass | pass | missing | 0.00247529 | 0.00874188 |  |
| draft/rounded-pocket-walls | pass | pass | pass | missing | 0.00564187 | 0.0148478 |  |
| draft/t-block-sides-drafted-until-its-bar-and-stem-close | refused | refused | pass | missing | 0.0017472 | 0.033912 | the constructor declined: A solid with faces replaced is not valid: 4 issues: LoopSelfInte |
| edit/block-top-moved-up | pass | pass | wrong | missing | 0.00961781 | 0.00756202 |  |
| edit/hole-widened | pass | pass | wrong | missing | 0.00958585 | 0.00738871 |  |
| edit/l-block-riser-moved | pass | pass | pass | missing | 0.00178468 | 0.00602365 |  |
| feature/hole-through-the-upper-arm | pass | pass | pass | missing | 0.00344725 | 0.00649487 |  |
| feature/pad-down-to-cylinder | pass | pass | pass | missing | 0.00832727 | 0.0084208 |  |
| feature/post-up-to-dome | pass | pass | pass | missing | 0.0139046 | 0.00971563 |  |
| feature/rib-revolved-to-a-stop | pass | pass | pass | missing | 0.0173121 | 0.0168359 |  |
| fillet/ball-and-post | pass | pass | pass | pass | 0.0299113 | 0.0100759 |  |
| fillet/bezier-dome-one-edge | refused | refused | wrong | pass | 0.104449 | 0.0477588 | the constructor declined: A rounded solid: a blend ends where its faces go on, and no othe |
| fillet/boss-s-curve | pass | pass | refused | pass | 0.0592374 | 0.00195699 |  |
| fillet/box-all-edges | pass | pass | pass | pass | 0.235529 | 0.0103737 |  |
| fillet/box-one-edge | pass | pass | pass | pass | 0.00421119 | 0.0041328 |  |
| fillet/conic-edge | pass | pass | pass | pass | 0.0131574 | 0.0199088 |  |
| fillet/cylinder-rim | pass | pass | pass | pass | 0.0248161 | 0.00356506 |  |
| fillet/cylinder-rim-to-dome | pass | pass | pass | pass | 0.00900004 | 0.00313302 |  |
| fillet/elliptic-boss-root | pass | pass | pass | missing | 0.39009 | 0.0246344 |  |
| fillet/elliptic-cylinder-rim | pass | pass | pass | missing | 0.379323 | 0.00943756 |  |
| fillet/elliptic-hole-rim | pass | pass | pass | missing | 0.423166 | 0.0368256 |  |
| fillet/elliptic-section-cylinder-rim | pass | pass | pass | missing | 0.0307709 | 0.00295742 |  |
| fillet/eye-across-a-bar | pass | pass | pass | missing | 0.0372326 | 0.0168242 |  |
| fillet/frame-rim-lobe-into-reverse-arc | pass | pass | pass | missing | 0.284413 | 0.0120868 |  |
| fillet/half-cylinder-every-edge-rounded | refused | refused | pass | missing | 0.00584695 | 0.00730635 | the constructor declined: Rounds that meet at a vertex are closed between planar faces |
| fillet/hole-waist | pass | pass | refused | pass | 0.0528495 | 0.00273299 |  |
| fillet/knife-edge | pass | pass | pass | missing | 0.00237384 | 0.00580839 |  |
| fillet/l-block-end-mixed-corner | pass | pass | pass | pass | 0.0566355 | 0.0197869 |  |
| fillet/l-block-inside-consumed | pass | pass | refused | pass | 0.0063722 | 0.00450165 |  |
| fillet/l-pocket-floor-round-as-tight-as-its-corners | pass | pass | pass | missing | 3.19296 | 0.0270322 |  |
| fillet/lobed-plate-rims | pass | pass | pass | missing | 0.8863 | 0.0173031 |  |
| fillet/nearly-flat-ridge | pass | pass | crashed | missing | 0.00353746 | 0.0944405 |  |
| fillet/notched-cube-inside-corner | pass | pass | pass | pass | 0.0372926 | 0.00915542 |  |
| fillet/nurbs-cylinder-rim | pass | pass | pass | pass | 0.417851 | 0.0237241 |  |
| fillet/octahedron-all-edges | pass | pass | pass | wrong | 0.416181 | 0.0163078 |  |
| fillet/parabolic-cylinder-rim | pass | pass | pass | missing | 0.0199368 | 0.00343648 |  |
| fillet/plate-full-round | pass | pass | refused | missing | 0.275843 | 0.00308031 |  |
| fillet/plate-rim-over-a-blended-lug | pass | pass | pass | missing | 0.353608 | 0.0211439 |  |
| fillet/pocket-floor-round-as-tight-as-its-corners | pass | pass | pass | missing | 1.55929 | 0.0141404 |  |
| fillet/rectangular-pyramid-all-edges | refused | refused | pass | wrong | 0.0256729 | 0.0138565 | the constructor declined: No ball of the radius touches every face at a rounded vertex |
| fillet/round-swallowing-a-tiny-face | refused | refused | refused | missing | 0.000731418 | 0.00722808 | the constructor declined: A blend runs off a face of its edge |
| fillet/rounded-block-top-rim | pass | pass | pass | pass | 0.173213 | 0.00874178 |  |
| fillet/slab-half-round | pass | pass | refused | pass | 0.00453793 | 0.00117749 |  |
| fillet/sliver-strip | pass | pass | pass | pass | 0.0075945 | 0.00476431 |  |
| fillet/spline-boss-rim | pass | pass | pass | missing | 0.474173 | 0.0107515 |  |
| fillet/square-boss-root-mixed-corners | pass | pass | pass | pass | 0.817044 | 0.0112314 |  |
| fillet/tee-of-two-cylinders | pass | pass | wrong | pass | 1.77455 | 0.0284055 |  |
| fillet/vane-on-a-spherical-crown | refused | refused | pass | missing | 0.0870698 | 0.0476105 | the constructor declined: A rounded solid: a blend ends where its faces go on, and no othe |
| fillet/variable-radius-concave-edge | pass | pass | wrong | missing | 0.0164411 | 0.0150129 |  |
| fillet/variable-radius-edge | pass | pass | wrong | pass | 0.1133 | 0.0133773 |  |
| fillet/variable-radius-obtuse-edge | pass | pass | wrong | missing | 0.0801601 | 0.0149832 |  |
| fillet/variable-radius-semicircular-rim | pass | pass | wrong | missing | 0.141216 | 0.0171058 |  |
| fillet/variable-radius-to-a-point | pass | pass | wrong | missing | 0.0729906 | 0.0108346 |  |
| geometry/ellipsoid | pass | pass | pass | missing | 0.00036681 | 0.00289956 |  |
| geometry/ellipsoid-half | pass | pass | pass | missing | 0.00559841 | 0.0289933 |  |
| geometry/elliptic-cylinder | pass | pass | pass | missing | 0.000654962 | 0.00269779 |  |
| geometry/elliptic-hole | pass | pass | pass | missing | 0.00961408 | 0.024317 |  |
| geometry/high-degree-bezier-dome | pass | pass | pass | missing | 0.0166851 | 0.0643561 |  |
| geometry/horn-torus | pass | pass | pass | missing | 0.000136899 | 0.00218242 |  |
| geometry/hyperboloid | pass | pass | pass | missing | 0.000592848 | 0.00286963 |  |
| geometry/hyperboloid-of-two-sheets | pass | pass | pass | missing | 0.000571168 | 0.00264688 |  |
| geometry/hyperboloid-ruled | pass | pass | pass | missing | 0.0012481 | 0.00342091 |  |
| geometry/lemon | pass | pass | pass | missing | 0.000531919 | 0.0024405 |  |
| geometry/nurbs-cone | pass | pass | pass | missing | 0.000893471 | 0.00928756 |  |
| geometry/nurbs-sphere | pass | pass | pass | missing | 0.00081514 | 0.00275357 |  |
| geometry/oblate-spheroid | pass | pass | pass | missing | 0.000351732 | 0.00250483 |  |
| geometry/paraboloid | pass | pass | pass | missing | 0.000520227 | 0.00271791 |  |
| geometry/periodic-bspline-prism | pass | pass | pass | missing | 0.00044419 | 0.0027053 |  |
| geometry/periodic-bspline-ring | pass | pass | pass | missing | 0.000510496 | 0.0030111 |  |
| geometry/saddle-drum | pass | pass | pass | missing | 0.0108119 | 0.033606 |  |
| geometry/saddle-drum-bored | pass | pass | pass | missing | 0.0220391 | 0.0542482 |  |
| geometry/spindle-torus | pass | pass | pass | missing | 0.000528534 | 0.00247857 |  |
| geometry/torus-nearly-horn | pass | pass | pass | missing | 8.5765e-05 | 0.00219451 |  |
| loft/slab-pinched-on-four-guides | pass | pass | pass | missing | 0.00531727 | 0.073687 |  |
| loft/square-spire-on-four-guides | pass | pass | pass | missing | 0.00441682 | 0.0780986 |  |
| loft/square-to-octagon | pass | pass | pass | missing | 0.00142289 | 0.00509416 |  |
| loft/square-to-round | pass | pass | pass | missing | 0.0037774 | 0.00622812 |  |
| loft/square-to-round-three-times-larger | pass | pass | pass | missing | 0.00404038 | 0.00632722 |  |
| nurbs/bezier-dome | pass | pass | pass | missing | 0.000360913 | 0.0237886 |  |
| nurbs/bspline-dome | pass | pass | pass | missing | 0.00036792 | 0.0389962 |  |
| nurbs/cuspidal-patch-sliced-through-its-cusp | pass | pass | pass | missing | 0.00698078 | 0.0214973 |  |
| nurbs/drilled-dome | pass | pass | pass | missing | 0.0126039 | 0.0396859 |  |
| nurbs/drum-in-a-nurbs-sleeve | pass | pass | pass | missing | 0.0630415 | 0.0384842 |  |
| nurbs/flat-bspline-slabs-united | pass | pass | pass | missing | 0.0778149 | 0.0365284 |  |
| nurbs/folded-patch-notched-at-its-rim | pass | pass | wrong | missing | 0.00920508 | 0.0198213 |  |
| nurbs/groin-vault | pass | pass | wrong | missing | 0.0182009 | 0.349754 |  |
| nurbs/lens-of-two-nurbs-balls | pass | pass | pass | missing | 0.0128533 | 0.0506965 |  |
| nurbs/patch-over-a-near-layer-pierced | pass | pass | pass | missing | 0.00685731 | 0.024921 |  |
| nurbs/pinched-patch-sliced-beside-its-pinch | pass | pass | pass | missing | 0.00532188 | 0.0286546 |  |
| nurbs/sliced-dome | pass | pass | pass | missing | 0.00526663 | 0.0459368 |  |
| nurbs/vault-tangent-plane | pass | pass | pass | missing | 0.00514476 | 0.0254365 |  |
| offset/ball-tipped-cone-shrunk-past-its-tip | refused | refused | pass | missing | 0.08284 | 0.00243069 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/ball-tipped-cone-shrunk-twice-its-tip | refused | refused | pass | missing | 0.0850445 | 0.00231194 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/barrel-shrunk | refused | refused | pass | missing | 0.0105802 | 0.00379237 | BRep::offset declined: Inward joins require distinct two-face edges without seams or poles |
| offset/blind-bored-block-grown-past-its-bore | refused | refused | refused | missing | 0.0041692 | 0.00477787 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/box-grown | pass | pass | pass | missing | 0.0804205 | 0.0088398 |  |
| offset/box-shrunk | pass | pass | pass | missing | 0.00415576 | 0.00606889 |  |
| offset/box-with-a-spheroidal-cavity-grown | refused | refused | refused | missing | 0.00420489 | 0.00306425 | BRep::offset declined: Native BRep offset requires shell selection for multiple solids or  |
| offset/box-with-a-spheroidal-cavity-shrunk | refused | refused | refused | missing | 0.00772974 | 0.00304009 | BRep::offset declined: Native BRep offset requires shell selection for multiple solids or  |
| offset/cone-grown | refused | refused | pass | missing | 0.0115863 | 0.00308874 | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| offset/cylinder-cut-at-thirty-degrees-grown | refused | refused | pass | missing | 0.141388 | 0.00788822 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/cylinder-grown | pass | pass | pass | missing | 0.0100124 | 0.00314747 |  |
| offset/drilled-plate-grown | refused | refused | pass | missing | 0.121274 | 0.0116303 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/drilled-plate-grown-by-its-hole | refused | refused | refused | missing | 0.00650181 | 0.00532219 | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| offset/drilled-plate-grown-past-its-hole | refused | refused | refused | missing | 0.00723339 | 0.00564582 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/dumbbell-split | refused | refused | pass | missing | 0.0744215 | 0.0233615 | BRep::offset declined: Inward arrangement has no single section-only region with the origi |
| offset/elliptic-cylinder-grown | refused | refused | pass | missing | 0.0723663 | 0.00692282 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/elliptic-cylinder-shrunk | refused | refused | pass | missing | 0.0748368 | 0.0281483 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/elliptic-cylinder-shrunk-past-its-curvature | refused | refused | timeout | missing | 0.00407178 | 0.0404206 | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| offset/flanged-drum-shrunk | refused | refused | pass | missing | 0.0139106 | 0.011152 | BRep::offset declined: Inward construction requires one outer wire per source face; inward |
| offset/flat-elliptic-cylinder-grown | refused | refused | pass | missing | 0.0727385 | 0.0084784 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| offset/grooved-drum-grown | refused | refused | wrong | missing | 0.128634 | 0.0132066 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/l-block-grown | refused | refused | pass | missing | 0.00681043 | 0.0135172 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/l-block-shrunk | pass | pass | pass | missing | 0.0452193 | 0.010091 |  |
| offset/napkin-ring-grown | refused | refused | pass | missing | 0.142249 | 0.00537895 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/nurbs-ball-grown | pass | pass | refused | missing | 0.00278323 | 0.00140168 |  |
| offset/oblate-spheroid-grown | refused | refused | wrong | missing | 0.0242278 | 0.00704186 | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| offset/plate-with-a-square-hole-grown | refused | refused | pass | missing | 0.00628434 | 0.0185585 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/plus-shaped-plate-grown | refused | refused | pass | missing | 0.0102354 | 0.0251785 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/plus-shaped-plate-shrunk | pass | pass | pass | missing | 0.109828 | 0.0208589 |  |
| offset/recessed-plate-grown-past-its-recess | refused | refused | pass | missing | 0.00628192 | 0.0213499 | BRep::offset declined: BRep offset proves a focal collapse in the original trimmed face |
| offset/slant-cut-cylinder-grown | refused | refused | pass | missing | 0.140534 | 0.00825333 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-a-half | refused | refused | pass | missing | 0.149267 | 0.00837964 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-four | refused | refused | pass | missing | 0.142699 | 0.00849262 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-one-and-a-half | refused | refused | pass | missing | 0.138682 | 0.00825734 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-by-two | refused | refused | pass | missing | 0.143033 | 0.00826372 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/slant-cut-cylinder-grown-past-its-ellipse-curvature | refused | refused | pass | missing | 0.143262 | 0.00837198 | BRep::offset declined: BRep offset join cannot meet sampled surface tolerance |
| offset/square-pocketed-block-grown | refused | refused | pass | missing | 0.00853092 | 0.0178592 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/star-prism-grown | refused | refused | pass | missing | 0.0106966 | 0.0281707 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/tetrahedron-grown | pass | pass | pass | missing | 0.0438964 | 0.00756409 |  |
| offset/torus-grown-past-its-hole | refused | refused | wrong | missing | 0.00142392 | 0.00258067 | BRep::offset declined: BRep torus offset collapses or self-intersects |
| offset/torus-grown-to-its-hole | refused | refused | pass | missing | 0.00144052 | 0.0025619 | BRep::offset declined: BRep torus offset collapses or self-intersects |
| offset/torus-shrunk | pass | pass | pass | missing | 0.00237524 | 0.00283378 |  |
| offset/u-shaped-plate-grown | refused | refused | pass | missing | 0.00783056 | 0.017356 | BRep::offset declined: BRep offset concave, tangent-transition or mixed sharp joins requir |
| offset/wide-hole-plate-grown-by-its-hole | refused | refused | refused | missing | 0.0076694 | 0.0560364 | BRep::offset declined: BRep offset reaches or crosses a focal collapse; topology reconstru |
| parts/flange | pass | pass | pass | missing | 0.0178843 | 0.0193339 |  |
| parts/pin-lug | pass | pass | pass | missing | 0.00162741 | 0.00512311 |  |
| parts/pocketed-tray | pass | pass | pass | missing | 0.0189705 | 0.0183391 |  |
| parts/shelf-bracket | pass | pass | pass | missing | 0.000734336 | 0.00402817 |  |
| parts/star-handle | pass | pass | pass | missing | 0.00477903 | 0.00798644 |  |
| parts/turned-shaft | pass | pass | pass | missing | 0.000478197 | 0.00330193 |  |
| parts/v-belt-pulley | pass | pass | pass | missing | 0.00623076 | 0.00725695 |  |
| primitives/box | pass | pass | pass | pass | 0.000244159 | 0.00277618 |  |
| primitives/cone-frustum | pass | pass | pass | pass | 0.000213199 | 0.00238028 |  |
| primitives/cylinder | pass | pass | pass | pass | 0.000195157 | 0.00242932 |  |
| primitives/extruded-l | pass | pass | pass | pass | 0.0011327 | 0.00344014 |  |
| primitives/revolved-sector | pass | pass | pass | pass | 0.00037884 | 0.00338484 |  |
| primitives/revolved-washer | pass | pass | pass | pass | 0.00045415 | 0.00297447 |  |
| primitives/sphere | pass | pass | pass | pass | 0.000111486 | 0.00216132 |  |
| primitives/torus | pass | pass | pass | pass | 0.000124433 | 0.00218764 |  |
| scale/ball-screwed-round-a-tight-helix-ten-times-larger | refused | refused | refused | missing | 0.000172959 | 2.147e-06 | the constructor declined: A ball screwed along a helix tighter than itself folds |
| scale/balls-united-a-million-from-the-origin | pass | pass | pass | missing | 0.010818 | 0.0103857 |  |
| scale/balls-united-tens-of-metres-across | pass | pass | pass | missing | 0.0160267 | 0.0133085 |  |
| scale/box-screwed-inside-a-rod-a-hundred-times-larger | refused | refused | pass | missing | 15.989 | 14.3255 | the constructor declined: What a face sweeps could not be united with the solid: result is |
| scale/cylinders-crossed-a-million-from-the-origin | pass | pass | pass | missing | 0.00744738 | 0.0100678 |  |
| scale/micro-cylinder-rim-rounded-unequally | pass | pass | pass | missing | 0.0316005 | 0.00296859 |  |
| scale/micron-balls-united | pass | pass | pass | missing | 0.00554617 | 0.00709811 |  |
| scale/micron-cylinders-crossed | pass | pass | pass | missing | 0.00259615 | 0.00644525 |  |
| scale/villarceau-half-torus-ten-thousand-times-larger | pass | pass | pass | missing | 0.0182265 | 0.0785281 |  |
| scale/viviani-common-a-thousand-times-larger | pass | pass | pass | missing | 0.0150128 | 0.0562642 |  |
| scale/viviani-cut-a-thousand-times-larger | pass | pass | pass | missing | 0.0154677 | 0.0571421 |  |
| scale/viviani-union-a-thousand-times-larger | pass | pass | pass | missing | 0.0150148 | 0.0585783 |  |
| shell/ball-tipped-cone-hollowed-past-its-tip | refused | refused | pass | missing | 0.091786 | 0.008915 | BRep::offset declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/ball-tipped-cone-shelled-open-past-its-tip | refused | refused | pass | missing | 0.0991459 | 0.00962604 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/bored-frustum-sealed-below-its-opening | refused | refused | pass | missing | 0.0138653 | 0.011158 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/bored-frustum-sealed-below-its-opening-at-three-point-one-times-the-size | refused | refused | pass | missing | 0.0144598 | 0.0118375 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/box-five-faces-open | refused | refused | pass | missing | 0.00416589 | 0.00423516 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/box-hairline-cavity | pass | pass | pass | missing | 0.0405983 | 0.0064195 |  |
| shell/box-hollowed | pass | pass | pass | missing | 0.0085524 | 0.00690093 |  |
| shell/box-open-top | pass | pass | pass | missing | 0.0378721 | 0.00645309 |  |
| shell/box-open-top-and-bottom | pass | pass | pass | missing | 0.042526 | 0.00626877 |  |
| shell/box-open-top-and-front | refused | refused | pass | missing | 0.00217572 | 0.00616426 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/box-open-top-outward | refused | refused | pass | missing | 0.00164388 | 0.00843791 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/box-open-top-outward-sharp | refused | refused | pass | missing | 0.00303787 | 0.00580717 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/box-paper-thin | pass | pass | pass | missing | 0.0432834 | 0.00649922 |  |
| shell/box-walls-meeting | refused | refused | wrong | missing | 0.0173759 | 0.00642162 | BRep::hollow declined: Inward section collapses between triple vertices; inward stage sync |
| shell/capsule-open-at-its-dome | refused | refused | pass | missing | 0.0130218 | 0.00627213 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/capsule-open-base | refused | refused | pass | missing | 0.0207075 | 0.00533401 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/cone-open-base | refused | refused | pass | missing | 0.0282444 | 0.00431918 | BRep::hollow declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/cylinder-open-top | refused | refused | pass | missing | 0.00532807 | 0.0040167 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/cylinder-side-open | refused | refused | refused | missing | 0.00249085 | 0.000486047 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/drilled-block-open-at-its-bore | refused | refused | pass | missing | 0.0162507 | 0.00976167 | BRep::hollow declined: Native hollowing adjacent openings require a combined rim arrangeme |
| shell/drilled-block-open-top | refused | refused | pass | missing | 0.0124646 | 0.00958058 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/dumbbell-neck-filled | refused | refused | pass | missing | 0.109066 | 0.0200789 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/frustum-open-at-both-ends-closing-below-its-top | refused | refused | refused | missing | 0.087523 | 0.00241654 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/frustum-sealed-below-its-opening | refused | refused | wrong | missing | 0.0844994 | 0.0037969 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/frustum-too-thick-to-hollow | refused | refused | pass | missing | 0.087422 | 0.00326206 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/half-torus-open-ends | refused | refused | pass | missing | 0.0341961 | 0.00505052 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/hemisphere-open | refused | refused | pass | missing | 0.0111161 | 0.00432928 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/hemisphere-shelled-outward-open-at-its-dome | refused | refused | pass | missing | 0.00640606 | 0.00509582 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hemisphere-shelled-outward-open-at-its-dome-by-a-half | refused | refused | pass | missing | 0.00765971 | 0.00475416 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hemisphere-shelled-outward-open-at-its-dome-by-two | refused | refused | pass | missing | 0.00875328 | 0.00481845 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/hole-skin-merging-wall | refused | refused | pass | missing | 0.0124562 | 0.0106303 | BRep::hollow declined: Native hollow openings currently require one outer wire |
| shell/l-block-open-at-its-step-outward-sharp | refused | refused | wrong | missing | 0.00524332 | 0.00843496 | BRep::hollow declined: Native hollowing outward arc joins at openings are not implemented |
| shell/l-block-open-at-its-step-sharp | refused | refused | wrong | missing | 0.039444 | 0.00802488 | BRep::hollow declined: Inward arrangement has no single section-only region with the origi |
| shell/l-block-open-top | refused | refused | pass | missing | 0.0384187 | 0.0101283 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/l-block-open-top-sharp | refused | refused | pass | missing | 0.0391813 | 0.0106851 | BRep::hollow declined: Inward adjacent faces require exactly one transverse section branch |
| shell/oblate-spheroid-hollowed | refused | refused | wrong | missing | 0.0260597 | 0.00898666 | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/prolate-spheroid-hollowed | refused | refused | wrong | missing | 0.0323893 | 0.0091136 | BRep::offset declined: Surface offset has an undefined normal; a unique pole limit is requ |
| shell/sphere-hollowed | pass | pass | pass | missing | 0.0127022 | 0.00235361 |  |
| shell/sphere-open-at-a-cap | refused | refused | pass | missing | 0.0164445 | 0.00443512 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/sphere-opening-sealed | refused | refused | wrong | missing | 0.0163678 | 0.00433548 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/sphere-pinhole-opening | refused | refused | pass | missing | 0.0167769 | 0.00487106 | BRep::hollow declined: Inward joins require distinct two-face edges without seams or poles |
| shell/tall-frustum-sealed-below-its-opening | refused | refused | wrong | missing | 0.0969897 | 0.00376793 | BRep::hollow declined: Surface offset refinement cannot meet sampled tolerance; completed= |
| shell/torus-hollowed | pass | pass | pass | missing | 0.0834866 | 0.00288288 |  |
| singular/ball-cut-aslant-through-a-pole | pass | pass | pass | missing | 0.00145331 | 0.00568872 |  |
| singular/ball-dimpled-a-hair-from-its-cutters-pole | pass | pass | pass | missing | 0.00715192 | 0.0122496 |  |
| singular/ball-halved-through-its-poles | pass | pass | pass | missing | 0.00161844 | 0.00414593 |  |
| singular/balls-meeting-through-a-pole | pass | pass | pass | missing | 0.00393638 | 0.00761864 |  |
| singular/cone-cut-aslant-through-its-apex | pass | pass | pass | missing | 0.00281173 | 0.00406489 |  |
| singular/cone-halved-through-its-apex | pass | pass | pass | missing | 0.00217091 | 0.00435027 |  |
| singular/cylinder-hoof | pass | pass | pass | missing | 0.00241379 | 0.0062026 |  |
| singular/napkin-ring-poles-near-its-rims | pass | pass | pass | missing | 0.0090192 | 0.014065 |  |
| singular/napkin-ring-poles-on-its-rims | pass | pass | pass | missing | 0.00215152 | 0.0069625 |  |
| singular/saddle-drum-cut-level-through-its-saddle | pass | pass | pass | missing | 0.0207527 | 0.0462627 |  |
| singular/sectors-sharing-an-apex | pass | pass | pass | missing | 0.0135589 | 0.0312428 |  |
| singular/sectors-sharing-an-apex-ten-times-larger | pass | pass | wrong | missing | 0.0144313 | 0.0300466 |  |
| spline/peanut-prism | pass | pass | pass | missing | 0.000594242 | 0.00280768 |  |
| spline/pipe-on-planar-cubic | pass | pass | pass | missing | 0.02663 | 0.00426112 |  |
| spline/pipe-on-twisted-cubic | pass | pass | pass | missing | 0.0244225 | 0.00464486 |  |
| spline/rational-cap | pass | pass | pass | missing | 0.000391062 | 0.00282663 |  |
| spline/rational-spheroid | pass | pass | pass | missing | 0.000467296 | 0.00287058 |  |
| spline/revolved-cubic-dome | pass | pass | pass | missing | 0.000556713 | 0.00281134 |  |
| spline/square-on-planar-cubic | pass | pass | pass | missing | 0.0116657 | 0.00481553 |  |
| sweep/circle-along-a-nearly-full-arc | pass | pass | pass | missing | 0.000910328 | 0.0031001 |  |
| sweep/circle-along-arc | pass | pass | pass | pass | 0.00089069 | 0.00306378 |  |
| sweep/duct-elbow | pass | pass | pass | pass | 0.00100653 | 0.00420713 |  |
| sweep/helical-pipe | pass | pass | pass | wrong | 0.0731884 | 0.00820942 |  |
| sweep/helical-pipe-forty-turns | pass | pass | timeout | missing | 0.933792 | 0.243249 |  |
| sweep/helical-pipe-round-ends | pass | pass | pass | wrong | 0.0711754 | 0.160461 |  |
| sweep/hollow-reducer | pass | pass | pass | pass | 0.00274236 | 0.0330274 |  |
| sweep/mitered-elbow | pass | pass | pass | pass | 0.00155799 | 0.00561627 |  |
| sweep/mitered-picture-frame | pass | pass | pass | pass | 0.0043649 | 0.0160842 |  |
| sweep/mitered-pipe-on-cube-edges | pass | pass | pass | pass | 0.0026013 | 0.0139837 |  |
| sweep/square-along-a-nearly-full-arc | pass | pass | pass | missing | 0.000638468 | 0.00410554 |  |
| sweep/twisted-duct | pass | pass | pass | pass | 0.00173199 | 0.00396642 |  |
| swept/ball-end-mill-screwed-across-ring-sector | pass | pass | pass | missing | 0.966132 | 0.409897 |  |
| swept/ball-screwed-round-a-tight-helix | refused | refused | refused | missing | 0.000188278 | 2.817e-06 | the constructor declined: A ball screwed along a helix tighter than itself folds |
| swept/ball-screwed-round-a-tight-helix-on-a-tilted-axis | refused | refused | refused | missing | 0.000180503 | 2.741e-06 | the constructor declined: A ball screwed along a helix tighter than itself folds |
| swept/ball-swung-across-its-own-center-line | refused | refused | pass | missing | 0.0766428 | 0.0658313 | the constructor declined: What a face sweeps could not be united with the solid: a piece c |
| swept/ball-swung-groove | pass | pass | pass | missing | 0.0211098 | 0.021258 |  |
| swept/ball-thread-groove | pass | pass | pass | missing | 0.316745 | 0.578424 |  |
| swept/bar-plunged-aslant-into-plate | pass | pass | pass | missing | 0.00564606 | 0.0249119 |  |
| swept/bar-turned-facing-the-axis | pass | pass | pass | missing | 0.483748 | 0.218219 |  |
| swept/box-screwed-inside-a-rod | pass | pass | pass | missing | 2.25502 | 10.5529 |  |
| swept/box-screwed-inside-a-tilted-rod | pass | pass | pass | missing | 7.42673 | 10.5604 |  |
| swept/box-slid-along-its-face | pass | pass | pass | missing | 0.00221696 | 0.0116741 |  |
| swept/box-slid-aslant | pass | pass | pass | missing | 0.00382879 | 0.015544 |  |
| swept/coin-turned-about-a-line-through-its-rim | refused | refused | pass | missing | 0.00177121 | 0.198311 | the constructor declined: A face of the solid leads its motion in part, along a contact th |
| swept/core-drill-pushed-aslant-through-plate | pass | pass | pass | missing | 0.0392683 | 0.0151676 |  |
| swept/drill-pushed-through-plate | pass | pass | pass | missing | 0.00735803 | 0.00854244 |  |
| swept/drum-plunged-aslant-into-plate | pass | pass | pass | missing | 0.272929 | 0.134904 |  |
| swept/drum-pushed-through-plate | pass | pass | pass | missing | 0.030445 | 0.0192043 |  |
| swept/drum-screwed-across-ring-sector | built | built | pass | missing | 0.661633 | 2.07208 |  |
| swept/drum-swung-partway-into-ring-sector | pass | pass | pass | missing | 0.0208837 | 0.016247 |  |
| swept/end-mill-slid-across-block | pass | pass | pass | missing | 0.0213283 | 0.0183667 |  |
| swept/end-mill-turned-about-a-line-through-its-end | pass | pass | pass | missing | 0.0229561 | 0.0195106 |  |
| swept/fine-thread-with-sharp-crests | pass | pass | pass | missing | 18.2973 | 12.3182 |  |
| swept/frustum-screwed-across-ring-sector | pass | pass | pass | missing | 1.0298 | 0.451115 |  |
| swept/rod-spun-about-a-line-through-it | refused | refused | refused | missing | 0.0114205 | 0.209732 | the constructor declined: A face of the solid still leads its motion in part after it is c |
| swept/rounded-block-slid-aslant | pass | pass | wrong | missing | 0.1662 | 0.0224732 |  |
| swept/short-bar-screwed-through-rod | refused | refused | pass | missing | 1.45078 | 2.0851 | the constructor declined: What a face sweeps could not be united with the solid: result is |
| swept/square-bar-on-its-edge-swung | pass | pass | pass | missing | 0.00769352 | 0.0245246 |  |
| swept/square-bar-screwed-partway-up-rod | pass | pass | pass | missing | 2.56821 | 0.592686 |  |
| swept/square-bar-screwed-through-rod | pass | pass | pass | missing | 3.32911 | 1.31124 |  |
| swept/tetrahedron-screwed | pass | pass | pass | missing | 0.545016 | 2.23203 |  |
| swept/tilted-box-pushed-aslant-through-plate | pass | pass | pass | missing | 0.00563919 | 0.020171 |  |
| swept/v-bit-engraving-stopped | pass | pass | pass | missing | 0.0171368 | 0.0220625 |  |
| swept/v-wheel-slid-across-block | pass | pass | pass | missing | 0.0534507 | 0.0180901 |  |
| tangent/ball-in-a-paraboloid-cup | pass | pass | pass | pass | 0.798776 | 0.0221898 |  |
| tangent/ball-in-band | pass | pass | pass | pass | 0.00347052 | 0.0055734 |  |
| tangent/bore-a-micron-from-the-wall | pass | pass | pass | wrong | 0.00250194 | 0.00458295 |  |
| tangent/coaxial-overlap | pass | pass | pass | pass | 0.00188627 | 0.00488888 |  |
| tangent/cone-hollowed-to-a-thousandth-wall | pass | pass | pass | missing | 0.00419968 | 0.0237213 |  |
| tangent/cone-tip-on-face | pass | pass | pass | pass | 0.00162073 | 0.00512563 |  |
| tangent/cube-turned-a-hair | pass | pass | pass | pass | 0.0040569 | 0.0114606 |  |
| tangent/cylinder-bored-to-a-ten-thousandth-wall | pass | pass | pass | missing | 0.00455369 | 0.0202371 |  |
| tangent/cylinder-bored-to-a-thirty-thousandth-wall | pass | pass | pass | missing | 0.00678053 | 0.0146716 |  |
| tangent/cylinder-bored-to-a-thousandth-wall | pass | pass | pass | missing | 0.00446723 | 0.0401356 |  |
| tangent/cylinder-inscribed-through-a-cube | pass | pass | pass | pass | 0.00569103 | 0.0096101 |  |
| tangent/grazing-cylinders | pass | pass | pass | wrong | 0.00401686 | 0.0101461 |  |
| tangent/hairline-slot | pass | pass | pass | wrong | 0.00149383 | 0.00678465 |  |
| tangent/half-balls-overlapping | pass | pass | pass | pass | 0.00409641 | 0.00720539 |  |
| tangent/half-tori-overlapping | pass | pass | pass | pass | 0.0189316 | 0.0139901 |  |
| tangent/ice-cream-cone | pass | pass | pass | pass | 0.00251107 | 0.00618242 |  |
| tangent/inscribed-ball-common | pass | pass | pass | pass | 0.00336048 | 0.0042458 |  |
| tangent/inscribed-ball-union | pass | pass | pass | pass | 0.00356003 | 0.00499528 |  |
| tangent/knife-edge-dish | pass | pass | pass | pass | 0.00177304 | 0.00440073 |  |
| tangent/midsphere-common | pass | pass | pass | pass | 0.0159441 | 0.0328268 |  |
| tangent/paraboloid-tip-a-ten-thousandth-high | pass | pass | pass | wrong | 0.00613532 | 0.0102771 |  |
| tangent/paraboloid-tip-on-face | pass | pass | pass | pass | 0.0105378 | 0.0207364 |  |
| tangent/pole-cap-a-ten-thousandth-high | pass | pass | pass | wrong | 0.000916946 | 0.00363861 |  |
| tangent/small-box-widened-a-hundredth-cut | pass | pass | pass | missing | 0.00170162 | 0.0051781 |  |
| tangent/small-cone-widened-a-hundredth-cut | pass | pass | pass | missing | 0.00513051 | 0.00671665 |  |
| tangent/small-cube-raised-a-hundredth-common | pass | pass | pass | missing | 0.00126947 | 0.00534417 |  |
| tangent/small-cube-raised-a-hundredth-cut | pass | pass | pass | missing | 0.00108482 | 0.00531081 |  |
| tangent/small-cube-raised-a-hundredth-united | pass | pass | pass | missing | 0.00200733 | 0.00641371 |  |
| tangent/small-cube-turned-about-its-edge-common | pass | pass | pass | missing | 0.00126487 | 0.00616829 |  |
| tangent/small-cylinder-raised-a-hundredth-common | pass | pass | pass | missing | 0.00178712 | 0.00394967 |  |
| tangent/small-cylinder-raised-a-hundredth-cut | pass | pass | pass | missing | 0.00185104 | 0.00398337 |  |
| tangent/small-cylinder-raised-a-hundredth-united | pass | pass | pass | missing | 0.0020182 | 0.00436574 |  |
| tangent/small-cylinder-slid-a-fiftieth-common | pass | pass | pass | missing | 0.0064887 | 0.00914203 |  |
| tangent/small-cylinder-slid-a-fiftieth-cut | pass | pass | pass | missing | 0.00712797 | 0.00900702 |  |
| tangent/small-cylinder-slid-a-fiftieth-united | pass | pass | pass | missing | 0.00869307 | 0.00970587 |  |
| tangent/small-cylinder-widened-a-hundredth-cut | pass | pass | pass | missing | 0.00552628 | 0.00548826 |  |
| tangent/tangent-tee-common | pass | pass | pass | wrong | 0.0134278 | 0.0249197 |  |
| tangent/tangent-tee-union | pass | pass | pass | refused | 0.012102 | 0.0261593 |  |
| tangent/thin-lens | pass | pass | pass | wrong | 0.00393043 | 0.00472665 |  |
| tangent/torus-in-drum | pass | pass | pass | pass | 0.0463622 | 0.0192131 |  |
| tangent/torus-through-a-square-slab | pass | pass | pass | pass | 0.0685138 | 0.0155461 |  |
| tangent/villarceau-half-torus | pass | pass | pass | wrong | 0.014535 | 0.0331582 |  |
| tangent/viviani-common | pass | pass | pass | wrong | 0.0128159 | 0.0304648 |  |
| tangent/viviani-cut | pass | pass | pass | wrong | 0.0131678 | 0.0306036 |  |
| tangent/viviani-union | pass | pass | pass | wrong | 0.0106637 | 0.0322968 |  |
| tangent/wedge-a-millionth-steep | pass | pass | pass | wrong | 0.00106476 | 0.00502042 |  |
| thicken/cone-frustum | refused | refused | pass | missing | 0.0737628 | 0.00305223 | brep_thicken::face declined: Surface offset refinement cannot meet sampled tolerance; comp |
| thicken/half-pipe-inward | pass | pass | pass | missing | 0.022243 | 0.00343346 |  |
| thicken/half-pipe-outward | pass | pass | pass | missing | 0.0143183 | 0.00346339 |  |
| thicken/hemisphere-both-sides | pass | pass | pass | missing | 0.221427 | 0.00318151 |  |
| thicken/hemisphere-to-its-center | refused | refused | wrong | missing | 0.00685719 | 0.00370866 | brep_thicken::face declined: BRep normal sweep reaches or crosses an analytic focal collap |
| thicken/parabolic-trough | pass | pass | pass | missing | 0.0993221 | 0.0040359 |  |
| thicken/plate-with-holes | pass | pass | pass | missing | 0.0227701 | 0.00410916 |  |
| thicken/rectangle | pass | pass | pass | missing | 0.00713058 | 0.00357339 |  |
| thicken/sphere-skin | refused | refused | pass | missing | 0.00191924 | 0.00280416 | brep_thicken::face declined: Face thickening requires an open face with a nondegenerate fr |
| thicken/spherical-cap | pass | pass | pass | missing | 0.217848 | 0.00269741 |  |
| thicken/torus-inner-half | pass | pass | pass | missing | 0.422196 | 0.00296444 |  |
| thicken/tube | pass | pass | pass | missing | 0.0106544 | 0.00290485 |  |
