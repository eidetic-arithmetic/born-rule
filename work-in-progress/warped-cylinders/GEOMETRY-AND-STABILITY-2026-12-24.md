# General graph and quantitative geometry source/check receipt — 24 December 2026

Exact source snapshot `6bc08e0ca611f21a192b65c35b4c29328e2b9994`, directory `research/warped-cylinders/`. The five new manuscript commits are `3740686c40362c6d7c9175e5c6e338ae3e1d4299`, `d0a6b74196d1b9f87cfc090d92348a927019da0e`, `ebb7988d4caabcfb57dc14ca1d78691f2ef1f115`, `a8c3b526e914c80c1fe232fcb21c48cc3abb82a9`, and `8bb1ee2bcc6b6ad96892617f5a436897f734fe66`. No private organizing or operational documents are included.

| File | Git blob SHA | SHA-256 |
|---|---|---|
| all-radial-graphs.pdf | `f4ccb1fdf1df9c2fcfc8f5ad608638a20fcb35a7` | `6d403b58fc454ed2f5d84508588708f0de8dae4bbcb9cf77b10ce1cc199ee948` |
| all-radial-graphs.tex | `5efa29152c31c0db5e7a2f5573e70139df99f2e4` | `3e8cad7a724d0fc6066534ecefcc2d3149c34ae344969ef33a856db118f2cba0` |
| a-spacelike-graph.pdf | `226f8279ac56e9a1e35e01378135fbb31697c1a0` | `2558a62ba2bbdcc794d17f930d75720d1341d7738f7740580357bac922c57ca2` |
| a-spacelike-graph.tex | `49815eeb5fcf094c3f8e1000cfcf31afb5d96556` | `0b6e3b5f0c1daa9cc232b31017cfd624a66249add099a14df1e14faa7abd4834` |
| the-thinnest-strip.pdf | `ee57852f9d3e1fa2423ae0cb6f9b8a45df1bec49` | `5168128b62002ead25c9aca9512ce494ca11da12723ebc903a7ecb22ffb5daca` |
| the-thinnest-strip.tex | `c9423e2d49af6b82c05469f94b8a3844694edec8` | `427634c0b99015637196e315a7d4c89f105cf12cdd530d05cdfae0d81e4aae61` |
| two-points.pdf | `021bfc536ee7b51644251b603d828a965d3bf622` | `831ee607d9d23c28d01085886be90ca8c4f7b48623d8d3c64883b717d00c44e2` |
| two-points.tex | `996a4d7d8979c3efeef317e0afcd90938a27d60b` | `fd6e509408d255f2747f924e9d5073326f240cb2c51236066687c7172f17008c` |
| the-second-logarithm.pdf | `564e44447680ee79cb7402386b543611cb2f4684` | `13c30d89c74b3f568436d50a31417a7719f4ca2950d64270a0ded9508c9e1222` |
| the-second-logarithm.tex | `dda04621aec65af0105474a0aad3799e9cf03394` | `60b412313a05c5390bfb3477203e48387bf274b7a07dcf98ed501cce2913b168` |
| model_check.py | `4692f965dee0194f0b9013f01526c9141e1a2e79` | `fccfb2e8b41f44f394ffda33bf9d427681ec84038619e08a1f33e57a2847794a` |
| spacelike_check.py | `9f2149fc92a796a25f05c5c135fc05b577a4259f` | `7743b1cdc42c9fbdf9a229f7495ed2583f7d471d92b1395d1f0ecbee2d128bd3` |
| strip_check.py | `d5697cedba65d0e3012e9b2d45c6169aeb3da240` | `786a85d66736859713cd64615859547de1245e4999762fb5b4179e493995accd` |
| peak_check.py | `c5642526543c8bac1d320ecd05ff46cbf0d6090b` | `728648807bd13e7b4787b53d88b86704d1431b49d66fb27a187003148fd9b66b` |
| green_check.py | `24ea490fb0f83cc8f90513429d30b0e2855926d9` | `62422e53f2ebeeb6ff712118d8dd3c99616a93c2abff82a30ca01a363d551d7c` |

The five written arguments were read, including the general-wall adjoint and common-volume pairing, weak spacelike rearrangement and simultaneous slope choice, signed hull and common angular-time bounds, frame centering and local point-capacity lower bound, and nonlinear collision control with the reduced Green field. The predecessor theorem scopes and relevant point-charge citation were checked. This release does not claim full adversarial written-proof, external originality, or Lean verification.

Fresh replay with Python 3.12, NumPy 2.3.5, SciPy 1.17.0; BLAS and OMP one thread, warnings treated as errors. Imported dependencies (`cap_check.py`, `quarter_turn.py`, and `peak_check.py`) were exact pinned versions. Each script exited 0. The experiments use floating-point calculations, not rigorous interval proof.

## model_check.py

```text
pairs 1608 minimum ratio 1.0000664627681566
N zeros 72 max K at zero -0.004060971622646139
derivatives 176 [4.93693689e-06 2.24773318e-09 4.41467160e-07 1.14375261e-09
 3.99611507e-08 3.72764999e-11]
```

## spacelike_check.py

```text
model 60 errors [np.float64(1.8962609260597674e-13), 1.03674102566907e-13]
corner 120 min deficit 8.47469570997017e-06
max flux discrepancy 9.116977526642313e-14
```

## strip_check.py

```text
boosts 90 max absolute area and length errors [1.0658141036401503e-14, 6.217248937900877e-15]
derivatives 30 max scaled error 1.6075551523668748e-09
arc prices 570 min scaled gap -2.1621973773388353e-15
```

## peak_check.py

```text
2 0 antipodal [0.708651, 0.8408932, 0.9197419, 0.9600687]
2 1 antipodal [0.664574, 0.8225526, 0.9122862, 0.9569428]
2 0 mixed [1.3229597, 1.1244046, 1.0490802, 1.0203604]
3 0 antipodal [1.0000992, 1.000001, 1.0, 1.0]
3 1 antipodal [1.0000042, 1.0, 1.0, 1.0]
3 0 mixed [1.0698346, 1.0068263, 1.0002153, 1.0000002]
4 0 antipodal [0.9999998, 1.0, 1.0, 1.0]
4 1 antipodal [0.9998553, 0.9999986, 1.0, 1.0]
4 0 mixed [1.0825035, 1.0080247, 1.000253, 1.0000003]
6 0 antipodal [1.0, 1.0, 1.0, 1.0]
6 1 antipodal [0.9997475, 0.9999975, 1.0, 1.0]
6 0 mixed [1.1261535, 1.0120602, 1.0003795, 1.0000004]
maximum change on doubling order 1.3128387266192476e-12
```

## green_check.py

```text
0 4 [ 1.38629388e+00  8.86295430e-01  1.79329578e+00  1.41234503e+00
 -1.00000000e-08]
0 8 [1.38629436 0.88629436 1.62178383 1.3995873  0.        ]
0 16 [1.38629436 0.88629436 1.52052302 1.3930098  0.        ]
0 32 [1.38629436 0.88629436 1.46192581 1.38966959 0.        ]
0 64 [1.38629436 0.88629436 1.42849321 1.38798639 0.        ]
0 100 [1.38629436 0.88629436 1.41514274 1.38737828 0.        ]
limits [1.38629436 0.88629436 1.38629436 1.38629436 0.        ]
0.5 4 [1.38629388e+00 8.88924480e-01 1.93153071e+00 1.41260071e+00
 5.43860000e-04]
0.5 8 [1.38629436e+00 8.86295330e-01 1.74969804e+00 1.39958735e+00
 1.00000000e-07]
0.5 16 [1.38629436 0.88629436 1.64426079 1.3930098  0.        ]
0.5 32 [1.38629436 0.88629436 1.5837733  1.38966959 0.        ]
0.5 64 [1.38629436 0.88629436 1.54945177 1.38798639 0.        ]
0.5 100 [1.38629436 0.88629436 1.53579167 1.38737828 0.        ]
limits [1.38629436 0.88629436 1.50640887 1.38629436 0.        ]
1 4 [1.38629388e+00 8.92227190e-01 2.29327901e+00 1.41292130e+00
 1.22639000e-03]
1 8 [1.38629436e+00 8.86296550e-01 2.08402392e+00 1.39958741e+00
 2.30000000e-07]
1 16 [1.38629436 0.88629436 1.96745127 1.3930098  0.        ]
1 32 [1.38629436 0.88629436 1.90197933 1.38966959 0.        ]
1 64 [1.38629436 0.88629436 1.86532562 1.38798639 0.        ]
1 100 [1.38629436 0.88629436 1.85085493 1.38737828 0.        ]
limits [1.38629436 0.88629436 1.82007519 1.38629436 0.        ]
maximum changes on doubling order [1.10844667e-12 3.12638804e-13 4.80326889e-12 4.80326889e-12
 4.80326889e-12]
```

