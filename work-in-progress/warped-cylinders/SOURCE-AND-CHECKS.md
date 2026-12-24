# Source and verification receipt — 24 December 2026

Source snapshot: `80ad5b462cd825498230e73cc383726c03b23fb1`, directory `research/warped-cylinders/`. The numerical checker entered the source at `a7f8bbce77a4a821cae9da77ca0278309cd5cc58`.

| File | Git blob SHA | SHA-256 |
|---|---|---|
| a-circle-at-every-area.pdf | `67643d732830c3d36625f5df249ba411149ef30e` | `0e8ff11c3a50b67b42d8bf3b501f48bbeb52059b85ee8d3a8a96fd798e9a3998` |
| a-circle-at-every-area.tex | `74746f279c10e543c50199ec9e4159ea2c97f74e` | `a97831fcf51e041e683c618e7d998221f008e5267b87923185257dd25e176898` |
| circle_check.py | `9d3c2856aeb56f98b278dcbf2a38231c2361f707` | `f63d1dd8ecefad43c5f337afcf3506644dbb2b4e0bcffbbc466cdad2c3f2bb65` |

The manuscript's actual argument was read, including the signed Green identity for overhangs, the cancellation of cross derivatives in the affine comparison, the Dirichlet comparison, the converse via supporting tests, equality cases and the measure duality. The public release is a research draft, not a completed independent written-proof or Lean audit.

Fresh independent replay of the exact archived Python checker with Python 3.12: exit code 0. It uses floating-point numerical quadrature, not exact or interval arithmetic. The checks illustrate the stated calculations and do not certify the analytic theorems.

```text
symmetric 1 1.0 length/2pi, signed excess 1.0 0.0
symmetric 1 1.125 length/2pi, signed excess 0.971966658 -0.028033342
symmetric 1 2.0 length/2pi, signed excess 0.873849959 -0.126150041
symmetric 1 3.0 length/2pi, signed excess 0.831799945 -0.168200055
symmetric -1 1.0 length/2pi, signed excess 1.0 -0.0
symmetric -1 1.125 length/2pi, signed excess 1.048369356 -0.048369356
symmetric -1 2.0 length/2pi, signed excess 1.2176621 -0.2176621
symmetric -1 3.0 length/2pi, signed excess 1.290216133 -0.290216133
24 pairs of integrals, largest absolute critical excess 2.220446049250313e-16
64 profiles checked both ways, smallest excesses {1: 0.03225034927109649, -1: 0.03424085052392356}
loop with overhangs, bounds and length 2.236068 2.5846182 3.2969833 5.1254721
cone 0.0 lengths and limit 0.505 0.5005 0.50005 0.5
cone 0.25 lengths and limit 0.505 0.5005 0.50005 0.5
cone 0.5 lengths and limit 0.505025 0.5005003 0.50005 0.5
cone 0.73 lengths and limit 0.4489956 0.4444598 0.4440095 0.4439595
cone 0.96 lengths and limit 0.2014308 0.1964634 0.1960092 0.1959592
```
