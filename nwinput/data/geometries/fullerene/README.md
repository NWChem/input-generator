# High-symmetry fullerenes (`c<n>hs`)

For each n in 20, 24, 26, ..., 60, 70, 72, 76, 78, 80, 84, the classical fullerene isomer (12 pentagons,
isolated-pentagon rule not imposed) with the largest automorphism group, in a force-field geometry that is
exactly symmetric (not a quantum-chemical optimum).  Generated with `make_fullerenes.py` from
`TinySCF/molecules/fullerenes`; see the `title` of each entry in `../index.json` for point group and
isomer count.

Existing geometries `c20 ... c80` (other sources) are unchanged; these are `c<n>hs`.  Sizes that had no
geometry before (c34, c38, c40, ...) also get the plain `c<n>` alias.

All C-C bonds are 1.38-1.48 A (3n/2 bonds below 1.75 A; next-shortest distance above 2.3 A).

## NWChem notes

* The geometry block is written with `noautoz`: AUTOZ fails on these cages (`geom_binvr: #indep variables
  incorrect`) even though the symmetry is detected.  Optimizations therefore use Cartesian coordinates.
* NWChem has no icosahedral groups.  Checked with `d-scf`/sto-3g: C20 and C80 (Ih) are found as Th, C60 (Ih)
  reports `autosym failed` and runs without symmetry.
* At the default tolerance NWChem finds a lower group than the true one for C54 (D3h found as C3h),
  C58 (C3v found as C3) and C78 (D3h found as C3h).  The coordinates are exactly D3h/C3v (checked
  independently for C78: sigma_h and C3 deviations ~1e-14); `autosym 0.05` finds D3h for C78.  All other
  sizes are detected at their listed point group.
