---
description: Build mesh + SU2 NEMO config for a trajectory point and check it before running
argument-hint: [section: cross|side] [alpha_deg]
---
1. Run `python scripts/run_trajectory.py --alpha ${2:-65} --su2`. It writes four configs at peak
   heating: `cfd/su2/starship_2d_{side,cross}_s{1,2}.cfg` (two slices, stage 1 then stage 2).
2. Run `python scripts/make_mesh.py --section ${1:-cross} --alpha ${2:-65}`. The cross-section
   is the validation slice (target 3); mesh the side view only when asked. If gmsh fails to
   import, report the missing system library and stop.
3. Run `python scripts/check_mesh.py cfd/su2/mesh_starship_2d_${1:-cross}.su2` with the same
   `--h`, `--v` and `--alpha` as the trajectory point. Before declaring the case ready, report:
   - measured first-cell height and wall cell Re (gate ≲ 1)
   - for the cross-section, the shock-layer gate at all four angles
   - marker names in the mesh match the cfg (`wall`, `farfield`)
   - cfg option names valid for the installed SU2 (`SU2_CFD --help` or its
     `TestCases/nonequilibrium/` examples)
   - whether the wall is catalytic: the NEMO default is non-catalytic, while Sutton–Graves
     assumes recombination at the wall, so a non-catalytic q_w should come in low
4. For the cross-section, write the starting field with `scripts/init_shock_layer.py` (command in
   CLAUDE.md). Started from freestream, the shock stays on the wall.
5. Print the exact `mpirun` commands for stage 1 then stage 2 of that slice. Do not launch a
   long run without asking.
