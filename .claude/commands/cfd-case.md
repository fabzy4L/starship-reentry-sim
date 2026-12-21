---
description: Build mesh + SU2 NEMO config for a trajectory point and check it before running
argument-hint: [alpha_deg]
---
1. Run the trajectory with `--su2` to write `cfd/su2/starship_2d.cfg` at peak heating.
2. Run `python scripts/make_mesh.py --alpha ${1:-65}`. If gmsh fails to import, report
   the missing system library and stop.
3. Before declaring the case ready, check and report:
   - wall first-cell height vs. estimated viscous length (cell Re ≲ 1)
   - marker names in the mesh match the cfg (`wall`, `farfield`)
   - cfg option names valid for the installed SU2 (`SU2_CFD --help` or test cases)
4. Print the exact `mpirun` command. Do not launch a long run without asking.
