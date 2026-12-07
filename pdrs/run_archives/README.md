# Run archives

Each archive unpacks into the same `runs/` folder (unpack them all from the `pdrs` folder with
`for f in run_archives/*.tar.xz; do tar -xf $f; done`).  The number gives the order in which the computations were made, and the
later archives only add folders.  `RESULTS.md` names the folder of each result (`runs/...`).  Solutions and records
are kept; the state vectors of `Python` (`*_u.npy`) and the start profiles (`*.prof`) are left out of the archives of
set 6, because the tools rebuild them.  Grids are interior points, Z x Lambda.

| archive | size | what it holds |
|---|---|---|
| `runs_1_S-curves_families_P4_linear-reference.tar.xz` | 20 MB | S-curves of the 1-D manifolds (`runs/scurve_h2`, `scurve_h2_fine`, `scurve_h2z055`, `scurve_ch4b`, `maniZ`); the families of 1-D manifold solutions that define the nonlinear reference for hydrogen (`runs/nlr_h2dil`, `nlr_h2z055`); `maniL` for P4 (`runs/maniL_p4`); the release (linear) reference for the diluted hydrogen at 1000 1/s (`runs/zl`); the first `maniZL` computations with the nonlinear reference (`runs/zl_nlr`, `zl_nlr_z055_eps02`); chains and logs |
| `runs_2_H2-Zst0.055_41x91_CH4-families.tar.xz` | 12 MB | Zst = 0.055 hydrogen on 41 x 91 with the local-floor reference, with the R sweep, the alignment cases, and the extinction scans (`runs/zl_nlr_floorL/z055`); the families of 1-D manifold solutions for methane (`runs/nlr_ch4`, `nlr_ch4n`) and the first methane attempts (`runs/zl_nlr_floorL/ch4_try*`); start profiles and chains |
| `runs_3_H2-diluted_41x91.tar.xz` | 24 MB | the diluted hydrogen on 41 x 91 (`runs/zl_nlr_floorL/h2dil`, `h2dil_path`) and the extinguished-root example (`runs/zl_nlr_floor/h2dil_frozen_root`) |
| `runs_4_CH4_25x25.tar.xz` | 15 MB | methane on 25 x 25 with `PDRs`, with all cases and the extinction scans (`runs/zl_nlr_floorL/ch4`), the `Python` continuations that led to them (`runs/ch4_ptc`), and the 1-D manifold solutions at chi_ZZ = 22.1 1/s (`runs/nlr_ch4n/family`) |
| `runs_5_CH4_25x61_PDRs_25x121_python.tar.xz` | 18 MB | methane on 25 x 61 with `PDRs` (`runs/zl_nlr_floorL/ch4f`) and with `Python` on 25 x 61 and 25 x 121 (`runs/ch4_fine`, `ch4_fine121`) |
| `runs_6_H2-Zst0.055_41x183_41x367_83x91_part1.tar.xz`, `..._part2.tar.xz` | 11 + 21 MB | Zst = 0.055 hydrogen on the nested grids (`runs/zl_grid/z055/L183`, `L367`, the 83 x 91 check `Z83_L91`, and the R = 0 computations on 41 x 91 in `L91`; the other 41 x 91 computations are in set 2), with the a = 0 cases at R = 0-10, the alignment cases on 41 x 183, the extinction scans on 41 x 183, and the Z-refined family (`runs/nlr_h2z055_Z83`) |
| `runs_6_H2-diluted_41x183_41x367_83x91_part1.tar.xz`, `..._part2.tar.xz` | 13 + 23 MB | the same for the diluted hydrogen (`runs/zl_grid/h2dil`, with R = 0 and 0.01 on 41 x 91 in `L91`; the other 41 x 91 computations are in set 3; the Z-refined family `runs/nlr_h2dil_Z83`) |
| `runs_6_CH4_25x61_python.tar.xz` | 18 MB | methane with `Python` on 25 x 61 (`runs/zl_grid/ch4/L61`), with the a = 0 cases and the extinction scans at R = 0.03-3 |
| `runs_6_CH4_25x123_python.tar.xz` | 21 MB | methane on 25 x 123 (`runs/zl_grid/ch4/L123`), with the a = 0 cases, the alignment cases, the scans at R = 0 and 0.03, and the `PDRs` check at R = 1 |
| `runs_6_CH4_25x247_python.tar.xz` | 12 MB | methane on 25 x 247 (`runs/zl_grid/ch4/L247`), with the a = 0 cases |
| `runs_6_CH4_small-R_scans_51x61_python.tar.xz` | 24 MB | the methane scans at R = 0, 0.003, and 0.01 on 25 x 61 (`runs/zl_grid/ch4/R0_L61`, `R0.003_L61`, `R0.01_L61`) and everything on 51 x 61 (`runs/zl_grid/ch4/Z51_L61`, the second R = 0 start `Z51b_L61`), with the Z-refined family (`runs/nlr_ch4n_Z51`) |
| `runs_6_logs_benchmarks_members.tar.xz` | 0.02 MB | the logs and lane scripts of set 6 (`runs/zl_grid/logs`), the linear-solver benchmark (`runs/zl_grid/bench`), the 1-D manifold solutions at the chi_ZZ of the computations (`members_at.json`) |
