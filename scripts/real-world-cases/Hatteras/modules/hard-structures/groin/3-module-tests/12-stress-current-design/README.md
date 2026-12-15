# 12-stress-current-design: the 2026-12-15 groin, pushed until it breaks

**Question.** Strength 0.80 is above the 0.5 that `../6-stress/` supports. Does the current design (trap 1/2, 1/3, 1/6;
loss 0, 1/2, 1/3, 1/6) hold at 0.80 and the new waves (Hs 3.0, Tp 7.5, asymmetry 0.55, high-angle 0.49)?

    python rig_stress.py               # 850 cases on the 6-stress straight-coast rig, its rules unchanged
    python full_model_stress.py run    # 12 full-model hindcasts 1996-2009, guard recording instead of stopping
    python full_model_stress.py score
    python stress_figure.py            # figures/stress_current_design.png

Tables and figure are on D: under the same path. "Buxton's angles" are -30 to -5 deg. Sand is summed shoreline change.

**Findings**

1. **Strength is not the limit at Buxton.** Rig, 100 years: worst sand error 22 m at 0.80 against 87 m at 0.50. At 0.80
   five of the six angles pass; -20 deg misses (18 m against a 17 m limit). Full model: the groin's own sand balance
   closes to -1 m of 299 m gross by 2009, and the face peaks at 32 deg (limit 45).
2. **The guard would have stopped the hindcast in 1998**, at every strength from 0.5 to 1.0: -17 m against a 10 m limit at
   0.80. It is the only year of 13 that fails. The limit was raised to 20 m the same day
   (`../../README.md`, "The module's bounds"); these tables were made at 10 m.
3. **The fit is flat from 0.8 to 0.9** (RMSE GIS 1-8: 0.5 20.7, 0.7 12.6, 0.8 9.0, 0.9 8.6, 1.0 10.6 m).
4. **Waves are the limit.** Full model at 0.80: high-angle 0.47-0.50 works (RMSE 9-20 m); asymmetry 0.575 overbuilds
   (30 m), 0.60 is worse than no groin (81 against 33 m), 0.65 runs away (face 66 deg). Rig only: high-angle 0.52 and up
   and Hs 4.0 lose thousands of metres.
5. **Also weak on the rig at Buxton's angles:** a 264 m starting step loses 28-57 m at -20 to -30 deg; switching off
   after 50 years loses 18-51 m; 5-year on-off cycling and strongly varying waves fail everywhere. Coasts turned the other
   way (+10 to +30 deg) fail at 0.80.

Not tested here: 2009-2025 (run after, `../../PAPER_METHODS.md`), and Hs or high-angle above 0.50 in the full model.
