# Groin strength fitted to each wave climate (2026-12-17)

The final wave climate is not chosen yet. Each candidate climate needs its own groin strength, so the settings are kept
here per climate. These are the settings in Hannah's preferred position-change figures (2026-12-17):
`experiments/2026-12-15-new-base/figures/all_options_1996_2009.png` and `options_2009_2025_weak_groin_on.png` on D:
(`raw_runs/experiments/`).

Waves: Hs 3.0 m, Tp 7.5 s for all three; only asymmetry and the high-angle fraction change. End rates (edgeBE, m/yr,
GIS 1 / GIS 90) were solved with the groin off for each climate and window.

| Option | Asymmetry | High-angle | Groin 1996-2009 | Groin 2009-2025 | Trap shares (GIS 6, 7, 8) | Loss shares (GIS 6, 7, 8, 9) | Ends 1996 | Ends 2009 |
|---|---|---|---|---|---|---|---|---|
| A (current default) | 0.55 | 0.49 | 0.80 | 0.40 | 1/2, 1/3, 1/6 | 0, 1/2, 1/3, 1/6 | +3.3795 / +1.7626 | +16.1828 / +7.5754 |
| B | 0.60 | 0.49 | 0.20 | 0.10 | 1/2, 1/3, 1/6 | 0, 1/2, 1/3, 1/6 | +3.7046 / +2.2834 | +29.5861 / +8.7928 |
| C (waves before 2026-12-11) | 0.60 | 0.50 | 0.16 | 0.04 | 1, 0, 0 | 0, 2/3, 1/3 | +3.0688 / +2.0647 | +51.0016 / +10.3255 |

- **1996-2009 strength**: fitted on 1996-2009 GIS 1-8, groin off from 2017 (A: groin/PAPER_METHODS.md; B: the C1/C2
  session's refit, `experiments/2026-12-16-groin-refit-0p60-0p49`; C: the 2026-10-29 collision calibration).
- **2009-2025 strength**: the weaker 2009 groin fitted on 2009-2016 GIS 6-9, then left on through 2025
  (`HAT_GROIN_END_YEAR=2026`). In the runner the 2009 groin stops after 2016 unless that is set; the figure has it on.
  Because the strength is fitted on 2009-2016, 2025 near the groin is only partly a test.
- Settings that go with these runs: collision off for 1996, the 1999 relocation and 5.0 m Buxton ridge, C1/C2 25.1/3.97,
  1996 growth 0.03-0.05, sand check on (20 m).

Scores (position RMSE, m; from `2026-12-15-new-base/README.md` and `tables/`):

| Option | 1996-2009 island | 1996-2009 GIS 1-8 | 2009-2025 island | 2009-2025 GIS 1-8 |
|---|---|---|---|---|
| A | 22.1 | 9.0 | 31.3 | 5.2 |
| B | 20.5 | 4.8 | 27.8 | 15.1 |
| C | 22.1 | 6.4 | 25.9 | 24.9 |

Not done: stress tests for B and C at their strengths (A's 0.80 passed at five of six angles; groin/3-module-tests/12).
The runner defaults are still option A with the 2009 groin at 0.80 and off from 2017.
