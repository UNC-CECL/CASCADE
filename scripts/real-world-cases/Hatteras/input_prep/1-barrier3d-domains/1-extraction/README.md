# 1-extraction: the extractor's inputs and their audit

Step 1 of the domain pipeline. The data folder of the same name on D:
(`<start>/1-extraction/`) holds what the extractor reads and records: `npy-arrays/` (from
`0-elevation`), `npy-arrays_survey/`, `picks/` (written by the extractor's pick pass) and
`aerial-review/` (written here).

```
1-extraction/
  nodata_audit/     what the unsurveyed (no-data) cells do to a run; pond or lidar dropout (its README)
```

The extractor itself and its variants are step 2, `../2-dune-topo/` (moved there 2026-12-04).
The folder above (`../README.md`) has the whole domain pipeline.
