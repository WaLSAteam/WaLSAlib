# Geometry reference data

Synthetic inputs and numerical reference values for tests of polygon measurements, boundary sampling, intensity thresholds and modal comparisons. `provenance.json` records the reference source and data checksums.

Run the Python tests from the repository root:

```bash
python -m pytest tests/release/boundary/test_geometry_reference.py
```

MAC tables use original modes in rows and comparison modes in columns. Complex-field input columns are real(u), imaginary(u), real(v), imaginary(v). Spatial samples are ordered by y, then x, then mode.
