# Pipeline

Two chains run in parallel (RNA metadata extraction and ATAC link prep),
converge at stage 4 pass 1, branch out to the WNN neighbor computation, then
converge again at stage 4 pass 2. All hardcoded paths live in `config.py`
(Python) / `config.R` (R) -- edit those, not the individual scripts, if
something moves.
