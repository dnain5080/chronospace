# Wanderer

See how the sky changes in real NASA SPHEREx infrared images. Main tool (planned):
type any sky coordinates and play the images as a short video. Showcase (planned):
follow the interstellar comet 3I/ATLAS in 3D. Built for the 2026 Space Apps
challenge "Planet X and SPHEREx". No simulated data is used anywhere.

## Run Phase 1
    python3 -m venv .venv
    .venv/bin/pip install -r requirements.txt
    .venv/bin/python -m pipeline.phase1_select   
    .venv/bin/python -m pipeline.phase1_download   # about 95 MB
    .venv/bin/python -m pipeline.phase1_report
    .venv/bin/python -m pytest -q

Results: `results/phase1_checks.json` and `results/phase1_*.png`.

## Run Phase 2
    .venv/bin/python -m pipeline.fields            # about 255 MB: a comet patch and a control patch
    .venv/bin/python -m pipeline.detect            # finds sources without knowing any predicted position
    .venv/bin/python -m pipeline.phase2_check      # misses, false alarms, known asteroids
    .venv/bin/python -m pytest tests/test_link.py  # fails until pipeline/link.py is written
    .venv/bin/python -m pipeline.phase2_tracks     # needs pipeline/link.py

`pipeline/link.py` is an exercise: the guide is at the top of the file.
Known miss: comet image 0, where a cosmic-ray hit in the reference image covers the comet.

## Data and credit
SPHEREx DR1 and QR3 images from NASA/IPAC IRSA; positions from JPL Horizons; stars
from Gaia DR3.

This publication makes use of data products from the Spectro-Photometer for the
History of the Universe, Epoch of Reionization and Ices Explorer (SPHEREx), which is
a joint project of the Jet Propulsion Laboratory and the California Institute of
Technology, and is funded by the National Aeronautics and Space Administration.
