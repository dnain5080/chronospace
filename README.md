# Wanderer

See real Solar System objects move through real NASA SPHEREx infrared images.
Built around the NASA Space Apps challenge "Planet X and SPHEREx". It uses no
simulated or placeholder data, and it has not discovered anything new.

- **Search the sky:** type any coordinates and play every SPHEREx image of that patch
  like a short film. You can add up the images from each visit, subtract one visit from
  another, circle Gaia stars and see a quick spectrum. The address bar holds a link you can share.
- **Track what moves:** every object in a set of NASA images gets an ID that stays the same
  in every image. M1, M2 are moving, S1, S2 are stars and galaxies that stay put. Seven
  patches open at once; you can also look up another asteroid by name (Pallas) or a position.
  All IDs and positions download as a CSV file.
- **Follow an object:** the interstellar comet 3I/ATLAS and five asteroids in 3D, next to
  the NASA image taken at that moment. Blink, slide, subtract, or try to spot it yourself.
- **How it works:** method, results and limits in plain words.

## Run it

You need Python 3.12 and Node 22.

    python3.12 -m venv .venv
    .venv/bin/pip install -r requirements.txt
    cd web && npm ci && npm run build && cd ..
    .venv/bin/python -m server

Open http://127.0.0.1:8787. "Follow an object" and the seven ready patches under "Track what
moves" work offline. "Search the sky" needs the internet: each image is about 0.1 MB, so a search is usually 5 to 15 MB. Tracking a
new asteroid downloads up to about 25 MB; the button says how much. Images are kept
in `data/raw`, which you can delete at any time to free space.

The small server is needed because NASA's archive does not let web pages read its files
directly. It listens only on your own computer, and fetches only images that its own
archive search returned.

If the project is on an iCloud-synced Desktop, iCloud can rename files while they are being
rebuilt. The built site goes in `web/dist.nosync` to avoid this, but moving the project to
a folder that is not synced is safer.

## Test it

    .venv/bin/python -m pytest -q
    cd web && npm test

## Rebuild the results from NASA's data

About 140 MB of downloads in total. Steps already done are skipped.

    .venv/bin/python -m pipeline.phase1_select && .venv/bin/python -m pipeline.phase1_download
    .venv/bin/python -m pipeline.phase1_report    # is the comet really there?
    .venv/bin/python -m pipeline.fields           # choose and download the image pairs
    .venv/bin/python -m pipeline.detect           # find sources, never using predicted positions
    .venv/bin/python -m pipeline.tracks           # join them into tracks, then compare with Horizons
    .venv/bin/python -m pipeline.phase2_check     # misses and false alarms
    .venv/bin/python -m pipeline.bright_stars
    .venv/bin/python -m pipeline.export           # write web/public/data
    .venv/bin/python -m pipeline.catalog comet ceres vesta juno hygiea psyche control   # object IDs

## Method

1. Find images covering a patch and cut out small squares.
2. Pair each with an image of the same sky from another date at a similar wavelength
   (within 0.022 micron at the object; one wavelength channel is about 0.038 micron).
3. Subtract the ZODI layer, hide pixels flagged as bad, and align using the sky
   coordinates (WCS) in the files.
4. Subtract the pair and keep sources above 5 times the noise.
5. Join detections that move in a straight line at a steady speed.
6. Only then compare with JPL Horizons, using SPHEREx's own position as the viewpoint.

How objects get IDs (`pipeline/catalog.py`): a point is an M object only if it lines up at a
steady speed in 5 or more images. Stars are found in all images added together, then measured
in each one. A name is added only when position and motion both agree with JPL. Where an object
could not be measured, the page says why instead of guessing.

## Results

| Object | Found in images | Measured speed (arcsec/hour) | Horizons |
|---|---|---|---|
| 3I/ATLAS | 16 of 23 | 174.79 ± 0.22 | 175.04 |
| Ceres | 7 of 8 | 35.45 ± 0.08 | 35.46 |
| Vesta | 6 of 7 | 38.01 ± 0.21 | 38.00 |
| Juno | 7 of 7 | 28.71 ± 0.07 | 28.72 |
| Hygiea | 10 of 10 | 19.79 ± 0.11 | 19.83 |
| Psyche | 6 of 6 | 37.44 ± 0.08 | 37.44 |

Comet speed comes from the 12 December 2025 images. A control patch with no known
asteroid brighter than magnitude 21 gave 7 stray detections in 12 images and no tracks.

How reliable the IDs are, measured on the seven ready patches:

- Movers: all 6 known objects found and named, none in the control patch. With the image times
  shuffled 100 times per patch, so nothing real can line up, no false mover appeared.
- Fixed objects: 675 in total. In each patch 89% to 100% lie within 6 arcsec of a Gaia star
  (1% to 17% would by chance). The same ID typically stays within about 1 arcsec between images.

NASA's five test targets, viewed in the search tool (371 images):

| Target | Images | What the images show |
|---|---|---|
| Barnard's Star | 61 | So bright that it overloads the detector in every image; the centre is black |
| Epsilon Indi B | 97 | Clear, over 300 times the noise in all 6 visits, drifting west as expected |
| WISE 0855 | 67 | Seen in all 5 visits at 13 to 18 times the noise, moving west as expected |
| RW Aurigae | 55 | Clear, but overloads the detector in 54 images, so its core is often black |
| R Draconis | 91 | Overloads the detector in every image; the centre is black |

These used band 2 (band 5 for WISE 0855, band 3 for R Draconis). Another band may suit the
bright ones better; that has not been checked.

## Limits

- Asteroids fainter than about magnitude 15 are usually lost in the noise. That figure is an
  estimate from how clearly Hygiea (magnitude 12) shows. Adding the 12 comet-patch images along the
  exact paths of the 11 fainter asteroids there showed none of them.
- An object must appear in at least 5 images within a day and move about 5 arcsec an hour or more.
  Uranus and Neptune are slower than that and are not supported.
- Each patch is 15 arcmin wide (30 for the comet and control patches), and at most 150 stars get IDs.

- The objects are bright and known, and we picked patches they were known to cross. This
  is a demonstration, not a survey.
- In the comet patch, 11 fainter known asteroids were all missed, and there were 11 other
  detections. Leftovers are unverified candidates, most likely noise or cosmic rays.
- The cosmic-ray cut was tuned on the comet and control patches. The asteroid patches
  were not used for tuning.
- Five of the 11 August 2025 comet images show no detection. Four are too faint there and
  one has a bad pixel on the comet. Other misses: a cosmic ray in a comparison image (comet), saturation
  (Ceres), and a bad pixel in a comparison image (Vesta).
- Wavelengths use the lookup table in each file, which IRSA recommends for display, not
  precise spectroscopy. The site's spectrum is a quick look, not calibrated photometry.
- "Added up" and "Difference" on the search page mix wavelengths, so ordinary stars can
  leave traces.
- 3D positions are interpolated between Horizons samples and tested at three dates to
  within 0.0001 AU. Planet sizes are not to scale.
- Tested in one Chromium-based browser only.

## Data and credit

SPHEREx DR1 and QR3 images from the NASA/IPAC Infrared Science Archive (IRSA). Positions
and orbits from JPL Horizons; known-asteroid lists from the JPL Small-Body Identification
API; image visits from IRSA's MOST. Stars from ESA's Gaia DR3, read from IRSA.

This publication makes use of data products from the Spectro-Photometer for the
History of the Universe, Epoch of Reionization and Ices Explorer (SPHEREx), which is
a joint project of the Jet Propulsion Laboratory and the California Institute of
Technology, and is funded by the National Aeronautics and Space Administration.
