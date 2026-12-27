"""YOUR TURN: link detections from different images into moving-object tracks.

THE IDEA
The detector gives a list of dots. Each dot has a time and a position. Most are
noise and appear once. A real moving object appears in many images, and over a
few hours it moves in a straight line at a steady speed. Find sets of dots that
do that.

INPUTS (numpy arrays of the same length N; entry i of each describes dot i)
  hours   time since the first image, in hours
  east    position east of the patch centre, in arcsec
  north   position north of the patch centre, in arcsec
  image   which image the dot came from (0, 1, 2, ...)

SETTINGS
  min_images   a track needs dots from at least this many different images
  tolerance    a dot belongs to a line if it is within this many arcsec of
               where the line says the object is at that dot's time
  min_speed    ignore anything slower, in arcsec per hour (that is a star)
  max_speed    ignore anything faster

OUTPUT
  A list of tracks. Each track is a list of dot numbers (indices), sorted by
  time. Example of the shape: [[3, 8, 12, 15, 20]]. No tracks: return [].

RULES
  1. At most one dot per image in a track (keep the closest to the line).
  2. A dot can be in only one track.
  3. Tracks with the most dots come first.
  4. The input may be in any order, and may be empty.

HINTS
  1. Two dots from different images define a line. Speed east is
     (east[j] - east[i]) / (hours[j] - hours[i]), and the same for north.
     Total speed is np.hypot(speed_east, speed_north).
  2. Try every pair (i, j) with hours[j] > hours[i]. There are only a few dozen
     dots, so two simple for-loops are fast enough.
  3. For one line, predict where the object is at every dot's time:
         predicted_east = east[i] + speed_east * (hours - hours[i])
     numpy does this for all dots at once. Then get each dot's distance from
     its prediction with np.hypot.
  4. Pairs only minutes apart give a poor speed, because a small position error
     becomes a big speed error. You do not need to handle that: a pair from
     far-apart images will find the same track with a better line.
  5. Collect every candidate track, sort by length (longest first, then by
     smallest average distance), and accept each one whose dots are all unused.

CHECK YOUR WORK
  .venv/bin/python -m pytest tests/test_link.py -q
  .venv/bin/python -m pipeline.phase2_tracks
"""
import numpy as np


def link_detections(hours, east, north, image,
                    min_images=5, tolerance=6.0, min_speed=20.0, max_speed=1000.0):
    raise NotImplementedError("Your turn! Replace this line. The guide is at the top of pipeline/link.py")
