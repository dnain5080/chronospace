"""Link detections from different images into moving-object tracks.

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
"""
import numpy as np


def link_detections(hours, east, north, image,
                    min_images=5, tolerance=6.0, min_speed=20.0, max_speed=1000.0):
    hours, east, north, image = map(np.asarray, (hours, east, north, image))
    candidates = {}  # track (tuple of dot numbers) -> average distance from its line
    for i in range(len(hours)):
        for j in range(len(hours)):
            dt = hours[j] - hours[i]
            if dt <= 0 or image[i] == image[j]:
                continue
            # Two dots define a line with a speed.
            speed_east = (east[j] - east[i]) / dt
            speed_north = (north[j] - north[i]) / dt
            if not min_speed <= np.hypot(speed_east, speed_north) <= max_speed:
                continue
            # How far is every dot from where that line says it should be?
            gap = np.hypot(east[i] + speed_east * (hours - hours[i]) - east,
                           north[i] + speed_north * (hours - hours[i]) - north)
            closest = {}  # image -> its dot nearest the line
            for k in np.flatnonzero(gap <= tolerance):
                if image[k] not in closest or gap[k] < gap[closest[image[k]]]:
                    closest[image[k]] = k
            if len(closest) >= min_images:
                track = tuple(sorted((int(k) for k in closest.values()), key=lambda k: hours[k]))
                candidates[track] = min(candidates.get(track, np.inf), gap[list(track)].mean())
    tracks, used = [], set()
    for track in sorted(candidates, key=lambda t: (-len(t), candidates[t])):
        if not used & set(track):
            tracks.append(list(track))
            used |= set(track)
    return tracks
