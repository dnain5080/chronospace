import type { Body } from './types'

/** Position (AU, heliocentric ecliptic J2000) at a UTC date, interpolated between
 *  Horizons samples using their positions and velocities (cubic Hermite). */
export function positionAt(body: Body, mjd: number): [number, number, number] {
  const last = body.samples.length - 1
  const u = Math.min(Math.max((mjd - body.start_mjd) / body.step_days, 0), last)
  const i = Math.min(Math.floor(u), last - 1)
  const t = u - i, h = body.step_days
  const a = body.samples[i], b = body.samples[i + 1]
  const t2 = t * t, t3 = t2 * t
  const p = (k: number) =>
    (2 * t3 - 3 * t2 + 1) * a[k] + (t3 - 2 * t2 + t) * h * a[k + 3] +
    (-2 * t3 + 3 * t2) * b[k] + (t3 - t2) * h * b[k + 3]
  return [p(0), p(1), p(2)]
}
