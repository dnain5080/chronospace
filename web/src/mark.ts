import { escapeHtml } from './dom'
import { dateTime } from './sky'

export interface Mark { ra: number; dec: number; mjd: number; from: string }
export interface Checked {
  motion: { arcsec: number; days: number; per_hour: number; per_year: number; angle: number; toward: string }
  star: { name: string; apart: number; mas_per_year: number } | null
  bodies: { name: string; mag: number | null; apart: number }[]
  silent: string[]; still: boolean; candidate: boolean
}
const when = (m: Mark) => dateTime(new Date((m.mjd - 40587) * 864e5).toISOString())
export const speed = (m: Checked['motion']) => (m.days < 30 ? `${m.per_hour.toPrecision(3)} arcseconds an hour` : `${m.per_year.toPrecision(3)} arcseconds a year`)

/** The answer in one or two plain sentences. Never more certain than the catalogues allow. */
export function verdict(c: Checked): string {
  if (c.still) return 'The two marks are less than two pixels apart, so this may not have moved at all. Mark images further apart in time.'
  if (c.bodies.length) return `Already known: this fits ${c.bodies[0].name}, from JPL’s list of Solar System objects.`
  if (c.star) return `Already known: this fits a catalogued ${c.star.mas_per_year > 100 ? 'fast-moving ' : ''}star, ${c.star.name}.`
  if (c.silent.length) return `We could not finish the check, because ${c.silent.join(' and ')} did not answer. Try again before drawing any conclusion.`
  return 'Nothing in Gaia, CatWISE or JPL’s list (down to magnitude 18) matches both marks. That makes it an unverified candidate, not a discovery. Most turn out to be noise, a flaw in one image, or two different faint stars.'
}

export function report(a: Mark, b: Mark, c: Checked, link: string): string {
  const [p, q] = a.mjd <= b.mjd ? [a, b] : [b, a], at = (m: Mark) => `RA ${m.ra.toFixed(5)}, Dec ${m.dec.toFixed(5)} at ${when(m)} (MJD ${m.mjd.toFixed(5)}), ${m.from}`
  return [c.candidate ? 'Unverified candidate, marked by eye in Wanderer' : 'Object marked by eye in Wanderer', `First mark:  ${at(p)}`, `Second mark: ${at(q)}`,
    `Motion: ${c.motion.arcsec} arcsec in ${c.motion.days} days, ${speed(c.motion)}, toward ${c.motion.toward} (position angle ${c.motion.angle} degrees)`,
    `Check: ${verdict(c)}`, 'Marks are good to about one SPHEREx pixel, 6 arcsec.', `Images: ${link}`].join('\n')
}

export function resultHtml(c: Checked): string {
  return `<p><strong>${escapeHtml(verdict(c))}</strong></p><p>It moved ${c.motion.arcsec} arcseconds toward the ${c.motion.toward}, about ${speed(c.motion)}.</p>`
}
