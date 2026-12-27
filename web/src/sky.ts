/** Reading, writing and projecting sky coordinates. */

function parts(text: string): { sign: number; n: number[] } | null {
  const clean = text.trim().replace(/[−–]/g, '-').replace(/[hdms°'"′″:,]+/gi, ' ').trim()
  const sign = clean.startsWith('-') ? -1 : 1
  const n = clean.replace(/^[+-]\s*/, '').split(/\s+/).map(Number)
  if (!clean || n.length > 3 || n.some((v) => !Number.isFinite(v) || v < 0)) return null
  if (n.slice(1).some((v) => v >= 60)) return null
  return { sign, n }
}
const join = (n: number[]) => n[0] + (n[1] ?? 0) / 60 + (n[2] ?? 0) / 3600

/** Degrees, or hours-minutes-seconds such as 08h55m10.8s or 8 55 10.8. */
export function parseRa(text: string): number | null {
  const p = parts(text)
  if (!p || p.sign < 0) return null
  const hours = p.n.length > 1 || /h/i.test(text)
  const deg = join(p.n) * (hours ? 15 : 1)
  return deg >= 0 && deg < 360 ? deg : null
}
/** Degrees, or degrees-minutes-seconds such as -7d14m42.5s. */
export function parseDec(text: string): number | null {
  const p = parts(text)
  if (!p) return null
  const deg = p.sign * join(p.n)
  return Math.abs(deg) <= 90 ? deg : null
}

/** "133.795 -7.245", "08h55m10.8s, -7d14m42s" and the like. Null means it reads as a name. */
export function parsePlace(text: string): { ra: number; dec: number } | null {
  const t = text.trim().replace(/[−–]/g, '-')
  if (!/^[\d+\-.\s,:hdms°'"′″]+$/i.test(t) || !/\d/.test(t)) return null
  let cut: [string, string] | null = null
  const comma = t.split(','), sign = /^(\S.*?)\s+([+-].*)$/.exec(t), words = t.split(/\s+/)
  if (comma.length === 2) cut = [comma[0], comma[1]]
  else if (sign) cut = [sign[1], sign[2]]
  else if (words.length === 2 || words.length === 6) cut = [words.slice(0, words.length / 2).join(' '), words.slice(words.length / 2).join(' ')]
  if (!cut) return null
  const ra = parseRa(cut[0]), dec = parseDec(cut[1])
  return ra === null || dec === null ? null : { ra, dec }
}

const D = Math.PI / 180
/** The reverse of toPixel. */
export function toSky(x: number, y: number, ra0: number, dec0: number, pixels: number, arcsec: number) {
  const mid = (pixels - 1) / 2, e = ((mid - x) * arcsec) / 3600 * D, n = ((mid - y) * arcsec) / 3600 * D, d0 = dec0 * D
  const below = Math.cos(d0) - n * Math.sin(d0)
  const dec = Math.atan2(Math.sin(d0) + n * Math.cos(d0), Math.hypot(e, below)) / D
  return { ra: (((ra0 + Math.atan2(e, below) / D) % 360) + 360) % 360, dec }
}
/** Pixel on a north-up, east-left square image centred on (ra0, dec0). */
export function toPixel(ra: number, dec: number, ra0: number, dec0: number, pixels: number, arcsec: number) {
  const a = (ra - ra0) * D, d = dec * D, d0 = dec0 * D
  const c = Math.sin(d0) * Math.sin(d) + Math.cos(d0) * Math.cos(d) * Math.cos(a)
  const east = (Math.cos(d) * Math.sin(a)) / c / D * 3600
  const north = (Math.cos(d0) * Math.sin(d) - Math.sin(d0) * Math.cos(d) * Math.cos(a)) / c / D * 3600
  const mid = (pixels - 1) / 2
  return { x: mid - east / arcsec, y: mid - north / arcsec }
}

const MONTHS = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec']
export function shortDate(iso: string): string {
  return `${Number(iso.slice(8, 10))} ${MONTHS[Number(iso.slice(5, 7)) - 1]} ${iso.slice(0, 4)}`
}
export const dateTime = (iso: string) => `${shortDate(iso)}, ${iso.slice(11, 16)} UTC`
