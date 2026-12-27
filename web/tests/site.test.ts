import { readFileSync } from 'node:fs'
import { describe, expect, it } from 'vitest'
import { positionAt } from '../src/ephemeris'
import { centreFlux, median, stack, subtract } from '../src/pixels'
import { dateTime, parseDec, parseRa, toPixel } from '../src/sky'

const read = (f: string) => JSON.parse(readFileSync(new URL(`../public/data/${f}`, import.meta.url), 'utf8'))

describe('3D positions', () => {
  const index = read('index.json'), planets = read('planets.json')
  const bodies: Record<string, any> = { ...planets }
  for (const o of index.objects) bodies[o.name] = read(o.file).motion
  for (const check of read('position-checks.json')) {
    it(`match Horizons at MJD ${check.mjd_utc}`, () => {
      expect(Object.keys(check.positions).sort()).toEqual(Object.keys(bodies).sort())
      for (const [name, want] of Object.entries<number[]>(check.positions)) {
        const got = positionAt(bodies[name], check.mjd_utc)
        const gap = Math.hypot(...got.map((v, i) => v - want[i]))
        expect(gap, `${name} is ${gap} AU off`).toBeLessThan(1e-4)
      }
    })
  }
  it('agree with the distance from Earth printed on the page', () => {
    for (const o of index.objects) {
      const data = read(o.file)
      for (const x of data.observations) {
        const a = positionAt(data.motion, x.mjd_utc), e = positionAt(planets.Earth, x.mjd_utc)
        // Horizons quotes the distance when the light left, minutes earlier, so allow 0.002 AU.
        expect(Math.abs(Math.hypot(...a.map((v, i) => v - e[i])) - x.earth_distance_au)).toBeLessThan(0.002)
      }
    }
  })
})

describe('coordinates', () => {
  it('reads the ways people write them', () => {
    expect(parseRa('08h55m10.831s')).toBeCloseTo(133.7951292, 6)
    expect(parseRa('8 55 10.831')).toBeCloseTo(133.7951292, 6)
    expect(parseRa('133.795')).toBe(133.795)
    expect(parseDec('-7d14m42.53s')).toBeCloseTo(-7.2451472, 6)
    expect(parseDec('−0 30 0')).toBe(-0.5)
    expect(parseDec('+66.755')).toBe(66.755)
  })
  it('refuses nonsense', () => {
    for (const t of ['', 'abc', '400', '-5', '1 2 3 4', '08h75m00s']) expect(parseRa(t), t).toBeNull()
    for (const t of ['', '91', '-90.1', 'north', '10d61m']) expect(parseDec(t), t).toBeNull()
  })
  it('puts north up, east left', () => {
    const c = toPixel(100, 60, 100, 60, 59, 6.15)
    expect([c.x, c.y]).toEqual([29, 29])
    expect(toPixel(100.01, 60, 100, 60, 59, 6.15).x).toBeLessThan(29)
    expect(toPixel(100, 60.01, 100, 60, 59, 6.15).y).toBeCloseTo(29 - 36 / 6.15, 3)
  })
  it('matches the positions astropy wrote into the export', () => {
    for (const o of read('index.json').objects) for (const x of read(o.file).observations) {
      const p = x.patch, q = toPixel(x.predicted.ra, x.predicted.dec, p.ra, p.dec, p.pixels, p.arcsec_per_pixel)
      expect(Math.hypot(q.x - x.predicted.x, q.y - x.predicted.y)).toBeLessThan(0.02)
    }
  })
  it('writes dates plainly', () => expect(dateTime('2025-12-14T07:40:55Z')).toBe('14 Dec 2025, 07:40 UTC'))
})

describe('pixels', () => {
  const N = NaN
  it('ignores masked pixels when stacking and keeps fully masked ones masked', () => {
    expect([...stack([new Float32Array([1, N, N]), new Float32Array([3, 5, N])])]).toEqual([2, 5, N])
  })
  it('subtracts and finds medians', () => {
    expect([...subtract(new Float32Array([5, N]), new Float32Array([2, 1]))]).toEqual([3, N])
    expect(median([9, N, 1, 4])).toBe(4)
  })
  it('sums light at the centre in mJy and refuses masked centres', () => {
    const im = new Float32Array(121).fill(1)
    expect(centreFlux(im, 11, 6.15)).toBeCloseTo(13 * (6.15 / 206264.806) ** 2 * 1e9, 8)
    im[60] = N
    expect(centreFlux(im, 11, 6.15)).toBeNull()
  })
})
