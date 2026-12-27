import { readFileSync } from 'node:fs'
import { describe, expect, it } from 'vitest'
import { cardHtml, type Wonders } from '../src/card'
import { positionAt } from '../src/ephemeris'
import { drawMarks, nearest, type Mark } from '../src/markers'
import { centreFlux, median, stack, subtract } from '../src/pixels'
import { dateTime, parseDec, parseRa, toPixel } from '../src/sky'
import { compass, isSeen, toCsv } from '../src/track'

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

describe('object IDs', () => {
  for (const f of ['comet', 'uranus', 'neptune', 'ceres', 'vesta', 'juno', 'hygiea', 'psyche', 'control']) it(`put ${f} at the pixel its sky position says, and never list a position that was not measured`, () => {
    const c = read(`tracks/${f}/catalog.json`)
    for (const o of [...c.movers, ...c.fixed]) for (const s of o.track) if (s) {
      const p = toPixel(s.ra, s.dec, c.ra, c.dec, c.pixels, c.arcsec_per_pixel)
      expect(Math.hypot(p.x - s.x, p.y - s.y)).toBeLessThan(0.05)
    }
    const rows = toCsv(c).split('\n').slice(1).map((r) => r.split(','))
    expect(rows.length).toBe((c.movers.length + c.fixed.length) * c.images.length)
    for (const r of rows) expect(r[6] !== '').toBe(['seen', 'faint'].includes(r[5]))
  })
  it('names directions and sightings', () => {
    expect([compass(0), compass(289), compass(350)]).toEqual(['north', 'west', 'north'])
    expect(isSeen(null)).toBe(false)
  })
})

describe('markers and cards', () => {
  const mark = (over: Partial<Mark>): Mark => ({ id: 'S1', tone: 'star', x: 50, y: 50, label: 'S1', named: false, chosen: false, seen: true, ...over })
  it('stay the same small size on screen whatever the picture size, and leave the object uncovered', () => {
    for (const scale of [0.1, 0.4]) {
      const d = /class="tick" d="M([\d.]+)/.exec(drawMarks([mark({})], 100, scale))![1]
      expect((Number(d) - 50) / scale).toBeCloseTo(6, 0)
    }
  })
  it('hide an unselected star’s ID until it is pointed at, and always show a mover’s', () => {
    expect(drawMarks([mark({})], 100, 0.15)).toContain('onhover')
    expect(drawMarks([mark({ id: 'M1', tone: 'moving', label: 'M1 Juno' })], 100, 0.15)).not.toContain('onhover')
  })
  it('pick the nearest object within reach, and nothing beyond it', () => {
    const items = [{ id: 'a', x: 10, y: 10 }, { id: 'b', x: 13, y: 10 }]
    expect(nearest(items, 12, 10, 5)?.id).toBe('b')
    expect(nearest(items, 40, 40, 5)).toBeUndefined()
  })
  it('escape names from catalogues', () => {
    expect(cardHtml('G1', { title: '<b>x', kind: '', groups: [], sources: [] }, [])).not.toContain('<b>x')
  })
  it('every scene object has a unique ID, a card, and sits where its sky position says', () => {
    const w = read('wonders.json') as Wonders
    expect(w.scenes.length).toBe(8)
    for (const s of w.scenes) {
      expect(new Set(s.objects.map((o) => o.id)).size).toBe(s.objects.length)
      for (const o of s.objects) {
        const p = toPixel(o.ra, o.dec, s.ra, s.dec, s.pixels, 6.15)
        expect(Math.hypot(p.x - o.x, p.y - o.y)).toBeLessThan(0.05)
        expect(o.facts.title && o.facts.sources).toBeTruthy()
      }
    }
    for (const l of w.loops) expect(l.at.length).toBe(l.frames)
  })
})
