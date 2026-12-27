import { readFileSync } from 'node:fs'
import { describe, expect, it } from 'vitest'
import { report, verdict, type Checked } from '../src/mark'
import { parsePlace, toPixel, toSky } from '../src/sky'
import { average, choose, through, toTable, type Point, type Shot, type Target } from '../src/spectrum'

const shot = (band: number, step: number, mjd: number, um = 2): Shot => ({ id: `i${mjd}`, band, step, um, mjd, ra: 1, dec: 2, release: 'DR1', visit: 0, url: 'https://irsa/x.fits' })
const point = (band: number, step: number, um: number, mjy: number, doubts: string[] = []): Point => ({ shot: shot(band, step, 61000 + um, um), r: { id: 'x', band, um, width: 0.05, mjy, err: 0.06 * mjy, doubts } })

describe('one box for names and positions', () => {
  it('reads positions', () => {
    expect(parsePlace('133.795 -7.245')).toEqual({ ra: 133.795, dec: -7.245 })
    expect(parsePlace('133.795, 7.245')).toEqual({ ra: 133.795, dec: 7.245 })
    const p = parsePlace('08h55m10.8s −7d14m42.5s')!
    expect(p.ra).toBeCloseTo(133.795, 4); expect(p.dec).toBeCloseTo(-7.24514, 4)
    expect(parsePlace('8 55 10.8 7 14 42.5')!.dec).toBeCloseTo(7.24514, 4)
  })
  it('leaves names alone', () => {
    for (const n of ['Barnard’s Star', 'M51', 'M 51', 'HD 189733', '2MASS J0415-0935', 'Juno', '704', 'WISE 0855', '']) expect(parsePlace(n), n).toBeNull()
  })
  it('turns a click back into the same place', () => {
    const at = toSky(12.3, 40.1, 331.1, -56.8, 59, 6.15), back = toPixel(at.ra, at.dec, 331.1, -56.8, 59, 6.15)
    expect(back.x).toBeCloseTo(12.3, 6); expect(back.y).toBeCloseTo(40.1, 6)
  })
})

describe('spectra', () => {
  it('starts with one image for each wavelength step, then more through time', () => {
    const shots = [...Array(9).keys()].flatMap((i) => [shot(1, 3, 61000 + i), shot(2, 3, 61000 + i)])
    expect(choose(shots, 1)).toHaveLength(2)
    expect(choose(shots, 4)).toHaveLength(8)
    expect(new Set(choose(shots, 4).filter((s) => s.band === 1).map((s) => s.mjd))).toContain(61008)
    expect(choose(shots, 1e9)).toHaveLength(18)
  })
  it('averages a step without favouring the fainter reading', () => {
    expect(average([point(1, 1, 1, 9), point(1, 1, 1, 11)])[0].mjy).toBeCloseTo(10, 0)
  })
  it('sees a flat spectrum as flat through every filter, and refuses to bridge holes', () => {
    const flat = Array.from({ length: 200 }, (_, i) => ({ um: 0.8 + i * 0.022, mjy: 5 }))
    for (const b of ['J', 'H', 'K', 'W1', 'W2']) expect(through(flat, b), b).toBeCloseTo(5, 6)
    expect(through(flat.filter((p) => p.um < 1.1 || p.um > 1.35), 'J')).toBeNull()
  })
  it('writes a table that says how it was made and which points to trust', () => {
    const t: Target = { key: 'k', name: 'A, "B"', moving: false, star: { source: 'Gaia DR3 1', pmra: 10, pmdec: -5 }, images: [] }
    const lines = toTable(t, [point(2, 1, 1.5, 3), point(1, 1, 1.0, 2, ['much light from a neighbour'])]).trim().split('\n'), data = lines.filter((l) => !l.startsWith('#'))
    expect(lines[0]).toContain('SPHEREx'); expect(lines[1]).toContain('Gaia DR3 1 motion 10, -5')
    expect(data).toHaveLength(3); expect(data[1]).toMatch(/^1,0\.05,2,0\.12,doubtful,much light/)
    for (const l of data) expect(l.split(',')).toHaveLength(data[0].split(',').length)
  })
})

describe('marking something that moved', () => {
  const c: Checked = { motion: { arcsec: 127, days: 5679, per_hour: 0.0009, per_year: 8.17, angle: 275, toward: 'west' }, star: null, bodies: [], silent: [], still: false, candidate: true }
  it('never calls anything a discovery', () => {
    expect(verdict(c)).toContain('unverified candidate, not a discovery')
    expect(verdict({ ...c, candidate: false, silent: ['the star catalogues'] })).toContain('could not finish')
    expect(verdict({ ...c, candidate: false, star: { name: 'Gaia DR3 1', apart: 1, mas_per_year: 8000 } })).toContain('Already known')
  })
  it('reports the earlier mark first', () => {
    const text = report({ ra: 2, dec: 2, mjd: 61000, from: 'SPHEREx' }, { ra: 1, dec: 1, mjd: 55320, from: 'WISE' }, c, 'http://x')
    expect(text.indexOf('WISE')).toBeLessThan(text.indexOf('SPHEREx image') === -1 ? text.indexOf('SPHEREx') : 1e9)
    expect(text).toMatch(/^Unverified candidate/)
  })
})

it('every page linked in the menu exists', () => {
  const html = readFileSync(new URL('../index.html', import.meta.url), 'utf8')
  for (const [, id] of html.matchAll(/<a href="#(\w+)" data-page/g)) expect(html).toContain(`<section id="${id}"`)
})
