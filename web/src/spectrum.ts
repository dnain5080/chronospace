import { $, escapeHtml } from './dom'
import filters from './filters.json'
import { draw, median, noise } from './pixels'
import { api, niceStep, Problem } from './search'
import { dateTime, parsePlace, shortDate } from './sky'

export interface Shot { id: string; band: number; um: number; mjd: number; ra: number; dec: number; release: string; visit: number; step: number; url: string; sun_au?: number; earth_au?: number; phase?: number }
export interface Reading { id: string; band: number; um: number; width: number; mjy?: number; err?: number; misfit?: number; near?: number; shift?: number | null; doubts?: string[]; flags?: string[]; problem?: string; stamp?: (number | null)[][] }
interface Published { band: string; survey: string; um: number; mjy: number }
export interface Target {
  key: string; name: string | null; moving: boolean; ra?: number; dec?: number; called?: string | null; type?: string | null
  star: { source: string; ra: number; dec: number; pmra: number; pmdec: number; epoch: number } | null; published?: Published[] | null; images: Shot[]
}
export interface Point { shot: Shot; r: Reading }

const PARALLEL = 5
const MB = 0.055 // one 3-arcminute cutout
const TYPES: Record<string, string> = { 'BrownD*': 'brown dwarf', Mira: 'pulsating red giant', 'BYDraV*': 'variable red dwarf', RedSG: 'red supergiant', 'HighPM*': 'fast-moving star', Star: 'star', '*': 'star', 'PM*': 'fast-moving star', Galaxy: 'galaxy', G: 'galaxy', Seyfert2: 'active galaxy', Seyfert1: 'active galaxy', AGN: 'active galaxy', QSO: 'quasar', PN: 'planetary nebula', Planet: 'planet of another star', 'WD*': 'white dwarf' }

/** Everything the server needs to measure one image. It remembers nothing between requests. */
export function measureQuery(t: Target, s: Shot): string {
  const q = new URLSearchParams({ url: s.url, ra: `${s.ra}`, dec: `${s.dec}`, mjd: `${s.mjd}` })
  if (!t.moving) { q.set('ra0', `${t.ra}`); q.set('dec0', `${t.dec}`) }
  if (t.star) q.set('itself', t.star.source)
  return q.toString()
}

function place(t: Target): string {
  const q = new URLSearchParams({ ra: `${t.ra}`, dec: `${t.dec}` }), s = t.star
  if (s) for (const [k, v] of Object.entries({ star_ra: s.ra, star_dec: s.dec, pmra: s.pmra, pmdec: s.pmdec, epoch: s.epoch })) q.set(k, `${v}`)
  return q.toString()
}

/** At most `per` images for each wavelength step, spread evenly through time. */
export function choose(shots: Shot[], per: number): Shot[] {
  const groups = new Map<string, Shot[]>()
  for (const s of [...shots].sort((a, b) => a.mjd - b.mjd)) {
    const k = `${s.band}/${s.step}`
    groups.set(k, [...(groups.get(k) ?? []), s])
  }
  // One image per step: take the middle one. More: first to last, evenly.
  return [...groups.values()].flatMap((g) => g.length <= per ? g : Array.from({ length: per }, (_, i) => g[per === 1 ? g.length >> 1 : Math.round((i * (g.length - 1)) / (per - 1))]))
}

/** One value per wavelength step: the average, weighted by how precise each reading is. */
export function average(points: Point[]) {
  const groups = new Map<string, Point[]>()
  for (const p of points) groups.set(`${p.shot.band}/${p.shot.step}`, [...(groups.get(`${p.shot.band}/${p.shot.step}`) ?? []), p])
  return [...groups.entries()].map(([k, g]) => {
    // Readings share a relative error, so weighting by it alone would favour the fainter ones.
    const mid = median(g.map((p) => p.r.mjy!)) || 1
    const w = g.map((p) => 1 / Math.max(p.r.err!, 0.06 * Math.abs(mid)) ** 2), sum = w.reduce((a, b) => a + b, 0)
    const mjy = g.reduce((s, p, i) => s + w[i] * p.r.mjy!, 0) / sum
    const spread = g.length > 1 ? Math.sqrt(g.reduce((s, p, i) => s + w[i] * (p.r.mjy! - mjy) ** 2, 0) / sum / (g.length - 1)) : 0
    return { band: Number(k.split('/')[0]), um: g.reduce((s, p, i) => s + w[i] * p.r.um, 0) / sum, mjy, err: Math.max(1 / Math.sqrt(sum), spread), n: g.length }
  }).sort((a, b) => a.um - b.um)
}

/** What another telescope's filter would have seen of our spectrum. Null until our points cover the filter. */
export function through(mean: { um: number; mjy: number }[], band: string): number | null {
  const f = (filters.filters as Record<string, { um: number[]; through: number[]; photons: boolean }>)[band]
  const pts = [...mean].sort((a, b) => a.um - b.um)
  let sum = 0, used = 0, all = 0
  f.um.forEach((um, i) => {
    const w = f.through[i] * (f.photons ? 1 / um : 1 / um ** 2)
    all += w
    const k = pts.findIndex((p) => p.um >= um), b = pts[k], a = pts[k - 1]
    if (!a || !b || b.um - a.um > 0.06 * um) return // never bridge a hole in the spectrum
    sum += w * (a.mjy + ((b.mjy - a.mjy) * (um - a.um)) / (b.um - a.um || 1)); used += w
  })
  return used > 0.8 * all ? sum / used : null
}
export function compare(points: Point[], known: Published[]) {
  const mean = average(points)
  return known.map((k) => ({ ...k, ours: through(mean, k.band) }))
}

export function toTable(t: Target, points: Point[]): string {
  const q = (v: unknown) => (/[",\n]/.test(String(v)) ? `"${String(v).replace(/"/g, '""')}"` : String(v ?? ''))
  const head = ['wavelength_um', 'width_um', 'flux_mjy', 'flux_err_mjy', 'use', 'doubts', 'flags', 'misfit', 'neighbour_share', 'shift_arcsec', 'mjd_utc_mid', 'ra_deg', 'dec_deg', 'detector', 'release', 'sun_au', 'spherex_au', 'phase_deg', 'nasa_observation', 'nasa_file']
  const notes = [
    `Wanderer spectrum of ${t.name ?? t.key}. Made from NASA SPHEREx images (IRSA).`,
    `Followed with: ${t.moving ? 'IRSA Moving Object Search Tool positions' : t.star ? `${t.star.source} motion ${t.star.pmra.toFixed(0)}, ${t.star.pmdec.toFixed(0)} mas/yr` : 'fixed position, no catalogued motion'}.`,
    'Forced fit of a Gaussian 0.8 times the PSF_FWHM in each image, divided by 0.96 for light in the wings. Errors include a 6% floor. Wavelengths are from the file lookup table (WCS-WAVE).',
    'Not NASA photometry. For publication, confirm with the IRSA Spectrophotometry Tool.', 'read with: astropy.table.Table.read(file, format="ascii.csv", comment="#")']
  const rows = [...points].sort((a, b) => a.r.um - b.r.um).map(({ shot: s, r }) => [r.um, r.width, r.mjy ?? '', r.err ?? '', r.problem ? 'no' : r.doubts!.length ? 'doubtful' : 'yes', r.problem ?? r.doubts!.join('; '), (r.flags ?? []).join(' '),
    r.misfit ?? '', r.near ?? '', r.shift ?? '', s.mjd.toFixed(6), s.ra, s.dec, s.band, s.release, s.sun_au ?? '', s.earth_au ?? '', s.phase ?? '', s.id, s.url].map(q).join(','))
  return [...notes.map((n) => `# ${n}`), head.join(','), ...rows].join('\n') + '\n'
}

export function save(name: string, text: string, type = 'text/csv') {
  const a = document.createElement('a')
  a.href = URL.createObjectURL(new Blob([text], { type }))
  a.download = name
  a.click()
  setTimeout(() => URL.revokeObjectURL(a.href), 1000)
}

/** One object's light at every SPHEREx wavelength, measured where the object was in each image. */
export class SpectrumPage {
  private target?: Target
  private points: Point[] = []
  private asked = new Set<string>()
  private chosen?: Point
  private abort = new AbortController()
  private opened = ''
  private active = false
  private busy = false
  private failed = 0

  constructor(private root: HTMLElement, go: (hash: string) => void) {
    const form = $<HTMLFormElement>('#m-form', root), input = $<HTMLInputElement>('#m-query', root)
    form.onsubmit = (e) => {
      e.preventDefault()
      const text = input.value.trim(), at = parsePlace(text)
      if (!text) { this.say('Type a name or a position first.'); input.focus(); return }
      this.opened = ''
      go(`#spectrum/${encodeURIComponent(at ? `${at.ra.toFixed(5)},${at.dec.toFixed(5)}` : text)}`)
    }
    $('#m-more', root).onclick = () => void this.measure(4)
    $('#m-all', root).onclick = () => void this.measure(1e9)
    $('#m-stop', root).onclick = () => { this.abort.abort(); this.busy = false; this.render() }
    $<HTMLSelectElement>('#m-visit', root).onchange = () => { this.chosen = undefined; this.render(); void this.measure(1) }
    for (const id of ['#m-doubtful', '#m-log', '#m-average']) $<HTMLInputElement>(id, root).onchange = () => this.render()
    $('#m-csv', root).onclick = () => this.target && save(`wanderer-spectrum-${(this.target.name ?? this.target.key).replace(/[^\w.+-]+/g, '-')}.csv`, toTable(this.target, this.points))
    $('#m-chart', root).onclick = (e) => { const p = this.under(e); if (p) this.pick(p) }
    $('#m-chart', root).onkeydown = (e) => {
      if (e.key !== 'ArrowLeft' && e.key !== 'ArrowRight') return
      const list = this.shown().sort((a, b) => a.r.um - b.r.um), i = list.indexOf(this.chosen!)
      if (!list.length) return
      e.preventDefault()
      this.pick(list[(i + (e.key === 'ArrowRight' ? 1 : -1) + list.length) % list.length])
    }
  }

  close() { this.active = false; this.abort.abort(); if (this.busy) { this.opened = ''; this.busy = false } }

  async open(where = '') {
    this.active = true
    if (where === this.opened && this.target) return
    this.abort.abort()
    this.abort = new AbortController()
    const { signal } = this.abort
    Object.assign(this, { opened: where, target: undefined, points: [], asked: new Set(), chosen: undefined, busy: false, failed: 0 })
    if (!where) { this.root.dataset.state = 'empty'; this.say(''); return }
    this.root.dataset.state = 'loading'
    const at = parsePlace(where)
    $<HTMLInputElement>('#m-query', this.root).value = where.replace(/,(?=\S)/, ', ')
    this.say('Looking it up, working out how it moves, and listing the images that show it. This takes up to a minute.')
    try {
      const t = (await (await api(`target?${at ? `ra=${at.ra}&dec=${at.dec}` : `name=${encodeURIComponent(where)}`}`, signal)).json()) as Target
      if (signal.aborted) return
      if (!t.images.length) throw new Problem('SPHEREx has no released images of this yet.')
      this.target = t
      this.root.dataset.state = 'ready'
      this.describe(t)
      if (!t.moving) void api(`published?${place(t)}`, signal).then((r) => r.json()).then((j: { published: Published[] }) => { t.published = j.published }).catch(() => { t.published = null })
        .then(() => { if (this.target === t) this.render() })
      await this.measure(1)
    } catch (e) {
      if (signal.aborted) return
      this.opened = ''
      this.root.dataset.state = 'empty'
      this.say(e instanceof Problem ? e.message : 'Something went wrong while looking this up. Try again.')
    }
  }

  private say(text: string) { $('#m-status', this.root).textContent = text }

  private describe(t: Target) {
    $('#m-title', this.root).textContent = t.name ?? `${t.ra!.toFixed(4)}, ${t.dec! < 0 ? '−' : '+'}${Math.abs(t.dec!).toFixed(4)}`
    const first = Math.min(...t.images.map((i) => i.mjd)), last = Math.max(...t.images.map((i) => i.mjd)), lines: string[] = []
    if (t.called) lines.push(`Matched to ${t.called}${t.type ? `, ${TYPES[t.type] ?? `type ${t.type}`}` : ''}.`)
    if (t.moving) lines.push('It moves across the sky, so each image is measured where JPL’s orbit puts it at that moment.')
    else if (t.star) {
      const pm = Math.hypot(t.star.pmra, t.star.pmdec) / 1000, total = (pm * (last - first)) / 365.25
      lines.push(`Followed with its motion from ${t.star.source.split(' ')[0] === 'Gaia' ? 'Gaia' : 'WISE'}: ${pm < 0.1 ? 'less than 0.1' : pm.toFixed(1)} arcseconds a year${total > 1 ? `, or ${total.toFixed(1)} arcseconds between the first and last image` : ''}.`)
    } else lines.push('No catalogued star sits exactly here, so it is measured at a fixed position. A galaxy or nebula wider than a few arcseconds will come out too faint.')
    $('#m-about', this.root).textContent = lines.join(' ')
    const visit = $<HTMLSelectElement>('#m-visit', this.root), n = Math.max(...t.images.map((i) => i.visit)) + 1
    const label = (v: number) => { const g = t.images.filter((i) => i.visit === v); return { n: g.length, text: `${shortDate(iso(g[0].mjd))}, ${g.length} images` } }
    const list = Array.from({ length: n }, (_, v) => ({ v, ...label(v) }))
    // An asteroid's brightness changes with its distance, so its visits are not mixed unless asked.
    visit.innerHTML = `${n > 1 ? '<option value="all">All dates together</option>' : ''}${list.map((l) => `<option value="${l.v}">${l.text}</option>`).join('')}`
    visit.value = t.moving || n === 1 ? String(list.sort((a, b) => b.n - a.n)[0].v) : 'all'
    $('#m-visit-hint', this.root).textContent = t.moving && n > 1 ? 'It was at a different distance on each visit, so its brightness differs too.' : ''
  }

  private pool() {
    const v = $<HTMLSelectElement>('#m-visit', this.root).value
    return this.target!.images.filter((i) => v === 'all' || i.visit === Number(v))
  }
  private inPool(p: Point) { const v = $<HTMLSelectElement>('#m-visit', this.root).value; return v === 'all' || p.shot.visit === Number(v) }
  private shown() {
    const doubtful = $<HTMLInputElement>('#m-doubtful', this.root).checked
    return this.points.filter((p) => this.inPool(p) && p.r.mjy !== undefined && (doubtful || !p.r.doubts!.length))
  }
  /** For wavelength steps without one clean measurement: the next image not tried yet. */
  private gaps() {
    const key = (s: Shot) => `${s.band}/${s.step}`, clean = new Set(this.points.filter((p) => p.r.doubts && !p.r.doubts.length && this.inPool(p)).map((p) => key(p.shot)))
    const next = new Map<string, Shot>()
    for (const s of this.pool()) if (!clean.has(key(s)) && !next.has(key(s)) && !this.asked.has(`${s.band}/${s.id}`)) next.set(key(s), s)
    return [...next.values()]
  }
  private left(per: number) { return choose(this.pool(), per).filter((s) => !this.asked.has(`${s.band}/${s.id}`)) }

  private async measure(per: number, again = 2, list?: Shot[]) {
    if (this.busy || !this.target) return
    const queue = list ?? this.left(per), total = queue.length, t = this.target
    if (this.abort.signal.aborted) this.abort = new AbortController()
    const { signal } = this.abort
    if (!total) { this.render(); return }
    this.busy = true
    this.render()
    let done = 0, problem: unknown
    this.say(list ? `Filling gaps with ${total} other images` : `Measuring ${total} images`)
    await Promise.all(Array.from({ length: PARALLEL }, async () => {
      for (let s = queue.shift(); s && !signal.aborted; s = queue.shift()) {
        try {
          const r = (await (await api(`flux?${measureQuery(t, s)}`, signal)).json()) as Reading
          if (signal.aborted) return
          this.asked.add(`${s.band}/${s.id}`)
          this.points.push({ shot: s, r: { ...r, um: r.um ?? s.um } })
        } catch (e) { if (!signal.aborted) { problem = e; this.failed++ } }
        done++
        if (!signal.aborted) { this.say(list ? `Filling gaps with other images: ${done} of ${total}` : `Measured ${done} of ${total} images`); if (done % 5 === 0) this.render() }
      }
    }))
    if (signal.aborted || this.target !== t) return
    this.busy = false
    if (!this.points.length && problem) { this.render(); this.say(problem instanceof Problem ? problem.message : 'The images could not be measured. Try again.'); return }
    const holes = again && !problem ? this.gaps() : []
    if (holes.length && this.active) return void this.measure(per, again - 1, holes)
    this.render()
  }

  private render() {
    if (!this.target || !this.active) return
    const mine = this.points.filter((p) => this.inPool(p)), good = mine.filter((p) => p.r.mjy !== undefined && !p.r.doubts!.length)
    const doubtful = mine.filter((p) => p.r.doubts?.length), bad = mine.filter((p) => p.r.problem)
    if (!this.busy && mine.length) {
      const why = new Map<string, number>()
      for (const p of bad) why.set(p.r.problem!, (why.get(p.r.problem!) ?? 0) + 1)
      this.say(`${good.length} clean measurements, ${doubtful.length} doubtful${bad.length ? `, ${bad.length} not possible (${[...why].map(([w, n]) => `${n} ${w}`).join(', ')})` : ''}.${this.failed ? ` ${this.failed} images did not arrive.` : ''}`)
    }
    const more = this.left(4).length, all = this.left(1e9).length
    const set = (id: string, n: number, text: string) => { const b = $<HTMLButtonElement>(id, this.root); b.hidden = this.busy || !n; b.textContent = `${text} ${n} more images, ${Math.max(1, Math.round(n * MB))} MB` }
    set('#m-more', all > more * 1.2 ? more : 0, 'Make it sharper:')
    set('#m-all', all, 'Use everything:')
    $('#m-stop', this.root).hidden = !this.busy
    $<HTMLButtonElement>('#m-csv', this.root).disabled = !mine.length
    this.chart()
    this.table(good)
    this.detail()
  }

  private spots: { p: Point; x: number; y: number }[] = []
  private chart() {
    const box = $('#m-chart', this.root), pts = this.shown(), known = this.target!.published ?? []
    if (pts.length < 2) { this.spots = []; box.innerHTML = `<p class="quiet">${this.busy ? 'The first points appear in a few seconds.' : 'There are not enough clean measurements to draw a spectrum.'}</p>`; return }
    const wide = Math.max(320, box.clientWidth), W = wide, H = Math.round(Math.min(460, Math.max(300, wide * 0.5))), L = 58, B = 44, T = 12, R = 14
    const log = $<HTMLInputElement>('#m-log', this.root).checked, ys = pts.map((p) => p.r.mjy!).sort((a, b) => a - b), q = (f: number) => ys[Math.round(f * (ys.length - 1))]
    const x0 = 0.7, x1 = 5.05, X = (v: number) => L + ((v - x0) / (x1 - x0)) * (W - L - R)
    let top = Math.max(q(0.985) * 1.12, ...known.filter((k) => k.mjy < q(0.985) * 2).map((k) => k.mjy * 1.08), 2 * median(pts.map((p) => p.r.err!)))
    let low = Math.min(0, q(0.02) * 1.1)
    if (log) { const up = ys.filter((v) => v > 0); low = Math.max(top / 1e4, (up[Math.floor(up.length * 0.03)] ?? top / 100) * 0.7); top *= 1.1 }
    const f = (v: number) => (log ? Math.log10(Math.max(v, low)) : v), Y = (v: number) => T + (1 - (f(v) - f(low)) / (f(top) - f(low))) * (H - T - B)
    const step = niceStep((top - low) / 5), digits = Math.max(0, -Math.floor(Math.log10(step)))
    const ticks = log ? [1, 2, 5].flatMap((m) => Array.from({ length: 12 }, (_, e) => m * 10 ** (e - 6))).filter((v) => v >= low && v <= top)
      : Array.from({ length: Math.floor(top / step) - Math.ceil(low / step) + 1 }, (_, i) => (Math.ceil(low / step) + i) * step)
    const inside = (v: number) => v >= low && v <= top, clamp = (v: number) => Math.min(top, Math.max(low, v))
    this.spots = pts.filter((p) => inside(p.r.mjy!)).map((p) => ({ p, x: X(p.r.um), y: Y(p.r.mjy!) }))
    const over = pts.length - this.spots.length
    const mean = $<HTMLInputElement>('#m-average', this.root).checked ? average(pts.filter((p) => !p.r.doubts!.length)) : []
    const lines = [1, 2, 3, 4, 5, 6].map((b) => mean.filter((m) => m.band === b && inside(m.mjy)).map((m) => `${X(m.um).toFixed(1)},${Y(m.mjy).toFixed(1)}`).join(' '))
    box.innerHTML = `<svg viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" role="img" aria-label="Spectrum: brightness in millijansky against wavelength from 0.7 to 5 micrometres, ${pts.length} measurements. The CSV file holds every value.">
      ${ticks.map((v) => `<line x1="${L}" x2="${W - R}" y1="${Y(v)}" y2="${Y(v)}" class="grid"/><text x="${L - 8}" y="${Y(v) + 4}" text-anchor="end">${log ? Number(v.toPrecision(2)) : v.toFixed(digits)}</text>`).join('')}
      ${[1, 2, 3, 4, 5].map((v) => `<text x="${X(v)}" y="${H - B + 18}" text-anchor="middle">${v}</text>`).join('')}
      <text x="${(L + W - R) / 2}" y="${H - 6}" text-anchor="middle" class="name">Wavelength (µm)</text>
      <text transform="translate(13 ${(T + H - B) / 2}) rotate(-90)" text-anchor="middle" class="name">Brightness (mJy)</text>
      ${this.spots.map(({ p, x }) => `<line x1="${x}" x2="${x}" y1="${Y(clamp(p.r.mjy! + p.r.err!))}" y2="${Y(clamp(p.r.mjy! - p.r.err!))}" class="bar${p.r.doubts!.length ? ' doubt' : ''}"/>`).join('')}
      ${lines.filter((l) => l.includes(' ')).map((l) => `<polyline points="${l}" class="mean"/>`).join('')}
      ${this.spots.map(({ p, x, y }) => `<circle cx="${x}" cy="${y}" r="${p === this.chosen ? 6 : 3.6}" class="${p.r.doubts!.length ? 'doubt' : 'good'}${p === this.chosen ? ' chosen' : ''}"/>`).join('')}
      ${known.filter((k) => inside(k.mjy)).map((k) => `<g class="known"><title>${k.survey} ${k.band}: ${k.mjy} mJy</title><path d="M${X(k.um)} ${Y(k.mjy) - 8}l8 8l-8 8l-8 -8z"/><text x="${X(k.um)}" y="${Y(k.mjy) - 13}" text-anchor="middle">${k.band}</text></g>`).join('')}
    </svg>${over ? `<p class="hint">${over} outlying point${over > 1 ? 's are' : ' is'} beyond the edge of the graph. The CSV file has ${over > 1 ? 'them' : 'it'}.</p>` : ''}`
    $('#m-legend', this.root).innerHTML = `<li><i class="good"></i>One image</li>${pts.some((p) => p.r.doubts!.length) ? '<li><i class="doubt"></i>Doubtful</li>' : ''}${mean.length ? '<li><i class="mean"></i>Average of the clean ones</li>' : ''}${known.some((k) => inside(k.mjy)) ? '<li><i class="known"></i>Published by 2MASS or WISE</li>' : ''}`
  }

  private under(e: MouseEvent) {
    const svg = this.root.querySelector('#m-chart svg')
    if (!svg) return
    const b = svg.getBoundingClientRect(), k = svg.clientWidth ? Number(svg.getAttribute('width')) / b.width : 1, x = (e.clientX - b.left) * k, y = (e.clientY - b.top) * k
    const near = this.spots.map((s) => ({ s, d: Math.hypot(s.x - x, s.y - y) })).sort((a, b) => a.d - b.d)[0]
    return near && near.d < 26 ? near.s.p : undefined
  }
  private pick(p: Point) { this.chosen = p; this.chart(); this.detail() }

  private table(good: Point[]) {
    const known = this.target!.published, box = $('#m-check', this.root)
    if (this.target!.moving) { box.innerHTML = '<p class="hint">Asteroids change brightness as they spin and as their distance changes, so there is no fixed published value to compare with.</p>'; return }
    if (known === undefined) { box.innerHTML = '<p class="hint">Asking the 2MASS and WISE catalogues.</p>'; return }
    if (known === null) { box.innerHTML = '<p class="hint">The 2MASS and WISE catalogues did not answer, so this check is missing.</p>'; return }
    if (!known.length) { box.innerHTML = '<p class="hint">2MASS and WISE have no usable brightness for this object.</p>'; return }
    box.innerHTML = `<table><thead><tr><th scope="col">Survey</th><th scope="col">Published</th><th scope="col">Here</th><th scope="col">Ratio</th></tr></thead><tbody>${compare(good, known).map((c) =>
      `<tr><th scope="row">${c.survey} ${c.band}</th><td>${num(c.mjy)}</td><td>${c.ours === null ? 'not covered' : num(c.ours)}</td><td>${c.ours === null ? '' : (c.ours / c.mjy).toFixed(2)}</td></tr>`).join('')}</tbody></table>
      <p class="hint">In mJy. Our spectrum is averaged over each telescope’s own filter, so 1.00 means full agreement. SPHEREx stops at 5 µm and sees only 84% of the W2 filter. Stars that vary can differ, because the surveys looked years earlier.</p>`
  }

  private detail() {
    const box = $('#m-point', this.root), p = this.chosen
    if (!p) { box.innerHTML = '<p class="hint">Click a point to see the pixels it came from.</p>'; return }
    const { r, shot: s } = p, rows: [string, string][] = [['Date', dateTime(iso(s.mjd))], ['Wavelength', `${r.um.toFixed(3)} µm`], ['Brightness', `${num(r.mjy!)} ± ${num(r.err!)} mJy`], ['Verdict', r.doubts!.length ? r.doubts!.join(', ') : r.mjy! < 3 * r.err! ? 'clean, but too faint to be sure it is there' : 'clean'],
      ['Light from neighbours', `${Math.round(r.near! * 100)}%`], ...(r.shift == null ? [] : [['Found this far from the prediction', `${r.shift.toFixed(1)}″`] as [string, string]]), ...(s.sun_au ? [['Distance from the Sun', `${s.sun_au.toFixed(2)} AU`] as [string, string]] : [])]
    box.innerHTML = `<canvas role="img" aria-label="The 11 by 11 pixels around the object in this image"></canvas><dl class="facts">${rows.map(([k, v]) => `<div><dt>${k}</dt><dd>${escapeHtml(v)}</dd></div>`).join('')}</dl><a href="${escapeHtml(s.url)}" target="_blank" rel="noopener">Original NASA file (large)</a>`
    const flat = Float32Array.from(r.stamp!.flat().map((v) => v ?? NaN)), n = noise(flat) || 0.05, peak = Math.max(...flat.filter(Number.isFinite), 5 * n)
    draw($<HTMLCanvasElement>('canvas', box), flat, r.stamp!.length, -2 * n, peak, Math.max(2 * n, peak / 20))
  }
}

const iso = (mjd: number) => new Date((mjd - 40587) * 864e5).toISOString()
const num = (v: number) => (Math.abs(v) >= 100 ? v.toFixed(0) : Number(v.toPrecision(3)).toString())
