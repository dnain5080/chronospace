import { $, escapeHtml, typing } from './dom'
import { centreFlux, draw, median, noise, stack, subtract } from './pixels'
import { dateTime, shortDate, toPixel } from './sky'

interface Listed { id: string; time_utc: string; mjd: number; um: number; collection: string; source_url: string }
interface Found { ra: number; dec: number; size: number; band: number; pixels: number; arcsec_per_pixel: number; images: Listed[] }
interface Info { id: string; um: number; width_um: number; astrometry_ok: boolean; too_bright: boolean; masked_fraction: number; flags: Record<string, number>; time_utc: string; mjd: number }
interface Frame { listed: Listed; info: Info; data: Float32Array }
interface Visit { frames: Frame[]; data: Float32Array; mjd: number; label: string }
interface Stars { epoch: number; stars: number[][] }
export interface Query { ra: number; dec: number; size: number; band: number }

const VISIT_GAP_DAYS = 20
const PARALLEL = 5

export class Problem extends Error {}

export async function api(path: string, signal: AbortSignal): Promise<Response> {
  let r: Response
  try { r = await fetch(`api/${path}`, { signal }) } catch (e) {
    if (signal.aborted) throw e
    throw new Problem('The search server is not running. Start it with “.venv/bin/python -m server” in the wanderer folder, then try again.')
  }
  const kind = r.headers.get('content-type') ?? ''
  if (r.ok && !kind.includes('html')) return r
  if (kind.includes('json')) throw new Problem(((await r.json()) as { error: string }).error)
  throw new Problem('The search server is not running. Start it with “.venv/bin/python -m server” in the wanderer folder, then try again.')
}

/** The main tool: any patch of sky, played as a short film. */
export class SearchPage {
  private found?: Found
  private frames: Frame[] = []
  private visits: Visit[] = []
  private stars?: Stars
  private spectrum = new Map<string, { um: number; mjy: number; err: number }>()
  private abort = new AbortController()
  private mode: 'images' | 'visits' | 'difference' = 'images'
  private at = 0
  private timer = 0
  private sigma = 0.05
  private busy = false
  private active = false

  constructor(private root: HTMLElement) {
    $('#s-play', root).onclick = () => (this.timer ? this.stop() : this.play())
    $<HTMLInputElement>('#s-when', root).oninput = (e) => { this.stop(); this.at = Number((e.target as HTMLInputElement).value); this.render() }
    $('#s-prev', root).onclick = () => { this.stop(); this.step(-1) }
    $('#s-next', root).onclick = () => { this.stop(); this.step(1) }
    $<HTMLSelectElement>('#s-speed', root).onchange = () => { if (this.timer) { this.stop(); this.play() } }
    root.querySelectorAll<HTMLInputElement>('input[name=smode]').forEach((r) => (r.onchange = () => {
      this.mode = r.value as typeof this.mode
      this.stop(); this.at = 0; this.render()
    }))
    for (const id of ['#s-contrast', '#s-gaia', '#s-cross', '#s-from', '#s-to']) $<HTMLInputElement>(id, root).oninput = () => this.render()
    $('#s-all', root).onclick = () => void this.otherBands()
    $('#s-copy', root).onclick = async () => {
      try { await navigator.clipboard.writeText(location.href); $('#s-copy', root).textContent = 'Link copied' }
      catch { $('#s-copy', root).textContent = 'Copy the address bar instead' }
      setTimeout(() => ($('#s-copy', root).textContent = 'Copy link to this patch'), 2500)
    }
    addEventListener('keydown', (e) => {
      if (!this.active || typing(e) || e.metaKey || e.ctrlKey) return
      if (e.key === 'ArrowRight') { this.stop(); this.step(1) }
      else if (e.key === 'ArrowLeft') { this.stop(); this.step(-1) }
      else if (e.key === ' ') this.timer ? this.stop() : this.play()
      else return
      e.preventDefault()
    })
    new ResizeObserver(() => this.active && this.found && this.render()).observe($('#s-stage', root))
  }

  close() { this.active = false; this.stop(); this.abort.abort() }

  async open(q: Query) {
    this.active = true
    this.stop()
    this.abort.abort()
    const { signal } = (this.abort = new AbortController())
    const samePlace = this.found && this.found.ra === q.ra && this.found.dec === q.dec && this.found.size === q.size
    if (!samePlace) { this.spectrum.clear(); this.stars = undefined }
    Object.assign(this, { found: undefined, frames: [], visits: [], at: 0, busy: true })
    this.root.dataset.state = 'loading'
    this.say('Asking NASA’s archive which images cover this patch')
    const where = `ra=${q.ra}&dec=${q.dec}&size=${q.size}`
    try {
      const found = (await (await api(`search?${where}&band=${q.band}`, signal)).json()) as Found
      if (!found.images.length) {
        this.root.dataset.state = 'empty'
        this.say('SPHEREx has no released images of this patch in this band yet. Try another band, or one of the example targets.')
        return
      }
      this.found = found
      this.root.dataset.state = 'ready'
      if (!this.stars) void api(`stars?${where}`, signal).then((r) => r.json()).then((s: Stars) => { this.stars = s; this.render() })
        .catch(() => { if (!signal.aborted) $('#s-gaia-note', this.root).textContent = 'Gaia stars are unavailable right now.' })
      const failed = await this.load(found, signal, (f) => { this.frames.push(f); this.frames.sort((a, b) => a.info.mjd - b.info.mjd); this.collect() })
      this.busy = false
      if (!this.frames.length) throw new Problem('NASA’s archive listed images but none could be downloaded. Try again in a minute.')
      this.say(`${this.frames.length} images from ${shortDate(this.frames[0].info.time_utc)} to ${shortDate(this.frames.at(-1)!.info.time_utc)}.${failed ? ` ${failed} could not be downloaded.` : ''}`)
      this.collect()
    } catch (e) {
      if (signal.aborted) return
      this.busy = false
      this.root.dataset.state = this.frames.length ? 'ready' : 'empty'
      this.say(e instanceof Problem ? e.message : 'Something went wrong while loading this patch. Search again to retry.')
    }
  }

  /** Download every listed image, a few at a time. Returns how many failed. */
  private async load(found: Found, signal: AbortSignal, add: (f: Frame) => void) {
    const queue = [...found.images]
    let failed = 0, done = 0, problem: unknown
    await Promise.all(Array.from({ length: PARALLEL }, async () => {
      for (let item = queue.shift(); item && !signal.aborted; item = queue.shift()) {
        try {
          const r = await api(`frame?ra=${found.ra}&dec=${found.dec}&size=${found.size}&band=${found.band}&id=${item.id}`, signal)
          const info = JSON.parse(r.headers.get('x-frame-info')!) as Info
          const data = new Float32Array(await r.arrayBuffer())
          if (signal.aborted) return
          const f = { listed: item, info, data }
          const mjy = info.astrometry_ok ? centreFlux(data, found.pixels, found.arcsec_per_pixel) : null
          if (mjy !== null) this.spectrum.set(`${found.band}/${item.id}`, { um: info.um, mjy, err: noise(data) * Math.sqrt(13) * (found.arcsec_per_pixel / 206264.806) ** 2 * 1e9 })
          add(f)
        } catch (e) { if (!signal.aborted) { failed++; problem = e } }
        done++
        if (!signal.aborted) this.say(`Loading images: ${done} of ${found.images.length}`)
      }
    }))
    if (!signal.aborted && failed === found.images.length) throw problem
    return failed
  }

  private async otherBands() {
    const found = this.found
    if (!found || this.busy) return
    this.busy = true
    this.render()
    const { signal } = this.abort
    try {
      for (let band = 1; band <= 6; band++) {
        if (band === found.band || [...this.spectrum.keys()].some((k) => k.startsWith(`${band}/`))) continue
        const other = (await (await api(`search?ra=${found.ra}&dec=${found.dec}&size=${found.size}&band=${band}`, signal)).json()) as Found
        if (other.images.length) await this.load(other, signal, () => this.renderSpectrum())
      }
      this.say('All six bands are loaded into the spectrum.')
    } catch (e) { if (!signal.aborted) this.say(e instanceof Problem ? e.message : 'The other bands could not be loaded.') }
    if (!signal.aborted) { this.busy = false; this.render() }
  }

  private say(text: string) { $('#s-status', this.root).textContent = text }

  /** Group images into visits: SPHEREx returns to a patch about every six months. */
  private collect() {
    this.sigma = median(this.frames.map((f) => noise(f.data))) || 0.05
    const groups: Frame[][] = []
    for (const f of this.frames.filter((f) => f.info.astrometry_ok)) {
      const g = groups.at(-1)
      if (g && f.info.mjd - g.at(-1)!.info.mjd < VISIT_GAP_DAYS) g.push(f)
      else groups.push([f])
    }
    this.visits = groups.map((frames) => ({
      frames, data: stack(frames.map((f) => f.data)), mjd: frames.reduce((s, f) => s + f.info.mjd, 0) / frames.length,
      label: `${shortDate(frames[0].info.time_utc)}${frames.length > 1 ? ` to ${shortDate(frames.at(-1)!.info.time_utc)}` : ''}, ${frames.length} image${frames.length > 1 ? 's' : ''} added`,
    }))
    for (const [id, pick] of [['#s-from', 0], ['#s-to', this.visits.length - 1]] as const) {
      const s = $<HTMLSelectElement>(id, this.root), old = this.busy ? '' : s.value
      s.innerHTML = this.visits.map((v, i) => `<option value="${i}">${escapeHtml(v.label)}</option>`).join('')
      s.value = old && Number(old) < this.visits.length ? old : String(pick)
    }
    this.render()
  }

  private get length() { return this.mode === 'images' ? this.frames.length : this.mode === 'visits' ? this.visits.length : 1 }
  private step(n: number) { if (this.length) { this.at = (this.at + n + this.length) % this.length; this.render() } }
  private play() {
    if (this.length < 2) return
    this.timer = window.setInterval(() => this.step(1), 1000 / Number($<HTMLSelectElement>('#s-speed', this.root).value))
    this.render()
  }
  private stop() { clearInterval(this.timer); this.timer = 0; $('#s-play', this.root).textContent = 'Play' }

  private render() {
    if (!this.found || !this.active) return
    const { pixels, arcsec_per_pixel: scale } = this.found
    this.root.dataset.mode = this.mode
    this.at = Math.min(this.at, Math.max(0, this.length - 1))
    const when = $<HTMLInputElement>('#s-when', this.root)
    when.max = String(Math.max(0, this.length - 1))
    when.value = String(this.at)
    $('#s-play', this.root).textContent = this.timer ? 'Pause' : 'Play'
    const high = 2 ** Number($<HTMLInputElement>('#s-contrast', this.root).value)
    let image: Float32Array | undefined, sigma = this.sigma, mjd = 0, caption = '', facts: [string, string][] = [], source = ''
    if (this.mode === 'images') {
      const f = this.frames[this.at]
      if (f) {
        image = f.data; mjd = f.info.mjd; source = f.listed.source_url
        caption = `${dateTime(f.info.time_utc)}, ${f.info.um.toFixed(3)} µm`
        const flags = Object.entries(f.info.flags).filter(([n]) => !['SOURCE', 'FULLSAMPLE'].includes(n)).sort((a, b) => b[1] - a[1]).slice(0, 4)
        facts = [['Image', `${this.at + 1} of ${this.frames.length}`], ['Date', dateTime(f.info.time_utc)],
          ['Wavelength at the centre', `${f.info.um.toFixed(3)} µm`], ['Release', f.listed.collection === 'spherex_dr1' ? 'DR1' : 'QR3'],
          ['Pixels hidden as bad', `${(100 * f.info.masked_fraction).toFixed(1)}%`],
          ['Flagged pixels', flags.length ? flags.map(([n, c]) => `${n.toLowerCase().replace(/_/g, ' ')} ${c}`).join(', ') : 'none'],
          ['Position solution', f.info.astrometry_ok ? 'good' : 'poor, left out of visits']]
      }
    } else if (this.mode === 'visits') {
      const v = this.visits[this.at]
      if (v) {
        image = v.data; mjd = v.mjd; sigma /= Math.sqrt(v.frames.length)
        caption = v.label
        facts = [['Visit', `${this.at + 1} of ${this.visits.length}`], ['Images added', String(v.frames.length)],
          ['Wavelengths', `${Math.min(...v.frames.map((f) => f.info.um)).toFixed(2)} to ${Math.max(...v.frames.map((f) => f.info.um)).toFixed(2)} µm`]]
      }
    } else {
      const a = this.visits[Number($<HTMLSelectElement>('#s-from', this.root).value)], b = this.visits[Number($<HTMLSelectElement>('#s-to', this.root).value)]
      if (a && b && a !== b) {
        image = subtract(b.data, a.data); mjd = b.mjd; sigma *= Math.hypot(1 / Math.sqrt(a.frames.length), 1 / Math.sqrt(b.frames.length))
        caption = 'Bright: only in the later visit. Dark: only in the earlier one'
        facts = [['Later visit', b.label], ['Earlier visit', a.label]]
      } else caption = this.visits.length < 2 ? 'Only one visit so far, so there is nothing to subtract' : 'Choose two different visits'
    }
    const canvas = $<HTMLCanvasElement>('#s-sky', this.root)
    if (image) {
      if (this.mode === 'difference') draw(canvas, image, pixels, -high * sigma, high * sigma, 3 * sigma)
      else draw(canvas, image, pixels, -2 * sigma, high * sigma, 2 * sigma)
    } else canvas.getContext('2d')!.clearRect(0, 0, canvas.width, canvas.height)
    $('#s-caption', this.root).textContent = caption
    const over = this.frames.filter((f) => f.info.too_bright).length
    $('#s-bright', this.root).textContent = over ? `The object at the centre overloaded the detector in ${over} of ${this.frames.length} images. NASA marks those pixels as unusable, so they are left black.` : ''
    $('#s-facts', this.root).innerHTML = facts.map(([k, v]) => `<div><dt>${k}</dt><dd>${escapeHtml(v)}</dd></div>`).join('')
    const link = $<HTMLAnchorElement>('#s-source', this.root)
    link.hidden = !source
    link.href = source
    this.overlay(pixels, scale, mjd)
    this.renderSpectrum()
  }

  private overlay(pixels: number, scale: number, mjd: number) {
    const c = $<HTMLCanvasElement>('#s-overlay', this.root), size = c.clientWidth, ratio = Math.min(devicePixelRatio, 2)
    c.width = c.height = size * ratio
    const ctx = c.getContext('2d')!, k = (size * ratio) / pixels
    ctx.strokeStyle = 'rgba(236, 232, 223, .8)'
    ctx.lineWidth = ratio
    if ($<HTMLInputElement>('#s-gaia', this.root).checked && this.stars && mjd) {
      const years = 2000 + (mjd - 51544.5) / 365.25 - this.stars.epoch
      for (const [ra, dec, pmra, pmdec, rp] of this.stars.stars) {
        if (rp > 17) continue
        const d = dec + (pmdec * years) / 3.6e6, r = ra + (pmra * years) / 3.6e6 / Math.cos((d * Math.PI) / 180)
        const p = toPixel(r, d, this.found!.ra, this.found!.dec, pixels, scale)
        if (p.x < 0 || p.y < 0 || p.x > pixels || p.y > pixels) continue
        ctx.beginPath()
        ctx.arc((p.x + 0.5) * k, (p.y + 0.5) * k, (5 + Math.max(0, 14 - rp)) * ratio, 0, 7)
        ctx.stroke()
      }
    }
    if ($<HTMLInputElement>('#s-cross', this.root).checked) {
      const m = (size * ratio) / 2, a = 10 * ratio, b = 24 * ratio
      ctx.beginPath()
      for (const [x, y] of [[1, 0], [-1, 0], [0, 1], [0, -1]]) { ctx.moveTo(m + x * a, m + y * a); ctx.lineTo(m + x * b, m + y * b) }
      ctx.stroke()
    }
  }

  private renderSpectrum() {
    const pts = [...this.spectrum.values()].filter((p) => p.err > 0)
    const box = $('#s-spectrum', this.root), bands = new Set([...this.spectrum.keys()].map((k) => k[0]))
    const all = $<HTMLButtonElement>('#s-all', this.root)
    all.hidden = bands.size === 6
    all.disabled = this.busy
    if (pts.length < 2) { box.innerHTML = '<p class="quiet">The spectrum appears once a few images have loaded.</p>'; return }
    const W = 340, H = 190, L = 46, B = 34, T = 8, R = 8
    const xs = pts.map((p) => p.um), x0 = Math.min(...xs), x1 = Math.max(...xs), pad = (x1 - x0) * 0.03 || 0.01
    const ys = pts.map((p) => p.mjy).sort((a, b) => a - b), q = (f: number) => ys[Math.round(f * (ys.length - 1))]
    const top = Math.max(q(0.98) * 1.15, 3 * median(pts.map((p) => p.err))), low = Math.min(0, q(0.02) * 1.15)
    const X = (v: number) => L + ((v - x0 + pad) / (x1 - x0 + 2 * pad)) * (W - L - R), Y = (v: number) => T + (1 - (v - low) / (top - low)) * (H - T - B)
    const step = niceStep((top - low) / 4), wave = niceStep((x1 - x0) / 4)
    const list = (a: number, b: number, s: number) => Array.from({ length: Math.floor(b / s) - Math.ceil(a / s) + 1 }, (_, i) => (Math.ceil(a / s) + i) * s)
    const digits = (s: number) => Math.max(0, -Math.floor(Math.log10(s)))
    box.innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Brightness at the centre of the patch against wavelength, ${pts.length} measurements">
      ${list(low, top, step).map((v) => `<line x1="${L}" x2="${W - R}" y1="${Y(v)}" y2="${Y(v)}" class="grid"/><text x="${L - 6}" y="${Y(v) + 3}" text-anchor="end">${v.toFixed(digits(step))}</text>`).join('')}
      ${list(x0, x1, wave).map((v) => `<text x="${X(v)}" y="${H - B + 14}" text-anchor="middle">${v.toFixed(digits(wave))}</text>`).join('')}
      <text x="${(L + W - R) / 2}" y="${H - 4}" text-anchor="middle">Wavelength (µm)</text>
      ${pts.filter((p) => p.mjy <= top && p.mjy >= low).map((p) => `<line x1="${X(p.um)}" x2="${X(p.um)}" y1="${Y(Math.min(top, p.mjy + p.err))}" y2="${Y(Math.max(low, p.mjy - p.err))}" class="bar"/><circle cx="${X(p.um)}" cy="${Y(p.mjy)}" r="2.2"><title>${p.um.toFixed(3)} µm: ${p.mjy.toPrecision(3)} ± ${p.err.toPrecision(2)} mJy</title></circle>`).join('')}
    </svg>`
  }
}

function niceStep(raw: number) {
  const p = 10 ** Math.floor(Math.log10(raw)), f = raw / p
  return (f > 5 ? 10 : f > 2 ? 5 : f > 1 ? 2 : 1) * p
}
