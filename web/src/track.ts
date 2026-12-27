import { $, escapeHtml, getJson, typing } from './dom'
import { cardHtml, type Facts, type Photo, type Wonders } from './card'
import { clickAt, drawMarks, nearest, type Mark } from './markers'
import { api, Problem } from './search'
import { dateTime, parseDec, parseRa, shortDate } from './sky'

export interface Spot { ra: number; dec: number; x: number; y: number; snr?: number; status?: 'seen' | 'faint' | 'hidden' | 'outside'; why?: string }
export interface Thing { id: string; kind: 'moving' | 'fixed'; seen: number; track: (Spot | null)[]; facts?: Facts }
export interface Mover extends Thing { name: string | null; speed: number; speed_err: number; direction: number; jpl_speed?: number; gap_arcsec?: number }
export interface Fixed extends Thing, Spot { snr: number; type?: 'star' | 'galaxy' | 'unknown' }
export interface Catalog {
  ra: number; dec: number; size: number; pixels: number; arcsec_per_pixel: number; naming: string; enough_images: boolean; single_detections: number
  images: { time_utc: string; mjd: number; obs_id: string; um: number; source_url: string; image: string; difference: string }[]
  movers: Mover[]; fixed: Fixed[]; known_not_found: { name: string; mag: number | null }[]; folder?: string; pictures?: Record<string, string>; slow?: boolean; facts_missing?: string
}
interface Visit { ra: number; dec: number; at: number; images: number; date: string; hours: number; mag: number | null; slow?: boolean }

/** Patches worked out in advance, so they open at once and need no server. */
const SAVED: [string, string][] = [['comet', '3I/ATLAS'], ['uranus', 'Uranus'], ['neptune', 'Neptune'], ['ceres', 'Ceres'], ['vesta', 'Vesta'], ['juno', 'Juno'], ['hygiea', 'Hygiea'], ['psyche', 'Psyche'], ['control', 'Nothing moving']]
const MB_PER_IMAGE = 1.45, MB_PER_SLOW_IMAGE = 0.55   // one picture and its comparison picture
const FAINT_MAG = 15
const STATUS = { seen: 'Seen', faint: 'Seen, faint', hidden: 'Not measured', outside: 'Outside' }

export const isSeen = (s: Spot | null) => !!s && (s.status === undefined || s.status === 'seen' || s.status === 'faint')
export const compass = (deg: number) => ['north', 'north-east', 'east', 'south-east', 'south', 'south-west', 'west', 'north-west'][Math.round(deg / 45) % 8]

/** One line per object per image. Positions are only given where the object was seen. */
export function toCsv(c: Catalog): string {
  const q = (v: unknown) => (/[",\n]/.test(String(v)) ? `"${String(v).replace(/"/g, '""')}"` : String(v))
  const rows = [['id', 'name', 'kind', 'image', 'time_utc', 'status', 'ra_deg', 'dec_deg', 'signal_to_noise', 'nasa_observation']]
  for (const o of [...c.movers, ...c.fixed]) c.images.forEach((im, k) => {
    const s = o.track[k], ok = isSeen(s)
    rows.push([o.id, o.kind === 'moving' ? (o as Mover).name ?? 'unverified candidate' : o.facts?.title === 'Star' ? '' : o.facts?.title ?? '', o.kind === 'moving' ? 'moving' : (o as Fixed).type ?? 'fixed', k + 1, im.time_utc, s?.status ?? (s ? 'seen' : 'not seen'),
      ok ? s!.ra : '', ok ? s!.dec : '', ok ? s!.snr ?? '' : '', im.obs_id].map(q))
  })
  return rows.map((r) => r.join(',')).join('\n')
}

export class TrackPage {
  private data?: Catalog
  private pictures: Record<'image' | 'difference', HTMLImageElement[]> = { image: [], difference: [] }
  private at = 0
  private chosen = ''
  private view: 'image' | 'difference' = 'image'
  private timer = 0
  private active = false
  private opened = ''
  private abort = new AbortController()
  private marks: Mark[] = []
  private photos: Record<string, Photo> = {}

  constructor(private root: HTMLElement, private go: (hash: string) => void) {
    $('#t-saved', root).innerHTML = SAVED.map(([f, n]) => `<li><a href="#track/${f}">${n}</a></li>`).join('')
    $('#t-play', root).onclick = () => (this.timer ? this.stop() : this.play())
    $('#t-prev', root).onclick = () => { this.stop(); this.step(-1) }
    $('#t-next', root).onclick = () => { this.stop(); this.step(1) }
    $<HTMLInputElement>('#t-when', root).oninput = (e) => { const v = Number((e.target as HTMLInputElement).value); this.stop(); this.at = v; this.render() }
    root.querySelectorAll<HTMLInputElement>('input[name=tview]').forEach((r) => (r.onchange = () => { this.view = r.value as typeof this.view; this.render(); this.strip() }))
    $('#t-stars', root).onchange = () => this.render()
    $('#t-csv', root).onclick = () => this.download()
    root.addEventListener('click', (e) => {
      const el = (e.target as Element).closest<HTMLElement | SVGElement>('[data-pick], [data-frame], [data-visit]')
      if (!el) return
      if (el.dataset.pick) this.pick(el.dataset.pick, true)
      else if (el.dataset.frame) { this.stop(); this.at = Number(el.dataset.frame); this.render() }
      else if (el.dataset.visit) this.go(`#track/${el.dataset.visit}`)
    })
    const svg = $('#t-overlay', root)
    svg.addEventListener('click', (e) => {
      if (!this.data) return
      const p = clickAt(e, svg, this.data.pixels), hit = nearest(this.marks.map((m) => ({ id: m.id, x: m.x, y: m.y })), p.x, p.y, 18 * p.scale)
      if (hit) this.pick(hit.id)
    })
    new ResizeObserver(() => this.active && this.render()).observe(svg)
    const form = $<HTMLFormElement>('#t-form', root)
    form.onsubmit = (e) => { e.preventDefault(); void this.lookUp($<HTMLInputElement>('#t-query', form).value.trim()) }
    addEventListener('keydown', (e) => {
      if (!this.active || !this.data || typing(e) || e.metaKey || e.ctrlKey) return
      if (e.key === 'ArrowRight') { this.stop(); this.step(1) }
      else if (e.key === 'ArrowLeft') { this.stop(); this.step(-1) }
      else if (e.key === ' ') this.timer ? this.stop() : this.play()
      else return
      e.preventDefault()
    })
  }

  close() { this.active = false; this.stop(); if (this.root.dataset.state === 'loading') { this.abort.abort(); this.opened = '' } }

  /** `where` is a saved patch, or "ra,dec,time" for a visit worked out by the server. */
  private spectrumLink(o: Mover | Fixed) {
    const name = o.kind === 'moving' ? (o as Mover).name?.replace(/^\d+ /, '') : null
    if (o.kind === 'moving') return name && !name.startsWith('3I') ? `<p class="links"><a href="#spectrum/${encodeURIComponent(name)}">Measure its spectrum</a></p>` : ''
    const at = o.track.find(isSeen)
    return at ? `<p class="links"><a href="#spectrum/${at.ra},${at.dec}">Measure its spectrum</a></p>` : ''
  }

  /** Look an asteroid up by name, from a link elsewhere on the site. */
  search(name: string) {
    this.active = true
    $<HTMLInputElement>('#t-query', this.root).value = name
    void this.lookUp(name)
  }

  async open(where = 'comet') {
    this.active = true
    if (where === this.opened) return
    this.stop()
    this.abort.abort()
    const { signal } = (this.abort = new AbortController())
    this.opened = where
    this.data = undefined
    this.root.dataset.state = 'loading'
    this.root.querySelectorAll('#t-saved a').forEach((a) => (a.getAttribute('href') === `#track/${where}` ? a.setAttribute('aria-current', 'true') : a.removeAttribute('aria-current')))
    const live = /^([\d.]+),(-?[\d.]+),([\d.]+)(,slow)?$/.exec(where)
    this.say(live ? 'Downloading the pictures from NASA and finding every object in them. This can take a minute.' : 'Loading')
    try {
      let data: Catalog, folder: string
      if (live) {
        data = (await (await api(`track?ra=${live[1]}&dec=${live[2]}&at=${live[3]}${live[4] ? '&slow=1' : ''}`, signal)).json()) as Catalog
        folder = data.folder!
      } else {
        if (!SAVED.some(([f]) => f === where)) throw new Problem('That link does not match a saved patch. Pick one above.')
        folder = `data/tracks/${where}/`
        data = await getJson<Catalog>(`${folder}catalog.json`)
      }
      const load = (name: string) => new Promise<HTMLImageElement>((ok, no) => {
        const im = new Image(); im.onload = () => ok(im); im.onerror = () => no(new Problem('A picture could not be loaded. Open the patch again.')); im.src = data.pictures?.[name] ?? folder + name
      })
      const [image, difference] = await Promise.all((['image', 'difference'] as const).map((k) => Promise.all(data.images.map((i) => load(i[k])))))
      try { this.photos = (await getJson<Wonders>('data/wonders.json')).bodies } catch { /* the cards work without photos */ }
      if (signal.aborted) return
      Object.assign(this, { data, pictures: { image, difference }, at: 0, chosen: data.movers[0]?.id ?? data.fixed[0]?.id ?? '' })
      const first = data.movers[0]
      if (first) this.at = Math.max(0, first.track.findIndex(isSeen))
      this.root.dataset.state = 'ready'
      this.summary(data)
      this.tables(data)
      this.pick(this.chosen)
    } catch (e) {
      if (signal.aborted) return
      this.opened = ''
      this.root.dataset.state = 'empty'
      this.say(e instanceof Problem ? e.message : 'This patch could not be loaded. Try again.')
    }
  }

  private say(t: string) { $('#t-status', this.root).textContent = t }

  private summary(d: Catalog) {
    const n = d.movers.length, a = d.images[0], b = d.images.at(-1)!
    const found = n ? `${n} moving object${n > 1 ? 's' : ''}` : 'nothing that moves'
    const galaxies = d.fixed.filter((f) => f.type === 'galaxy').length, unknown = d.fixed.filter((f) => f.type === 'unknown').length, rest = d.fixed.length - galaxies - unknown
    const still = [galaxies && `${galaxies} ${galaxies === 1 ? 'galaxy' : 'galaxies'}`, rest && `${rest} star${rest === 1 ? '' : 's'}`, unknown && `${unknown} fixed point${unknown === 1 ? '' : 's'} no catalogue identifies`].filter(Boolean).join(', ')
    this.say(`Found ${found}${still ? `, ${still},` : ''} in ${d.images.length} images, ${dateTime(a.time_utc)} to ${dateTime(b.time_utc)}.`
      + (d.enough_images ? '' : ' A moving object needs at least 5 images to be confirmed, and this visit has fewer.')
      + (d.naming === 'ok' || d.naming === 'skipped' ? '' : ` ${d.naming}`) + (d.facts_missing ? ` ${d.facts_missing}` : ''))
    const missed = d.known_not_found.map((k) => `${k.name}${k.mag ? ` (magnitude ${k.mag})` : ''}`)
    $('#t-left', this.root).textContent = (d.single_detections === 0 ? '' : d.single_detections === 1
      ? 'One other point appeared in the difference pictures without being part of a path. It is most likely noise or a cosmic ray, so it gets no ID.'
      : `${d.single_detections} other points appeared in the difference pictures without lining up into a path. They are most likely noise or cosmic rays, so they get no ID.`)
      + (missed.length ? ` JPL lists objects here that we did not find: ${missed.join(', ')}.` : '')
  }

  private tables(d: Catalog) {
    const total = d.images.length
    $('#t-movers', this.root).innerHTML = d.movers.length ? d.movers.map((m) => `<button type="button" class="mover" data-pick="${m.id}">
      <b>${m.id}</b><span class="who">${escapeHtml(m.facts?.title ?? m.name ?? 'Unverified candidate')}</span></button>`).join('')
      : '<p class="quiet">Nothing here moved in a straight line at a steady speed.</p>'
    $('#t-fixed tbody', this.root).innerHTML = d.fixed.map((s) => `<tr data-pick="${s.id}"><th scope="row"><button type="button" class="plain">${s.id}</button></th><td>${escapeHtml(s.facts?.title ?? 'Fixed')}</td><td>${s.seen} of ${total}</td></tr>`).join('')
  }

  private find(id: string): Mover | Fixed | undefined { return this.data?.movers.find((m) => m.id === id) ?? this.data?.fixed.find((s) => s.id === id) }

  private pick(id: string, fromList = false) {
    this.chosen = id
    const o = this.find(id), d = this.data, card = $('#t-card', this.root)
    card.hidden = !o || !d
    if (o && d) {
      const facts = o.facts ?? { title: (o as Mover).name ?? 'Unverified candidate', kind: '', groups: [], sources: [] }
      const measured: [string, string][] = [['Measured in', `${o.seen} of ${d.images.length} images`]]
      if (o.kind === 'moving') {
        const m = o as Mover
        measured.push(['Moves', `${m.speed.toFixed(1)} arcsec an hour, ${compass(m.direction)}`])
        if (m.jpl_speed !== undefined) measured.push(['NASA’s own figure', `${m.jpl_speed.toFixed(1)} arcsec an hour`])
      } else measured.push(['Right ascension', `${(o as Fixed).ra.toFixed(4)}°`], ['Declination', `${(o as Fixed).dec.toFixed(4)}°`])
      card.className = `card ${o.kind}`
      card.innerHTML = cardHtml(o.id, facts, measured, facts.photo ? this.photos[facts.title] : null) + this.spectrumLink(o)
      if (fromList && card.getBoundingClientRect().top < 0) card.scrollIntoView({ block: 'start' })
    }
    this.render()
    this.strip()
  }

  private step(n: number) { if (this.data) { this.at = (this.at + n + this.data.images.length) % this.data.images.length; this.render() } }
  private play() { this.timer = window.setInterval(() => this.step(1), 700); this.render() }
  private stop() { clearInterval(this.timer); this.timer = 0; $('#t-play', this.root).textContent = 'Play' }

  private render() {
    const d = this.data
    if (!d) return
    const P = d.pixels, im = d.images[this.at], when = $<HTMLInputElement>('#t-when', this.root)
    when.max = String(d.images.length - 1)
    when.value = String(this.at)
    $('#t-play', this.root).textContent = this.timer ? 'Pause' : 'Play'
    const canvas = $<HTMLCanvasElement>('#t-sky', this.root)
    canvas.width = canvas.height = P
    canvas.getContext('2d')!.drawImage(this.pictures[this.view][this.at], 0, 0)
    $('#t-caption', this.root).textContent = `Image ${this.at + 1} of ${d.images.length}, ${dateTime(im.time_utc)}, ${im.um.toFixed(2)} µm`
    $<HTMLAnchorElement>('#t-source', this.root).href = im.source_url

    const svg = $('#t-overlay', this.root), many = $<HTMLSelectElement>('#t-stars', this.root).value, all = many === 'all'
    let stars = 0
    const fixed = d.fixed.filter((s) => s.id === this.chosen || all || (many === 'some' && (s.type === 'galaxy' || stars++ < 25))).map((s): Mark => {
      const p = s.track[this.at] ?? s
      return { id: s.id, tone: s.type === 'galaxy' ? 'galaxy' : 'star', x: p.x + 0.5, y: p.y + 0.5, label: s.id, named: all || s.type === 'galaxy', chosen: s.id === this.chosen, seen: isSeen(s.track[this.at]) }
    })
    const moving = d.movers.filter((m) => m.track[this.at]!.status !== 'outside').map((m): Mark => {
      const p = m.track[this.at]!
      return { id: m.id, tone: 'moving', x: p.x + 0.5, y: p.y + 0.5, label: `${m.id} ${m.facts?.title ?? m.name ?? ''}`.trim(), named: true, chosen: m.id === this.chosen, seen: isSeen(p),
        path: m.track.filter(isSeen).map((q) => ({ x: q!.x + 0.5, y: q!.y + 0.5 })) }
    })
    this.marks = [...fixed, ...moving]
    svg.setAttribute('viewBox', `0 0 ${P} ${P}`)
    svg.innerHTML = drawMarks(this.marks, P, P / (svg.clientWidth || 680))

    this.root.querySelectorAll<HTMLElement>('.mover, #t-fixed tr[data-pick]').forEach((el) => el.toggleAttribute('data-chosen', el.dataset.pick === this.chosen))
    this.root.querySelectorAll<HTMLElement>('.mover').forEach((el) => el.setAttribute('aria-pressed', String(el.dataset.pick === this.chosen)))
    this.root.querySelectorAll<HTMLElement>('#t-strip [data-frame]').forEach((el) => (Number(el.dataset.frame) === this.at ? el.setAttribute('aria-current', 'true') : el.removeAttribute('aria-current')))
  }

  /** The chosen object cut out of every image, side by side. */
  private strip() {
    const d = this.data, o = this.find(this.chosen), box = $('#t-strip', this.root)
    if (!d || !o) { box.innerHTML = ''; return }
    $('#t-strip-title', this.root).textContent = `${o.id} ${o.facts?.title ?? ''} in every image`
    const W = 25
    box.innerHTML = d.images.map((im, k) => {
      const s = o.track[k], state = s?.status ?? (s ? 'seen' : 'hidden')
      return `<li><button type="button" data-frame="${k}"><canvas width="${W}" height="${W}"></canvas><span>${d.slow ? `${shortDate(im.time_utc.slice(0, 10)).replace(/ \d{4}$/, '')} ` : ''}${im.time_utc.slice(11, 16)}</span><span class="${isSeen(s) ? '' : 'quiet'}">${STATUS[state]}</span></button>${s?.why ? `<p class="hint">${escapeHtml(s.why)}</p>` : ''}</li>`
    }).join('')
    box.querySelectorAll('canvas').forEach((c, k) => {
      const s = o.track[k] ?? (o.kind === 'fixed' ? (o as Fixed) : null)
      if (s && s.status !== 'outside') c.getContext('2d')!.drawImage(this.pictures[this.view][k], Math.round(s.x) - 12, Math.round(s.y) - 12, W, W, 0, 0, W, W)
    })
    this.render()
  }

  /** An asteroid name, or a position, becomes a list of visits to choose from. */
  private async lookUp(text: string) {
    const out = $('#t-visits', this.root), button = $<HTMLButtonElement>('#t-form button', this.root)
    if (!text) { out.innerHTML = '<p>Type the name of an asteroid, Uranus or Neptune, or a position such as 305.85, -6.60.</p>'; return }
    const parts = text.split(/\s*,\s*/), ra = parts.length === 2 ? parseRa(parts[0]) : null, dec = parts.length === 2 ? parseDec(parts[1]) : null
    button.disabled = true
    out.innerHTML = '<p>Asking NASA’s archive when SPHEREx looked there. This takes about ten seconds.</p>'
    try {
      const r = (await (await api(ra !== null && dec !== null ? `visits?ra=${ra}&dec=${dec}` : `find?name=${encodeURIComponent(text)}`, new AbortController().signal)).json()) as { name: string | null; visits: Visit[] }
      const what = escapeHtml(r.name ?? 'this position')
      const faint = r.visits[0]?.mag && r.visits[0].mag > FAINT_MAG ? `<p>${what} is about magnitude ${r.visits[0].mag}. Objects fainter than about ${FAINT_MAG} are usually lost in the noise here, so it may not be found.</p>` : ''
      out.innerHTML = r.visits.length ? `<p>SPHEREx visited ${what} ${r.visits.length} time${r.visits.length > 1 ? 's' : ''} with enough images to follow something moving.</p>${faint}<ul>${r.visits.slice(0, 6).map((v) =>
        `<li><button type="button" data-visit="${v.ra},${v.dec},${v.at}${v.slow ? ',slow' : ''}">Find movers on ${shortDate(v.date)}</button><span class="quiet">${v.images} images over ${v.hours > 48 ? `${Math.round(v.hours / 24)} days` : `${v.hours} hours`}, up to ${Math.ceil(v.images * (v.slow ? MB_PER_SLOW_IMAGE : MB_PER_IMAGE))} MB to download</span></li>`).join('')}</ul>`
        : `<p>SPHEREx has not taken enough images of ${what} close together in time to confirm that it moves.</p>`
    } catch (e) { out.innerHTML = `<p>${escapeHtml(e instanceof Problem ? e.message : 'The archive could not be reached. Try again.')}</p>` }
    button.disabled = false
  }

  private download() {
    if (!this.data) return
    const a = document.createElement('a')
    a.href = URL.createObjectURL(new Blob([toCsv(this.data)], { type: 'text/csv' }))
    a.download = `wanderer-${this.opened.replace(/[^\w.-]+/g, '_')}.csv`
    a.click()
    setTimeout(() => URL.revokeObjectURL(a.href), 1000)
  }
}
