import { $, escapeHtml, getJson, reducedMotion, typing } from './dom'
import { dateTime, shortDate } from './sky'
import type { SolarView } from './solar'
import type { Index, ObjectData, Observation } from './types'

type Mode = 'blink' | 'slider' | 'difference'
const BLINK_MS = 700 // slower than 2 changes a second
const DATA = 'data/'

/** The two linked views: the object in 3D, and the NASA image from the same moment. */
export class FollowPage {
  private data?: ObjectData
  private index = 0
  private mode: Mode = 'blink'
  private blinking = !reducedMotion()
  private showing: 'image' | 'reference' = 'image'
  private marker = true
  private split = 50
  private playing = 0
  private guess: { x: number; y: number; answered: boolean } | null = null
  private images = new Map<string, HTMLImageElement>()
  private loadId = 0
  private active = false

  constructor(private root: HTMLElement, private solar: SolarView, private catalog: Index, private onChange: (id: string, n: number) => void) {
    const picker = $<HTMLSelectElement>('#object', root)
    picker.innerHTML = catalog.objects.map((o) => `<option value="${o.id}">${escapeHtml(o.name)}</option>`).join('')
    picker.onchange = () => void this.open(picker.value, 0)
    $<HTMLInputElement>('#when', root).oninput = (e) => { const n = Number((e.target as HTMLInputElement).value); this.stop(); this.go(n) }
    $('#play', root).onclick = () => (this.playing ? this.stop() : this.play())
    root.querySelectorAll<HTMLInputElement>('input[name=mode]').forEach((r) => (r.onchange = () => { this.mode = r.value as Mode; this.render() }))
    $('#blink-pause', root).onclick = () => { this.blinking = !this.blinking; this.render() }
    $('#blink-swap', root).onclick = () => { this.blinking = false; this.showing = this.showing === 'image' ? 'reference' : 'image'; this.render() }
    $<HTMLInputElement>('#split', root).oninput = (e) => { this.split = Number((e.target as HTMLInputElement).value); this.render() }
    $<HTMLInputElement>('#marker', root).onchange = (e) => { this.marker = (e.target as HTMLInputElement).checked; this.render() }
    $('#spot', root).onclick = () => (this.guess ? this.endSpot() : this.startSpot())
    const stage = $('#stage', root)
    stage.onclick = (e) => {
      if (!this.guess) return
      const box = stage.getBoundingClientRect(), n = this.now.patch.pixels
      this.guess = { x: ((e.clientX - box.left) / box.width) * n - 0.5, y: ((e.clientY - box.top) / box.height) * n - 0.5, answered: true }
      this.render()
    }
    stage.onkeydown = (e) => {
      if (!this.guess) return
      const step = e.shiftKey ? 10 : 2, moves: Record<string, [number, number]> = { ArrowLeft: [-step, 0], ArrowRight: [step, 0], ArrowUp: [0, -step], ArrowDown: [0, step] }
      if (e.key === 'Enter') this.guess.answered = true
      else if (moves[e.key]) {
        const n = this.now.patch.pixels - 1
        this.guess = { x: Math.min(n, Math.max(0, this.guess.x + moves[e.key][0])), y: Math.min(n, Math.max(0, this.guess.y + moves[e.key][1])), answered: false }
      } else return
      e.preventDefault()
      this.render()
    }
    addEventListener('keydown', (e) => {
      if (!this.active || typing(e) || e.metaKey || e.ctrlKey) return
      if (e.key === 'ArrowRight') { this.stop(); this.go(this.index + 1) }
      else if (e.key === 'ArrowLeft') { this.stop(); this.go(this.index - 1) }
      else if (e.key === ' ') this.playing ? this.stop() : this.play()
      else return
      e.preventDefault()
    })
    setInterval(() => {
      if (!this.active || !this.data || this.mode !== 'blink' || !this.blinking || document.hidden) return
      this.showing = this.showing === 'image' ? 'reference' : 'image'
      this.render()
    }, BLINK_MS)
  }

  private get now(): Observation { return this.data!.observations[this.index] }

  async open(id: string, n?: number) {
    this.active = true
    this.stop()
    const entry = this.catalog.objects.find((o) => o.id === id) ?? this.catalog.objects[0]
    const load = ++this.loadId
    const status = $('#follow-status', this.root)
    $<HTMLSelectElement>('#object', this.root).value = entry.id
    if (this.data?.id !== entry.id) {
      status.textContent = `Loading ${entry.name}`
      try {
        const data = await getJson<ObjectData>(DATA + entry.file)
        if (load !== this.loadId) return
        this.data = data
      } catch {
        status.textContent = `${entry.name} could not be loaded. Check that the data folder is in place, then reload the page.`
        return
      }
      status.textContent = ''
      this.endSpot(false)
      this.solar.setObject(this.data)
      const range = $<HTMLInputElement>('#when', this.root)
      range.max = String(this.data.observations.length - 1)
      this.ticks()
    }
    this.go(n ?? this.best(), false)
    this.solar.frameObject()
  }

  close() { this.active = false; this.stop() }

  /** Start on the clearest observation. */
  private best() {
    return this.data!.observations.reduce((b, o, i, all) => ((o.snr ?? 0) > (all[b].snr ?? 0) ? i : b), 0)
  }

  private go(n: number, animate = true) {
    if (!this.data) return
    this.index = Math.min(this.data.observations.length - 1, Math.max(0, n))
    if (this.guess) this.guess = { x: this.now.patch.pixels / 2, y: this.now.patch.pixels / 2, answered: false }
    this.solar.setDate(this.now.mjd_utc, animate)
    for (const o of this.data.observations.slice(this.index, this.index + 3)) for (const k of Object.values(o.images)) this.picture(k)
    this.render()
    this.onChange(this.data.id, this.index)
  }

  private play() {
    if (!this.data) return
    if (this.index === this.data.observations.length - 1) this.go(0)
    this.playing = window.setInterval(() => {
      if (this.index >= this.data!.observations.length - 1) this.stop()
      else this.go(this.index + 1)
    }, 1000)
    this.render()
  }
  private stop() { if (!this.playing) return; clearInterval(this.playing); this.playing = 0; this.render() }

  private startSpot() {
    this.stop()
    const n = this.now.patch.pixels
    this.guess = { x: n / 2, y: n / 2, answered: false }
    this.render()
    $('#stage', this.root).focus()
  }
  private endSpot(render = true) { this.guess = null; if (render) this.render() }

  private ticks() {
    const obs = this.data!.observations, last = Math.max(1, obs.length - 1)
    $('#ticks', this.root).innerHTML = obs.map((o, i) => {
      const newDay = i === 0 || obs[i - 1].time_utc.slice(0, 10) !== o.time_utc.slice(0, 10)
      const side = i === 0 ? ' first' : i > last * 0.85 ? ' last' : ''
      return `<li class="${o.measured ? 'found' : 'missed'}${side}" style="left:${(100 * i) / last}%">${newDay ? `<span>${shortDate(o.time_utc)}</span>` : ''}</li>`
    }).join('')
  }

  private picture(path: string) {
    let im = this.images.get(path)
    if (!im) {
      im = new Image()
      im.onload = () => this.active && this.render()
      im.onerror = () => { $('#follow-status', this.root).textContent = 'An image could not be loaded. Reload the page to try again.' }
      im.src = DATA + path
      this.images.set(path, im)
    }
    return im
  }

  private render() {
    if (!this.data) return
    const o = this.now, n = o.patch.pixels, spotting = !!this.guess && !this.guess.answered
    const canvas = $<HTMLCanvasElement>('#sky', this.root), ctx = canvas.getContext('2d')!
    if (canvas.width !== n) canvas.width = canvas.height = n
    const a = this.picture(o.images.image), b = this.picture(o.images.reference), d = this.picture(o.images.difference)
    ctx.clearRect(0, 0, n, n)
    const paint = (im: HTMLImageElement, x = 0, w = n) => { if (im.complete && im.naturalWidth) ctx.drawImage(im, x, 0, w, n, x, 0, w, n) }
    const cut = Math.round((this.split / 100) * n)
    if (this.mode === 'difference') paint(d)
    else if (this.mode === 'slider') { paint(a, 0, cut); paint(b, cut, n - cut) }
    else paint(this.showing === 'image' ? a : b)

    this.root.dataset.mode = this.mode
    $('#blink-pause', this.root).textContent = this.blinking ? 'Pause blinking' : 'Start blinking'
    $('#split-line', this.root).style.left = `${(cut / n) * 100}%`
    $('#stage', this.root).classList.toggle('spotting', spotting)
    $('#spot', this.root).textContent = this.guess ? 'Stop guessing' : 'Can you spot it?'
    $('#play', this.root).textContent = this.playing ? 'Pause' : 'Play'
    const when = $<HTMLInputElement>('#when', this.root)
    when.value = String(this.index)
    when.setAttribute('aria-valuetext', `${dateTime(o.time_utc)}, observation ${this.index + 1} of ${this.data.observations.length}`)

    const target = o.measured ?? o.predicted
    const pin = (sel: string, x: number, y: number, on: boolean) => {
      const el = $(sel, this.root)
      el.hidden = !on
      el.style.left = `${((x + 0.5) / n) * 100}%`
      el.style.top = `${((y + 0.5) / n) * 100}%`
    }
    pin('#target', target.x, target.y, (this.marker && !this.guess) || !!this.guess?.answered)
    $('#target', this.root).classList.toggle('expected', !o.measured)
    pin('#cursor', this.guess?.x ?? 0, this.guess?.y ?? 0, !!this.guess)

    const which = this.mode === 'difference' ? 'Brightness that changed between the two dates'
      : this.mode === 'slider' ? `Left: ${shortDate(o.time_utc)}. Right: ${shortDate(o.reference.time_utc)}`
      : this.showing === 'image' ? `${dateTime(o.time_utc)}, ${o.wavelength_um.toFixed(3)} µm`
      : `Same sky on ${shortDate(o.reference.time_utc)}, ${o.reference.wavelength_um.toFixed(3)} µm`
    $('#caption', this.root).textContent = which

    const say = $('#spot-result', this.root)
    if (!this.guess) say.textContent = ''
    else if (!this.guess.answered) say.textContent = `Click where you think ${this.data.name} is, or move the cross with the arrow keys and press Enter. It is missing on the other date.`
    else {
      const px = Math.hypot(this.guess.x - target.x, this.guess.y - target.y), arcsec = px * o.patch.arcsec_per_pixel
      say.textContent = `${px < 4 ? 'You found it.' : 'Not quite.'} You were ${px.toFixed(1)} pixels away, which is ${arcsec.toFixed(0)} arcseconds.${o.measured ? '' : ' This was a hard one: our detector missed it too.'}`
    }

    const set = (id: string, text: string) => { $(id, this.root).textContent = text }
    set('#f-date', dateTime(o.time_utc))
    set('#f-wave', `${o.wavelength_um.toFixed(3)} µm`)
    set('#f-dist', `${o.earth_distance_au.toFixed(3)} AU`)
    set('#f-speed', `${o.speed_km_s.toFixed(1)} km/s`)
    set('#f-found', o.measured
      ? `Yes, ${Math.round(o.snr!)} times the noise and ${o.measured.offset_arcsec.toFixed(1)}″ from NASA's prediction`
      : `No. ${o.miss_reason}`)
    set('#kind', this.data.kind)
    $<HTMLAnchorElement>('#f-source', this.root).href = o.source_url
    $<HTMLAnchorElement>('#f-reference', this.root).href = o.reference.source_url
  }
}
