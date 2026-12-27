import { cardHtml, type Scene, type Wonders } from './card'
import { $, escapeHtml, getJson, reducedMotion } from './dom'
import { clickAt, drawMarks, nearest } from './markers'
import { dateTime } from './sky'

const CLIP = 480   // clips are drawn larger than their pixels so the marks stay sharp

/** Galaxies and nebulae with IDs, and a moving clip of everything we track. */
export class ExplorePage {
  private data?: Wonders
  private scene?: Scene
  private chosen = ''
  private timer = 0
  private frame = 0
  private active = false

  constructor(private root: HTMLElement) {
    const svg = $('#x-overlay', root)
    svg.addEventListener('click', (e) => {
      if (!this.scene) return
      const p = clickAt(e, svg, this.scene.pixels), hit = nearest(this.scene.objects.map((o) => ({ ...o, x: o.x + 0.5, y: o.y + 0.5 })), p.x, p.y, 18 * p.scale)
      if (hit) this.pick(hit.id)
    })
    root.addEventListener('click', (e) => { const el = (e.target as Element).closest<HTMLElement>('button[data-pick]'); if (el) this.pick(el.dataset.pick!) })
    root.querySelectorAll<HTMLInputElement>('input[name=xview]').forEach((r) => (r.onchange = () => { root.dataset.view = r.value }))
    $('#x-ids', root).onchange = () => this.render()
    $('#x-pause', root).onclick = () => (this.timer ? this.pause() : this.play())
    new ResizeObserver(() => this.active && this.render()).observe(svg)
  }

  close() { this.active = false; this.pause() }

  async open(id = 'm51') {
    this.active = true
    try {
      if (!this.data) { this.data = await getJson<Wonders>('data/wonders.json'); this.fill(this.data) }
    } catch { $('#x-status', this.root).textContent = 'The pictures could not be loaded. Reload the page to try again.'; return }
    if (!this.active) return
    this.scene = this.data.scenes.find((s) => s.id === id) ?? this.data.scenes[0]
    const s = this.scene, main = s.objects.find((o) => o.main) ?? s.objects[0]
    this.root.querySelectorAll('#x-scenes a').forEach((a) => (a.getAttribute('href') === `#explore/${s.id}` ? a.setAttribute('aria-current', 'true') : a.removeAttribute('aria-current')))
    $<HTMLImageElement>('#x-sky', this.root).src = s.image
    $<HTMLImageElement>('#x-sky', this.root).alt = `${s.title} in infrared, from SPHEREx`
    $('#x-title', this.root).textContent = s.title
    $('#x-line', this.root).textContent = s.line
    $('#x-kind', this.root).textContent = `${s.kind}. ${s.distance[0].toUpperCase()}${s.distance.slice(1)} away.`
    this.root.dataset.photo = String(!!s.photo)
    this.root.dataset.view = 'spherex'
    $<HTMLInputElement>('input[name=xview][value=spherex]', this.root).checked = true
    if (s.photo) {
      Object.assign($<HTMLImageElement>('#x-photo img', this.root), { src: s.photo.file, alt: `${s.title}, ${s.photo.title}` })
      $('#x-photo figcaption', this.root).innerHTML = `<a href="${escapeHtml(s.photo.url)}" target="_blank" rel="noopener">${escapeHtml(s.photo.title)}</a>, ${escapeHtml(s.photo.credit)}`
    }
    const c = s.colours.map((q) => `${q.um} µm`), images = s.colours.reduce((n, q) => n + q.images, 0)
    $('#x-caption', this.root).textContent = `${images} SPHEREx images. Blue is ${c[0]}, green ${c[1]}, red ${c[2]}.`
    const count = (t: string) => s.objects.filter((o) => o.type === t).length
    const parts = [[count('galaxy'), 'galaxy', 'galaxies'], [count('star'), 'star', 'stars'], [count('nebula'), 'nebula', 'nebulae'], [count('unknown'), 'point not identified', 'points not identified']].filter(([n]) => n).map(([n, one, many]) => `${n} ${n === 1 ? one : many}`)
    $('#x-list-title', this.root).textContent = `Everything with an ID here: ${parts.join(', ')}`
    $('#x-list', this.root).innerHTML = s.objects.map((o) => `<li><button type="button" data-pick="${o.id}"><b>${o.id}</b> ${escapeHtml(o.facts.title)}</button></li>`).join('')
    this.pick(main.id)
    if (!reducedMotion()) this.play()
  }

  private pick(id: string) {
    this.chosen = id
    const o = this.scene!.objects.find((q) => q.id === id)!
    $('#x-card', this.root).innerHTML = cardHtml(o.id, o.facts, [])
    this.root.querySelectorAll('#x-list button').forEach((b) => b.setAttribute('aria-pressed', String((b as HTMLElement).dataset.pick === id)))
    this.render()
  }

  private render() {
    const s = this.scene, svg = $('#x-overlay', this.root)
    if (!s || !svg.clientWidth) return
    const show = $<HTMLSelectElement>('#x-ids', this.root).value
    svg.setAttribute('viewBox', `0 0 ${s.pixels} ${s.pixels}`)
    svg.innerHTML = drawMarks(s.objects.filter((o) => o.id === this.chosen || show === 'all' || (show === 'some' && (o.type === 'galaxy' || o.type === 'nebula')))
      .map((o) => ({ id: o.id, tone: o.type === 'star' || o.type === 'unknown' ? 'star' : 'galaxy', x: o.x + 0.5, y: o.y + 0.5, label: o.id, named: true, chosen: o.id === this.chosen, seen: true })), s.pixels, s.pixels / svg.clientWidth)
  }

  private fill(d: Wonders) {
    $('#x-scenes', this.root).innerHTML = d.scenes.map((s) => `<li><a href="#explore/${s.id}"><img src="${s.image}" alt="" loading="lazy">${escapeHtml(s.title)}</a></li>`).join('')
    $('#x-loops', this.root).innerHTML = d.loops.map((l, i) => {
      const span = l.hours > 48 ? `${Math.round(l.hours / 24)} days` : `${Math.round(l.hours)} hours`
      return `<li><a href="#track/${l.id}"><span class="clip"><canvas data-loop="${i}" width="${CLIP}" height="${CLIP}" role="img" aria-label="${escapeHtml(l.title)} moving past fixed stars"></canvas></span><strong>${escapeHtml(l.title)}</strong><span class="quiet">${escapeHtml(l.kind)}</span><span class="quiet">${l.frames} images over ${span}</span></a><span class="when" data-when="${i}"></span></li>`
    }).join('')
    d.loops.forEach((l, i) => { const im = new Image(); im.onload = () => { this.strips[i] = im; this.draw() }; im.src = l.image })
    $('#x-photos', this.root).innerHTML = d.photos.map((p) => `<li><img src="${escapeHtml(p.photo.file)}" alt="${escapeHtml(p.title)}" loading="lazy"><strong>${escapeHtml(p.title)}</strong><span class="quiet">${escapeHtml(p.kind)}, <a href="${escapeHtml(p.source)}" target="_blank" rel="noopener">${escapeHtml(p.distance)}</a> away</span><span class="quiet"><a href="${escapeHtml(p.photo.url)}" target="_blank" rel="noopener">NASA photo</a>, ${escapeHtml(p.photo.credit)}</span></li>`).join('')
  }

  private strips: HTMLImageElement[] = []
  private draw() {
    this.data?.loops.forEach((l, i) => {
      const c = this.root.querySelector<HTMLCanvasElement>(`[data-loop="${i}"]`), im = this.strips[i]
      if (!c || !im) return
      const k = this.frame % l.frames, g = c.getContext('2d')!
      g.drawImage(im, k * l.width, 0, l.width, l.width, 0, 0, CLIP, CLIP)
      const z = CLIP / l.width, x = (l.at[k][0] + 0.5) * z, y = (l.at[k][1] + 0.5) * z
      for (const [color, w] of [['#000a', 7], ['#f2a541', 2.5]] as const) {
        g.strokeStyle = color; g.lineWidth = w
        g.beginPath()
        for (const [a, b] of [[1, 0], [-1, 0], [0, 1], [0, -1]]) { g.moveTo(x + a * 24, y + b * 24); g.lineTo(x + a * 40, y + b * 40) }
        g.stroke()
      }
      $(`[data-when="${i}"]`, this.root).textContent = dateTime(l.times[k])
    })
  }
  private play() { clearInterval(this.timer); this.timer = window.setInterval(() => { this.frame++; this.draw() }, 600); $('#x-pause', this.root).textContent = 'Pause clips' }
  private pause() { clearInterval(this.timer); this.timer = 0; $('#x-pause', this.root).textContent = 'Play clips' }
}
