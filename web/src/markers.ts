import { escapeHtml } from './dom'

export interface Mark { id: string; tone: 'moving' | 'galaxy' | 'star'; x: number; y: number; label: string; named: boolean; chosen: boolean; seen: boolean; path?: { x: number; y: number }[] }

/** Marks in the style of a finder chart: short ticks that point at an object without
 *  covering it. Sizes are in screen pixels, whatever the size of the picture.
 *  `scale` is how many picture pixels one screen pixel spans, `size` the picture's width. */
export function drawMarks(marks: Mark[], size: number, scale: number): string {
  const taken: number[][] = [], gapOf = (m: Mark) => (m.tone === 'moving' ? 10 : 6) * scale
  for (const m of marks) { const g = gapOf(m); taken.push([m.x - g, m.y - g, m.x + g, m.y + g]) }
  // Labels are placed in order of importance, each on the first side where it covers nothing.
  const rank = (m: Mark) => (m.chosen ? 0 : m.tone === 'moving' ? 1 : m.tone === 'galaxy' ? 2 : 3)
  const labels = new Map<string, string>()
  for (const m of [...marks].sort((a, b) => rank(a) - rank(b))) {
    const font = (m.tone === 'moving' || m.chosen ? 13 : 11) * scale, w = m.label.length * font * 0.61, h = font * 0.8, g = gapOf(m) + (m.tone === 'moving' ? 10 : 7) * scale
    const spots = [[m.x + g, m.y + h / 2], [m.x - g - w, m.y + h / 2], [m.x - w / 2, m.y - g], [m.x - w / 2, m.y + g + h]]
    const inside = ([l, b]: number[]) => l > 0 && l + w < size && b - h > 0 && b < size
    const free = ([l, b]: number[]) => !taken.some(([l2, t2, r2, b2]) => l < r2 && l + w > l2 && b - h < b2 && b > t2)
    const good = spots.find((s) => inside(s) && free(s)), always = m.chosen || m.tone === 'moving'
    const [l, b] = good ?? spots.find(inside) ?? spots[0]
    const show = (m.named && !!good) || always
    if (show) taken.push([l, b - h, l + w, b])
    labels.set(m.id, `<text x="${l.toFixed(2)}" y="${b.toFixed(2)}" font-size="${font.toFixed(2)}"${show ? '' : ' class="onhover"'}>${escapeHtml(m.label)}</text>`)
  }
  return marks.map((m) => {
    const g = gapOf(m), t = g + (m.tone === 'moving' ? 8 : 5) * scale, f = (v: number) => v.toFixed(2)
    const sides = m.chosen || m.tone === 'moving' ? [[1, 0], [-1, 0], [0, 1], [0, -1]] : [[1, 0], [0, -1]]
    const ticks = sides.map(([a, b]) => `M${f(m.x + a * g)} ${f(m.y + b * g)}L${f(m.x + a * t)} ${f(m.y + b * t)}`).join('')
    const path = m.path ? `<polyline points="${m.path.map((p) => `${f(p.x)},${f(p.y)}`).join(' ')}"/>${m.path.map((p) => `<circle class="was" cx="${f(p.x)}" cy="${f(p.y)}" r="${f(1.4 * scale)}"/>`).join('')}` : ''
    return `<g data-mark="${m.id}" class="${m.tone}${m.chosen ? ' chosen' : ''}${m.seen ? '' : ' unseen'}">${path}<circle class="hit" cx="${f(m.x)}" cy="${f(m.y)}" r="${f(13 * scale)}"/><path class="under" d="${ticks}"/><path class="tick" d="${ticks}"/>${labels.get(m.id)}</g>`
  }).join('')
}

/** The object nearest a click, if it is within a fingertip of one. */
export function nearest<T extends { x: number; y: number }>(items: T[], x: number, y: number, reach: number): T | undefined {
  let best: T | undefined, d = reach
  for (const i of items) { const q = Math.hypot(i.x - x, i.y - y); if (q <= d) { d = q; best = i } }
  return best
}

/** Where a click fell, in picture pixels. */
export function clickAt(e: MouseEvent, svg: Element, size: number) {
  const r = svg.getBoundingClientRect()
  return { x: ((e.clientX - r.left) / r.width) * size, y: ((e.clientY - r.top) / r.height) * size, scale: size / r.width }
}
