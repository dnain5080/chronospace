import { escapeHtml } from './dom'

export interface Facts { title: string; kind: string; groups: { title: string; rows: [string, string][] }[]; sources: [string, string][]; photo?: string }
export interface Photo { title: string; credit: string; file: string; url: string }
export interface Wonders {
  scenes: Scene[]
  photos: { id: string; title: string; kind: string; distance: string; source: string; photo: Photo }[]
  bodies: Record<string, Photo>
  loops: { id: string; title: string; kind: string; width: number; frames: number; hours: number; speed: number; times: string[]; at: [number, number][]; image: string }[]
}
export interface Scene {
  id: string; title: string; also: string; kind: string; line: string; distance: string; ra: number; dec: number; size: number; pixels: number; usable: number; image: string
  colours: { um: number; images: number; source_url: string }[]; photo: Photo | null
  objects: { id: string; type: 'galaxy' | 'star' | 'nebula' | 'unknown'; x: number; y: number; ra: number; dec: number; main?: boolean; facts: Facts }[]
}

const link = (url: string, text: string) => `<a href="${escapeHtml(url)}" target="_blank" rel="noopener">${escapeHtml(text)}</a>`

/** Everything known about one object, in words. `measured` is what Wanderer itself saw. */
export function cardHtml(id: string, facts: Facts, measured: [string, string][], photo?: Photo | null): string {
  const groups = [...(measured.length ? [{ title: 'What we measured', rows: measured }] : []), ...facts.groups]
  return `${photo ? `<figure><img src="${escapeHtml(photo.file)}" alt="${escapeHtml(facts.title)}, photographed by a NASA mission" loading="lazy"><figcaption>${link(photo.url, 'NASA photo')}, ${escapeHtml(photo.credit)}</figcaption></figure>` : ''}
    <h2><b>${id}</b> ${escapeHtml(facts.title)}</h2><p class="kind">${escapeHtml(facts.kind)}</p>
    ${groups.map((g) => `<h3>${escapeHtml(g.title)}</h3><dl class="facts">${g.rows.map(([k, v]) => `<div><dt>${escapeHtml(k)}</dt><dd>${escapeHtml(v)}</dd></div>`).join('')}</dl>`).join('')}
    ${facts.sources.length ? `<p class="hint">Facts from ${facts.sources.map(([n, u]) => link(u, n)).join(' and ')}.</p>` : ''}`
}
