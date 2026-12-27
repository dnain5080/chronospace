import '@fontsource/marcellus/latin-400.css'
import '@fontsource-variable/hanken-grotesk/wght.css'
import '@fontsource/spline-sans-mono/latin-400.css'
import './style.css'
import { $, escapeHtml, getJson } from './dom'
import { ExplorePage } from './explore'
import { FollowPage } from './follow'
import { api, Problem, SearchPage, type Query } from './search'
import { parseDec, parsePlace, parseRa } from './sky'
import { SolarView } from './solar'
import { SpectrumPage } from './spectrum'
import { TrackPage } from './track'
import type { Body, Index, ObjectData } from './types'

/** NASA's five test targets. Positions are for 2026, moved there with Gaia DR3 motions;
 *  Epsilon Indi B uses its bright companion's motion. NASA gives WISE 0855 at its 2010 position;
 *  it has since moved 2 arcminutes west, which we confirmed in the images. */
const EXAMPLES: [string, number, number, number][] = [
  ['Barnard’s Star', 269.44627, 4.7682, 2],
  ['Epsilon Indi B', 331.0961, -56.8011, 2],
  ['WISE 0855', 133.75955, -7.24219, 5],
  ['RW Aurigae', 76.95656, 30.40125, 2],
  ['R Draconis', 248.16723, 66.75502, 3],
]
const BANDS = ['0.7 to 1.1 µm', '1.1 to 1.7 µm', '1.6 to 2.4 µm', '2.4 to 3.9 µm', '3.8 to 4.4 µm', '4.4 to 5.0 µm']
const SIZES: [number, string][] = [[0.05, '3 arcmin'], [0.1, '6 arcmin'], [0.15, '9 arcmin'], [0.25, '15 arcmin']]

const pages = { home: $('#home'), search: $('#search'), track: $('#track'), spectrum: $('#spectrum'), explore: $('#explore'), follow: $('#follow'), how: $('#how') }
type Page = keyof typeof pages

function theme(set?: string) {
  let saved: string | null = null
  try { if (set) localStorage.setItem('theme', set); saved = localStorage.getItem('theme') } catch { /* private window */ }
  const now = set ?? saved ?? 'dark'
  document.documentElement.dataset.theme = now
  $('#theme').textContent = now === 'dark' ? 'Light mode' : 'Dark mode'
  return now
}

/** The coordinate form appears on the opening and on the search page. */
function setupForms() {
  for (const form of document.querySelectorAll<HTMLFormElement>('form.coords')) {
    $('.bands', form).innerHTML = BANDS.map((b, i) => `<option value="${i + 1}">${b}</option>`).join('')
    $('.sizes', form).innerHTML = SIZES.map(([v, t]) => `<option value="${v}">${t}</option>`).join('')
    const get = (n: string) => form.elements.namedItem(n) as HTMLInputElement
    get('size').value = '0.1'
    get('band').value = '2'
    form.onsubmit = async (e) => {
      e.preventDefault()
      const text = get('where').value.trim(), error = $('.error', form), button = $<HTMLButtonElement>('button', form)
      const rest = { size: Number(get('size').value), band: Number(get('band').value) }
      error.textContent = ''
      get('where').setAttribute('aria-invalid', String(!text))
      if (!text) { error.textContent = 'Type a name such as Barnard’s Star, or a position such as 133.795 -7.245.'; get('where').focus(); return }
      const at = parsePlace(text)
      if (at) { navigate(searchUrl({ ra: round(at.ra), dec: round(at.dec), ...rest })); return }
      button.disabled = true
      error.textContent = `Looking up ${text}`
      try {
        const p = (await (await api(`name?name=${encodeURIComponent(text)}`, new AbortController().signal)).json()) as { name: string; ra?: number; dec?: number; moving?: boolean }
        const n = escapeHtml(p.name), u = encodeURIComponent(p.name.replace(/^\d+ /, ''))
        if (p.moving) error.innerHTML = `${n} moves across the sky, so it has no fixed position. <a href="#track/find/${u}">See its pictures</a> or <a href="#spectrum/${u}">measure its spectrum</a>.`
        else { error.textContent = ''; navigate(searchUrl({ ra: p.ra!, dec: p.dec!, ...rest, name: p.name })) }
      } catch (x) {
        get('where').setAttribute('aria-invalid', 'true')
        error.textContent = x instanceof Problem ? x.message : 'The name could not be looked up. Try again.'
      }
      button.disabled = false
    }
  }
  for (const list of document.querySelectorAll('#search .examples'))
    list.innerHTML = EXAMPLES.map(([name, ra, dec, band]) => `<li><a href="${searchUrl({ ra, dec, size: 0.1, band, name })}">${escapeHtml(name)}</a></li>`).join('')
}
const round = (v: number) => Math.round(v * 1e5) / 1e5
const searchUrl = (q: Query) => `?ra=${q.ra}&dec=${q.dec}&size=${q.size}&band=${q.band}${q.name ? `&name=${encodeURIComponent(q.name)}` : ''}`

function navigate(url: string) { history.pushState(null, '', url); route() }

let search: SearchPage | undefined, track: TrackPage | undefined, measure: SpectrumPage | undefined, explore: ExplorePage | undefined, follow: FollowPage | undefined, solar: SolarView | undefined, catalog: Index | undefined

function show(page: Page) {
  for (const [name, el] of Object.entries(pages)) el.hidden = name !== page
  document.body.dataset.page = page
  document.querySelectorAll<HTMLAnchorElement>('header nav a').forEach((a) => {
    if (a.dataset.page === page) a.setAttribute('aria-current', 'page')
    else a.removeAttribute('aria-current')
  })
  if (page !== 'follow') follow?.close()
  if (page !== 'search') search?.close()
  if (page !== 'track') track?.close()
  if (page !== 'spectrum') measure?.close()
  if (page !== 'explore') explore?.close()
  document.title = { home: 'Wanderer', search: 'Search the sky, Wanderer', track: 'Track what moves, Wanderer', spectrum: 'Measure a spectrum, Wanderer', explore: 'Explore the universe, Wanderer', follow: 'Follow an object, Wanderer', how: 'How it works, Wanderer' }[page]
}

function route() {
  const params = new URLSearchParams(location.search), hash = location.hash.slice(1).split('/')
  document.body.classList.toggle('embed', params.has('embed'))
  if (hash[0] === 'follow') {
    show('follow')
    if (!solar || !follow) return
    solar.mount($('#space'), false)
    void follow.open(hash[1] ?? '3i-atlas', hash[2] === undefined ? undefined : Number(hash[2]) - 1 || 0)
  } else if (hash[0] === 'track') {
    show('track')
    track ??= new TrackPage(pages.track, (h) => navigate(`./${h}`))
    if (hash[1] === 'find') track.search(decodeURIComponent(hash[2] ?? ''))
    else void track.open(hash[1])
  } else if (hash[0] === 'spectrum') {
    show('spectrum')
    measure ??= new SpectrumPage(pages.spectrum, (h) => navigate(`./${h}`))
    void measure.open(decodeURIComponent(hash[1] ?? ''))
  } else if (hash[0] === 'explore') {
    show('explore')
    explore ??= new ExplorePage(pages.explore)
    void explore.open(hash[1])
  } else if (hash[0] === 'how') { show('how'); scrollTo(0, 0) }
  else if (params.has('ra') || hash[0] === 'search') {
    show('search')
    search ??= new SearchPage(pages.search)
    const ra = parseRa(params.get('ra') ?? ''), dec = parseDec(params.get('dec') ?? '')
    const size = Number(params.get('size') ?? 0.1), band = Number(params.get('band') ?? 2)
    const form = $<HTMLFormElement>('form.coords', pages.search), set = (n: string, v: string) => ((form.elements.namedItem(n) as HTMLInputElement).value = v)
    if (!params.has('ra')) { pages.search.dataset.state = 'empty'; $('#s-status').textContent = 'Type a name or position, or pick one of NASA’s test targets.'; return }
    const name = params.get('name')?.slice(0, 60) || undefined
    set('where', name ?? `${params.get('ra')} ${params.get('dec') ?? ''}`)
    if (ra === null || dec === null || !SIZES.some(([s]) => s === size) || !(band >= 1 && band <= 6 && Number.isInteger(band))) {
      pages.search.dataset.state = 'empty'
      $('#s-status').textContent = 'The link has a position, size or band that this page cannot read. Enter the position again.'
      return
    }
    set('size', String(size)); set('band', String(band))
    void search.open({ ra: round(ra), dec: round(dec), size, band, name })
  } else {
    show('home')
    if (solar) { solar.mount($('#opening-space'), true); solar.overview() }
  }
}

async function start() {
  theme()
  $('#theme').onclick = () => { theme(document.documentElement.dataset.theme === 'dark' ? 'light' : 'dark'); solar?.recolor() }
  setupForms()
  addEventListener('popstate', route)
  document.addEventListener('click', (e) => {
    const a = (e.target as HTMLElement).closest('a')
    const href = a?.getAttribute('href')
    if (!href || !/^[?#]|^\.\/$/.test(href) || e.metaKey || e.ctrlKey || href === '#main') return
    e.preventDefault()
    navigate(href.startsWith('#') ? `./${href}` : href)
  })
  route()
  try {
    const [index, planets, stars] = await Promise.all([
      getJson<Index>('data/index.json'), getJson<Record<string, Body>>('data/planets.json'), getJson<number[][]>('data/stars.json')])
    catalog = index
    const first = await getJson<ObjectData>(`data/${index.objects[0].file}`)
    try {
      solar = new SolarView(planets, stars)
    } catch {
      document.body.classList.add('no-3d')
      $('#follow-status').textContent = 'This browser cannot draw the 3D view. Try a current version of Chrome, Safari or Firefox.'
      return
    }
    solar.setObject(first)
    follow = new FollowPage(pages.follow, solar, catalog, (id, n) => {
      if (document.body.dataset.page === 'follow') history.replaceState(null, '', `./#follow/${id}/${n + 1}`)
    })
    void results(index)
    if (['home', 'follow'].includes(document.body.dataset.page!)) route()
  } catch (e) {
    $('#follow-status').textContent = `The Solar System data could not be loaded. ${e instanceof Error ? e.message : ''}`
  }
}

/** Fill the results on the "How it works" page from the exported data. */
async function results(index: Index) {
  const objects = await Promise.all(index.objects.map((o) => getJson<ObjectData>(`data/${o.file}`)))
  $('#results tbody').innerHTML = objects.map((o) => {
    const t = o.tracks.find((t) => t.match === o.name), found = o.observations.filter((x) => x.measured).length
    return `<tr><th scope="row">${escapeHtml(o.name)}</th><td>${found} of ${o.observations.length}</td><td>${t ? `${t.speed.toFixed(2)} ± ${t.speed_err.toFixed(2)}` : 'no track'}</td><td>${t?.horizons_speed?.toFixed(2) ?? ''}</td></tr>`
  }).join('')
  const c = index.control, p = index.comet_patch
  $('#control').textContent = `In a crowded patch with no known asteroid brighter than magnitude 21, the detector raised ${c.detections} false or unexplained detections in ${c.images} images. None lined up into a track.`
  $('#comet-score').textContent = `In the December comet patch it found the comet in ${p.found} of ${p.images} images, raised ${p.other_detections} other detections, and missed all ${p.known_asteroids_not_found} faint known asteroids there.`
}

void start()
