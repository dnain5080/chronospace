export const $ = <T extends HTMLElement>(selector: string, root: ParentNode = document) => {
  const el = root.querySelector<T>(selector)
  if (!el) throw new Error(`missing element ${selector}`)
  return el
}
export const reducedMotion = () => matchMedia('(prefers-reduced-motion: reduce)').matches
export const escapeHtml = (s: string) => s.replace(/[&<>"']/g, (c) => `&#${c.charCodeAt(0)};`)
/** True when a key press belongs to a form control rather than to the page. */
export const typing = (e: KeyboardEvent) =>
  e.target instanceof HTMLElement && !!e.target.closest('input, select, textarea, button, a, [tabindex="0"]')

export async function getJson<T>(url: string): Promise<T> {
  const r = await fetch(url)
  if (!r.ok) throw new Error(`${url} could not be loaded (${r.status})`)
  return r.json() as Promise<T>
}
