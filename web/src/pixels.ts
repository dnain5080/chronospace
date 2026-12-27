/** Maths on real pixel values: stretch, stacking, subtraction, brightness. NaN = masked. */

export function median(values: Float32Array | number[]): number {
  const v = Float32Array.from(values as ArrayLike<number>).filter((x) => Number.isFinite(x)).sort()
  return v.length ? v[v.length >> 1] : NaN
}
/** Scatter of the background, ignoring stars. */
export function noise(image: Float32Array): number {
  const m = median(image)
  return 1.4826 * median(image.map((v) => Math.abs(v - m)))
}
/** Average of several images, skipping masked pixels. */
export function stack(images: Float32Array[]): Float32Array {
  const out = new Float32Array(images[0].length)
  for (let i = 0; i < out.length; i++) {
    let s = 0, n = 0
    for (const im of images) if (Number.isFinite(im[i])) { s += im[i]; n++ }
    out[i] = n ? s / n : NaN
  }
  return out
}
export const subtract = (a: Float32Array, b: Float32Array) => a.map((v, i) => v - b[i])

/** Total brightness within `radius` pixels of the image centre, in millijansky. */
export function centreFlux(image: Float32Array, pixels: number, arcsec: number, radius = 2): number | null {
  const mid = (pixels - 1) / 2
  let sum = 0, used = 0, all = 0
  for (let y = 0; y < pixels; y++) for (let x = 0; x < pixels; x++) {
    if (Math.hypot(x - mid, y - mid) > radius) continue
    all++
    const v = image[y * pixels + x]
    if (Number.isFinite(v)) { sum += v; used++ }
  }
  if (used < all) return null
  const steradians = (arcsec / 206264.806) ** 2
  return sum * steradians * 1e9 // MJy to mJy
}

/** Draw with an asinh stretch from lo to hi. Masked pixels stay transparent. */
export function draw(canvas: HTMLCanvasElement, image: Float32Array, pixels: number, lo: number, hi: number, soft: number) {
  canvas.width = canvas.height = pixels
  const ctx = canvas.getContext('2d')!
  const out = ctx.createImageData(pixels, pixels)
  const a = Math.asinh(lo / soft), b = Math.asinh(hi / soft)
  for (let i = 0; i < image.length; i++) {
    if (!Number.isFinite(image[i])) continue
    const g = 255 * Math.min(1, Math.max(0, (Math.asinh(image[i] / soft) - a) / (b - a)))
    out.data.set([g, g, g, 255], i * 4)
  }
  ctx.putImageData(out, 0, 0)
}
