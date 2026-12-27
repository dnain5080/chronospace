import * as THREE from 'three'
import { OrbitControls } from 'three/examples/jsm/controls/OrbitControls.js'
import { positionAt } from './ephemeris'
import { reducedMotion } from './dom'
import type { Body, ObjectData } from './types'

/** Ecliptic (x, y, z north) to three.js (y up). */
const place = (p: number[], out = new THREE.Vector3()) => out.set(p[0], p[2], -p[1])
const ease = (t: number) => (t < 0.5 ? 4 * t ** 3 : 1 - (-2 * t + 2) ** 3 / 2)
const css = (name: string) => getComputedStyle(document.documentElement).getPropertyValue(name).trim()
const line = (points: number[][], material: THREE.Material) =>
  new THREE.Line(new THREE.BufferGeometry().setFromPoints(points.map((p) => place(p))), material)

/** Screen sizes only. They are chosen to be visible, not to scale. */
const DOT: Record<string, number> = { Sun: 0.013, Jupiter: 0.009, Saturn: 0.008, Uranus: 0.007, Neptune: 0.007 }

/** The 3D Solar System. One instance is shared by the opening and the follow page. */
export class SolarView {
  readonly root = document.createElement('div')
  private renderer: THREE.WebGLRenderer
  private scene = new THREE.Scene()
  private camera = new THREE.PerspectiveCamera(42, 1, 0.01, 5000)
  private controls: OrbitControls
  private labels = document.createElement('div')
  private dots = new Map<string, { mesh: THREE.Mesh; label: HTMLElement; size: number }>()
  private planetLines: THREE.Line[] = []
  private objectLine?: THREE.Line
  private sight: THREE.Line
  private stars: THREE.Points
  private object?: ObjectData
  private mjd = 61023.3
  private frame = 0
  private moves: { start: number; ms: number; step: (t: number) => void }[] = []
  private shift = 0

  constructor(private planets: Record<string, Body>, stars: number[][]) {
    this.root.className = 'solar'
    this.renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true })
    this.renderer.setPixelRatio(Math.min(devicePixelRatio, 2))
    this.renderer.domElement.setAttribute('role', 'img')
    this.labels.className = 'solar-labels'
    this.labels.setAttribute('aria-hidden', 'true')
    this.root.append(this.renderer.domElement, this.labels)

    const sky = new THREE.BufferGeometry()
    sky.setAttribute('position', new THREE.Float32BufferAttribute(
      stars.flatMap((s) => place(s).multiplyScalar(2000).toArray()), 3))
    sky.setAttribute('size', new THREE.Float32BufferAttribute(stars.map((s) => Math.max(0.9, 3.6 - 0.55 * s[3])), 1))
    this.stars = new THREE.Points(sky, new THREE.ShaderMaterial({
      transparent: true, depthWrite: false,
      uniforms: { color: { value: new THREE.Color() }, opacity: { value: 0.6 }, ratio: { value: this.renderer.getPixelRatio() } },
      vertexShader: 'attribute float size; uniform float ratio; void main(){ gl_Position = projectionMatrix * modelViewMatrix * vec4(position,1.); gl_PointSize = size * ratio; }',
      fragmentShader: 'uniform vec3 color; uniform float opacity; void main(){ float d = length(gl_PointCoord - .5); if (d > .5) discard; gl_FragColor = vec4(color, opacity); }',
    }))
    this.scene.add(this.stars)

    for (const [name, body] of Object.entries(planets)) {
      const l = line(body.orbit, new THREE.LineBasicMaterial({ transparent: true, opacity: name === 'Earth' ? 0.55 : 0.28 }))
      this.planetLines.push(l)
      this.scene.add(l)
      this.addDot(name)
    }
    this.addDot('Sun')
    this.sight = new THREE.Line(new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(), new THREE.Vector3()]),
      new THREE.LineDashedMaterial({ transparent: true, opacity: 0.8, dashSize: 0.06, gapSize: 0.05 }))
    this.sight.frustumCulled = false
    this.scene.add(this.sight)

    this.camera.position.set(4, 9, 15)
    this.controls = new OrbitControls(this.camera, this.renderer.domElement)
    Object.assign(this.controls, { enableDamping: true, dampingFactor: 0.08, minDistance: 0.4, maxDistance: 140, enablePan: false })
    this.controls.addEventListener('change', () => this.draw())
    this.controls.addEventListener('start', () => { this.moves = []; this.controls.autoRotate = false })
    new ResizeObserver(() => this.resize()).observe(this.root)
    this.recolor()
  }

  private addDot(name: string) {
    const mesh = new THREE.Mesh(new THREE.SphereGeometry(1, 24, 16), new THREE.MeshBasicMaterial())
    const label = document.createElement('span')
    label.textContent = name
    this.labels.append(label)
    this.scene.add(mesh)
    this.dots.set(name, { mesh, label, size: DOT[name] ?? 0.006 })
  }

  mount(parent: HTMLElement, opening: boolean) {
    parent.prepend(this.root)
    this.shift = opening ? 0.2 : 0
    this.controls.enableZoom = !opening
    this.controls.autoRotate = opening && !reducedMotion()
    this.controls.autoRotateSpeed = 0.15
    this.resize()
  }

  setObject(data: ObjectData) {
    if (this.objectLine) {
      this.scene.remove(this.objectLine)
      this.objectLine.geometry.dispose()
      const old = this.dots.get('object')!
      this.scene.remove(old.mesh)
      old.label.remove()
      this.dots.delete('object')
    }
    this.object = data
    this.objectLine = line(data.motion.orbit, new THREE.LineBasicMaterial({ transparent: true, opacity: 0.9 }))
    this.scene.add(this.objectLine)
    this.addDot('object')
    const dot = this.dots.get('object')!
    dot.label.textContent = data.name
    dot.label.className = 'tracked'
    dot.size = 0.009
    this.renderer.domElement.setAttribute('aria-label',
      `3D map of the Solar System showing the Sun, the planets and the path of ${data.name}`)
    this.recolor()
    this.update()
  }

  recolor() {
    const ink = new THREE.Color(css('--ink')), accent = new THREE.Color(css('--accent'))
    for (const [name, d] of this.dots) (d.mesh.material as THREE.MeshBasicMaterial).color = name === 'object' ? accent : ink
    for (const l of this.planetLines) (l.material as THREE.LineBasicMaterial).color = ink
    if (this.objectLine) (this.objectLine.material as THREE.LineBasicMaterial).color = accent
    ;(this.sight.material as THREE.LineDashedMaterial).color = ink
    ;(this.stars.material as THREE.ShaderMaterial).uniforms.color.value = ink
    this.draw()
  }

  /** Move every body to a date, passing through the real positions in between. */
  setDate(mjd: number, animate = true) {
    const from = this.mjd
    if (!animate || reducedMotion() || Math.abs(mjd - from) < 1e-6) { this.mjd = mjd; this.update(); return }
    const ms = Math.min(1600, 350 + 40 * Math.abs(mjd - from))
    this.move(ms, (t) => { this.mjd = from + (mjd - from) * ease(t); this.update() })
  }

  /** Glide so the Sun, Earth and the object are all in view. */
  frameObject(ms = 2600) {
    if (!this.object) return
    const earth = place(positionAt(this.planets.Earth, this.mjd)), obj = place(positionAt(this.object.motion, this.mjd))
    const centre = new THREE.Vector3().add(earth).add(obj).divideScalar(3)
    const reach = Math.max(centre.length(), centre.distanceTo(earth), centre.distanceTo(obj), 0.8)
    const side = new THREE.Vector3().subVectors(obj, earth).cross(new THREE.Vector3(0, 1, 0)).normalize()
    const to = side.multiplyScalar(1.7).add(new THREE.Vector3(0, 1.9, 0)).normalize()
      .multiplyScalar(reach * 3.5 * Math.max(1, 1.35 / this.camera.aspect)).add(centre)
    this.glide(to, centre, ms)
  }

  overview(ms = 0) { this.glide(new THREE.Vector3(3.2, 4.6, 8.4), new THREE.Vector3(0, 0, 0), ms) }

  private glide(position: THREE.Vector3, target: THREE.Vector3, ms: number) {
    const p0 = this.camera.position.clone(), t0 = this.controls.target.clone()
    if (!ms || reducedMotion()) { this.camera.position.copy(position); this.controls.target.copy(target); this.controls.update(); this.draw(); return }
    this.move(ms, (t) => {
      this.camera.position.lerpVectors(p0, position, ease(t))
      this.controls.target.lerpVectors(t0, target, ease(t))
    })
  }

  private move(ms: number, step: (t: number) => void) {
    this.moves.push({ start: performance.now(), ms, step })
    this.draw()
  }

  private update() {
    for (const [name, body] of Object.entries(this.planets)) place(positionAt(body, this.mjd), this.dots.get(name)!.mesh.position)
    if (this.object) {
      const earth = this.dots.get('Earth')!.mesh.position, obj = this.dots.get('object')!.mesh.position
      place(positionAt(this.object.motion, this.mjd), obj)
      this.sight.geometry.setFromPoints([earth, obj])
      this.sight.computeLineDistances()
    }
    this.draw()
  }

  private resize() {
    const { clientWidth: w, clientHeight: h } = this.root
    if (!w || !h) return
    this.renderer.setSize(w, h, false)
    this.camera.aspect = w / h
    if (this.shift && w > 900) this.camera.setViewOffset(w, h, -w * this.shift, 0, w, h)
    else this.camera.clearViewOffset()
    this.camera.updateProjectionMatrix()
    this.draw()
  }

  private draw() {
    if (!this.frame) this.frame = requestAnimationFrame((now) => this.render(now))
  }

  private render(now: number) {
    this.frame = 0
    if (!this.root.isConnected || !this.root.clientWidth) return
    this.moves = this.moves.filter((m) => {
      const t = Math.min(1, Math.max(0, (now - m.start) / m.ms))
      m.step(t)
      return t < 1
    })
    const again = this.controls.update() || this.moves.length > 0 || this.controls.autoRotate
    const { clientWidth: w, clientHeight: h } = this.root
    const taken: [number, number][] = []
    const order = [...this.dots].sort(([a], [b]) => rank(a) - rank(b))
    const v = new THREE.Vector3()
    this.camera.updateMatrixWorld()
    for (const [, d] of order) {
      d.mesh.scale.setScalar(d.mesh.position.distanceTo(this.camera.position) * d.size)
      v.copy(d.mesh.position).project(this.camera)
      const x = (v.x + 1) / 2 * w, y = (1 - v.y) / 2 * h
      const clear = v.z < 1 && x > 0 && x < w && y > 10 && y < h - 10 && !taken.some(([a, b]) => Math.abs(a - x) < 62 && Math.abs(b - y) < 18)
      d.label.style.opacity = clear ? '1' : '0'
      if (!clear) continue
      taken.push([x, y])
      const gap = 7 + d.size * h * 1.3, wide = d.label.offsetWidth
      d.label.style.transform = `translate(${x + gap + wide > w ? x - gap - wide : x + gap}px, ${y - 10}px)`
    }
    this.renderer.render(this.scene, this.camera)
    if (again) this.draw()
  }
}
const rank = (n: string) => ['object', 'Earth', 'Sun'].indexOf(n) + 1 || 9
