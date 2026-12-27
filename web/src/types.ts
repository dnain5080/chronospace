export interface Place { ra: number; dec: number; x: number; y: number }
export interface Observation {
  object: string; field: string; time_utc: string; mjd_utc: number
  patch: { ra: number; dec: number; pixels: number; arcsec_per_pixel: number }
  wavelength_um: number; collection: string; source_url: string; obs_id: string
  predicted: Place; measured: (Place & { offset_arcsec: number }) | null
  snr: number | null; miss_reason: string | null; other_detections: number
  earth_distance_au: number; sun_distance_au: number; speed_km_s: number; sky_motion_arcsec_hr: number
  images: { image: string; reference: string; difference: string }
  reference: { obs_id: string; time_utc: string; wavelength_um: number; collection: string; source_url: string }
}
export interface Body { start_mjd: number; step_days: number; samples: number[][]; orbit: number[][] }
export interface Track {
  match: string; n: number; images: number; field: string
  speed: number; speed_err: number; direction: number; direction_err: number
  horizons_speed: number | null; horizons_direction: number | null
}
export interface ObjectData {
  id: string; name: string; kind: string; observations: Observation[]; tracks: Track[]; motion: Body; bound: boolean
}
export interface Index {
  objects: { id: string; name: string; kind: string; file: string; observations: number; found: number }[]
  control: { images: number; detections: number; tracks: number }
  comet_patch: { images: number; found: number; other_detections: number; known_asteroids_not_found: number }
  pixel_arcsec: number
}
