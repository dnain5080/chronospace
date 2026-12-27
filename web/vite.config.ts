import { defineConfig } from 'vite'

export default defineConfig({
  base: './',
  server: { port: 5173, proxy: { '/api': 'http://127.0.0.1:8787' } },
  // iCloud syncs the Desktop and can rename freshly built files. It skips names ending in .nosync.
  build: { outDir: 'dist.nosync', emptyOutDir: true, chunkSizeWarningLimit: 900 },
})
