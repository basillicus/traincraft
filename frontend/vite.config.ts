import { createRequire } from 'node:module'
import { readFileSync } from 'node:fs'
import { defineConfig, type Plugin } from 'vite'
import react from '@vitejs/plugin-react'

// chemiscope ships a pre-built UMD bundle the Dataset widget loads as a raw
// <script> (it mutates its own exports, so it can't survive Vite's ESM
// dep-prebundle). `?url` gets it emitted verbatim in the production build, but
// the dev server otherwise runs the fetched .js through esbuild — which expands
// the minified ES classes and breaks its bundled 3Dmol at runtime. This dev-only
// middleware answers the bundle's own path with the untouched bytes.
function chemiscopeRaw(): Plugin {
  const file = createRequire(import.meta.url).resolve('chemiscope/dist/chemiscope.min.js')
  return {
    name: 'chemiscope-raw',
    apply: 'serve',
    configureServer(server) {
      server.middlewares.use((req, res, next) => {
        // Only answer the widget's fetch() (Sec-Fetch-Dest: empty). The same
        // path with ?url is also requested by the module graph as an import —
        // that one must reach vite and come back as `export default "<url>"`.
        const isModuleReq = req.headers['sec-fetch-dest'] === 'script'
        if (!isModuleReq && req.url && req.url.split('?')[0].endsWith('/chemiscope/dist/chemiscope.min.js')) {
          res.setHeader('Content-Type', 'text/javascript')
          res.end(readFileSync(file))
          return
        }
        next()
      })
    },
  }
}

// Dev-server proxy: the SPA talks to `/api/*`, which maps onto a local
// `traincraft serve` instance (default 127.0.0.1:8137, no path prefix).
export default defineConfig({
  plugins: [react(), chemiscopeRaw()],
  // react-grid-layout reads process.env["NODE_ENV"] at drag time; bracket
  // access dodges the default NODE_ENV define, so the browser needs process.env
  // to exist or every drag/resize dies with "process is not defined"
  define: { 'process.env': {} },
  server: {
    proxy: {
      '/api': {
        target: 'http://127.0.0.1:8137',
        rewrite: (path) => path.replace(/^\/api/, ''),
      },
    },
  },
})
