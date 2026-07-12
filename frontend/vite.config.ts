import { defineConfig } from 'vite'
import react from '@vitejs/plugin-react'

// Dev-server proxy: the SPA talks to `/api/*`, which maps onto a local
// `traincraft serve` instance (default 127.0.0.1:8137, no path prefix).
export default defineConfig({
  plugins: [react()],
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
