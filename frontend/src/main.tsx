import { StrictMode } from 'react'
import { createRoot } from 'react-dom/client'
import { QueryClient, QueryClientProvider } from '@tanstack/react-query'
import { createBrowserRouter, RouterProvider } from 'react-router-dom'
import './index.css'
import App from './App.tsx'
import RunsPage from './pages/RunsPage.tsx'
import RunDetailPage from './pages/RunDetailPage.tsx'
import ShellPrototypePage from './prototype/shell/ShellPrototypePage.tsx'

const queryClient = new QueryClient({
  defaultOptions: {
    queries: { retry: 1, refetchOnWindowFocus: false },
  },
})

const router = createBrowserRouter([
  {
    path: '/',
    element: <App />,
    children: [
      { index: true, element: <RunsPage /> },
      { path: 'runs/:name', element: <RunDetailPage /> },
    ],
  },
  // PROTOTYPE — workbench shell variants; delete when the design is decided
  { path: '/prototype/shell', element: <ShellPrototypePage /> },
])

createRoot(document.getElementById('root')!).render(
  <StrictMode>
    <QueryClientProvider client={queryClient}>
      <RouterProvider router={router} />
    </QueryClientProvider>
  </StrictMode>,
)
