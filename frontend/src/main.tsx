import { StrictMode } from 'react'
import { createRoot } from 'react-dom/client'
import { QueryClient, QueryClientProvider } from '@tanstack/react-query'
import { createBrowserRouter, RouterProvider } from 'react-router-dom'
import './index.css'
import App from './App.tsx'
import RunsPage from './pages/RunsPage.tsx'
import RunDetailPage from './pages/RunDetailPage.tsx'
import ShellPage from './shell/ShellPage.tsx'

const queryClient = new QueryClient({
  defaultOptions: {
    queries: { retry: 1, refetchOnWindowFocus: false },
  },
})

const router = createBrowserRouter([
  // the workbench shell — the app's home
  { path: '/', element: <ShellPage /> },
  // classic pages: run browser + run detail
  {
    path: '/runs',
    element: <App />,
    children: [
      { index: true, element: <RunsPage /> },
      { path: ':name', element: <RunDetailPage /> },
    ],
  },
])

createRoot(document.getElementById('root')!).render(
  <StrictMode>
    <QueryClientProvider client={queryClient}>
      <RouterProvider router={router} />
    </QueryClientProvider>
  </StrictMode>,
)
