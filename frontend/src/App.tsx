import { Link, Outlet } from 'react-router-dom'

function App() {
  return (
    <>
      <header className="topbar">
        <Link to="/" className="brand">
          TrainCraft
        </Link>
        <nav>
          <Link to="/">Workbench</Link> <Link to="/runs">Runs</Link>
        </nav>
      </header>
      <main className="page">
        <Outlet />
      </main>
    </>
  )
}

export default App
