"""Thin service layer: the same operations as HTTP (FastAPI) and MCP tools.

``core.py`` holds the dependency-free operations; ``create_app`` /
``create_mcp`` wrap them for the two transports. fastapi/uvicorn/mcp are
optional deps (``pixi install -e service``) imported only inside the factories,
so the core package stays lean.
"""

from .app import create_app
from .mcp_server import create_mcp

__all__ = ["create_app", "create_mcp"]
