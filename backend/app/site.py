"""Serving the whole product from one address: a shared login and the web app."""
import base64
import binascii
import secrets

from starlette.datastructures import Headers
from starlette.responses import Response
from starlette.staticfiles import StaticFiles
from starlette.types import ASGIApp, Receive, Scope, Send


class SiteLogin:
    """HTTP Basic login for everything except /health.

    One shared password, only meant to be used behind HTTPS. It keeps outsiders
    away from customer data; it does not tell consultants apart.
    """

    def __init__(self, app: ASGIApp, user: str, password: str) -> None:
        self.app = app
        self.expected = f"{user}:{password}".encode()

    def _allowed(self, header: str) -> bool:
        scheme, _, value = header.partition(" ")
        if scheme.lower() != "basic":
            return False
        try:
            given = base64.b64decode(value, validate=True)
        except (binascii.Error, ValueError):
            return False
        return secrets.compare_digest(given, self.expected)

    async def __call__(self, scope: Scope, receive: Receive, send: Send) -> None:
        if scope["type"] == "lifespan" or scope.get("path") == "/health" \
                or self._allowed(Headers(scope=scope).get("authorization", "")):
            await self.app(scope, receive, send)
            return
        response = Response("Perlu login.", status_code=401, headers={"WWW-Authenticate": 'Basic realm="ASKREATIF"'})
        await response(scope, receive, send)


class WebApp(StaticFiles):
    """Flutter web build. File names stay the same between builds, so browsers
    must ask whether a file changed before using their copy."""

    def file_response(self, *args, **kwargs) -> Response:
        response = super().file_response(*args, **kwargs)
        response.headers["Cache-Control"] = "no-cache"
        return response
