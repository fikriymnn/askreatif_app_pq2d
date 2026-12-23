from fastapi import FastAPI
from fastapi.testclient import TestClient

from app.site import SiteLogin, WebApp


def _site(tmp_path):
    (tmp_path / "index.html").write_text("beranda")
    (tmp_path / "main.dart.js").write_text("kode")
    app = FastAPI()
    app.add_middleware(SiteLogin, user="askreatif", password="rahasia-tes")

    @app.get("/health")
    def health():
        return {"status": "ok"}

    @app.get("/api/v1/customers")
    def customers():
        return []

    app.mount("/", WebApp(directory=str(tmp_path), html=True), name="web")
    return TestClient(app)


def test_everything_but_health_needs_the_login(tmp_path):
    c = _site(tmp_path)
    assert c.get("/health").status_code == 200
    for path in ("/", "/main.dart.js", "/api/v1/customers", "/docs", "/openapi.json", "/health/"):
        r = c.get(path, follow_redirects=False)
        assert r.status_code == 401, path
        assert r.headers["www-authenticate"].startswith("Basic")
    assert c.get("/", auth=("askreatif", "salah")).status_code == 401
    assert c.get("/", headers={"Authorization": "Basic %%%"}).status_code == 401
    assert c.get("/", headers={"Authorization": "Bearer x"}).status_code == 401


def test_login_opens_the_web_app_and_the_api(tmp_path):
    c = _site(tmp_path)
    c.auth = ("askreatif", "rahasia-tes")
    assert c.get("/").text == "beranda"
    r = c.get("/main.dart.js")
    assert r.text == "kode" and r.headers["cache-control"] == "no-cache"
    assert c.get("/main.dart.js", headers={"If-None-Match": r.headers["etag"]}).status_code == 304
    assert c.get("/api/v1/customers").json() == []
