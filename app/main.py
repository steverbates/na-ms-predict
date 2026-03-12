from pathlib import Path

from fastapi import FastAPI
from fastapi.staticfiles import StaticFiles
from fastapi.responses import FileResponse, Response

from app.api.routes import router

# Resolve frontend directory relative to this file
APP_DIR = Path(__file__).resolve().parent
FRONTEND_DIR = APP_DIR.parent / "frontend"

# Minimal 1x1 transparent PNG for favicon (avoids 404 on /favicon.ico)
FAVICON_PNG = (
    b"\x89PNG\r\n\x1a\n\x00\x00\x00\rIHDR\x00\x00\x00\x01\x00\x00\x00\x01"
    b"\x08\x06\x00\x00\x00\x1f\x15\xc4\x89\x00\x00\x00\nIDATx\x9cc\x00\x01"
    b"\x00\x00\x05\x00\x01\r\n-\xb4\x00\x00\x00\x00IEND\xaeB`\x82"
)


def create_app() -> FastAPI:
    app = FastAPI(title="MS-FragPredict", version="0.1.0")
    app.include_router(router, prefix="/api")

    if FRONTEND_DIR.is_dir():
        app.mount("/static", StaticFiles(directory=str(FRONTEND_DIR)), name="static")

    @app.get("/favicon.ico", include_in_schema=False)
    async def favicon():
        return Response(content=FAVICON_PNG, media_type="image/png")

    @app.get("/")
    async def root():
        index_path = FRONTEND_DIR / "index.html"
        if not index_path.exists():
            return {"message": "MS-FragPredict API", "docs": "/docs"}
        return FileResponse(str(index_path))

    return app


app = create_app()
