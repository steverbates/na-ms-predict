#!/usr/bin/env python3
"""
Development server runner for MS-FragPredict
Run with: uv run python run.py
Or after uv sync: python run.py
"""
import uvicorn

if __name__ == "__main__":
    uvicorn.run(
        "app.main:app",
        host="0.0.0.0",  # Listen on all interfaces
        port=8000,
        reload=True,
        log_level="info"
    )
