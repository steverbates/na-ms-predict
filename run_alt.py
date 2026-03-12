#!/usr/bin/env python3
"""
Development server runner for MS-FragPredict on port 8001
Run with: uv run python run_alt.py
"""
import uvicorn

if __name__ == "__main__":
    uvicorn.run(
        "app.main:app",
        host="0.0.0.0",
        port=8001,  # Different port to avoid conflict
        reload=True,
        log_level="info"
    )
