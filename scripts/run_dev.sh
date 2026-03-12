#!/usr/bin/env bash
# Run development server: uv run uvicorn app.main:app --reload
set -e
cd "$(dirname "$0")/.."
exec uv run uvicorn app.main:app --reload --port 8000
