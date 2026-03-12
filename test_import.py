#!/usr/bin/env python3
"""Test if all imports work correctly"""
import sys

print("Testing imports...")

try:
    print("1. Testing FastAPI...")
    from fastapi import FastAPI
    print("   ✓ FastAPI OK")
except ImportError as e:
    print(f"   ✗ FastAPI FAILED: {e}")
    sys.exit(1)

try:
    print("2. Testing RDKit...")
    from rdkit import Chem
    print("   ✓ RDKit OK")
except ImportError as e:
    print(f"   ✗ RDKit FAILED: {e}")
    sys.exit(1)

try:
    print("3. Testing app modules...")
    from app.main import app
    print("   ✓ app.main OK")
except Exception as e:
    print(f"   ✗ app.main FAILED: {e}")
    import traceback
    traceback.print_exc()
    sys.exit(1)

print("\n✅ All imports successful!")
print("\nNow testing server startup...")

try:
    import uvicorn
    print("Starting server on http://127.0.0.1:8000")
    uvicorn.run(
        "app.main:app",
        host="0.0.0.0",  # Changed to 0.0.0.0 to accept all connections
        port=8000,
        reload=True,
        log_level="info"
    )
except Exception as e:
    print(f"Server startup failed: {e}")
    import traceback
    traceback.print_exc()
    sys.exit(1)
