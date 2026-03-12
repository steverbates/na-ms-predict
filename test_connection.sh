#!/bin/bash
# Test if server is responding
echo "Testing localhost connections..."
echo ""

echo "1. Testing http://localhost:8000"
curl -I http://localhost:8000 2>&1
echo ""

echo "2. Testing http://127.0.0.1:8000"
curl -I http://127.0.0.1:8000 2>&1
echo ""

echo "3. Testing http://0.0.0.0:8000"
curl -I http://0.0.0.0:8000 2>&1
echo ""

echo "4. Checking what's listening on port 8000:"
lsof -i :8000 2>&1
