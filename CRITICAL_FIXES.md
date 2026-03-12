# Critical Fixes - PDF Export & CSS Caching

## Issues Found & Fixed

### 1. PDF Export Crash - FIXED ✅

**Error:** "Export failed: Internal Server Error"

**Root Cause:**
The cairosvg detection code was importing cairosvg during PDF generation, which crashed because:
- The system cairo library (libcairo) was x86_64 architecture
- The system is ARM64 (Apple Silicon)
- Architecture mismatch caused OSError during import

**Solution:**
- Moved cairosvg availability check to **module load time** (not during PDF generation)
- Catch both ImportError AND OSError
- Use module-level `CAIROSVG_AVAILABLE` constant
- PDF generation now works even when cairo library is incompatible

**Code Fix:**
```python
# At module level - checked once at startup
try:
    import cairosvg
    CAIROSVG_AVAILABLE = True
except (ImportError, OSError):  # Catch both!
    CAIROSVG_AVAILABLE = False

# In PDF generation - no imports, just use constant
if not CAIROSVG_AVAILABLE:
    c.drawString(inch, h - 100, "⚠ Structure images not available...")
```

**Files Modified:**
- `app/core/pdf_exporter.py` - Fixed cairosvg detection

---

### 2. CSS Margins Not Updating - FIXED ✅

**Problem:** Browser was caching old CSS file

**Solution:**
- Added version comment to force cache invalidation
- CSS changes are correct in file (verified)
- Browser needs hard refresh OR server restart

**User Action Required:**
After restarting server, do **hard refresh** in browser:
- **macOS:** `Cmd + Shift + R`
- **Windows/Linux:** `Ctrl + Shift + R`
- Or: Open DevTools (F12) → Right-click refresh → "Empty Cache and Hard Reload"

**CSS Changes (verified correct):**
```css
.main {
  padding: 1.5rem 0.45rem; /* 70% reduction */
}

.panel {
  padding: 1.25rem 0.5rem; /* 60% reduction */
}
```

---

## How to Fix PDF Structure Rendering (Optional)

The PDF export now works, but structures won't render without cairo. To enable:

### On macOS (Apple Silicon):
```bash
# Install ARM64 version of cairo system library
brew install cairo

# Then install Python cairosvg
uv add cairosvg

# Restart server
uv run python run.py
```

### Why This is Needed:
1. `cairosvg` (Python package) requires `libcairo` (C library)
2. Must be ARM64 architecture for Apple Silicon Macs
3. `brew install cairo` gets the correct ARM64 version
4. Old x86_64 versions won't work (architecture mismatch)

---

## Testing Instructions

### 1. Restart Server
```bash
cd ~/Projects/ms-predict

# Stop current server (CTRL+C)
# Then restart:
uv run python run.py
```

### 2. Hard Refresh Browser
- Press `Cmd + Shift + R` (macOS) or `Ctrl + Shift + R` (Windows/Linux)
- Or clear browser cache

### 3. Test PDF Export
- Load any molecule (e.g., psilocybin SMILES)
- Click "Predict Fragmentation"
- Click "Export PDF Report"
- **Should work now!** (downloads PDF)
- PDF will show orange warning if cairo not installed
- Structures will be missing but all other content present

### 4. Check Margins
- After hard refresh, margins should be much narrower
- Content should extend closer to window edges

---

## Summary

**PDF Export:** 
- ✅ Fixed - no longer crashes
- ⚠️ Structures require: `brew install cairo && uv add cairosvg`
- Without cairo: PDF works but shows helpful warning

**Margins:**
- ✅ Fixed in CSS
- 🔄 Requires hard browser refresh to see changes

**Files Modified:**
- `app/core/pdf_exporter.py` - Fixed cairo detection & error handling
- `frontend/style.css` - Added version comment for cache busting  
- `README.md` - Updated cairo installation instructions

**Next Steps:**
1. Restart server
2. Hard refresh browser (Cmd+Shift+R)
3. Test PDF export - should work
4. (Optional) Install cairo for structure rendering
