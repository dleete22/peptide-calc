#!/bin/bash
# Builds "Peptide Calculator.app" next to this script, so you can double-click it
# (or drag it to the Dock). It simply runs peptide_gui.py with the Python found now.
# Re-run this script if you move the project folder or change your Python.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
PY="$(command -v python3)" || { echo "python3 not found"; exit 1; }
"$PY" -c "import tkinter" 2>/dev/null || { echo "This Python ($PY) has no tkinter."; exit 1; }
APP="$HERE/Peptide Calculator.app"

rm -rf "$APP"
mkdir -p "$APP/Contents/MacOS" "$APP/Contents/Resources"
[ -f "$HERE/assets/AppIcon.icns" ] && cp "$HERE/assets/AppIcon.icns" "$APP/Contents/Resources/AppIcon.icns"
cat > "$APP/Contents/Info.plist" <<PLIST
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0"><dict>
  <key>CFBundleName</key><string>Peptide Calculator</string>
  <key>CFBundleDisplayName</key><string>Peptide Calculator</string>
  <key>CFBundleIdentifier</key><string>local.peptide-calc</string>
  <key>CFBundleExecutable</key><string>PeptideCalculator</string>
  <key>CFBundlePackageType</key><string>APPL</string>
  <key>CFBundleIconFile</key><string>AppIcon</string>
  <key>CFBundleVersion</key><string>1.0</string>
  <key>NSHighResolutionCapable</key><true/>
</dict></plist>
PLIST
cat > "$APP/Contents/MacOS/PeptideCalculator" <<LAUNCH
#!/bin/bash
exec "$PY" "$HERE/peptide_gui.py" "\$@"
LAUNCH
chmod +x "$APP/Contents/MacOS/PeptideCalculator"
echo "Built: $APP"
echo "Uses Python: $PY"
