#!/usr/bin/env bash
# This file is part of newVM.
# Copyright (C) 2026 Howard Dent
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Package one Lazarus project as a signed, notarised, universal macOS app in a
# drag-to-Applications disk image:
#
#   release/package-macos.sh [options] <path/to/Project.lpi>
#
#   --name <text>       the app's display name [the project's name]
#   --id <bundle id>    CFBundleIdentifier [com.github.howarddent.<project>]
#   --version <x.y>     CFBundleShortVersionString [1.0]
#   --profile <name>    notarytool keychain profile [mhuk-notary]
#   --identity <id>     codesign identity, name or SHA-1 [the keychain's one
#                       valid "Developer ID Application" identity]
#   --no-notarize       sign but do not notarise (for a quick local build)
#   --working-tree      package the tracked files as they are now, not HEAD
#
# Example (the first use, 2027-01-02):
#   release/package-macos.sh --name "Mental Health UK" \
#     demos/mentalHealthUK/mentalHealthUK.lpi
#
# Steps:
#  1. Stage a clean copy of the sources (git archive of HEAD, or the working
#     tree's tracked files) and put release/newVMConfig.release.inc in place
#     of newVMConfig.inc: no backend libraries, so the app needs only macOS.
#  2. Build with lazbuild (Cocoa) for aarch64 and x86_64, adding -O2 -Xs -g-
#     -WM11.0 (optimised, stripped, macOS 11 or later) to the staged .lpi.
#  3. Fail if either binary links anything outside /System/Library or
#     /usr/lib. (newVM still looks for optional libraries such as FFTW by name
#     at run time; with the release config nothing depends on finding them.)
#  4. lipo the two into one binary and build the .app, with an Info.plist
#     whose NSPrincipalClass is TCocoaApplication - NOT NSApplication: the
#     LCL's Cocoa interface needs its own subclass, and a bundle naming
#     NSApplication dies at launch with "-[NSApplication lclSetLCLMainLoop:]:
#     unrecognized selector" (Finder reports only error -10810).
#  5. Sign the app (hardened runtime, secure timestamp), notarise it, staple.
#  6. Build the .dmg (the app plus an Applications link), sign, notarise,
#     staple, and check both with Gatekeeper (spctl).
#
# Output: release/out/<Project>-<version>.dmg (release/out is not tracked).
#
# One-off set-up, on the Mac that signs (see CLAUDE.md, "Packaging a demo for
# macOS"):
#  - a "Developer ID Application" certificate with its private key in the
#    login keychain. An "Apple Development" certificate will not do: Apple
#    does not notarise it. It must come from the paid team, not a "Personal
#    Team"; Xcode -> Settings -> Accounts -> Manage Certificates, or a CSR
#    uploaded at developer.apple.com.
#  - a notarytool profile: run, in Terminal.app itself (its password prompt
#    does not work through a non-interactive shell),
#      xcrun notarytool store-credentials "<profile>" \
#        --apple-id <Apple ID> --team-id <team ID from the certificate>
#    with an app-specific password from appleid.apple.com.
set -euo pipefail

NAME=""; BUNDLEID=""; VERSION="1.0"; PROFILE="mhuk-notary"; IDENTITY=""
NOTARIZE=1; WORKTREE=0
while [ $# -gt 0 ]; do
  case "$1" in
    --name) NAME="$2"; shift 2 ;;
    --id) BUNDLEID="$2"; shift 2 ;;
    --version) VERSION="$2"; shift 2 ;;
    --profile) PROFILE="$2"; shift 2 ;;
    --identity) IDENTITY="$2"; shift 2 ;;
    --no-notarize) NOTARIZE=0; shift ;;
    --working-tree) WORKTREE=1; shift ;;
    -h|--help) sed -n '5,22p' "$0"; exit 0 ;;
    -*) echo "unknown option $1" >&2; exit 2 ;;
    *) break ;;
  esac
done
[ $# -eq 1 ] || { echo "usage: $0 [options] <path/to/Project.lpi>" >&2; exit 2; }
[ "$(uname -s)" = Darwin ] || { echo "macOS only" >&2; exit 2; }

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
LPI="$1"
case "$LPI" in /*) LPI="${LPI#"$ROOT"/}" ;; esac
[ -f "$ROOT/$LPI" ] || { echo "no such project: $LPI" >&2; exit 2; }
PROJ="$(basename "$LPI" .lpi)"
PROJDIR="$(dirname "$LPI")"
TARGET="$(sed -n '/<Target>/,/<\/Target>/s/.*<Filename Value="\([^"]*\)".*/\1/p' "$ROOT/$LPI" | head -1)"
TARGET="${TARGET:-$PROJ}"
NAME="${NAME:-$PROJ}"
BUNDLEID="${BUNDLEID:-com.github.howarddent.$(echo "$PROJ" | tr '[:upper:]' '[:lower:]' | tr -cd 'a-z0-9.-')}"

LAZDIR="${LAZDIR:-$HOME/lazarus 2}"
[ -x "$LAZDIR/lazbuild" ] || LAZDIR="$HOME/Lazarus"
LAZBUILD="$LAZDIR/lazbuild"
[ -x "$LAZBUILD" ] || { echo "lazbuild not found (set LAZDIR)" >&2; exit 2; }

if [ -z "$IDENTITY" ]; then
  IDENTITY="$(security find-identity -v -p codesigning | awk '/"Developer ID Application:/{print $2; exit}')"
  [ -n "$IDENTITY" ] || { echo "no valid Developer ID Application identity in the keychain" >&2; exit 2; }
fi
echo "== $PROJ: \"$NAME\" $VERSION ($BUNDLEID)"
echo "   identity $(security find-identity -v -p codesigning | grep -F "$IDENTITY" | sed 's/.*"\(.*\)"/\1/' | head -1)"

OUT="$ROOT/release/out"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/package-macos.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
STAGE="$WORK/stage"
mkdir -p "$STAGE" "$OUT"

echo "== stage ($([ $WORKTREE = 1 ] && echo 'working tree' || echo "HEAD $(git -C "$ROOT" rev-parse --short HEAD)"))"
if [ $WORKTREE = 1 ]; then
  (cd "$ROOT" && git ls-files -z | xargs -0 tar -cf - ) | tar -xf - -C "$STAGE"
else
  git -C "$ROOT" archive HEAD | tar -xf - -C "$STAGE"
fi
cp "$ROOT/release/newVMConfig.release.inc" "$STAGE/newVMConfig.inc"

# optimised, stripped, macOS 11+: append to the project's custom options
python3 -I - "$STAGE/$LPI" <<'PY'
import re, sys
p = sys.argv[1]; s = open(p).read()
extra = "-O2 -Xs -g- -WM11.0"
m = re.search(r'(<CustomOptions Value=")([^"]*)(")', s)
if m:
    s = s[:m.end(2)] + " " + extra + s[m.end(2):]
else:
    i = s.rindex("</CompilerOptions>")
    s = s[:i] + '  <Other>\n      <CustomOptions Value="%s"/>\n    </Other>\n  ' % extra + s[i:]
open(p, "w").write(s)
PY

for CPU in aarch64 x86_64; do
  echo "== build $CPU"
  ( cd "$STAGE/$PROJDIR" && "$LAZBUILD" --lazarusdir="$LAZDIR" --ws=cocoa --cpu=$CPU -B "$PROJ.lpi" ) \
    > "$WORK/build-$CPU.log" 2>&1 || { tail -20 "$WORK/build-$CPU.log"; echo "build failed ($CPU)" >&2; exit 1; }
  mv "$STAGE/$PROJDIR/$TARGET" "$WORK/$TARGET-$CPU"
  BAD="$(otool -L "$WORK/$TARGET-$CPU" | tail -n +2 | awk '{print $1}' | grep -v -E '^(/System/Library/|/usr/lib/)' || true)"
  [ -z "$BAD" ] || { echo "links outside the system ($CPU):"; echo "$BAD"; exit 1; }
  echo "   $(lipo -archs "$WORK/$TARGET-$CPU"), minos $(otool -l "$WORK/$TARGET-$CPU" | awk '/LC_BUILD_VERSION/{f=1} f&&/minos/{print $2; exit}')"
done

echo "== app bundle"
APP="$WORK/dist/$NAME.app"
mkdir -p "$APP/Contents/MacOS" "$APP/Contents/Resources"
lipo -create -output "$APP/Contents/MacOS/$TARGET" "$WORK/$TARGET-aarch64" "$WORK/$TARGET-x86_64"
[ -f "$ROOT/LICENSE" ] && cp "$ROOT/LICENSE" "$APP/Contents/Resources/LICENSE.txt"
cat > "$APP/Contents/Info.plist" <<EOF
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
  <key>CFBundleDevelopmentRegion</key><string>en</string>
  <key>CFBundleExecutable</key><string>$TARGET</string>
  <key>CFBundleIdentifier</key><string>$BUNDLEID</string>
  <key>CFBundleInfoDictionaryVersion</key><string>6.0</string>
  <key>CFBundleName</key><string>$PROJ</string>
  <key>CFBundleDisplayName</key><string>$NAME</string>
  <key>CFBundlePackageType</key><string>APPL</string>
  <key>CFBundleShortVersionString</key><string>$VERSION</string>
  <key>CFBundleVersion</key><string>$VERSION</string>
  <key>LSMinimumSystemVersion</key><string>11.0</string>
  <key>NSHighResolutionCapable</key><true/>
  <key>NSPrincipalClass</key><string>TCocoaApplication</string>
  <key>NSHumanReadableCopyright</key><string>Copyright (C) 2026 Howard Dent. GPL-3.0-or-later.</string>
</dict>
</plist>
EOF
plutil -lint -s "$APP/Contents/Info.plist"

notarize() {  # $1 file to submit, $2 thing to staple
  echo "   notarising $(basename "$1")"
  local result id
  result="$(xcrun notarytool submit "$1" --keychain-profile "$PROFILE" --wait 2>&1)" || { echo "$result"; exit 1; }
  id="$(echo "$result" | awk '/^ *id:/{print $2; exit}')"
  if ! echo "$result" | grep -q 'status: Accepted'; then
    echo "$result" | tail -5
    xcrun notarytool log "$id" --keychain-profile "$PROFILE" || true
    exit 1
  fi
  xcrun stapler staple -q "$2"
  xcrun stapler validate -q "$2"
}

echo "== sign app"
codesign --force --options runtime --timestamp --sign "$IDENTITY" "$APP"
codesign --verify --deep --strict "$APP"
if [ $NOTARIZE = 1 ]; then
  ditto -c -k --keepParent "$APP" "$WORK/app.zip"
  notarize "$WORK/app.zip" "$APP"
  spctl --assess --type execute "$APP"
fi

echo "== disk image"
DMG="$OUT/$PROJ-$VERSION.dmg"
mkdir -p "$WORK/dmgroot"
ditto "$APP" "$WORK/dmgroot/$NAME.app"
ln -s /Applications "$WORK/dmgroot/Applications"
rm -f "$DMG"
hdiutil create -quiet -volname "$NAME" -srcfolder "$WORK/dmgroot" -ov -format UDZO -imagekey zlib-level=9 "$DMG"
codesign --force --timestamp --sign "$IDENTITY" "$DMG"
if [ $NOTARIZE = 1 ]; then
  notarize "$DMG" "$DMG"
  spctl --assess --type open --context context:primary-signature "$DMG"
  echo "   Gatekeeper: accepted (Notarized Developer ID)"
else
  echo "   not notarised: on another Mac the first launch needs right-click > Open"
fi

echo "== done"
ls -lh "$DMG" | awk '{print "   " $NF "  " $5}'
echo "   SHA-256 $(shasum -a 256 "$DMG" | cut -d' ' -f1)"
