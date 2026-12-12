#!/usr/bin/env bash
# Builds gizmol for the system this runs on and packs it as the release page gives it, into dist/.
#
#   packaging/pack.sh
#
# Linux: a .tar.gz with the program, its .desktop file and icon. Windows (in Git's bash): a .zip
# with the program. Both for the processor this runs on, x86-64 or ARM. macOS: a .zip with
# gizmol.app, for both kinds of processor. Each has the licences of gizmol and of the libraries in it.
set -euo pipefail
cd "$(dirname "$0")/.."

version=$(sed -n 's/^version = "\(.*\)"/\1/p' Cargo.toml | head -1)
out=$PWD/dist
work=$out/work
rm -rf "$work"
mkdir -p "$work"

# Smaller and a little faster than a developer's release build, and slower to make.
export CARGO_PROFILE_RELEASE_LTO=thin CARGO_PROFILE_RELEASE_STRIP=symbols

# build TARGET: the program's path.
build() {
    cargo build --locked --release -p gizmol --target "$1" >&2
    echo "${CARGO_TARGET_DIR:-target}/$1/release/gizmol"
}

# papers FOLDER TARGET: the licences, into FOLDER.
papers() {
    cp LICENSE-MIT LICENSE-APACHE README.md CHANGELOG.md "$1"
    "$(command -v python3 || command -v python)" packaging/licences.py "$2" >"$1/THIRD-PARTY.txt"
}

case "$(uname -s)" in
Linux)
    target=$(uname -m)-unknown-linux-gnu
    folder=gizmol-$version-linux-$(uname -m)
    mkdir "$work/$folder"
    cp "$(build "$target")" packaging/gizmol.desktop packaging/gizmol.png "$work/$folder"
    papers "$work/$folder" "$target"
    tar -C "$work" -czf "$out/$folder.tar.gz" "$folder"
    ;;
MINGW* | MSYS*)
    # (Rust's own host, not uname's: Git's bash may be an x86-64 program on an ARM machine)
    target=$(rustc -vV | sed -n 's/^host: //p')
    folder=gizmol-$version-windows-${target%%-*}
    mkdir "$work/$folder"
    cp "$(build "$target").exe" "$work/$folder"
    papers "$work/$folder" "$target"
    rm -f "$out/$folder.zip"
    (cd "$work" && 7z a -bso0 "$out/$folder.zip" "$folder")
    ;;
Darwin)
    export MACOSX_DEPLOYMENT_TARGET=11.0
    folder=gizmol-$version-macos
    app=$work/$folder/gizmol.app/Contents
    mkdir -p "$app/MacOS" "$app/Resources"
    arm=$(build aarch64-apple-darwin)
    intel=$(build x86_64-apple-darwin)
    lipo -create -output "$app/MacOS/gizmol" "$arm" "$intel"
    sed "s/VERSION/$version/" packaging/Info.plist >"$app/Info.plist"
    set="$work/gizmol.iconset"
    mkdir "$set"
    for size in 16 32 128 256 512; do
        sips -z $size $size packaging/macos.png --out "$set/icon_${size}x$size.png" >/dev/null
        double=$((size * 2))
        sips -z $double $double packaging/macos.png --out "$set/icon_${size}x$size@2x.png" >/dev/null
    done
    iconutil -c icns "$set" -o "$app/Resources/gizmol.icns"
    papers "$work/$folder" aarch64-apple-darwin
    # Signed by no one, which is what the processor asks for; not what Apple's Gatekeeper does.
    codesign --force --sign - "$work/$folder/gizmol.app"
    rm -f "$out/$folder.zip"
    ditto -c -k --keepParent "$work/$folder" "$out/$folder.zip"
    ;;
*)
    echo "no package is made for $(uname -s)" >&2
    exit 1
    ;;
esac
rm -rf "$work"
ls -l "$out"
