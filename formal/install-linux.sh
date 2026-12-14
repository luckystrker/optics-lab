#!/usr/bin/env bash
# Minimal Lean for the standalone checker. Optional argument is a local release archive.
set -euo pipefail
archive=${1:-}
if [[ -n "$archive" ]]; then archive=$(realpath "$archive"); fi
cd "$(dirname "$0")"
version=4.36.0
sha256=2b7ab1ed8b92d2e6abfaf41344823b510064dbc9c0260cac73eb496ab2dea6eb
if [[ $(uname -sm) != "Linux x86_64" || $(<../src/opticslab/proofs/lean-toolchain) != "leanprover/lean4:v$version" ]]; then
    echo "Expected Linux x86_64 and Lean $version. Otherwise use elan." >&2
    exit 1
fi
if [[ -x .toolchain/bin/lean ]]; then
    .toolchain/bin/lean --version
    exit
fi
work=$(mktemp -d .toolchain-tmp.XXXXXXXX)
trap 'rm -rf -- "$work"' EXIT
archive=${archive:-"$work/lean.tar.zst"}
if [[ $# -eq 0 ]]; then
    curl -fsSL --retry 2 -o "$archive" \
        "https://github.com/leanprover/lean4/releases/download/v$version/lean-$version-linux.tar.zst"
fi
echo "$sha256  $archive" | sha256sum --check
mkdir "$work/lean"
tar --zstd -xf "$archive" --strip-components=1 -C "$work/lean" --wildcards \
    '*/bin/lean' '*/lib/lean/*.so' '*/lib/lean/Init*.olean*' '*/lib/lean/Init*.ir' '*/LICENSE*'
"$work/lean/bin/lean" --version
mv -T "$work/lean" .toolchain
