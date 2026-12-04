#!/usr/bin/env bash
set -euo pipefail
umask 022

if [[ $# != 1 || ! ${1:-} =~ ^v?[0-9]+(\.[0-9]+)+-r[0-9]+$ ]]; then
    echo "Usage: package_release.sh TAG_OR_VERSION (e.g. v1.3-r2)" >&2
    exit 2
fi

cd -- "$(git rev-parse --show-toplevel)"
version=${1#v}
tag="refs/tags/v$version"
root="EVG-$version"
archive="EVG-v$version-src.tar.gz"
commit=$(git rev-parse --verify "$tag^{commit}")
hts=$(git rev-parse --verify "$commit:external/htslib")
codecs=$(git -C external/htslib rev-parse --verify "$hts:htscodecs")

mkdir -p build
stage=$(mktemp -d build/.evg-src.XXXXXXXX)
trap 'rm -rf -- "$stage"' EXIT
git -c tar.umask=0022 archive --prefix="$root/" "$commit" | tar -xf - -C "$stage"
git -C external/htslib -c tar.umask=0022 archive "$hts" | tar -xf - -C "$stage/$root/external/htslib"
git -C external/htslib/htscodecs -c tar.umask=0022 archive "$codecs" |
    tar -xf - -C "$stage/$root/external/htslib/htscodecs"

stamp=$(git show -s --format=%ct "$commit")
LC_ALL=C tar --sort=name --mtime="@$stamp" --mode='g-s' --owner=0 --group=0 --numeric-owner \
    -C "$stage" -cf - "$root" | gzip -n > "$stage/$archive"
mv -- "$stage/$archive" "build/$archive"
sha256sum "build/$archive"
