#!/usr/bin/env bash
set -euo pipefail
umask 022

if [[ $# != 1 || ! ${1:-} =~ ^v?[0-9]+(\.[0-9]+)+(-r[0-9]+|[.-]?(alpha|beta|rc)[0-9]+)?$ ]]; then
    echo "Usage: package_release.sh TAG_OR_VERSION (e.g. v1.3-r2)" >&2
    exit 2
fi

cd -- "$(git rev-parse --show-toplevel)"
version=${1#v}
tag="refs/tags/$1"
if [[ $1 != v* ]] && ! git show-ref --verify --quiet "$tag"; then
    tag="refs/tags/v$version"
fi
root="EVG-$version"
archive="EVG-v$version-src.tar.gz"
commit=$(git rev-parse --verify "$tag^{commit}")

mkdir -p build
stage=$(mktemp -d build/.evg-src.XXXXXXXX)
trap 'rm -rf -- "$stage"' EXIT

# Export this revision and the gitlinks it records, including nested submodules.
export_source() {
    local repo=$1 revision=$2 destination=$3 entry path object
    git -C "$repo" -c tar.umask=0022 archive --prefix="$destination/" "$revision" |
        tar -xf - -C "$stage"
    git -C "$repo" ls-tree -rz "$revision" |
        while IFS= read -r -d '' entry; do
            [[ $entry == '160000 commit '* ]] || continue
            path=${entry#*$'\t'}
            object=${entry%%$'\t'*}
            export_source "$repo/$path" "${object##* }" "$destination/$path"
        done
}

export_source . "$commit" "$root"

stamp=$(git show -s --format=%ct "$commit")
LC_ALL=C tar --sort=name --mtime="@$stamp" --mode='g-s' --owner=0 --group=0 --numeric-owner \
    -C "$stage" -cf - "$root" | gzip -n > "$stage/$archive"
mv -- "$stage/$archive" "build/$archive"
sha256sum "build/$archive"
