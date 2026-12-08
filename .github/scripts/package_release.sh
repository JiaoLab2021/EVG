#!/usr/bin/env bash
set -euo pipefail
umask 022

if [[ $# != 1 || ! ${1:-} =~ ^v[0-9]+\.[0-9]+\.[0-9]+$ ]]; then
    echo "Usage: package_release.sh TAG (e.g. v1.3.2)" >&2
    exit 2
fi

cd -- "$(git rev-parse --show-toplevel)"
version=${1#v}
root="EVG-$version"
archive="EVG-v$version-src.tar.gz"
commit=$(git rev-parse --verify "refs/tags/$1^{commit}")

program_version=$(git show "$commit:include/ProgramMetadata.hpp" |
    sed -n 's/^inline constexpr const char\* version *= "\(.*\)";$/\1/p')
if [[ $program_version != "$version" ]]; then
    echo "include/ProgramMetadata.hpp has version '$program_version' but the tag is $1" >&2
    exit 1
fi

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
