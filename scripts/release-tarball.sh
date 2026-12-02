#!/usr/bin/env bash
# Build the release files of tag vX.Y.Z in dist/ (used by the release-tarball
# CI job, can be run locally):
#   dist/trahrhe-X.Y.Z.tar.gz          git archive of the tag
#   dist/trahrhe-X.Y.Z.tar.gz.sha256
#   dist/RELEASE_NOTES.md              the X.Y.Z section of CHANGELOG.md
# Also accepts a release candidate tag vX.Y.Z-rc.N (its notes start with a
# line saying so). Fails when VERSION in the tag is not the tag's version.
set -euo pipefail

tag="${1:?usage: $0 vX.Y.Z[-rc.N]}"
[[ "$tag" =~ ^v[0-9]+\.[0-9]+\.[0-9]+(-rc\.[1-9][0-9]*)?$ ]] || {
	echo "release-tarball: '$tag' is not a vX.Y.Z or vX.Y.Z-rc.N tag" >&2
	exit 1
}
version="${tag#v}"
cd "$(git rev-parse --show-toplevel)"

tagged_version="$(git show "$tag:VERSION")"
[[ "$tagged_version" == "$version" ]] || {
	echo "release-tarball: VERSION is '$tagged_version' in $tag, expected '$version'" >&2
	exit 1
}

mkdir -p dist
name="trahrhe-$version"
git archive --prefix="$name/" -o "dist/$name.tar.gz" "$tag"
(cd dist && sha256sum "$name.tar.gz" >"$name.tar.gz.sha256")

git show "$tag:CHANGELOG.md" >dist/CHANGELOG.md
latest="$(grep -m1 '^## \[' dist/CHANGELOG.md || true)"
[[ "$latest" == "## [$version]"* ]] || {
	echo "release-tarball: CHANGELOG.md of $tag starts with '$latest', expected $version" >&2
	exit 1
}
{
	if [[ "$version" == *-rc.* ]]; then
		printf '**Release candidate** of %s: for testing, not a final release.\n\n' \
			"${version%%-*}"
	fi
	scripts/release-notes.sh dist/CHANGELOG.md
} >dist/RELEASE_NOTES.md
rm dist/CHANGELOG.md
ls -l dist
