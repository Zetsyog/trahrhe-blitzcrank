#!/usr/bin/env bash
# Push the Docker image (.#dockerImage of flake.nix) to the GitLab container
# registry (used by the release-docker CI job):
#   vX.Y.Z       pushed as X.Y.Z, X.Y and latest
#   vX.Y.Z-rc.N  pushed as X.Y.Z-rc.N only
# IMAGE is the image archive to push (the CI job passes the one built and
# tested by the check job); without it, the image is built here, which runs
# the test suite. Fails when VERSION is not the tag's version. Needs skopeo
# (and nix without IMAGE), and the CI_REGISTRY_IMAGE, CI_REGISTRY_USER and
# CI_REGISTRY_PASSWORD variables that GitLab CI sets.
set -euo pipefail

tag="${1:?usage: $0 vX.Y.Z[-rc.N] [IMAGE]}"
image="${2:-}"
[[ "$tag" =~ ^v[0-9]+\.[0-9]+\.[0-9]+(-rc\.[1-9][0-9]*)?$ ]] || {
	echo "release-docker: '$tag' is not a vX.Y.Z or vX.Y.Z-rc.N tag" >&2
	exit 1
}
version="${tag#v}"
: "${CI_REGISTRY_IMAGE:?}" "${CI_REGISTRY_USER:?}" "${CI_REGISTRY_PASSWORD:?}"

[[ "$(cat VERSION)" == "$version" ]] || {
	echo "release-docker: VERSION is '$(cat VERSION)', expected '$version'" >&2
	exit 1
}

# The connection from the ci.inria.fr runners to the registry sometimes fails
# the TLS handshake ("remote error: tls: error decoding message"): retry each
# registry call (a copy is idempotent).
retry() {
	local n
	for n in 1 2 3 4 5; do
		"$@" && return 0
		echo "release-docker: attempt $n/5 failed, retrying in $((n * 15))s" >&2
		sleep $((n * 15))
	done
	return 1
}

if [[ -z "$image" ]]; then
	nix build -L --out-link image.tar.gz .#dockerImage
	image=image.tar.gz
fi
[[ -f "$image" ]] || {
	echo "release-docker: no image archive '$image'" >&2
	exit 1
}

creds="$CI_REGISTRY_USER:$CI_REGISTRY_PASSWORD"
retry skopeo --insecure-policy copy --dest-creds "$creds" \
	"docker-archive:$image" "docker://$CI_REGISTRY_IMAGE:$version"

if [[ "$version" != *-* ]]; then
	for alias in "${version%.*}" latest; do
		retry skopeo --insecure-policy copy --src-creds "$creds" --dest-creds "$creds" \
			"docker://$CI_REGISTRY_IMAGE:$version" "docker://$CI_REGISTRY_IMAGE:$alias"
	done
fi
