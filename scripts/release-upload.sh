#!/usr/bin/env bash
# Upload the release files that scripts/release-tarball.sh built in dist/ to
# the project's GitLab package registry (used by the release-tarball CI job),
# and write release.env (RELEASE_VERSION=X.Y.Z[-rc.N]) for the release job.
# Needs curl, and the CI_JOB_TOKEN, CI_API_V4_URL and CI_PROJECT_ID variables
# that GitLab CI sets.
set -euo pipefail

tag="${1:?usage: $0 vX.Y.Z[-rc.N]}"
version="${tag#v}"
: "${CI_JOB_TOKEN:?}" "${CI_API_V4_URL:?}" "${CI_PROJECT_ID:?}"

for f in "dist/trahrhe-$version.tar.gz" "dist/trahrhe-$version.tar.gz.sha256"; do
	curl --fail-with-body --header "JOB-TOKEN: $CI_JOB_TOKEN" --upload-file "$f" \
		"$CI_API_V4_URL/projects/$CI_PROJECT_ID/packages/generic/trahrhe/$version/${f#dist/}"
done

echo "RELEASE_VERSION=$version" >release.env
