#!/usr/bin/env bash
# Print the notes of the latest release: the first "## [X.Y.Z]" section of
# CHANGELOG.md, without its heading. Used for the tag message
# (scripts/release.sh) and the GitLab release description (.gitlab-ci.yml).
set -euo pipefail

changelog="${1:-CHANGELOG.md}"
awk '
	/^<!-- release links -->/ { exit }
	/^## \[/ { if (++n > 1) exit; next }
	n == 1
' "$changelog" | sed '/./,$!d'
