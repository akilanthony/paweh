#!/usr/bin/env bash
# Assemble a review site with the exact published, validated Shinylive beta.
set -euo pipefail

site=${1:?Supply the directory of a built pkgdown site}
pages_commit=${2:?Supply the verified current gh-pages commit}
app_release=197bd2af8352b7f42b11878a119d77d1dddbf836

test -f "$site/index.html"
test -f "$site/articles/index.html"
test -f "$site/reference/index.html"
test -f "$site/.nojekyll"
if [[ -e "$site/app" || -L "$site/app" ]]; then
  echo "The pkgdown output already contains app/. Assemble from a fresh documentation build." >&2
  exit 1
fi

if ! git cat-file -e "$app_release^{commit}" 2>/dev/null; then
  git fetch --no-tags --depth=1 origin "$app_release"
fi
pinned_tree=$(git rev-parse --verify "$app_release:app")
published_tree=$(git rev-parse --verify "$pages_commit:app")
if [[ "$published_tree" != "$pinned_tree" ]]; then
  echo "The published app differs from the reviewed release. Verify the new application before updating the pin." >&2
  exit 1
fi

git archive "$app_release" app | tar -xf - -C "$site"
test -f "$site/app/index.html"
test -f "$site/app/app.json"
test -f "$site/app/shinylive-sw.js"
printf 'Combined site contains the reviewed Shinylive app tree %s\n' "$pinned_tree"
