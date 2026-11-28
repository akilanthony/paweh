# Review and publish the combined Pages site

The pkgdown workflow builds with read-only repository access. A build on `develop` uploads the `paweh-combined-site` artifact after adding the reviewed dashboard from Pages commit `197bd2af8352b7f42b11878a119d77d1dddbf836`. This pins the validated Wasm files and the published beta notice together. The workflow has no publishing job.

To assemble a local review site from a fresh pkgdown build, run these commands from the repository root:

```sh
git fetch --no-tags origin refs/heads/gh-pages
pages_base=$(git rev-parse FETCH_HEAD)
bash .github/scripts/assemble-pages.sh docs "$pages_base"
```

The assembler refuses an existing `docs/app/` or a published app different from the pinned app. A future dashboard release needs its own validation and explicit pin update before combined documentation builds can use it. The generated site's app tree should equal `e37dd4442d6c9124c07a4021d47321d99565f90a` for this beta. Review the combined site under the `/paweh/` prefix, including all articles, the reference index, the dashboard launch links, and the app itself.

## Promote an approved combined artifact

1. Record the review artifact and the current `gh-pages` commit. Use a fresh disposable clone of `gh-pages` from `https://github.com/akilanthony/paweh.git`. Confirm its remote URL and check that its head equals the baseline used for review. If the branch advanced, restage and review the combined site against the new head.
2. Unpack the approved combined artifact. Confirm that it includes `.nojekyll` and `app/index.html`. In the disposable clone, sync the **whole** combined tree with `rsync -a --delete --exclude=.git COMBINED_SITE/ PAGES_CLONE/`. Stage it with `git add -A`. Require `git diff --cached --exit-code HEAD -- app/` to pass before committing. This check rejects an absent, replaced, or incomplete app even if the wrong artifact was provided. Review all staged documentation changes.
3. After publication is approved, commit in the disposable clone and run `git push origin HEAD:refs/heads/gh-pages` as a normal fast-forward. Check that the Pages build succeeded for the new commit. Open the homepage and the dashboard launch link over HTTPS and verify documentation routes and a dashboard calculation.

## Roll back a documentation release

In the disposable clone at the current published head, restore the recorded baseline with `git restore --source "$pages_base" --staged --worktree -- .`. Verify that `git write-tree` equals `git rev-parse "$pages_base^{tree}"`. Commit the restoration as a new descendant and push normally to `gh-pages`. The baseline for this navigation update is `197bd2af8352b7f42b11878a119d77d1dddbf836`. That tree includes the validated beta at the same URL and with the same worker and cache generation.
