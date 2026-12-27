# `/repo:update-tools` Reference — Landing (step 5)

Companion to `commands/repo/update-tools.md` (steps 4–5). Read item 1 in step 4, before applying the update, then finish the remaining landing procedure in step 5. The default landing behavior and explicit confirmation for pushing the `tooling/…` branch stay inline in the command.

1. **Establish the updater's file list before applying.** Use the exact
   repo-relative files the confirmed updater will create, change or delete in
   Git, including both sides of moves, mode changes, marker blocks and tracked
   receipts. Check the list against the selected source revision and installer
   mode. A dry run that lists only payload copies omits receipt and wiring
   updates. A directory, a wildcard or a list of dirty paths in `$LAND` does
   not establish which files the updater owns.

   Choose one source for the plan per tool and per action. Clear
   the preceding plan during checkout selection on every run.

   - **In-place installer with a verified manifest.** Build the Bash array
     `UPDATE_PATHS` from its complete write set for this checkout, source
     revision and options. Include files it can rewrite even when their bytes
     would match HEAD on a clean checkout. For example, an updater that writes
     only the version file has `UPDATE_PATHS=(.loom/VERSION)`. Check ignored
     host-local outputs separately against the installer's own preservation
     rules. Confirm the destructive Loom reinstall separately and use its
     uninstall **and** install manifests.
   - **Isolated update.** For a checkout-scoped updater without a complete
     manifest, run the confirmed update once in a fresh private worktree at
     `$LAND_BASE`, with the source, options, pins and configuration from
     the preview. Use this route for Git-deliverable output. Use the in-place
     route for installers that must provision the destination's local state.
     Keep the real landing checkout untouched while generating the diff.
     For Loom resync, use its native `--output` support and stage the literal
     files its successful run reports there. For another relocatable tool,
     prepare the checkout before running the approved updater against `$PLAN`:

     ```bash
     plan_dir=$(mktemp -d) || exit 1
     PLAN="$plan_dir/update"
     git -C "$LAND" worktree add --detach "$PLAN" "$LAND_BASE" || exit 1
     initial_status=$(git -C "$PLAN" status --porcelain --untracked-files=all) || exit 1
     [ -z "$initial_status" ] || { echo "Private worktree contains checkout-hook changes." >&2; exit 1; }
     ```

     Re-apply any agreed patch there. If the output includes
     foreign files, use the updater's own verified list or stop. When every
     change in that private worktree belongs to this update, stage it with:

     ```bash
     (set -o pipefail
      git -C "$PLAN" ls-files -z --modified --others --exclude-standard |
        git --literal-pathspecs -C "$PLAN" add --pathspec-from-file=- --pathspec-file-nul
     ) || exit 1
     ```

   For the isolated route, save the exact staged diff and its literal
   filenames. Use the absolute path of that private worktree as `PLAN`:

   ```bash
   [ "$(git -C "$PLAN" rev-parse HEAD)" = "$LAND_BASE" ] || exit 1
   UPDATE_TREE=$(git -C "$PLAN" write-tree) || exit 1
   PLAN_FILES=$(mktemp -d) || exit 1
   git -C "$PLAN" diff --no-renames --name-only -z --output="$PLAN_FILES/paths" \
     "$LAND_BASE" "$UPDATE_TREE" || exit 1
   git -C "$PLAN" diff --binary --full-index --no-renames --no-ext-diff --no-textconv \
     --src-prefix=a/ --dst-prefix=b/ --output="$PLAN_FILES/update.patch" \
     "$LAND_BASE" "$UPDATE_TREE" || exit 1
   UPDATE_PATHS=()
   while IFS= read -r -d '' path; do UPDATE_PATHS+=("$path"); done < "$PLAN_FILES/paths"
   ```

   If neither source establishes the update, stop before applying. Keep the
   plan and the commands below in the same Bash session.

   After confirmation and immediately before apply, check the destination,
   the index and all planned paths. An unrelated unstaged change may remain.
   `--no-commit` also allows unrelated staged work and detached HEAD.

   ```bash
   same_landing_checkout() {
     [ "$(git -C "$LAND" rev-parse --verify HEAD)" = "$LAND_BASE" ] &&
       [ "$(git -C "$LAND" symbolic-ref --quiet HEAD || :)" = "$LAND_REF" ]
   }
   literal_leaf_paths() {
     local path parent
     for path in "${UPDATE_PATHS[@]}"; do
       case "/$path/" in *//*|*/./*|*/../*|*/.git/*) return 1 ;; esac
       parent="$path"
       while [[ "$parent" = */* ]]; do
         parent=${parent%/*}
         [ ! -L "$LAND/$parent" ] || return 1
       done
       [ ! -d "$LAND/$path" ] || [ -L "$LAND/$path" ] || return 1
     done
   }
   check_landing_inputs() {
     local flags overlap
     same_landing_checkout || { echo "ERROR: landing branch changed before apply." >&2; return 1; }
     if [ "$LAND_SHAPE" != "uncommitted" ] && ! git -C "$LAND" diff --cached --quiet --; then
       echo "ERROR: landing index contains staged work or cannot be read." >&2
       return 1
     fi
     if ! declare -p UPDATE_PATHS 2>/dev/null | grep -q '^declare -a '; then
       echo "ERROR: missing verified updater file list." >&2
       return 1
     fi
     literal_leaf_paths || { echo "ERROR: updater plan must name literal repo-relative files." >&2; return 1; }
     if [ "${#UPDATE_PATHS[@]}" -gt 0 ]; then
       flags=$(git --literal-pathspecs -C "$LAND" ls-files -v -- "${UPDATE_PATHS[@]}") || return 1
       if grep -Eq '^[a-zS] ' <<< "$flags"; then
         echo "ERROR: Git may hide local edits on an assume-unchanged or skip-worktree path." >&2
         return 1
       fi
       overlap=$(git --literal-pathspecs -C "$LAND" status --porcelain=v1 --no-renames \
         --untracked-files=all --ignored=matching -- "${UPDATE_PATHS[@]}") || return 1
       if [ -n "$overlap" ]; then
         printf 'ERROR: local changes overlap the updater plan:\n%s\n' "$overlap" >&2
         return 1
       fi
     fi
   }
   # Capture just the installer's files as soon as it returns. Its own
   # staging operations use a private index, including under --no-commit.
   run_landing_updater() {
     check_landing_inputs || return 1
     local initial_tree index_dir rc=0
     initial_tree=$(git -C "$LAND" write-tree) || return 1
     index_dir=$(mktemp -d) || return 1
     (
       cd "$LAND" || exit 1
       export GIT_INDEX_FILE="$index_dir/index"
       git read-tree "$initial_tree" || exit 1
       "$@" || exit 1
       if [ "$LAND_SHAPE" != "uncommitted" ]; then
         literal_leaf_paths || { echo "ERROR: updater plan now includes a directory." >&2; exit 1; }
         git read-tree "$LAND_BASE" || exit 1
         if [ "${#UPDATE_PATHS[@]}" -gt 0 ]; then
           git --literal-pathspecs add -- "${UPDATE_PATHS[@]}" || exit 1
         fi
       fi
     ) || rc=$?
     if [ "$rc" = 0 ] && [ "$LAND_SHAPE" != "uncommitted" ]; then
       UPDATE_TREE=$(GIT_INDEX_FILE="$index_dir/index" git -C "$LAND" write-tree) || rc=1
     fi
     rm -f -- "$index_dir/index" && rmdir "$index_dir" || return 1
     return "$rc"
   }
   ```

   For the isolated route, apply only the saved patch to the working tree.
   This is the apply step for this tool. For the in-place route, run the
   confirmed installer in `$LAND` as shown in the update guide. When the
   operator chose *apply and re-patch*, pass a Bash function to
   `run_landing_updater` that runs the installer and applies the approved
   patch on success. Both operations finish before the wrapper saves the
   update tree.

   ```bash
   check_landing_inputs || exit 1
   [ -f "$PLAN_FILES/update.patch" ] || exit 1
   if [ -s "$PLAN_FILES/update.patch" ]; then
     git -C "$LAND" apply --binary --whitespace=nowarn "$PLAN_FILES/update.patch" || exit 1
   fi
   ```

2. **Stage and review the updater's files.** After apply and any agreed
   re-patch, recheck the branch and index. Both routes have already saved
   the exact output in `UPDATE_TREE`. Stage the planned paths from that tree
   and check the entire destination index against it before review.

   ```bash
   REVIEW_TREE=""
   if [ "$LAND_SHAPE" != "uncommitted" ]; then
     if ! same_landing_checkout || ! git -C "$LAND" diff --cached --quiet --; then
       echo "ERROR: landing branch or index changed during update — stopping before staging." >&2
       exit 1
     fi
     if [ "${#UPDATE_PATHS[@]}" -gt 0 ]; then
       git --literal-pathspecs -C "$LAND" restore --source="$UPDATE_TREE" --staged -- "${UPDATE_PATHS[@]}" || exit 1
     fi
     REVIEW_TREE=$(git -C "$LAND" write-tree) || exit 1
     if [ "$REVIEW_TREE" != "$UPDATE_TREE" ]; then
       echo "ERROR: staged tree differs from the captured updater output." >&2
       exit 1
     fi
     git -C "$LAND" diff "$LAND_BASE" "$REVIEW_TREE" || exit 1
     git -C "$LAND" diff --stat "$LAND_BASE" "$REVIEW_TREE" || exit 1
     git -C "$LAND" diff --numstat "$LAND_BASE" "$REVIEW_TREE" || exit 1
   fi
   ```

   Inspect the saved diff for each planned file, including deletions and mode
   changes. Check any edit to a planned path against the expected installer output.

   **Any file from step 4's `LOCAL MODIFICATIONS` set whose net delta is
   negative must be called out by name in the landing summary** — e.g.
   `roles/guide.md: -81 lines — flagged local modification was overwritten;
   re-apply before committing`. For *apply and re-patch*, verify the agreed
   correction is present in the captured tree. If review finds a missing or
   incorrect patch, stop and capture the corrected output before landing.

   A net-negative file that was **not** in the flagged set is normally a
   genuine upstream trim — mention it in the summary, but it needs no action.
   If step 4 flagged nothing, say so explicitly ("no repo-local modifications
   flagged") so the absence is a reported result rather than an unasked
   question.

3. **Commit + land on the checkout step 4 selected — without ever committing
   straight to the default branch.**

   The three shapes use the same commit procedure. Create the commit in a
   private worktree from the reviewed tree. Then fast-forward the selected
   branch to that commit. This preserves later edits in the destination's
   index and working tree. Git refuses a conflicting fast-forward.

   ```bash
   MSG="chore(tooling): update <tool> <old>→<new>"
   ```

   **Loom's commit subject is not negotiable.** Loom's
   `resync-installed.sh` local-divergence guard trusts an installed file only
   when its last commit subject matches `RESYNC_COMMIT_SUBJECT_RE`, and the
   generic `chore(tooling): update …` subject does not match. Commit a Loom
   update with a subject that does, and every other tool keeps the generic one:

   | Tool | `$MSG` |
   |------|--------|
   | Loom | `chore(loom): resync installed Loom to v<new>` |
   | Repo Skills, Anvil, kicad-tools | `chore(tooling): update <tool> <old>→<new>` |

   `<new>` must be a plain `X.Y.Z` — the regex is end-anchored, so nothing but
   an optional ` (#N)` may follow it. This also covers the commit-drift case:
   if Loom's version is identical on both sides, still emit the `v<new>` form,
   because the regex has no sha form. (Companion issue proposing a
   content-based guard: rjwalters/loom#12618.)

   ```bash
   if [ "$LAND_SHAPE" != "uncommitted" ]; then
     base_tree=$(git -C "$LAND" rev-parse "$LAND_BASE^{tree}") || exit 1
     if [ "$REVIEW_TREE" = "$base_tree" ]; then
       echo "The verified update produced no version-controlled changes."
     else
       same_landing_checkout || { echo "ERROR: landing branch changed before commit." >&2; exit 1; }
       review_dir=$(mktemp -d) || exit 1
       review_wt="$review_dir/commit"
       git -C "$LAND" worktree add --detach "$review_wt" "$LAND_BASE" || exit 1
       # Materialize the exact reviewed bytes for normal commit hooks.
       git -C "$review_wt" restore --source="$REVIEW_TREE" --staged --worktree -- . || exit 1
       git -C "$review_wt" commit -m "$MSG" || exit 1
       commit=$(git -C "$review_wt" rev-parse HEAD) || exit 1
       [ "$(git -C "$review_wt" rev-parse 'HEAD^{tree}')" = "$REVIEW_TREE" ] &&
         [ "$(git -C "$review_wt" rev-parse HEAD^)" = "$LAND_BASE" ] &&
         same_landing_checkout ||
         { echo "ERROR: commit or destination differs from review. Inspect $review_wt." >&2; exit 1; }
       git -C "$LAND" merge --ff-only --no-autostash --no-overwrite-ignore "$commit" ||
         { echo "Fast-forward refused. Reviewed commit $commit is in $review_wt." >&2; exit 1; }
       git -C "$LAND" worktree remove "$review_wt" && rmdir "$review_dir" || exit 1
       if [ "$LAND_SHAPE" = "tooling" ]; then
         echo "Landed on '$BRANCH' in $LAND instead of '$CUR' ($PROTECTION_SOURCE)."
       else
         echo "Landed $commit on '$EXPECTED_BRANCH' in $LAND."
       fi
     fi
   fi
   ```

   After a successful isolated update, remove its session scratch files and
   its private plan worktree after verifying the reviewed output is preserved.
   Keep the worktree available for inspection if a check fails.

   **Pushing the `tooling/…` branch and opening the PR happens only on
   explicit operator confirmation — never automatically:**

   ```bash
   # $BRANCH here is the name re-derived from $WT in step 4 — the actual local
   # branch — so this pushes the right refspec on both worktree paths. Using
   # the requested `tooling/update-…` name on the worktree.sh path would fail
   # with `src refspec … does not match any`, since the branch there is
   # `feature/tooling/update-…`.
   git -C "$WT" push -u origin "$BRANCH"
   gh pr create --head "$BRANCH" --base "$DEFAULT" --title "$MSG" \
     --body "Automated tool bump via /repo:update-tools (Safety Rule 5 carve-out)."
   ```

   This is a **narrow carve-out of Safety Rule 5** ("never push"), scoped to
   the `tooling/…` branch alone, confirmed by the operator each time — not a
   repeal of the rule. Rule 5's prohibition on pushing `$DEFAULT` itself is
   unchanged: nothing in this path ever pushes `$DEFAULT`, protected or not.

4. **Report** the resulting commit (`git -C "$LAND" log --oneline -1`), the
   flagged-set outcome from item 2, which `$LAND_SHAPE` was taken and why
   (`default` / `feature` / `tooling` — on `tooling`, quote
   `$PROTECTION_SOURCE` as the detector set it, e.g. "ruleset rule(s):
   pull_request", and name `$BRANCH`, the branch actually landed on, which
   the `worktree.sh` path `feature/`-prefixes), and — for the two shapes that
   stop at a local commit (`default`, `feature`) — a reminder that it has
   **not** been pushed (run `git push` explicitly to share it). The `tooling`
   shape's PR, once opened, is already shared; report its URL instead of a
   push reminder.
