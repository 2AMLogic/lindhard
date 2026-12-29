# `/repo:update-tools` Reference — Landing (step 5)

Companion to `commands/repo/update-tools.md` (steps 4–5). Read item 1 in step 4, before running the update, then finish the remaining landing procedure in step 5. The default landing behavior and explicit confirmation for pushing the `tooling/…` branch stay inline in the command.

1. **Run the update in a private worktree.** No updater or installer ever
   writes to `$LAND`. A list of filenames cannot say which process wrote a
   file's contents, so an edit saved in `$LAND` while an installer runs there
   could be overwritten or committed. Every tool takes this one route. Keep
   the commands below in the same Bash session.

   After the operator confirms, prepare `$PLAN` (step 4 named it) at the
   pinned head. Loom's `--output` creates it itself:

   ```bash
   case "<tool>" in
     [Ll][Oo][Oo][Mm]) ;;
     *)
       git -C "$LAND" worktree add --detach "$PLAN" "$LAND_BASE" || exit 1
       initial_status=$(git -C "$PLAN" status --porcelain --untracked-files=all) || exit 1
       [ -z "$initial_status" ] || { echo "Private worktree contains checkout-hook changes." >&2; exit 1; }
       ;;
   esac
   ```

   Run the confirmed update against `$PLAN` as shown in the update guide. When
   the operator chose *apply and re-patch*, apply the agreed patch in `$PLAN`
   too. Then save the exact output:

   ```bash
   [ "$(git -C "$PLAN" rev-parse HEAD)" = "$LAND_BASE" ] || { echo "ERROR: the updater moved the private worktree's head." >&2; exit 1; }
   case "<tool>:${PLAN_REINSTALL:-0}" in
     [Ll][Oo][Oo][Mm]:0)
       # Stage only Loom's own path list. Its worktree can hold other files
       # (for example from a checkout hook) that must never enter Git or the
       # review diff. No list means Loom withheld it: stop.
       stage_prefix='git --literal-pathspecs add -- '
       stage_line=$(sed -n "s/^ *\($stage_prefix.*\)\$/\1/p" "$plan_dir/apply") || exit 1
       if [ -n "$stage_line" ]; then
         # Loom prints the paths %q-quoted, so eval restores each argument.
         eval "stage_paths=(${stage_line#"$stage_prefix"})" || exit 1
         git -C "$PLAN" --literal-pathspecs add -- "${stage_paths[@]}" || exit 1
       elif ! grep -qx ' *(no resync output to commit)' "$plan_dir/apply"; then
         echo "ERROR: Loom gave no staging list. Inspect $PLAN; nothing was captured or delivered." >&2
         exit 1
       fi
       git -C "$PLAN" status --porcelain --untracked-files=all |
         sed -n 's/^.[^ ] /not delivered (outside Loom staging list): /p' ;;
     *) git -C "$PLAN" add -A || exit 1 ;;
   esac
   UPDATE_TREE=$(git -C "$PLAN" write-tree) || exit 1
   PLAN_FILES=$(mktemp -d) || exit 1
   git -C "$PLAN" diff --no-renames --name-only -z --output="$PLAN_FILES/paths" \
     "$LAND_BASE" "$UPDATE_TREE" || exit 1
   git -C "$PLAN" diff --binary --full-index --no-renames --no-ext-diff --no-textconv \
     --src-prefix=a/ --dst-prefix=b/ --output="$PLAN_FILES/update.patch" \
     "$LAND_BASE" "$UPDATE_TREE" || exit 1
   UPDATE_PATHS=()
   while IFS= read -r -d '' path; do UPDATE_PATHS+=("$path"); done < "$PLAN_FILES/paths"
   # Ignored outputs are destination-local state and are NOT delivered.
   git -C "$PLAN" status --porcelain --ignored | sed -n 's/^!! /not delivered (ignored): /p'
   ```

   If an installer must also provision state in the destination (an ignored
   sidecar, a virtualenv, host links), that is a separate operation which the
   operator confirms and runs after landing. It is never part of this capture.
   If an installer cannot run against `$PLAN`, or would redirect its writes to
   the primary checkout, stop: there is no in-place fallback.

2. **Review the captured output before delivering it.**

   ```bash
   REVIEW_TREE="$UPDATE_TREE"
   git -C "$LAND" diff "$LAND_BASE" "$REVIEW_TREE" || exit 1
   git -C "$LAND" diff --stat "$LAND_BASE" "$REVIEW_TREE" || exit 1
   git -C "$LAND" diff --numstat "$LAND_BASE" "$REVIEW_TREE" || exit 1
   ```

   Inspect the diff for each file, including deletions and mode changes. If
   the output includes files the update should not own, stop.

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

   Delivery is the only step that writes to `$LAND`. The three committing
   shapes create the commit in a private worktree from the reviewed tree, then
   fast-forward the selected branch to it. They refuse when any update path has
   a staged or unstaged change, including a deletion, which a fast-forward
   would silently undo. `--no-commit` runs this step too: it applies the saved
   patch to the working tree and leaves the index alone. Either way, unrelated
   edits and staged work stay as they were.

   First define the checks that both deliveries run:

   ```bash
   same_landing_checkout() {
     [ "$(git -C "$LAND" rev-parse --verify HEAD)" = "$LAND_BASE" ] &&
       [ "$(git -C "$LAND" symbolic-ref --quiet HEAD || :)" = "$LAND_REF" ]
   }
   check_delivery() {
     local flags dirty
     same_landing_checkout || { echo "ERROR: landing branch changed during the update." >&2; return 1; }
     [ "${#UPDATE_PATHS[@]}" -gt 0 ] || return 0
     flags=$(git --literal-pathspecs -C "$LAND" ls-files -v -- "${UPDATE_PATHS[@]}") || return 1
     if grep -Eq '^[a-zS] ' <<< "$flags"; then
       echo "ERROR: Git may hide local edits on an assume-unchanged or skip-worktree path." >&2
       return 1
     fi
     [ "$LAND_SHAPE" != "uncommitted" ] || return 0
     dirty=$(git --literal-pathspecs -C "$LAND" status --porcelain --untracked-files=all -- "${UPDATE_PATHS[@]}") || return 1
     if [ -n "$dirty" ]; then
       printf 'ERROR: Fast-forward refused: local changes on update paths:\n%s\nUpdate saved in %s\n' \
         "$dirty" "$PLAN_FILES/update.patch" >&2
       return 1
     fi
   }
   ```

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
   check_delivery || exit 1
   if [ "$LAND_SHAPE" = "uncommitted" ]; then
     if [ -s "$PLAN_FILES/update.patch" ]; then
       git -C "$LAND" apply --binary --whitespace=nowarn "$PLAN_FILES/update.patch" ||
         { echo "Delivery refused: local edits conflict. Update saved in $PLAN_FILES/update.patch" >&2; exit 1; }
     fi
   else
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
         check_delivery ||
         { echo "ERROR: commit or destination differs from review. Inspect $review_wt." >&2; exit 1; }
       # --no-squash overrides a configured branch.<name>.mergeOptions.
       git -C "$LAND" merge --ff-only --no-squash --no-autostash --no-overwrite-ignore "$commit" ||
         { echo "Fast-forward refused. Reviewed commit $commit is in $review_wt." >&2; exit 1; }
       # A zero exit is not proof that the branch moved.
       [ "$(git -C "$LAND" symbolic-ref --quiet HEAD)" = "$LAND_REF" ] &&
         [ "$(git -C "$LAND" rev-parse --verify "$LAND_REF")" = "$commit" ] ||
         { echo "ERROR: $LAND_REF is not at reviewed commit $commit, which is in $review_wt." >&2; exit 1; }
       # The commit is verified, so leftover files (a checkout hook's, say) only
      # keep the scratch worktree around. Never force its removal.
      git -C "$LAND" worktree remove "$review_wt" && rmdir "$review_dir" ||
        echo "NOTE: landed; kept $review_wt for inspection." >&2
       if [ "$LAND_SHAPE" = "tooling" ]; then
         echo "Landed on '$BRANCH' in $LAND instead of '$CUR' ($PROTECTION_SOURCE)."
       else
         echo "Landed $commit on '$EXPECTED_BRANCH' in $LAND."
       fi
     fi
   fi
   ```

   After a successful update, remove its session scratch files and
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
   (`uncommitted` — no commit; the patch is in the working tree for review;
   `default` / `feature` / `tooling` — on `tooling`, quote
   `$PROTECTION_SOURCE` as the detector set it, e.g. "ruleset rule(s):
   pull_request", and name `$BRANCH`, the branch actually landed on, which
   the `worktree.sh` path `feature/`-prefixes), and — for the two shapes that
   stop at a local commit (`default`, `feature`) — a reminder that it has
   **not** been pushed (run `git push` explicitly to share it). The `tooling`
   shape's PR, once opened, is already shared; report its URL instead of a
   push reminder.
