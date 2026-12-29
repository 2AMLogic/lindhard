#!/usr/bin/env python3
"""Exercise the installed Repo Skills recipes and SessionStart admission rules.

Run: python3 .github/scripts/test_repo_skills_safety.py
All Git operations use disposable fixtures with local remotes.
"""

import json
import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
CLAUDE = ROOT / ".claude/skills/repo"
AGENTS = ROOT / ".agents/skills/repo"
NOTE = ".claude/handoff.md"
NOTE_BODY = "# Handoff\nlocal-only fixture text\n"


def bash_block(path, needle):
    """Lift the published Bash block, as an agent would execute it."""
    for block in re.findall(r"^[ \t]*```bash\n(.*?)^[ \t]*```$", path.read_text(),
                            flags=re.MULTILINE | re.DOTALL):
        if needle in block:
            return block
    raise AssertionError(f"{needle!r} missing from {path}")


class GitFixture(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.scratch = Path(scratch.name).resolve()
        # The calling Loom session may inject Git config or hook paths. Keep
        # fixture config, hooks, identity, and ignore behavior self-contained.
        self.env = {key: value for key, value in os.environ.items()
                    if not key.startswith("GIT_")}
        self.env.update(
            GIT_CONFIG_GLOBAL=os.devnull,
            GIT_CONFIG_NOSYSTEM="1",
            GIT_AUTHOR_NAME="Repo Skills fixture",
            GIT_AUTHOR_EMAIL="fixture@example.invalid",
            GIT_COMMITTER_NAME="Repo Skills fixture",
            GIT_COMMITTER_EMAIL="fixture@example.invalid",
            LOOM_ROLE="",
            REPO_HANDOFF_SIBLING_ROOT="",
            LOOM_FORGE_TYPE="github",
        )
        self.repo = self.scratch / "consumer repo"
        self.repo.mkdir()
        self.git("init", "-qb", "main")

    def git(self, *args, cwd=None):
        return subprocess.run(
            ["git", "-C", str(cwd or self.repo), *args],
            env=self.env, check=True, text=True, capture_output=True, timeout=15,
        ).stdout.strip()

    def write(self, relative, content):
        path = self.repo / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content)
        return path

    def head(self, cwd=None):
        return self.git("rev-parse", "HEAD", cwd=cwd)


class UpdateToolsTests(GitFixture):
    def setUp(self):
        super().setUp()
        self.write(".gitignore", ".loom/worktrees/\n")
        self.write(".loom/VERSION", "1\n")
        self.write("README.md", "consumer\n")
        updater = self.write(
            ".loom/scripts/resync-installed.sh",
            "#!/usr/bin/env bash\n"
            f'printf "%s\\n" "$*" >> {shlex.quote(str(self.scratch / "updater.log"))}\n'
            'if [ "$1" = "--dry-run" ]; then exit 2; fi\n'
            "printf '2\\n' > .loom/VERSION\n",
        )
        self.updater = updater
        updater.chmod(0o755)
        self.git("add", ".")
        self.git("commit", "-qm", "consumer base")
        self.base = self.head()
        origin = self.scratch / "origin.git"
        self.git("clone", "-q", "--bare", str(self.repo), str(origin))
        self.git("remote", "add", "origin", str(origin))
        self.git("fetch", "-q", "origin")
        self.git("remote", "set-head", "origin", "main")
        self.source = self.scratch / "tool source"
        self.git("clone", "-q", str(origin), str(self.source))
        installer = self.source / "install.sh"
        self.install_log = self.scratch / "install-target"
        installer.write_text(
            "#!/usr/bin/env bash\n"
            f'printf "%s\\n" "${{!#}}" > {shlex.quote(str(self.install_log))}\n'
            'printf "2\\n" > "${!#}/.loom/VERSION"\n'
            'git -C "${!#}" add -- .loom/VERSION\n'
        )
        installer.chmod(0o755)
        self.git("switch", "-qc", "feature/topic")

        # This fixture only uses local Git repos. Stub branch protection so
        # the published detector cannot make a request to the real forge.
        bin_dir = self.scratch / "bin"
        bin_dir.mkdir()
        gh = bin_dir / "gh"
        gh.write_text("#!/usr/bin/env bash\nexit 0\n")
        gh.chmod(0o755)
        self.env["PATH"] = f"{bin_dir}{os.pathsep}{self.env['PATH']}"

    def run_recipe(self, force=False, issue="", no_commit=False,
                   after_preview="", after_apply="", after_review="", reinstall=False,
                   tool="demo"):
        update = CLAUDE / "references/update-tools-update.md"
        landing = CLAUDE / "references/update-tools-landing.md"
        apply = (bash_block(update, '--confirm-reinstall "$PLAN"')
                 if reinstall else bash_block(update, "# apply after the confirmation"))
        blocks = [
            bash_block(update, "default_branch_requires_pr() {"),
            bash_block(update, 'LAND_SHAPE="tooling"'),
            bash_block(update, '"$LAND/<tool-root>/scripts/resync-installed.sh" --dry-run'),
            bash_block(update, '"$preview_file.updates"'),
            after_preview,
            bash_block(landing, 'worktree add --detach "$PLAN"'),
            apply,
            after_apply,
            bash_block(landing, 'git -C "$PLAN" add -A'),
            bash_block(landing, 'REVIEW_TREE="$UPDATE_TREE"'),
            after_review,
            bash_block(landing, 'MSG="chore(tooling): update'),
            bash_block(landing, "check_delivery() {"),
            bash_block(landing, 'worktree add --detach "$review_wt"'),
            'echo "RECIPE_COMPLETE"',
        ]
        recipe = "\n".join(blocks)
        for placeholder, value in {
            "<this-repo>": str(self.repo),
            "<source>": str(self.source),
            "<tool-root>": ".loom",
            "<tool>": tool,
            "<old>": "1",
            "<new>": "2",
        }.items():
            recipe = recipe.replace(placeholder, value)
        env = dict(self.env, TMPDIR=str(self.scratch), FORCE_BRANCH=str(int(force)),
                   ISSUE_NUMBER=issue, NO_COMMIT=str(int(no_commit)))
        return subprocess.run(
            ["bash", "-c", recipe], env=env, cwd=self.repo,
            text=True, capture_output=True, timeout=20,
        )

    def configure_updater(self, extra):
        with self.updater.open("a") as script:
            script.write(extra)
        self.git("add", ".loom/scripts/resync-installed.sh")
        self.git("commit", "-qm", "configure fixture updater")
        self.base = self.head()

    def save_in_destination(self, relative, content):
        """Shell text: an editor saving into the consumer checkout."""
        return f"printf '%s\\n' {shlex.quote(content)} > {shlex.quote(str(self.repo / relative))}\n"

    def assert_stopped(self, result, message, version="1"):
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn(message, result.stderr)
        self.assertNotIn("RECIPE_COMPLETE", result.stdout)
        self.assertEqual(self.head(), self.base)
        self.assertEqual((self.repo / ".loom/VERSION").read_text().strip(), version)

    def assert_succeeded(self, result):
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("RECIPE_COMPLETE", result.stdout)

    def updater_runs(self):
        log = self.scratch / "updater.log"
        return log.read_text().splitlines() if log.exists() else []

    def make_helper(self, worktree):
        # Deliberately claim the desired branch in the helper's JSON, so the
        # test requires the recipe to verify the actual Git ref at the path.
        payload = json.dumps({
            "success": True, "worktreePath": str(worktree),
            "branchName": "feature/tooling/update-demo-2",
        })
        self.write(".loom/scripts/worktree.sh",
                   "#!/usr/bin/env bash\n"
                   f"printf '%s\\n' {shlex.quote(payload)}\n").chmod(0o755)

    def use_loom_updater(self, stage=True):
        """A stand-in for Loom's --output mode and its staging recipe, plus a
        post-checkout hook that leaves a file in every new worktree."""
        recipe = (
            "  printf '    git --literal-pathspecs add --'; printf ' %q' .loom/VERSION; echo\n"
            if stage else "  echo 'WARN: Commit recipe withheld.'\n")
        self.updater.write_text(
            "#!/usr/bin/env bash\n"
            'if [ "$1" = "--dry-run" ]; then exit 2; fi\n'
            'git worktree add -q --detach "$2" "$4" || exit 1\n'
            "printf '2\\n' > \"$2/.loom/VERSION\"\n" + recipe)
        self.git("commit", "-qam", "loom updater fixture")
        self.base = self.head()
        hook = self.repo / ".git/hooks/post-checkout"
        hook.write_text("#!/usr/bin/env bash\necho private > checkout-notes.txt\n")
        hook.chmod(0o755)

    def test_loom_capture_stages_only_the_updater_list(self):
        self.use_loom_updater()
        result = self.run_recipe(tool="Loom")
        self.assert_succeeded(result)
        self.assertEqual(self.git("show", "--format=", "--name-only", "HEAD"), ".loom/VERSION")
        self.assertNotIn("+private", result.stdout)
        self.assertIn("outside Loom staging list): checkout-notes.txt", result.stdout)

    def test_loom_withheld_staging_list_stops_capture(self):
        self.use_loom_updater(stage=False)
        result = self.run_recipe(tool="Loom")
        self.assert_stopped(result, "Loom gave no staging list")
        self.assertNotIn("+private", result.stdout)

    def check_deletion_survives(self, command, branch=None):
        if branch:
            self.git("switch", branch)
        result = self.run_recipe(after_apply=command)
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("local changes on update paths", result.stderr)
        self.assertEqual(self.head(), self.base)
        self.assertFalse((self.repo / ".loom/VERSION").exists())

    def test_unstaged_deletion_survives(self):
        (self.repo / ".loom/VERSION").unlink()
        self.check_deletion_survives("", branch="main")

    def test_staged_deletion_survives(self):
        self.git("rm", "-q", ".loom/VERSION")
        self.check_deletion_survives("")

    def test_rename_during_update_survives(self):
        source = shlex.quote(str(self.repo / ".loom/VERSION"))
        self.check_deletion_survives(f"mv {source} {source}.draft")
        self.assertEqual((self.repo / ".loom/VERSION.draft").read_text(), "1\n")

    def test_deletion_survives_no_commit(self):
        (self.repo / ".loom/VERSION").unlink()
        result = self.run_recipe(no_commit=True)
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("Delivery refused", result.stderr)
        self.assertFalse((self.repo / ".loom/VERSION").exists())

    def test_no_commit_is_documented_as_delivering(self):
        for path in (ROOT / ".claude/commands/repo/update-tools.md",
                     ROOT / ".agents/skills/repo-update-tools/SKILL.md",
                     CLAUDE / "references/update-tools-update.md"):
            text = " ".join(path.read_text().split())
            self.assertNotIn("to skip this step", text, path)
            self.assertNotIn("step 5 is skipped", text, path)
            self.assertIn("applies the patch", text, path)

    def test_installed_mirrors_agree(self):
        for name in ("update-tools-update.md", "update-tools-landing.md"):
            self.assertEqual(
                (CLAUDE / "references" / name).read_bytes(),
                (AGENTS / "references" / name).read_bytes(),
            )

    def test_reused_issue_worktree_is_rejected_before_preview(self):
        worktree = self.repo / ".loom/worktrees/issue-1034"
        self.git("worktree", "add", "-qb", "feature/issue-1034", str(worktree), "main")
        self.make_helper(worktree)
        result = self.run_recipe(force=True, issue="1034")
        self.assert_stopped(result, "tooling worktree must be on")
        self.assertIn("feature/issue-1034", result.stderr)
        self.assertEqual(self.updater_runs(), [])
        self.assertEqual(self.head(worktree), self.base)
        self.assertEqual((worktree / ".loom/VERSION").read_text(), "1\n")

    def test_expected_tooling_worktree_is_accepted(self):
        worktree = self.repo / ".loom/worktrees/issue-1034"
        self.git("worktree", "add", "-qb", "feature/tooling/update-demo-2",
                 str(worktree), "main")
        self.make_helper(worktree)
        self.assert_succeeded(self.run_recipe(force=True, issue="1034"))
        self.assertEqual(self.head(), self.base)
        self.assertNotEqual(self.head(worktree), self.base)
        self.assertEqual(self.git("show", "--format=", "--name-only", "HEAD", cwd=worktree),
                         ".loom/VERSION")

    def test_reinstall_runs_in_private_worktree(self):
        worktree = self.repo / ".loom/worktrees/tooling-update-demo-2"
        self.assert_succeeded(self.run_recipe(force=True, reinstall=True))
        target = Path(self.install_log.read_text().strip())
        self.assertNotIn(target, (self.repo, worktree))
        self.assertEqual((self.repo / ".loom/VERSION").read_text(), "1\n")
        self.assertEqual(self.head(), self.base)
        self.assertEqual(self.git("show", "HEAD:.loom/VERSION", cwd=worktree), "2")

    def check_save_during_updater(self, content, **options):
        # The updater itself saves into the consumer, as a concurrent editor
        # would while a long installer is running.
        self.configure_updater(
            'if [ "$1" != "--dry-run" ]; then ' +
            self.save_in_destination(".loom/VERSION", content).strip() + "; fi\n")
        result = self.run_recipe(**options)
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(self.head(), self.base)
        self.assertEqual((self.repo / ".loom/VERSION").read_text(), content + "\n")

    def test_save_during_updater_survives_and_is_not_committed(self):
        self.check_save_during_updater("draft")

    def test_save_during_updater_survives_no_commit(self):
        self.check_save_during_updater("draft", no_commit=True)

    def test_local_edit_to_update_path_survives(self):
        self.write(".loom/VERSION", "local version\n")
        result = self.run_recipe()
        self.assert_stopped(result, "Fast-forward refused", version="local version")

    def test_unrelated_edit_during_update_stays_unstaged(self):
        result = self.run_recipe(after_apply=self.save_in_destination("README.md", "concurrent"))
        self.assert_succeeded(result)
        self.assertEqual(self.git("show", "--format=", "--name-only", "HEAD"), ".loom/VERSION")
        self.assertEqual(self.git("diff", "--name-only"), "README.md")

    def check_edit_after_review(self, *, force=False):
        dest = self.repo / ".loom/worktrees/tooling-update-demo-2" if force else self.repo
        edit = f"echo concurrent > {shlex.quote(str(dest / '.loom/VERSION'))}"
        result = self.run_recipe(force=force, after_review=edit)
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("Fast-forward refused", result.stderr)
        self.assertEqual(self.head(cwd=dest), self.base)
        self.assertEqual((dest / ".loom/VERSION").read_text(), "concurrent\n")

    def test_feature_edit_after_review_survives(self):
        self.check_edit_after_review()

    def test_default_edit_after_review_survives(self):
        self.git("switch", "main")
        self.check_edit_after_review()

    def test_tooling_edit_after_review_survives(self):
        self.check_edit_after_review(force=True)

    def test_default_branch_lands(self):
        self.git("switch", "main")
        self.assert_succeeded(self.run_recipe())
        self.assertEqual(self.git("show", "HEAD:.loom/VERSION"), "2")
        self.assertEqual(self.git("status", "--porcelain"), "")

    def test_squash_merge_option_cannot_fake_landing(self):
        self.git("config", "branch.feature/topic.mergeOptions", "--squash")
        self.assert_succeeded(self.run_recipe())
        self.assertNotEqual(self.head(), self.base)
        self.assertEqual(self.git("show", "HEAD:.loom/VERSION"), "2")
        self.assertEqual(self.git("status", "--porcelain"), "")

    def test_preview_lists_both_tools_update_verbs(self):
        self.updater.write_text(
            "#!/usr/bin/env bash\n"
            'if [ "$1" = "--dry-run" ]; then\n'
            "  echo '  would sync .claude/commands/repo/audit.md'\n"
            "  echo '  would sync hooks/x.sh  (execute bit missing)'\n"
            "  echo '  would update roles/guide.md'\n"
            "  echo '  would add new.md'\n"
            "  exit 2\nfi\n"
        )
        self.git("commit", "-qam", "preview fixture")
        self.base = self.head()
        result = self.run_recipe(after_preview='echo BEGIN; cat "$preview_file.updates"; echo END; exit 0')
        listed = result.stdout.split("BEGIN\n")[1].split("END")[0].splitlines()
        self.assertEqual(listed, [".claude/commands/repo/audit.md", "hooks/x.sh", "roles/guide.md"],
                         result.stderr)

    def test_same_branch_in_unrelated_repository_is_rejected(self):
        other = self.scratch / "unrelated"
        self.git("clone", "-q", str(self.source), str(other))
        self.git("switch", "-qc", "feature/tooling/update-demo-2", cwd=other)
        self.make_helper(other)
        result = self.run_recipe(force=True, issue="1034")
        self.assert_stopped(result, "does not share the consumer Git directory")
        self.assertEqual(self.updater_runs(), [])

    def test_detached_in_place_commit_is_rejected_before_preview(self):
        self.git("switch", "--detach")
        result = self.run_recipe()
        self.assert_stopped(result, "no named branch")
        self.assertEqual(self.updater_runs(), [])

    def test_pre_staged_file_stays_out_of_update_commit(self):
        self.write("wip.txt", "operator's staged work\n")
        self.git("add", "wip.txt")
        before = self.git("diff", "--cached")
        self.assert_succeeded(self.run_recipe())
        self.assertEqual(self.git("show", "--format=", "--name-only", "HEAD"), ".loom/VERSION")
        self.assertEqual(self.git("diff", "--cached"), before)

    def test_branch_change_during_update_stops_delivery(self):
        result = self.run_recipe(after_preview="git switch -q --detach")
        self.assert_stopped(result, "landing branch changed")

    def test_untracked_update_destination_survives(self):
        self.configure_updater("echo generated > 'new output'\n")
        self.write("new output", "user work\n")
        result = self.run_recipe()
        self.assert_stopped(result, "Fast-forward refused")
        self.assertEqual((self.repo / "new output").read_text(), "user work\n")

    def test_hidden_local_edit_stops_delivery(self):
        self.git("update-index", "--assume-unchanged", ".loom/VERSION")
        self.write(".loom/VERSION", "local version\n")
        self.assert_stopped(self.run_recipe(), "Git may hide local edits", version="local version")

    def test_binary_mode_and_literal_filename(self):
        name = "payload[*]\npart"
        self.configure_updater(f"printf '\\000\\377' > {shlex.quote(name)}\n"
                               f"chmod +x -- {shlex.quote(name)}\n")
        self.assert_succeeded(self.run_recipe())
        self.assertEqual((self.repo / name).read_bytes(), bytes([0, 255]))
        self.assertTrue(self.git("ls-tree", "HEAD", "--", name).startswith("100755 blob "))
        self.assertEqual(self.git("status", "--porcelain"), "")

    def test_renamed_updater_path_is_committed(self):
        self.configure_updater("if [ \"$1\" != --dry-run ]; then mv README.md 'renamed file.md'; fi\n")
        self.assert_succeeded(self.run_recipe())
        self.assertEqual(
            self.git("show", "--format=", "--no-renames", "--name-only", "HEAD").splitlines(),
            [".loom/VERSION", "README.md", "renamed file.md"],
        )
        self.assertEqual(self.git("status", "--porcelain"), "")

    def test_no_commit_reinstall_preserves_real_index(self):
        self.write("wip.txt", "staged\n")
        self.git("add", "wip.txt")
        index = self.git("write-tree")
        self.assert_succeeded(self.run_recipe(no_commit=True, reinstall=True))
        self.assertEqual(self.git("write-tree"), index)
        self.assertEqual(self.head(), self.base)
        self.assertEqual((self.repo / ".loom/VERSION").read_text(), "2\n")

    def test_noop_has_no_commit(self):
        self.updater.write_text("#!/usr/bin/env bash\nexit 0\n")
        self.git("commit", "-qam", "noop updater")
        self.base = self.head()
        self.assert_succeeded(self.run_recipe())
        self.assertEqual(self.head(), self.base)
        self.assertEqual(self.git("status", "--porcelain"), "")

    def test_no_commit_preserves_detached_head_and_staged_work(self):
        self.git("switch", "--detach")
        self.write("wip.txt", "operator's staged work\n")
        self.git("add", "wip.txt")
        before = self.git("diff", "--cached")
        self.assert_succeeded(self.run_recipe(force=True, no_commit=True))
        self.assertEqual(self.head(), self.base)
        self.assertEqual(self.git("diff", "--cached"), before)
        self.assertEqual((self.repo / ".loom/VERSION").read_text(), "2\n")


class HandoffTests(GitFixture):
    def allow_note(self):
        self.write(".gitignore", f"/{NOTE}\n")

    def contexts(self, cwd=None):
        """Run both actual consumers of the shared reader."""
        cwd = str(cwd or self.repo)
        reader = subprocess.run(
            ["bash", str(CLAUDE / "hooks/session-start-handoff.sh")],
            input=json.dumps({"cwd": cwd, "source": "startup"}),
            env=self.env, text=True, capture_output=True, timeout=10, check=True,
        )
        bridge = subprocess.run(
            ["bash", str(CLAUDE / "hooks/guard-agy-bridge.sh")],
            input=json.dumps({"cwd": cwd, "hookEventName": "SessionStart"}),
            env=self.env, text=True, capture_output=True, timeout=10, check=True,
        )
        reader_context = (json.loads(reader.stdout)["hookSpecificOutput"]["additionalContext"]
                          if reader.stdout else "")
        steps = json.loads(bridge.stdout).get("injectSteps", [])
        bridge_context = steps[0]["systemMessage"]["systemMessage"] if steps else ""
        return reader_context, bridge_context

    def test_ignored_untracked_note_is_inlined_from_subdirectory(self):
        self.write(".gitignore", (ROOT / ".gitignore").read_text())
        self.write(NOTE, NOTE_BODY)
        subdir = self.repo / "subdir"
        subdir.mkdir()
        for context in self.contexts(subdir):
            self.assertIn(NOTE_BODY.strip(), context)
        self.assertEqual((self.repo / NOTE).read_text(), NOTE_BODY)

    def test_ignored_note_in_linked_worktree_is_injected(self):
        self.allow_note()
        self.git("add", ".gitignore")
        self.git("commit", "-qm", "ignore rule")
        worktree = self.scratch / "linked"
        self.git("worktree", "add", "-qb", "feature/note", str(worktree))
        note = worktree / NOTE
        note.parent.mkdir()
        note.write_text(NOTE_BODY)
        for context in self.contexts(worktree):
            self.assertIn(NOTE_BODY.strip(), context)
            self.assertIn(str(note), context)

    def test_unignored_note_is_not_injected(self):
        self.write(NOTE, NOTE_BODY)
        self.assertEqual(self.contexts(), ("", ""))

    def test_tracked_note_is_not_injected_even_with_ignore_rule(self):
        self.allow_note()
        self.write(NOTE, NOTE_BODY)
        self.git("add", "-f", NOTE)
        self.assertEqual(self.contexts(), ("", ""))
        self.git("commit", "-qm", "fixture tracked note")
        self.assertEqual(self.contexts(), ("", ""))

    def test_symlinked_note_is_not_injected(self):
        self.allow_note()
        external = self.scratch / "external.md"
        external.write_text(NOTE_BODY)
        note = self.repo / NOTE
        note.parent.mkdir()
        note.symlink_to(external)
        self.assertEqual(self.contexts(), ("", ""))

    def test_symlinked_note_directory_is_not_injected(self):
        self.allow_note()
        external = self.scratch / "external"
        external.mkdir()
        (external / "handoff.md").write_text(NOTE_BODY)
        (self.repo / ".claude").symlink_to(external, target_is_directory=True)
        self.assertEqual(self.contexts(), ("", ""))

    def test_note_outside_git_checkout_is_not_injected(self):
        external = self.scratch / "external"
        (external / ".claude").mkdir(parents=True)
        (external / NOTE).write_text(NOTE_BODY)
        self.assertEqual(self.contexts(external), ("", ""))


if __name__ == "__main__":
    unittest.main()
