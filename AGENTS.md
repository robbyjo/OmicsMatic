# Finishing feature work

The user requires disk cleanup as part of finishing every feature. After the feature's validation and any requested publication are complete, remove its verified stale temporary files before reporting completion. Do this during the feature task; do not leave cleanup for a later request. When a task contains multiple features, clean up after each feature before starting the next one; do not wait until the whole task ends.

- Identify the task's temporary checkouts, compiler outputs, intermediate copies, and download caches. Remove those that are no longer needed and can be reproduced from retained source or verified replacements.
- Check current process ownership, file changes, Git status, merge state, nested worktrees, and applicable instructions first. Preserve active jobs, changing worktrees, unique local edits, original inputs, required runtimes, and credentials. Never stop an unrelated process to make cleanup possible.
- Before retiring a temporary Git worktree, confirm its commits remain reachable in persistent refs and recheck its HEAD and status. Keep branch refs and use `git worktree remove`. For a dirty worktree, verify that all local and staged changes are already represented in retained Git history and archive their exact bytes before removal. Keep unique or uncertain local edits in place.
- Software development outputs are disposable, not scientific evidence. After validation and any requested publication, delete obsolete compiler outputs, test and validation runs, reports, logs, intermediate copies, downloaded build caches, and temporary runtimes that are no longer needed. Do not accumulate or archive these generated outputs merely to preserve evidence of building the software. Preserve source code, committed test fixtures, unique local edits, and files required by active work. Actual user study data remain distinct from software test outputs and follow their applicable cleanup rules. Enumerate deletion targets explicitly; avoid broad `git clean` commands.
- Before a recursive deletion or move on Windows, verify each resolved absolute path stays within the intended task directory, check for reparse points, and use native PowerShell operations with literal paths.
- Record the removed paths, preservation checks, recovery locations, and measured free-space change in a cleanup receipt. Verify the main checkout's existing changes and unrelated work remain intact, then report the space recovered and anything deliberately retained.

Routine cleanup within the user's authorized task does not require another confirmation. Investigate uncertain data instead of deleting it or blocking unrelated safe cleanup.

## Local WSL and reference storage (2026-11-29)

The user explicitly requires WSL disabled and the large local SAIGE distribution
removed. Do not create, re-enable or rebuild local WSL distributions for feature
work. Use an existing authorized Linux host when Linux is needed, within that
host's existing execution permissions.

Store reusable reference data in GCS. Retain exact source/version information,
object generations, byte sizes, checksums and local restore notes. Verify the
complete GCS copy before removing local reference payloads. Keep local copies
only when needed by active work; remove verified disposable download fragments
and intermediate copies immediately after each feature.

The explicit WSL removal is documented in
`D:\projects\irQTL\output\20261130T013205Z_remove-local-wsl`.
