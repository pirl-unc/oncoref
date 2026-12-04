# Repository guidelines for agents and contributors

## Disk hygiene and avoiding duplicate copies

Historical heavy blobs (≥100 KB data tables, bulky standalone HTML/PDF/PPTX
outputs) from `docs/audits/` are externalized out of `HEAD` and indexed in
`docs/audits/archive-manifest.json` (keeping `docs/` ~63 MB instead of 1.7 GB).
`oncoref.audit_archive` resolves archived files on demand into
`~/.cache/oncoref/audit-archive/<revision>/` (from local Git objects offline, or
GitHub raw URLs in shallow CI clones) with SHA-256 verification.

1. **Build MkDocs only into `./site/`.**
   - Always run `mkdocs build --strict` (which targets the git-ignored `./site/`
     directory and overwrites the previous build).
   - Never pass `-d /tmp/oncoref-*` or `-d tmp/*-site`.
   - `mkdocs.yml` registers `scripts/mkdocs_hooks.py`, which uses copy-on-write
     cloning (`clonefile` on macOS APFS, `FICLONE` on Linux reflinks) and
     rewrites links to archived files in `docs/audits/archive-manifest.json` to
     immutable GitHub URLs.

2. **Cache reusable inputs once; clean up ephemeral scratch.**
   - Reusable downloaded datasets, matrices, and references belong in
     `~/.cache/oncoref/` (via `oncoref.data_bundle`, `oncoref.reference_data`,
     `oncoref.source_matrices`) or the shared git-ignored input caches under
     `./tmp/` (e.g. `tmp/cohort-intake`, `tmp/normal-atlas`,
     `tmp/tumor-restricted-matrices`, `tmp/cta-source-consolidation`,
     `tmp/target-catalog-cache`). Do not re-download them per task into `/tmp`.
   - If a command requires a temporary directory, clean it up before finishing
     (`tempfile.TemporaryDirectory` or `trap 'rm -rf ...' EXIT`).

3. **Keep clean checkouts and worktrees small and temporary.**
   - Do not leave full git clones in `/tmp/oncoref-*` or `./tmp/`.
   - When verifying wheel/sdist builds from a clean checkout (`MANIFEST.in`
     already excludes `docs/`), use a sparse checkout without `docs/audits/`:
     ```bash
     git clone --local --no-checkout --filter=blob:none . "$TMPDIR/oncoref-release"
     git -C "$TMPDIR/oncoref-release" sparse-checkout set --no-cone '/*' '!/docs/audits/'
     git -C "$TMPDIR/oncoref-release" checkout main
     ```
     and remove it on exit.
   - Always remove temporary `git worktree` checkouts (including under
     `.claude/worktrees/`) once merged or abandoned.

4. **Do not duplicate frozen data tables across `docs/audits/`.**
   - Generated reports (`index.md`, `.html`, `.pdf`, `.pptx`, figures,
     manifests) belong in `docs/audits/<run>/`.
   - Do not copy large frozen `.csv` / `.csv.gz` / `.zip` inputs from earlier
     `docs/audits/` directories or release bundles into a new audit directory;
     reference the existing canonical path or immutable release asset URL.

5. **Reclaiming scratch waste.**
   - Run `python scripts/clean_scratch.py` to inspect duplicate MkDocs builds,
     stale clones, and scratch `dist/` dirs, and pass `--apply` to delete them
     while preserving reusable input caches.

## Linting and static type checking

- Run `./lint.sh` before opening or updating a PR. It runs `ruff check`,
  `ruff format --check`, and `ty check --error-on-warning` (configured under
  `[tool.ruff]` and `[tool.ty]` in `pyproject.toml`).
