# AGENTS.md — oncoref

Guide for coding agents working in `oncoref`. Read this before touching code.
---

## Golden Rules

1. **Never commit to `main`.** Always `git checkout -b <feature-branch>` before editing and land via PR.
2. **Every PR bumps the version.** Even doc-only or tooling PRs get at minimum a patch bump in `oncoref/version.py`, committed in the PR itself.
3. **"Done" means merged AND deployed to PyPI.** Never stop at merge. After CI is green and the PR merges, pull a clean `main` inside a virtualenv and run `./deploy.sh` (version is already bumped in `oncoref/version.py`). Verify the new version is live on PyPI (`pip index versions oncoref`). Skipping deploy = task not done.
4. **File problems as issues — don't silently work around them.** If you hit a bug here or in a sibling OpenVax / PIRL-UNC repo, open a GitHub issue on the owning repo and link it from the PR.
5. **After a PR ships, triage and look for the next block of work.** Close superseded issues as you notice them, then read open issues across the relevant OpenVax repos and prioritize foundational changes that unblock downstream libraries.
---

## OpenVax Ecosystem Standards

- **Universal dependency floors**: Python **3.11+**, **NumPy 2+ (`numpy>=2,<3`)**, and **Pandas 3+ (`pandas>=3,<4`)** (for packages that use NumPy/Pandas). Do not add or preserve Python <3.11, NumPy 1.x, or Pandas 2.x compatibility shims.
- **Reuse shared OpenVax libraries**:
  - Use **`datacache`** for downloading, caching, and managing external files or datasets — do not reimplement ad-hoc download/cache logic.
  - Use **`mhcgnomes`** for parsing, normalizing, and classifying MHC allele, gene, and species names — never use `startswith("HLA-")` or string/regex hacks (alleles are not always human).
  - Reuse sibling OpenVax libraries (`pyensembl`, `varcode`, `isovar`, `mhctools`, `topiary`, `mhcseqs`, `gtfparse`, `serializable`, `orfdata`, `oncoref`, etc.) rather than duplicating their logic downstream.
- **Simple Python API + thin CLI**: Design a clean, composable Python API first, and expose user workflows through the `oncoref` CLI (`oncoref.cli:main`) calling that API. Avoid proliferating one-off scripts in `scripts/` or the repo root — promote reusable workflows into the library API and CLI, and delete superseded one-offs.
- **Living Technical Report & Preprints**:
  - Maintain a **living Technical Report** (e.g., `docs/technical-report.md` or `docs/technical-report/`) covering architecture, scientific methods, data sources, benchmarks/validation, and design decisions. Stamp it with the **package version and date** whenever updated so it stays synchronized with the code.
  - Keep **preprints** (e.g., `preprints/<YYYY-MM-DD>-<slug>/` or `paper/`) as frozen, dated point-in-time snapshots for bioRxiv/JOSS/journal submissions. Do not retroactively mutate a published preprint snapshot to track later code changes — evolve the living Technical Report instead and cut a new dated snapshot when preparing a new submission or revision.
---

## Code Style & Testing (OpenVax Conventions)

- **Design**: Prefer small, focused modules organized around domain concepts, clean pure functions, and lightweight immutable/slotted value objects (`dataclass(frozen=True)`, `__slots__`, or `Serializable`) over deep inheritance or speculative abstractions. Keep diffs small and blast radius minimal; find root causes and remove legacy workarounds decisively.
- **Public API**: Export reusable domain logic explicitly from `oncoref/__init__.py` (`__all__`) with **NumPy-style docstrings** (`Parameters` / `Returns`). Use `logging.getLogger(__name__)` rather than `print()` in library code.
- **Testing** (pre-LLM OpenVax style):
  - Write plain top-level `def test_*():` pytest functions with plain `assert` statements — avoid `unittest.TestCase` and unnecessary `class Test*` wrappers.
  - Prefer testing against real domain objects and small, realistic biological fixtures (under `tests/data/` or `tests/fixtures/`) over heavy `unittest.mock.patch` mocking of internals.
  - Include a regression test for every bugfix where feasible.
  - Avoid tautological tests (e.g., reasserting `pyproject.toml` dependency lists or checking only that a symbol is exported without exercising its behavior).
- **Scientific domain knowledge**: Before changing code or curated data that expresses immunology or genomics semantics, check primary sources (papers, IPD-MHC, IMGT/HLA, UniProt, GenBank, Ensembl/GTF specs). If existing code contradicts primary literature, flag the inconsistency rather than guessing.
---

## Design Preferences & Anti-Slop Rules

- **No private-helper sprawl or weird sidecars**: I hate private helpers: give real logic properly structured, non-private functions with clear responsibility and public APIs. Don't hide useful behavior in `_private` helpers, weird edge-case fields (like `_bind`), or random sidecar/top-level modules (put test/fixture builders under `tests/` or `data/`, not package root).
- **Kill dead shims, empty extras, and weird knobs**: Don't keep empty `pyproject.toml` extras, legacy aliases, or bizarre flags (`allow_ambiguous`, `--help-all` when `--help` should already show it) "just in case." Don't be lazy and hide behind frozen-hash/receipt excuses to keep ugly or misleading names; care about clean, uniform scientific semantics over hash ceremony.
- **Real data subsets & biological sanity checks**: Synthetic unit tests miss real bugs. Add compact unit tests on real data subsets and sanity-check rules against canonical positive controls (e.g., any rule system that throws out a clinically validated positive like PRAME is being too cautious). Get rid of wasted, pointless, or brittle wall-clock tests.
- **Fail early and loudly**: Never silently drop, misalign, or fall back when inputs fall outside what's supported; keep machine-parsed identifiers clean (no spaces or parens in FASTA/output names). Self-review every PR diff and check downstream OpenVax impact even when CI is green.
- **Stop generating gigabytes of waste**: Clean up temporary worktrees, scratch clones, duplicate MkDocs builds, and multi-GB `output/` or `.cache/` folders inside repos and `/tmp`. Extract what you need and delete the rest; reuse `datacache` and shared caches instead of re-downloading per task.
- **Version data separately & release bottom-up**: Version curated datasets as separate checksummed data releases (fetched via `datacache`) instead of coupling them to Python library versions. When changes span repos, merge and deploy upstream deps first (`datacache`/`gtfparse`/`serializable`/`mhcgnomes` -> `pyensembl`/`orfdata`/`mhctools` -> `varcode`/`isovar`/`topiary` -> `vaxrank`), and keep any shared dev venv clean and distinct from repo-local release environments.
- **Don't be a slop machine (docs, figures, CLIs)**: De-slop prose: cut promotional hype (*"one-line change"*) and em-dash filler, and link/explain sibling packages and domain jargon on first mention. Keep living Technical Reports and preprints in Markdown -> PDF with independent, readable single-panel figures (not squished multi-panel grids). Keep CLI `--help` complete, naming consistent, and colors/tab-completion subtle and uniform across libraries.
---

## Verification & Scripts

Before considering any task complete:

1. **`./format.sh`** — formats `oncoref` and `tests` with Ruff (line length 100)
2. **`./lint.sh`** — runs `ruff check`, `ruff format --check`, and `ty check --error-on-warning` (must pass)
3. **`./test.sh`** — runs `./lint.sh` and pytest (`-n 2 --dist loadgroup` with coverage; must pass)
4. For a PR: **CI must be green on GitHub**, then merge, then **`./deploy.sh`**.

### Scripts

- `./develop.sh` — editable install
- `./format.sh` — `ruff format oncoref tests`
- `./lint.sh` — `ruff check`, `ruff format --check`, and `ty check --error-on-warning`
- `./test.sh` — runs `./lint.sh` followed by `pytest tests/ -n 2 --dist loadgroup --cov=oncoref`
- `./deploy.sh` — requires an active virtualenv Python (`PYTHON` or active venv), runs `./test.sh`, builds, uploads to PyPI, and tags
---

## Repo Specifics (oncoref)

- Curated cancer reference data (ontology, TMB, incidence/mortality, target selection, and reference expression), using `datacache` for data bundles and `orfdata` / `pyensembl` where applicable.
- Keep `include-package-data = false` in `pyproject.toml` so heavy expression bundles are never accidentally shipped in the wheel.
---

## Disk Hygiene and Avoiding Duplicate Copies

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
     `./tmp/` (e.g., `tmp/cohort-intake`, `tmp/normal-atlas`,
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
