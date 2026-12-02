@AGENTS.md

Quick reminders (see `AGENTS.md` for full details):
- Build docs only into `./site/` (`mkdocs build --strict`); never `-d /tmp/oncoref-*` or `-d tmp/*-site`.
- Reuse caches in `~/.cache/oncoref/` and shared `./tmp/` input dirs; never re-download per task into `/tmp`.
- Remove temporary clones/worktrees (including `.claude/worktrees/`) when done; use sparse checkouts excluding `docs/audits/` for release packaging smoke tests.
- Do not copy existing large frozen `.csv`/`.csv.gz` inputs across `docs/audits/` folders; reference canonical paths or release assets.
