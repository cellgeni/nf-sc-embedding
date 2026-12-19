---
title: Changelog
nav_order: 13
---

# Changelog

Every user-visible change, by release, is in
[`CHANGELOG.md`](https://github.com/cellgeni/nf-sc-embedding/blob/main/CHANGELOG.md) in the repository.

- **Releases** use semantic versions, at 0.x for now: a release that breaks something (an input, an output, or a
  pipeline that includes `main.nf`) bumps the minor version (0.1.0 to 0.2.0), anything else the patch. Run a
  release with `-r 0.5.0`; `-r main` is the latest one. `software_versions.yml` records the version that made a set
  of results.
- **Modules** have their own semantic versions, in each module's `meta.yml`.
- **Changes not yet released** are on the `dev` branch, under "Unreleased" at the top of `CHANGELOG.md`. This
  site is built from `dev`, so it can describe a change before a release has it.
