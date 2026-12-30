# Sim Template

Start a Python simulation with a place for the model, tests for the installed package, and a review process for scientific results. The starter has no runtime dependencies. Add a solver and its independent reference when you know what you want to measure.

## Start a Simulation

1. Choose **[Use this template](https://github.com/AllHailSeizure/sim-template/generate)**, name the repository, and clone it. Use `master` as the default branch.
2. In a Python 3.11+ virtual environment, run the following from the new checkout.

   ```sh
   python scripts/prepare_package.py
   python -m pip install -e ".[dev]"
   python -m pytest
   python scripts/repo_hygiene.py
   ```

3. Commit the renamed package and `pyproject.toml` as part of the initial setup. Update the project description and replace this README with the question your simulation answers, how to run it, and the limits of the model.
4. Put the outline in the wiki. Create milestone `M1` and use **New issue → Milestone task** for the first measurable goal. For example, `1.1 — Verify the zero-force limit` could compare a trajectory with constant-velocity motion.

## Package Names

The setup command reads the Git remote named `origin`. GitHub Actions uses the repository name directly. CI, distribution builds, and publication work from a fresh copy of this template without a manual name edit.

| Repository | PyPI distribution | Python import | Source |
| --- | --- | --- | --- |
| `Wave-Lab` | `wave-lab` | `wave_lab` | `src/wave_lab/` |
| `Orbit` | `orbit` | `orbit` | `src/orbit/` |
| `2D-Lab` | `2d-lab` | `sim_2d_lab` | `src/sim_2d_lab/` |

Run setup before writing package imports. Repeating it with the same name is safe. It refuses to overwrite an existing directory or rename a project that already has a different custom name.

## Repository Setup

Each new repository needs its own settings.

- Enable Codex review for the repository. Require pull requests to `master` with `Hygiene`, `Tests`, and `Codex review gate` as required checks. See [Contributing](CONTRIBUTING.md) for the review loop.
- For public repositories, allow `pull_request_target` for `codex-gate.yml`, `codex-review.yml`, and `automerge.yml` in the repository’s Actions policy.
- The [shared workflows](https://github.com/AllHailSeizure/.github) keep PRs up to date and support the optional `review` and `automerge` labels. Only the review label shortcut needs a `CODEX_REVIEW_TOKEN` secret. The direct `@codex review` comment works with the Codex app enabled.

## Distributions and Releases

**Wheels** builds and tests the wheel and source distribution on Linux, macOS, and Windows. **Publish** takes a version on manual dispatch, derives the package name from the repository, and checks CI for the selected commit before staging a GitHub release and publishing to PyPI. See the [release instructions](CONTRIBUTING.md#releases) before the first release.

[MIT license](LICENSE.md)
