# Contributing

## Plan the work

Keep the project outline, model assumptions, and agreed numerical scope in the wiki. Name milestones `M1`, `M2`, and so on. Give each issue a title such as `10.2 — Check convergence` and assign it to the corresponding milestone, here `M10`. The part number is independent of GitHub’s issue number.

Use the [milestone task template](.github/ISSUE_TEMPLATE/milestone_task.md) to define the goal, dependencies, scope, validation criteria, exclusions, and sources. Agree on any change in scope or acceptance thresholds before implementation. Organize source files by domain so related work stays together across milestones.

## Verify the simulation

- Specify the model, units, assumptions, initial and boundary conditions, and numerical settings. Record the random seed for stochastic experiments.
- Check the implementation against analytic limits or an independent reference. Give the expected value, tolerance, measured result, and error. Test convergence as resolution, step size, or sample count changes.
- Distinguish numerical verification from validation against observations. Cite the source and version of reference data. Describe the range where the comparison holds and any known limitations.
- Keep PR checks fast and offline. Report longer runs on the issue with the commit, commands, configuration, and measurements needed to reproduce them. Keep raw data and generated arrays out of Git.

## Local checks

Use Python 3.11 or newer in a virtual environment. On the first checkout of a new project, run `python scripts/prepare_package.py` to derive the package name from the repository. Keep the model in `src/<package>/`, offline tests in `tests/`, and verification tools in `scripts/`.

```sh
python -m pip install -e ".[dev]"
python -m pytest
python scripts/repo_hygiene.py
```

## Required PR review loop

After the initial bootstrap, branch from current `master` and target `master` with a focused pull request. Keep top-level Markdown changes in a separate PR from code and configuration.

**Review scope.** The full current-head Codex review loop applies to all
substantive changes, including code, physics, numerical methods, data,
tests, CI, dependencies, security, governance, and releases. A narrow
documentation exception is available only for a complete same-repository
textual diff modifying existing regular non-executable README.md or
Markdown below docs/ (at most ten files and 200 changed lines, with no
additions/deletions/renames of files or mode changes). Governance, security,
license, release, benchmark, test, verification, research and report paths
are excluded. Explicit review requests and unresolved findings still require
review. If eligibility is unclear or the gate cannot verify the diff, use
full review. Wait for the required Codex check's explicit documentation
exemption, all required CI, and maintainer merge authorization before merging
an exempt PR. This is not a review approval or a bypass.


1. Run the relevant tests and repository checks. Link the issue with `Closes #<issue-number>` where appropriate. Report what ran, what passed, and what remains untested.
2. For non-exempt PRs, as soon as the PR is ready, the contributing agent must comment exactly `@codex review`.
3. Address each actionable finding and add regression tests where appropriate. Explain the fix in the review thread or give evidence if the finding does not apply. Test and push the changes.
4. **Comment `@codex review` again after each push.** Repeat until Codex completes a review of the current head with no unresolved findings. Any new commit, including an update from the base branch, invalidates the previous review. If the response is missing or only acknowledges the request, leave the PR open.
5. For a non-exempt PR, merge only after required CI passes, Codex clears the current head, and the maintainer authorizes the merge. Apply `automerge` only after all three conditions hold. Never bypass branch protection.

For non-exempt PRs, the `Codex review gate` check reads the Codex app’s completed summary for the latest commit. If it stays pending, check that the app is enabled and the summary matches the commit. Run **Codex gate** with the PR number to reconcile an existing summary.

## Releases

1. Configure PyPI Trusted Publishing for this repository, workflow `publish.yml`, and environment `pypi`. Confirm the distribution name derived from the repository.
2. Set the release version in `pyproject.toml` and `src/<package>/__init__.py`. Run `python -m build` and `python -m twine check --strict dist/*`. The **Wheels** workflow installs each distribution in a separate environment and runs `scripts/wheel_smoke.py` outside the checkout.
3. With maintainer authorization, open **Actions → Publish → Run workflow** on `master` and enter the committed version without a `v` prefix. Publication requires passing CI for the selected commit. The workflow rejects the template name, version `0.0.0`, and mismatched versions.
4. The workflow stages a draft GitHub release tagged `v<version>`, publishes the distributions to PyPI, then makes the GitHub release public. If a step fails, inspect the run and the draft before retrying.
