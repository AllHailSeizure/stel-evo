"""Narrow, fail-closed exemption for small same-repository documentation edits."""
from __future__ import annotations

from pathlib import PurePosixPath
import subprocess

MAX_FILES = 10
MAX_CHANGED_LINES = 200
PROTECTED_NAMES = {"agents", "contributing", "security", "license", "copying",
                   "changelog", "release", "releases", "governance", "support",
                   "benchmark", "benchmarks", "verification", "validation", "research",
                   "report", "reports", "test", "tests", "results", "milestone", "milestones"}
BOT = "chatgpt-codex-connector[bot]"


def document_path(path: str) -> bool:
    if not isinstance(path, str) or "\\" in path:
        return False
    p = PurePosixPath(path)
    if p.is_absolute() or str(p) != path or any(x in (".", "..") for x in p.parts):
        return False
    if p.suffix != ".md" or any(
            x.lower().split(".", 1)[0] in PROTECTED_NAMES for x in p.parts):
        return False
    return path == "README.md" or len(p.parts) > 1 and p.parts[0] == "docs"


def review_requested(pr, comments) -> bool:
    if any(label.get("name") == "review" for label in pr.get("labels", [])):
        return True
    for c in comments:
        body = (c.get("body") or "")
        if body.strip() in ("@codex review", "@codex security review"):
            return True
        user = c.get("user", {})
        if (user.get("login") == BOT and user.get("type") == "Bot"
                and "<!-- codex-pull-request-review-summary -->" in body):
            # An authenticated summary means Codex review has actually
            # started. Honor it even if the request label/comment was removed
            # or the summary is pending/stale. Never convert it into a waiver.
            return True
    return False


def eligible_files(pr, files, comments, repo) -> bool:
    if (pr.get("state") != "open" or pr.get("draft") is not False
            or pr.get("head", {}).get("repo", {}).get("full_name") != repo
            or pr.get("base", {}).get("repo", {}).get("full_name") != repo
            or review_requested(pr, comments)):
        return False
    if not 0 < len(files) <= MAX_FILES or pr.get("changed_files") != len(files):
        return False
    if len({f.get("filename") for f in files}) != len(files):
        return False
    total=0
    for f in files:
        if (not document_path(f.get("filename")) or f.get("status") != "modified"
                or f.get("previous_filename") is not None):
            return False
        additions,deletions,changes=(f.get(k) for k in ("additions","deletions","changes"))
        if (any(type(v) is not int or v<0 for v in (additions,deletions,changes))
                or changes!=additions+deletions or changes==0):
            return False
        patch=f.get("patch")
        if not isinstance(patch,str):
            return False
        lines=patch.splitlines()
        # A missing/truncated/binary diff or metadata-only change is never waived.
        if (sum(l.startswith("+") for l in lines)!=additions
                or sum(l.startswith("-") for l in lines)!=deletions):
            return False
        total+=changes
    return total<=MAX_CHANGED_LINES


def _tree_modes(api, repo, sha, paths):
    commit=api(f"repos/{repo}/git/commits/{sha}")
    tree=api(f"repos/{repo}/git/trees/{commit['tree']['sha']}?recursive=1")
    if tree.get("truncated") is not False:
        return {}
    return {v["path"]: (v["type"],v["mode"]) for v in tree["tree"] if v["path"] in paths}


def documentation_waiver(api, pr, comments, repo, number):
    """Check complete exact PR diff and regular, non-executable file modes."""
    try:
        count=pr.get("changed_files")
        if type(count) is not int or not 0<count<=MAX_FILES:
            return False
        if review_requested(pr, comments):
            return False
        pages=api(f"repos/{repo}/pulls/{number}/files?per_page=100","--paginate","--slurp")
        files=[f for page in pages for f in page]
        if not eligible_files(pr,files,comments,repo):
            return False
        paths={f["filename"] for f in files}
        for side in ("base","head"):
            modes=_tree_modes(api,repo,pr[side]["sha"],paths)
            if modes!={p:("blob","100644") for p in paths}:
                return False
        latest=api(f"repos/{repo}/pulls/{number}")
        if (latest.get("state")!="open" or latest.get("draft") is not False
                or any(latest[side]["sha"]!=pr[side]["sha"] for side in ("base","head"))
                or latest.get("changed_files")!=count):
            return False
        latest_pages=api(f"repos/{repo}/issues/{number}/comments?per_page=100","--paginate","--slurp")
        latest_comments=[c for page in latest_pages for c in page]
        return not review_requested(latest,latest_comments)
    except (KeyError,TypeError,ValueError,AttributeError,subprocess.CalledProcessError):
        # API unavailable, incomplete metadata or an unexpected format: never waive.
        return False
