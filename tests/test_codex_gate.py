"""Regression cases for the review gate, with synthetic API data."""
import json

import codex_gate as gate


def summary(head, unresolved=False, status="completed", actor=gate.BOT, user_type="Bot"):
    state = {"code_review": {"commit_sha": head, "status": status, "has_unresolved_findings": unresolved}}
    return {
        "user": {"login": actor, "type": user_type},
        "body": "<!-- codex-pull-request-review-summary -->\n<!-- codex-review-state:v1 " + json.dumps(state) + " -->",
        "updated_at": "2026-12-26T00:00:00Z",
        "id": 1,
    }


def test_review_gate_requires_completed_current_head_and_no_unresolved():
    assert gate.cleared([summary("new")], "new")
    assert not gate.cleared([summary("old")], "new")
    assert not gate.cleared([summary("new", unresolved=True)], "new")
    assert not gate.cleared([summary("new", status="pending")], "new")
    assert not gate.cleared([summary("new", actor="contributor", user_type="User")], "new")
    assert not gate.cleared([], "new")


def test_latest_summary_invalidates_previous_green_light():
    later = summary("new", unresolved=True)
    later["id"] = 2
    assert not gate.cleared([summary("new"), later], "new")
