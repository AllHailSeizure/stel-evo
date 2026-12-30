import copy
import importlib.util
from pathlib import Path

SPEC=importlib.util.spec_from_file_location("review_policy",Path(__file__).parents[1]/"scripts"/"review_policy.py")
policy=importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(policy)

REPO="owner/project"
PR={"state":"open","draft":False,"changed_files":1,"labels":[],
    "head":{"repo":{"full_name":REPO},"sha":"h"},"base":{"repo":{"full_name":REPO},"sha":"b"}}
FILE={"filename":"README.md","status":"modified","additions":1,"deletions":1,"changes":2,
      "patch":"@@ -1 +1 @@\n-old\n+new"}


def test_small_prose_only_diff_waives():
    assert policy.eligible_files(PR,[FILE],[],REPO)
    other={**FILE,"filename":"docs/usage.md"}
    assert policy.eligible_files(PR,[other],[],REPO)


def test_code_config_governance_release_and_science_paths_not_waived():
    for path in ("AGENTS.md","CONTRIBUTING.md","src/model.py","tests/test_solver.py",
                 ".github/workflows/ci.yml","pyproject.toml","LICENSE.md","CHANGELOG.md",
                 "reports/stellar.md","docs/verification/notes.md","docs/release.md",
                 "docs/../README.md","docs/AGENTS.md","docs/security.md"):
        assert not policy.eligible_files(PR,[{**FILE,"filename":path}],[],REPO), path
    assert not policy.eligible_files({**PR,"changed_files":2},[FILE,{**FILE,"filename":"src/x.py"}],[],REPO)


def test_incomplete_binary_or_renamed_diff_and_fork_fail_closed():
    for f in ({**FILE,"patch":None},{**FILE,"patch":"+new"},{**FILE,"status":"renamed"},
              {**FILE,"status":"added"},{**FILE,"status":"removed"},{**FILE,"changes":201}):
        assert not policy.eligible_files(PR,[f],[],REPO)
    assert not policy.eligible_files({**PR,"changed_files":2},[FILE],[],REPO)
    fork=copy.deepcopy(PR);fork["head"]["repo"]["full_name"]="external/project"
    assert not policy.eligible_files(fork,[FILE],[],REPO)
    assert not policy.eligible_files(PR,[FILE],[{"body":"@codex review"}],REPO)
    assert not policy.eligible_files({**PR,"labels":[{"name":"review"}]},[FILE],[],REPO)


def test_explicit_review_findings_are_not_waived():
    c={"user":{"login":policy.BOT,"type":"Bot"},
       "body":'<!-- codex-pull-request-review-summary -->\n<!-- codex-review-state:v1 {"code_review":{"has_unresolved_findings":true}} -->'}
    assert not policy.eligible_files(PR,[FILE],[c],REPO)
    for status in ("running","completed"):
        pending={"user":{"login":policy.BOT,"type":"Bot"},
                 "body":'<!-- codex-pull-request-review-summary --> '+
                        '{"code_review":{"status":"'+status+'","has_unresolved_findings":false}}'}
        assert not policy.eligible_files(PR,[FILE],[pending],REPO)


def test_exact_tree_modes_and_second_read():
    def mock(mode="100644",moved=False):
        def api(path,*args):
            if "/files?" in path:return [[FILE]]
            if "/git/commits/" in path:return {"tree":{"sha":"tree"}}
            if "/git/trees/" in path:return {"truncated":False,"tree":[{"path":"README.md","type":"blob","mode":mode}]}
            if "/issues/" in path:return [[]]
            if "/pulls/" in path:
                result=copy.deepcopy(PR)
                if moved:result["head"]["sha"]="different"
                return result
            raise AssertionError(path)
        return api
    assert policy.documentation_waiver(mock(),PR,[],REPO,1)
    assert not policy.documentation_waiver(mock(mode="120000"),PR,[],REPO,1)
    assert not policy.documentation_waiver(mock(moved=True),PR,[],REPO,1)
