#!/usr/bin/env python3
"""Admit existing source controls only from identical original workflow sources."""
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import urllib.request

run_id = os.environ["ORIGINAL_RUN_ID"]
if not re.fullmatch(r"[1-9][0-9]*", run_id):
    raise ValueError("Require an explicit numeric original workflow run ID")
repository = os.environ["GITHUB_REPOSITORY"]
headers = {"Authorization": "Bearer " + os.environ["GITHUB_TOKEN"],
           "Accept": "application/vnd.github+json", "User-Agent": "OmicsMatic-source-control-admission"}


def api(path):
    request = urllib.request.Request("https://api.github.com/repos/" + repository + "/" + path, headers=headers)
    with urllib.request.urlopen(request, timeout=40) as response:
        return json.load(response)


run = api("actions/runs/" + run_id)
if run["event"] != "workflow_dispatch" or run["path"] != ".github/workflows/bismark-validation.yml":
    raise ValueError("Source controls require the declared manual original Bismark workflow")
jobs = api("actions/runs/" + run_id + "/jobs?per_page=100")["jobs"]
source = [job for job in jobs if job["name"].startswith("original-controls (")]
if len(source) != 5 or any(job["conclusion"] != "success" for job in source):
    raise ValueError("All five original source profiles must have completed successfully")
paths = ["src/main/resources/org/jlinalg/omics/bismark/PROFILES.json",
         "src/main/resources/org/jlinalg/omics/bismark/prepare_runtime.py",
         "tools/literature/bismark_original_controls.py",
         "tools/literature/bismark_build_prerequisites.py"]
identities = {}
for path in paths:
    original = api("contents/" + path + "?ref=" + run["head_sha"])
    local = subprocess.check_output(["git", "hash-object", path], text=True).strip()
    if original["sha"] != local:
        raise ValueError("Original producer source differs from current source: " + path)
    identities[path] = local
out = Path(os.environ["RUNNER_TEMP"]) / "SOURCE-RUN-PROVENANCE.json"
out.write_text(json.dumps({"original_run_id": int(run_id), "original_head_sha": run["head_sha"],
    "source_jobs": [{"id": job["id"], "name": job["name"], "conclusion": job["conclusion"]} for job in source],
    "identical_producer_git_blobs": identities, "no_source_analysis_repeated": True}, indent=2) + "\n")
print("Admitted all five original profiles from identical pinned producer sources: " + run_id)
