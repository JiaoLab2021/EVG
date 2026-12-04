"""Propose EVG releases against the current Bioconda recipe."""

import json
import os
from pathlib import Path
import re
import subprocess
import sys
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from conda.models.version import VersionOrder


RECIPE_DIR = Path("recipes/evg")
UPSTREAM = "bioconda/bioconda-recipes"
OWNER = "duzezhen"
FORK = f"https://github.com/{OWNER}/bioconda-recipes.git"
BASE_VERSION = r"[0-9]+(?:\.[0-9]+)+"
SCHEMA_V1 = re.compile(r"^schema_version[ \t]*:[ \t]*1[ \t]*(?:#.*)?\r?$", re.M)
VERSION = re.compile(r"""^[ \t]*{%\s*set\s+version\s*=\s*(["'])(?P<value>[^"'\n]+)\1\s*%}[ \t]*\r?$""", re.M)
UPSTREAM_VERSION = re.compile(r"""version\s*\|\s*replace\(\s*(["'])_(r?)\1\s*,\s*(["'])-\2\3\s*\)""")
RELEASES = "https://github.com/JiaoLab2021/EVG/releases/download/"
REVIEW_LABEL = "please review & merge"
REVIEW_COMMENT = "@BiocondaBot please add label"


def command(*args):
    """Run a Git or GitHub CLI command and return its output."""
    return subprocess.check_output(args, text=True).strip()


def section(text, name):
    """Find a top-level recipe section without evaluating Jinja in the recipe."""
    return re.search(rf"^{name}[ \t]*:[ \t]*(?:#[^\n]*)?\r?\n(?P<body>(?:(?:[ \t]+[^\n]*|#[^\n]*)?\r?\n)*)",
                     text + "\n", re.M)


def field(text, name, key, pattern=r".+?", optional=False):
    """Locate a direct scalar field while preserving quoting, comments and spacing."""
    block = section(text, name)
    if block:
        indent = re.search(r"^([ ]+)[^\s#]", block["body"], re.M)
        if indent:
            match = list(re.finditer(rf"""^{indent[1]}{key}[ \t]*:[ \t]*(["']?)(?P<value>{pattern})\1[ \t]*(?:\#.*)?\r?$""",
                                     block["body"], re.M))
            if len(match) > 1:
                raise ValueError(f"Ambiguous {name}.{key} in the EVG recipe")
            if match:
                return tuple(block.start("body") + i for i in match[0].span("value"))
    if optional:
        return None
    raise ValueError(f"Expected one {name}.{key} field in the EVG recipe")


def version_fields(text):
    """Find the declarations that supply the package version in either recipe format."""
    spans = [m.span("value") for m in VERSION.finditer(text)]
    context = field(text, "context", "version", optional=True)
    if context:
        spans.append(context)
    if len(spans) > 1:
        raise ValueError("Ambiguous EVG version declarations")
    package = field(text, "package", "version")
    if not re.fullmatch(r"\$?{{\s*version\s*}}", text[slice(*package)]):
        spans.append(package)
    values = {text[slice(*span)] for span in spans}
    if len(values) != 1:
        raise ValueError("Expected one consistent package version in the EVG recipe")
    value = values.pop()
    if not re.fullmatch(rf"{BASE_VERSION}(?:_r[0-9]+)?", value):
        raise ValueError(f"Unsupported EVG package version: {value}")
    return value, spans


def release_source(text, current, tag):
    """Update a known EVG release URL and preserve the recipe's URL templates."""
    url_span = field(text, "source", "url")
    url = text[slice(*url_span)]
    if not url.startswith(RELEASES):
        return url_span, None
    segments = url[len(RELEASES):].split("/")
    if len(segments) != 2:
        return url_span, None
    tag_field, file_field = segments
    expr = re.search(r"^[ \t]*{%\s*set\s+upstream_version\s*=\s*(.*?)\s*%}[ \t]*\r?$", text, re.M)
    upstream = expr[1] if expr else ""
    context = field(text, "context", "upstream_version", optional=True)
    if context:
        match = re.fullmatch(r"\$\{\{\s*(.*?)\s*}}", text[slice(*context)])
        upstream = match[1] if match else ""

    def render(template, version):
        raw = version.replace("_r", "-r")
        values = {"name": "evg", "version": version}
        if UPSTREAM_VERSION.fullmatch(upstream):
            values["upstream_version"] = raw
        def replace(match):
            """Substitute the version expressions supported by the EVG recipe."""
            expression = match[1].strip()
            return raw if UPSTREAM_VERSION.fullmatch(expression) else values.get(expression, match[0])

        return re.sub(r"\$?{{(.*?)}}", replace, template)

    old_raw = current.replace("_r", "-r")
    old_tag = render(tag_field, current)
    if old_tag not in (old_raw, "v" + old_raw):
        return url_span, None
    raw = tag.removeprefix("v")
    version = raw.replace("-r", "_r")
    old_file = render(file_field, current)
    if old_file not in (f"EVG-v{old_raw}-src.tar.gz", f"EVG-{current}-src.tar.gz"):
        return url_span, None
    if current == version and old_tag != tag:
        raise ValueError(f"Recipe uses a different release tag ({old_tag}) for {version}")

    future_tag = tag
    if "{{" in tag_field:
        template = ("v" if tag.startswith("v") else "") + tag_field.removeprefix("v")
        if render(template, version) == tag:
            future_tag = template
    filename = f"EVG-v{raw}-src.tar.gz"
    future_file = file_field if render(file_field, version) == filename else filename
    return url_span, RELEASES + future_tag + "/" + future_file


def recipe_update(text, tag, digest):
    """Update the recipe to the canonical source archive verified by the release job."""
    version = tag.removeprefix("v").replace("-r", "_r")
    current, version_spans = version_fields(text)
    candidate, installed = VersionOrder(version), VersionOrder(current)
    if candidate < installed:
        if version.startswith(current + "_r"):
            raise ValueError(f"Conda sorts {version} below {current}. Use a higher base version for the revision.")
        print(f"Bioconda already carries a newer version ({current}).")
        return None

    url_span, source = release_source(text, current, tag)
    if source is None:
        raise ValueError("Recipe source does not select a verified EVG release archive")
    checksum = field(text, "source", "sha256", r"[0-9a-fA-F]{64}")
    if candidate == installed:
        if version != current or text[slice(*checksum)].lower() != digest:
            raise ValueError(f"Release {tag} conflicts with Bioconda version {current} or its SHA256")
        if text[slice(*url_span)] != source:
            # Migrate the retired filename without changing the version or build number.
            return text[:url_span[0]] + source + text[url_span[1]:]
        print(f"Bioconda already carries {tag} with the same SHA256.")
        return None

    edits = [(span, version) for span in version_spans]
    edits.extend([(url_span, source), (checksum, digest)])
    number = field(text, "build", "number", optional=True)
    if number:
        if not text[slice(*number)].isdigit():
            raise ValueError("Expected a numeric build.number in the EVG recipe")
        edits.append((number, "0"))
    for (left, right), replacement in sorted(edits, reverse=True):
        text = text[:left] + replacement + text[right:]
    return text


def public_api(path, raw=False):
    """Read public GitHub metadata before requiring credentials for a fork push."""
    url = f"https://api.github.com/{path}"
    headers = {"User-Agent": "EVG-release",
               "Accept": "application/vnd.github.raw+json" if raw else "application/vnd.github+json"}
    token = os.environ.get("GITHUB_TOKEN") or os.environ.get("GH_TOKEN")
    if token:
        headers["Authorization"] = "Bearer " + token
    with urlopen(Request(url, headers=headers), timeout=30) as response:
        return response.read().decode() if raw else json.load(response)


def request_reviews():
    """Request Bioconda review once the upstream checks pass on an EVG update."""
    pulls = json.loads(command("gh", "pr", "list", "--repo", UPSTREAM, "--base", "master",
                               "--author", OWNER, "--state", "open", "--limit", "1000",
                               "--json", "number,headRefName"))
    for pull in pulls:
        if re.fullmatch(rf"update-evg-{BASE_VERSION}(?:_r[0-9]+)?", pull["headRefName"]):
            request_review(pull["number"], pull["headRefName"])


def request_review(number, branch):
    """Check the current PR head, CI results and previous requests before commenting."""
    api = f"repos/{UPSTREAM}"
    endpoint = f"{api}/pulls/{number}"

    def eligible(pr):
        return (pr["state"] == "open" and not pr["draft"] and pr["base"]["ref"] == "master"
                and pr["user"]["login"] == OWNER and pr["head"]["ref"] == branch
                and (pr["head"]["repo"] or {}).get("full_name") == f"{OWNER}/bioconda-recipes"
                and not any(label["name"] == REVIEW_LABEL for label in pr["labels"]))

    pr = public_api(endpoint)
    if not eligible(pr):
        return
    tip = pr["head"]["sha"]
    # Check runs are attached to the fork head SHA in the upstream repository.
    checks = public_api(f"{api}/commits/{tip}/check-runs?per_page=100")
    if len(checks["check_runs"]) != checks["total_count"]:
        return
    if any(run["status"] != "completed" or run["conclusion"] not in ("success", "neutral", "skipped")
           for run in checks["check_runs"]):
        return
    statuses = public_api(f"{api}/commits/{tip}/status")
    if statuses["total_count"] and statuses["state"] != "success":
        return

    # A new head can report a passing check before the required jobs have registered.
    base = public_api(f"{api}/branches/master")
    required = base["protection"]["required_status_checks"]["checks"]
    passed = {(r["name"], r["app"]["id"]) for r in checks["check_runs"] if r["conclusion"] == "success"}
    names = {name for name, _ in passed} | {s["context"] for s in statuses["statuses"] if s["state"] == "success"}
    if not required:
        return
    for check in required:
        name, app = check["context"], check.get("app_id")
        if name not in names or (app not in (None, -1) and (name, app) not in passed):
            return

    # A maintainer may add tests or a patch to the recipe during review.
    files = public_api(f"{endpoint}/files?per_page=100")
    if len(files) != pr["changed_files"] or not files:
        return
    if any(not path.startswith("recipes/evg/") for item in files
           for path in (item["filename"], item.get("previous_filename", item["filename"]))):
        return
    pages = json.loads(command("gh", "api", "--paginate", "--slurp", f"{api}/issues/{number}/comments?per_page=100"))
    if any(c["user"]["login"] == OWNER and c["body"].strip().lower() == REVIEW_COMMENT.lower()
           for page in pages for c in page):
        return
    if command("gh", "api", "user", "--jq", ".login").lower() != OWNER:
        raise SystemExit(f"BIOCONDA_PR_TOKEN must belong to {OWNER}.")
    latest = public_api(endpoint)
    if eligible(latest) and latest["head"]["sha"] == tip:
        command("gh", "pr", "comment", str(number), "--repo", UPSTREAM, "--body", REVIEW_COMMENT)
        print(f"Requested Bioconda review for {latest['html_url']}")


def main():
    """Open one version update PR against the current upstream recipe."""
    tag = os.environ["RELEASE_TAG"]
    digest = os.environ["SOURCE_SHA256"]
    if not re.fullmatch(rf"v?{BASE_VERSION}(?:-r[0-9]+)?", tag) or not re.fullmatch(r"[0-9a-f]{64}", digest):
        raise ValueError("Expected an EVG release tag and its verified SHA256")
    paths = [RECIPE_DIR / name for name in ("meta.yaml", "recipe.yaml") if (RECIPE_DIR / name).is_file()]
    if len(paths) > 1:
        raise ValueError(f"Both meta.yaml and recipe.yaml exist under {RECIPE_DIR}; cannot select an update target.")
    if not paths:
        print("::notice::Submit the first EVG recipe from build/handoff/bioconda to Bioconda.")
        return

    recipe = paths[0]
    original = recipe.read_bytes().decode()
    if recipe.name == "recipe.yaml" and not SCHEMA_V1.search(original):
        raise ValueError("Expected schema_version: 1 in recipe.yaml")
    updated = recipe_update(original, tag, digest)
    if updated is None:
        return
    version = tag.removeprefix("v").replace("-r", "_r")
    branch = f"update-evg-{version}"
    head = f"{OWNER}:{branch}"
    api = f"repos/{UPSTREAM}/pulls?"
    pulls = public_api(api + urlencode({"base": "master", "head": head, "state": "all"}))
    if pulls:
        pr = next((p for p in pulls if p["state"] == "open"), pulls[0])
        if pr["state"] == "open":
            tip = pr["head"]["sha"]
            proposed = public_api(f"repos/{OWNER}/bioconda-recipes/contents/{recipe}?ref={tip}", raw=True)
            proposed = proposed.replace("\r\n", "\n")
            proposed_version, _ = version_fields(proposed)
            checksum = field(proposed, "source", "sha256", r"[0-9a-fA-F]{64}")
            url_span, source = release_source(proposed, proposed_version, tag)
            if proposed_version != version or source != proposed[slice(*url_span)] or proposed[slice(*checksum)].lower() != digest:
                raise ValueError(f"Existing PR {pr['html_url']} has a different release source or SHA256.")
        print(f"Existing PR for {tag} ({pr['state']}): {pr['html_url']}")
        return
    pending = public_api(api + urlencode({"base": "master", "head": "bioconda:bump/evg", "state": "open"}))
    if pending:
        print(f"::warning::An official EVG update PR is open. Retry after review: {pending[0]['html_url']}")
        return
    if not os.environ.get("GH_TOKEN"):
        raise SystemExit("Set the BIOCONDA_PR_TOKEN Actions secret to propose updates from the EVG repository.")
    if command("gh", "api", "user", "--jq", ".login").lower() != OWNER:
        raise SystemExit(f"BIOCONDA_PR_TOKEN must belong to {OWNER}.")

    command("gh", "auth", "setup-git", "--hostname", "github.com")
    ref = f"refs/heads/{branch}"
    if command("git", "ls-remote", "--heads", FORK, ref):
        # Resume a previous push only if the entire proposed change is the expected recipe update.
        command("git", "fetch", "--no-tags", FORK, ref)
        tip = command("git", "rev-parse", "FETCH_HEAD")
        changes = command("gh", "api", f"repos/{UPSTREAM}/compare/master...{tip}", "--jq",
                          '.files[] | .status + " " + .filename')
        previous = subprocess.check_output(["git", "show", f"FETCH_HEAD:{recipe}"]).decode()
        mode = command("git", "ls-tree", tip, "--", str(recipe)).split()[0]
        base_mode = command("git", "ls-tree", "HEAD", "--", str(recipe)).split()[0]
        if changes != f"modified {recipe}" or previous != updated or mode != base_mode:
            raise ValueError(f"The existing fork branch {branch} has different changes.")
    else:
        recipe.write_bytes(updated.encode())
        command("git", "config", "user.name", "Zezhen Du")
        command("git", "config", "user.email", "dzz0539@163.com")
        command("git", "add", "--", str(recipe))
        command("git", "commit", "-m", f"Update evg to {version}")
        push = ["git", "push", FORK, f"HEAD:{ref}"]
        result = subprocess.run(push, stderr=subprocess.PIPE, text=True, env={**os.environ, "LC_ALL": "C"})
        if result.returncode:
            if "shallow update not allowed" not in result.stderr or command("git", "rev-parse", "--is-shallow-repository") != "true":
                raise SystemExit(result.stderr)
            # A fork may still lack the base commit of the runner's shallow checkout.
            command("git", "fetch", "--unshallow", "--filter=blob:none", "origin", "master")
            command(*push)

    body = f"Update EVG to [{tag}](https://github.com/JiaoLab2021/EVG/releases/tag/{tag}).\n\nSource SHA256: `{digest}`.\n"
    subprocess.run(["gh", "pr", "create", "--repo", UPSTREAM, "--base", "master", "--head", head,
                    "--title", f"Update evg to {version}", "--body-file", "-"], input=body, text=True, check=True)


if __name__ == "__main__":
    if sys.argv[1:] == ["--request-review"]:
        request_reviews()
    elif not sys.argv[1:]:
        main()
    else:
        raise SystemExit("Usage: update_bioconda.py [--request-review]")
