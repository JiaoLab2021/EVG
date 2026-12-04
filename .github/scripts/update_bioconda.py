"""Propose an EVG release when the Bioconda recipe delegates updates to EVG."""

import json
import os
from pathlib import Path
import re
import subprocess
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from conda.models.version import VersionOrder
from ruamel.yaml import YAML


RECIPE_DIR = Path("recipes/evg")
UPSTREAM = "bioconda/bioconda-recipes"
OWNER = "duzezhen"
FORK = f"https://github.com/{OWNER}/bioconda-recipes.git"
BASE_VERSION = r"[0-9]+(?:\.[0-9]+)+"
SCHEMA_V1 = re.compile(r"^schema_version[ \t]*:[ \t]*1[ \t]*(?:#.*)?\r?$", re.M)
VERSION = re.compile(r"""^[ \t]*{%\s*set\s+version\s*=\s*(["'])(?P<value>[^"'\n]+)\1\s*%}[ \t]*\r?$""", re.M)
UPSTREAM_VERSION = re.compile(r"""version\s*\|\s*replace\(\s*(["'])_(r?)\1\s*,\s*(["'])-\2\3\s*\)""")
RELEASES = "https://github.com/JiaoLab2021/EVG/releases/download/"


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
    if old_file == f"EVG-v{old_raw}-src.tar.gz":
        filename = f"EVG-v{raw}-src.tar.gz"
    elif old_file == f"EVG-{current}-src.tar.gz":
        filename = f"EVG-{version}-src.tar.gz"
    else:
        return url_span, None

    future_tag = tag
    if "{{" in tag_field:
        future_tag = ("v" if tag.startswith("v") else "") + tag_field.removeprefix("v")
    future_file = filename if "{{" not in file_field else file_field
    if render(future_tag, version) != tag or render(future_file, version) != filename:
        return url_span, None
    return url_span, RELEASES + future_tag + "/" + future_file


def recipe_update(text, tag, digest):
    """Build a recipe change, or explain who handles this release."""
    version = tag.removeprefix("v").replace("-r", "_r")
    current, version_spans = version_fields(text)
    candidate, installed = VersionOrder(version), VersionOrder(current)
    if candidate < installed:
        if version.startswith(current + "_r"):
            raise ValueError(f"Conda sorts {version} below {current}. Use a higher base version for the revision.")
        print(f"Bioconda already carries a newer version ({current}).")
        return None

    extra = section(text, "extra")
    config = YAML(typ="safe").load(extra[0])["extra"] if extra else {}
    autobump = (config or {}).get("autobump") or {}
    delegated = autobump.get("enable") is False
    if not delegated and candidate != installed:
        if SCHEMA_V1.search(text):
            raise ValueError("The verified Bioconda updater scans meta.yaml. Set extra.autobump.enable: false "
                             "for EVG to propose updates to recipe.yaml.")
        if "-r" in tag and not (autobump.get("override") or {}).get("link"):
            raise ValueError("Bioconda skips release versions containing '-'. Configure extra.autobump.override.link "
                             "for the underscore-named source, or set extra.autobump.enable: false for EVG updates.")
        url_span, source = release_source(text, current, tag)
        url = text[slice(*url_span)]
        if source and source != url and "{{" in url:
            raise ValueError("The recipe URL template needs to change for this release tag. "
                             "Update it or set extra.autobump.enable: false for EVG updates.")
        print("Bioconda autobump handles updates for this recipe.")
        return None

    url_span, source = release_source(text, current, tag)
    if source is None:
        if not delegated:
            print("Bioconda autobump handles this recipe and its source checksum.")
            return None
        raise ValueError("Recipe source does not select a verified EVG release archive")
    checksum = field(text, "source", "sha256", r"[0-9a-fA-F]{64}")
    if candidate == installed:
        if version != current or text[slice(*url_span)] != source or text[slice(*checksum)].lower() != digest:
            raise ValueError(f"Release {tag} conflicts with Bioconda version {current} or its SHA256")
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
    if os.environ.get("GITHUB_TOKEN"):
        headers["Authorization"] = "Bearer " + os.environ["GITHUB_TOKEN"]
    with urlopen(Request(url, headers=headers), timeout=30) as response:
        return response.read().decode() if raw else json.load(response)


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
    main()
