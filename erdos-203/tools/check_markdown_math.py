#!/usr/bin/env python3
"""Check the tracked Markdown math syntax using Pandoc's GFM + MathML renderer.

This is a local compatibility check, not GitHub MathJax itself or a proof checker.
Requires Pandoc 3.x; does not rewrite files or access the network.
"""
import argparse
import concurrent.futures
import json
import re
import shutil
import subprocess
from pathlib import Path

RAW_TEX = re.compile(r"\\[a-zA-Z]+|\$")
# GitHub rejected this macro in its live Markdown renderer. Pandoc and KaTeX
# may accept it, so check the actual math nodes separately. This is an
# observed restriction, not a purported exhaustive GitHub allowlist.
GITHUB_BLOCKED = re.compile(r"\\(operatorname)(?![A-Za-z])")
# Ordinary dollar math is subject to Markdown punctuation escaping before
# reaching GitHub's MathJax. Observed by inspecting public Markdown API
# math-renderer payloads: braces, spacing, underscores and double slash.
GITHUB_ESCAPE_RISK = re.compile(r"\\(?:[{},;!_#|]|\\)")
FENCE = re.compile(r"^\s*(`{3,}|~{3,})(.*?)\s*$")
INLINE = re.compile(
    r"(?P<code>`+)(?P<codetext>.*?)\1|(?P<protected>\$`[^`\n]*`\$)|"
    r"(?P<ordinary>(?<!\\)\$(?![\s$`])(?:\\.|[^$\n])+?(?<!\s)\$)"
)


def ordinary_math_payloads(raw):
    """Find ordinary math delimiters, ignoring code and protected math."""
    fence = None
    block = None
    for line in raw.decode().splitlines():
        match = FENCE.match(line)
        if fence:
            if (match and match[1][0] == fence[0] and len(match[1]) >= len(fence)
                    and not match[2].strip()):
                fence = None
            continue
        if block is not None:
            if line.strip() == "$$":
                yield "\n".join(block)
                block = None
            else:
                block.append(line)
            continue
        if match:
            fence = match[1]
        elif line.strip() == "$$":
            block = []
        else:
            for token in INLINE.finditer(line):
                if token["ordinary"]:
                    yield token["ordinary"][1:-1]



def walk(value):
    if isinstance(value, dict):
        kind = value.get("t")
        if kind in ("Math", "Str"):
            yield value
        elif kind in ("Code", "RawInline", "RawBlock"):
            return
        elif kind in ("Link", "Image"):
            yield from walk(value["c"][1])
        elif kind == "CodeBlock":
            if "math" in value["c"][0][1]:
                yield {"t": "Math", "c": [{"t": "DisplayMath"}, value["c"][1]]}
        else:
            for child in value.values():
                yield from walk(child)
    elif isinstance(value, list):
        for child in value:
            yield from walk(child)


def pandoc(raw, *args):
    return subprocess.run(
        ["pandoc", "-f", "gfm+tex_math_dollars", *args],
        input=raw, capture_output=True, check=True,
    )


def inspect(raw):
    ast = json.loads(pandoc(raw, "-t", "json").stdout)
    nodes = list(walk(ast))
    count = sum(n["t"] == "Math" for n in nodes)
    problems = [
        "unparsed math-like token: " + n["c"][:100]
        for n in nodes if n["t"] == "Str" and RAW_TEX.search(n["c"])
    ]
    for node in nodes:
        if node["t"] == "Math":
            for macro in GITHUB_BLOCKED.finditer(node["c"][1]):
                problems.append("GitHub-incompatible macro: \\" + macro.group(1))
    for payload in ordinary_math_payloads(raw):
        if GITHUB_ESCAPE_RISK.search(payload):
            problems.append("GitHub Markdown escape risk; use protected inline math or a math fence: " + payload[:100])
    rendered = pandoc(raw, "-t", "html", "--mathml")
    actual = len(re.findall(rb"<math(?:\s|>)", rendered.stdout))
    if actual != count:
        problems.append(f"expected {count} MathML elements, got {actual}")
    if rendered.stderr.strip():
        problems.append(rendered.stderr.decode(errors="replace").strip())
    return count, problems


def self_test():
    good = b"Inline $x^2$.\n\n```math\n\\frac{1}{2}\n```\n\n```sh\necho '$literal'\n```\n"
    n, issues = inspect(good)
    if n != 2 or issues:
        raise RuntimeError(f"positive fixture failed: {n}, {issues}")
    for bad in (b"Broken $x^2\n", b"Raw \\(x\\le2\\)\n",
                b"```math\n\\frac{1}\n```\n"):
        _, issues = inspect(bad)
        if not issues:
            raise RuntimeError(f"negative fixture accepted: {bad!r}")
    # The screenshot reported this exact inline macro error even though
    # the original local renderer check passed. Also test display and star.
    for bad in (br"$p\equiv1\pmod{\operatorname{lcm}(2,e)}$",
                b"```math\n\\operatorname{ord}_p(2)\n```\n",
                br"$\operatorname*{cap}(r)$"):
        _, issues = inspect(bad)
        if not any("GitHub-incompatible macro:" in issue for issue in issues):
            raise RuntimeError(f"GitHub restriction fixture accepted: {bad!r}")
    safe = br"$p\equiv1\pmod{\mathrm{lcm}(2,e)}$ and `\operatorname{lcm}`."
    _, issues = inspect(safe)
    if issues:
        raise RuntimeError(f"supported replacement/code fixture failed: {issues}")
    for bad in (br"$\{1,2\}$", br"$a\,b$", br"$a\_b$",
                b"$$\n\\sum_{\\substack{a>0\\\\b>0}}\n$$\n"):
        _, issues = inspect(bad)
        if not any("GitHub Markdown escape risk" in issue for issue in issues):
            raise RuntimeError(f"GitHub escape fixture accepted: {bad!r}")
    for safe in (br"$`\{1,2\}`$", br"$`a\,b`$", br"$`a\_b`$",
                 b"```math\n\\sum_{\\substack{a>0\\\\b>0}}\n```\n",
                 b"```sh\necho '$a\\,b$'\n```\n"):
        _, issues = inspect(safe)
        if issues:
            raise RuntimeError(f"protected math/code fixture failed: {safe!r}: {issues}")
    print("Math rendering fixture tests PASS (7 positive; 10 negative).")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("paths", nargs="*", help="Markdown files; default: all tracked .md files")
    args = parser.parse_args()
    if shutil.which("pandoc") is None:
        parser.error("Pandoc 3.x must be installed")
    if args.self_test:
        self_test()
    root = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
    files = [Path(p).resolve() for p in args.paths] if args.paths else [
        root / p for p in subprocess.check_output(
            ["git", "-C", str(root), "ls-files", "-z", "*.md"], text=True
        ).split("\0") if p
    ]

    def check(path):
        try:
            return path, *inspect(path.read_bytes())
        except (OSError, ValueError, subprocess.CalledProcessError) as exc:
            return path, 0, [str(exc)]

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(check, files))
    errors = [(p, issue) for p, _, issues in results for issue in issues]
    for path, issue in errors:
        print(f"{path.relative_to(root) if path.is_relative_to(root) else path}: {issue}")
    print(f"{len(files)} Markdown files; {sum(n for _, n, _ in results)} math expressions; {len(errors)} issues.")
    return bool(errors)


if __name__ == "__main__":
    raise SystemExit(main())
