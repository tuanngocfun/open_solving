"""Benign mock of stale files in temporary location, no compilation."""
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from runpy import run_path

if len(sys.argv) != 3:
    raise SystemExit("usage: check_resolver_precedence.py PACKAGE_ROOT REPO_ROOT")
pkg,repo=map(Path,sys.argv[1:])
m=run_path(str(pkg/"04_issue3_and_strict_50m_census/w76_t09_census_and_parser_neg.py"))
fn=m["resolve_cpp_src"]
with TemporaryDirectory() as t:
    stale=Path(t)/"stale_example.cpp"
    stale.write_text("// synthetic stale source for path test, not executed\n")
    fn.__globals__["DEFAULT_CPP"]=stale
    fn.__globals__["FALLBACK_CPP"]=Path(t)/"missing.cpp"
    if fn(repo) != stale:
        raise ValueError("Unexpected resolver behavior")
    print("CONFIRMED: stale temp candidate takes precedence over pinned copy; binding gap")
