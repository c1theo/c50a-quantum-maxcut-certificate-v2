#!/usr/bin/env python3
"""Static AST and text-hygiene auditor for the C_50a verification suite.

Checks:
  1. Zero floating-point literals, zero float/round/complex calls, zero ast.Div
     ('/') operators, zero assert statements in both verify_c50a_v1.py and
     verify_c50a_v2.py.
  2. Strict stdlib import allowlists (V1: argparse, fractions, hashlib, json, sys;
     V2: argparse, hashlib, json, sys -- explicitly banning fractions in V2).
  3. Zero shared top-level non-main function definitions between V1 and V2.
  4. Generic text hygiene across all repository text files: zero CR bytes,
     zero em/en dashes, zero local filesystem path prefixes.
"""

import ast
import os
import sys


REPO_DIR = os.path.dirname(os.path.abspath(__file__))
V1_FILE = "verify_c50a_v1.py"
V2_FILE = "verify_c50a_v2.py"

ALLOWED_IMPORTS = {
    V1_FILE: {"argparse", "fractions", "hashlib", "json", "sys"},
    V2_FILE: {"argparse", "hashlib", "json", "sys"},
}
BANNED_CALLS = {"float", "round", "complex", "eval", "exec", "compile", "__import__"}
LOCAL_PATH_PREFIXES = ("file:///", "/home/", "/Users/", ":\\Users\\")
TEXT_EXTS = {".py", ".md", ".txt", ".json", ".cff", ""}


def audit_verifier_ast(filename):
    path = os.path.join(REPO_DIR, filename)
    with open(path, "r", encoding="utf-8") as f:
        src = f.read()
    tree = ast.parse(src, filename=filename)

    floats = 0
    divs = 0
    asserts = 0
    banned_imports = []
    banned_calls = []
    top_defs = set()

    for node in tree.body:
        if isinstance(node, ast.FunctionDef):
            top_defs.add(node.name)

    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
            floats += 1
        elif isinstance(node, ast.Div):
            divs += 1
        elif isinstance(node, ast.Assert):
            asserts += 1
        elif isinstance(node, ast.Import):
            for alias in node.names:
                mod = alias.name.split(".")[0]
                if mod not in ALLOWED_IMPORTS[filename]:
                    banned_imports.append(mod)
        elif isinstance(node, ast.ImportFrom):
            mod = (node.module or "").split(".")[0]
            if mod not in ALLOWED_IMPORTS[filename]:
                banned_imports.append(mod)
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id in BANNED_CALLS:
                banned_calls.append(node.func.id)
            elif isinstance(node.func, ast.Attribute) and node.func.attr in BANNED_CALLS:
                banned_calls.append(node.func.attr)

    return {
        "floats": floats,
        "divs": divs,
        "asserts": asserts,
        "banned_imports": banned_imports,
        "banned_calls": banned_calls,
        "top_defs": top_defs,
    }


def audit_repo_hygiene():
    cr_count = 0
    em_count = 0
    en_count = 0
    path_hits = []
    for fn in sorted(os.listdir(REPO_DIR)):
        if fn.startswith(".") or fn == "__pycache__":
            continue
        full = os.path.join(REPO_DIR, fn)
        if not os.path.isfile(full):
            continue
        _, ext = os.path.splitext(fn)
        if ext.lower() not in TEXT_EXTS:
            continue
        with open(full, "rb") as f:
            raw = f.read()
        cr_count += raw.count(b"\r")
        txt = raw.decode("utf-8")
        em_count += txt.count("\u2014")
        en_count += txt.count("\u2013")
        if fn != os.path.basename(__file__):
            for pref in LOCAL_PATH_PREFIXES:
                if pref in txt:
                    path_hits.append((fn, pref))
    return cr_count, em_count, en_count, path_hits


def main():
    r1 = audit_verifier_ast(V1_FILE)
    r2 = audit_verifier_ast(V2_FILE)
    shared = (r1["top_defs"] & r2["top_defs"]) - {"main"}
    cr, em, en, path_hits = audit_repo_hygiene()

    errors = []
    for name, r in ((V1_FILE, r1), (V2_FILE, r2)):
        if r["floats"]:
            errors.append(name + ": float/complex literals=" + str(r["floats"]))
        if r["divs"]:
            errors.append(name + ": ast.Div=" + str(r["divs"]))
        if r["asserts"]:
            errors.append(name + ": assert=" + str(r["asserts"]))
        if r["banned_imports"]:
            errors.append(name + ": banned_imports=" + repr(r["banned_imports"]))
        if r["banned_calls"]:
            errors.append(name + ": banned_calls=" + repr(r["banned_calls"]))
    if shared:
        errors.append("shared non-main defs=" + repr(sorted(shared)))
    if cr:
        errors.append("CR bytes=" + str(cr))
    if em:
        errors.append("em dashes=" + str(em))
    if en:
        errors.append("en dashes=" + str(en))
    if path_hits:
        errors.append("local path hits=" + repr(path_hits))

    if errors:
        print("AST AUDIT FAIL | " + " ; ".join(errors))
        sys.exit(1)

    print(
        "AST AUDIT PASS | V1_defs="
        + str(len(r1["top_defs"]))
        + " V2_defs="
        + str(len(r2["top_defs"]))
        + " shared_non_main=0 | floats=0 ast_Div=0 assert=0 banned_imports=0 banned_calls=0 CR=0 em=0 en=0 path_hits=0"
    )


if __name__ == "__main__":
    main()
