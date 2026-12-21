#!/usr/bin/env python3
"""E035 Linux-portability lint of every C++ file shipped in the OBTM <= 52 release bundle (standard library only).

    python3 -I scripts/e035_portability_lint.py [--root DIR] [OUT_JSON]
    python3 -I scripts/e035_portability_lint.py --selftest

Shipped set (computed the same way as scripts/e033_build_release.py, but read off the Makefile itself so that the
script also runs inside the release bundle): every src/... .cpp/.hpp named in the release Makefile, plus the transitive
closure of their quoted #includes; an include of a generated build/....inc prefix is replaced by the source the
Makefile cuts it from (rule "build/x.inc: src/y.cpp"); includes not found next to the including file are resolved in
the r54 directory R54P1 of the Makefile (third_party, scanned but never edited).
Layout: --root DIR (default: the parent of this script's directory) is the research repository if
DIR/release/obtm52/Makefile exists (Makefile = that file, sources under DIR), otherwise a release bundle if
DIR/Makefile exists (Makefile at the bundle root).

Each file is scanned after removing comments (line numbers kept) for the macOS-only tokens TOKENS below.  An
occurrence is GUARDED iff it lies in a branch of a preprocessor conditional that implies __APPLE__: the true branch of
#ifdef __APPLE__ / #if defined(__APPLE__) / #if __APPLE__ / #if defined(__APPLE__) && ... / #elif defined(__APPLE__),
or the #else branch of #ifndef __APPLE__ / #if !defined(__APPLE__).  Nesting of #if / #ifdef / #ifndef / #elif /
#else / #endif is tracked; the #else branch of an __APPLE__ test is NOT guarded.  Exit status 1 iff some occurrence is
unguarded (or a source cannot be resolved), else 0.  The JSON lists the files scanned and every occurrence.
"""
import json
import os
import re
import sys

TOKENS = ["<mach/mach.h>", "<sys/qos.h>", "<sys/mount.h>", "F_NOCACHE", "pthread_set_qos_class_self_np",
          "mach_task_basic_info", "task_info(", "mach_task_self", "QOS_CLASS_", "f_mntonname", "struct statfs"]
APPLE = r"(?:defined\s*\(\s*__APPLE__\s*\)|defined\s+__APPLE__|__APPLE__)"


def strip_comments(text):
    """Remove // and /* */ comments, keeping newlines (and string / char literals) so line numbers stay exact."""
    out, i, n = [], 0, len(text)
    while i < n:
        c = text[i]
        if c == "/" and i + 1 < n and text[i + 1] == "/":
            j = text.find("\n", i)
            i = n if j < 0 else j
        elif c == "/" and i + 1 < n and text[i + 1] == "*":
            j = text.find("*/", i + 2)
            j = n if j < 0 else j + 2
            out.append("\n" * text.count("\n", i, j))
            i = j
        elif c in "\"'":
            j = i + 1
            while j < n and text[j] != c and text[j] != "\n":
                j += 2 if text[j] == "\\" else 1
            out.append(text[i:j + 1])
            i = j + 1
        else:
            out.append(c)
            i += 1
    return "".join(out)


def cond_kind(cond):
    """+1 if the condition implies __APPLE__, -1 if it implies NOT __APPLE__, 0 otherwise."""
    c = re.sub(r"\s+", " ", cond.strip())
    if re.fullmatch(r"\(?\s*" + APPLE + r"\s*\)?(\s*&&.*)?", c) or re.fullmatch(r".*&&\s*" + APPLE + r"\s*", c):
        return 1
    if re.fullmatch(r"!\s*\(?\s*" + APPLE + r"\s*\)?", c):
        return -1
    return 0


def scan_text(text):
    """[(line, token, guarded, source line)] for every token occurrence in text."""
    lines = strip_comments(text).split("\n")
    raw = text.split("\n")
    stack = []  # per open conditional: [kind of the current branch condition (+1 apple, -1 not apple, 0 other), any_apple_branch_seen]
    hits = []
    k = 0
    while k < len(lines):
        line = lines[k]
        m = re.match(r"\s*#\s*(ifdef|ifndef|if|elif|else|endif)\b(.*)", line)
        if m:
            d, rest = m.group(1), m.group(2)
            while rest.rstrip().endswith("\\") and k + 1 < len(lines):  # continued directive
                k += 1
                rest = rest.rstrip()[:-1] + " " + lines[k]
            if d == "ifdef":
                stack.append([1 if rest.strip() == "__APPLE__" else 0])
            elif d == "ifndef":
                stack.append([-1 if rest.strip() == "__APPLE__" else 0])
            elif d == "if":
                stack.append([cond_kind(rest)])
            elif d == "elif":
                if stack:
                    stack[-1][0] = cond_kind(rest)
            elif d == "else":
                if stack:
                    # the #else of a negative test (#ifndef __APPLE__) is the apple branch; of a positive one it is not
                    stack[-1][0] = 1 if stack[-1][0] == -1 else 0
            elif d == "endif":
                if stack:
                    stack.pop()
            k += 1
            continue
        guarded = any(f[0] == 1 for f in stack)
        for t in TOKENS:
            if t in line:
                hits.append((k + 1, t, guarded, raw[k].strip()[:160] if k < len(raw) else ""))
        k += 1
    return hits


def layout(root):
    if os.path.exists(os.path.join(root, "release/obtm52/Makefile")):
        return "repository", os.path.join(root, "release/obtm52/Makefile")
    if os.path.exists(os.path.join(root, "Makefile")):
        return "bundle", os.path.join(root, "Makefile")
    raise SystemExit(f"no release Makefile under {root}")


def shipped(root, mk_path):
    mk = open(mk_path).read()
    m = re.search(r"^R54P1\s*=\s*(\S+)", mk, re.M)
    r54p1 = m.group(1) if m else "third_party/4x4x4-obtm-54-research/research/phase1"
    inc = dict(re.findall(r"^(build/[\w/]+\.inc):\s*(src/[\w/]+\.(?:cpp|hpp))", mk, re.M))
    todo = sorted(set(re.findall(r"\bsrc/[\w/]+\.(?:cpp|hpp)", mk)))
    seen, unresolved = set(), []
    while todo:
        f = todo.pop()
        if f in seen:
            continue
        seen.add(f)
        p = os.path.join(root, f)
        if not os.path.exists(p):
            unresolved.append(f)
            continue
        for i in re.findall(r'^\s*#\s*include\s+"([^"]+)"', open(p, errors="replace").read(), re.M):
            cand = os.path.normpath(os.path.join(os.path.dirname(f), i))
            if cand in inc:
                todo.append(inc[cand])
            elif os.path.exists(os.path.join(root, cand)):
                todo.append(cand)
            elif os.path.exists(os.path.join(root, r54p1, i)):
                todo.append(os.path.normpath(f"{r54p1}/{i}"))
            else:
                unresolved.append(f"{i} (included from {f})")
    return sorted(seen), unresolved, inc, r54p1


def selftest():
    cases = [
        ("#include <mach/mach.h>\n", [False]),
        ("#ifdef __APPLE__\n#include <mach/mach.h>\n#endif\n", [True]),
        ("#if defined(__APPLE__)\nF_NOCACHE\n#else\nF_NOCACHE\n#endif\n", [True, False]),
        ("#ifndef __APPLE__\nF_NOCACHE\n#else\nF_NOCACHE\n#endif\n", [False, True]),
        ("#if !defined(__APPLE__)\nF_NOCACHE\n#else\nF_NOCACHE\n#endif\n", [False, True]),
        ("#ifdef __APPLE__\n#if X\nF_NOCACHE\n#else\nF_NOCACHE\n#endif\n#endif\nF_NOCACHE\n", [True, True, False]),
        ("#if X\nF_NOCACHE\n#elif defined(__APPLE__)\nF_NOCACHE\n#else\nF_NOCACHE\n#endif\n", [False, True, False]),
        ("#if defined(__APPLE__) && defined(__MACH__)\ntask_info(x)\n#endif\n", [True]),
        ("#if defined(__APPLE__) || defined(__linux__)\ntask_info(x)\n#endif\n", [False]),
        ("// F_NOCACHE in a comment\n/* <sys/qos.h>\n F_NOCACHE */ int x;\n", []),
        ("#ifdef __APPLE__\n#else\n#include <sys/mount.h>\n#endif\n", [False]),
    ]
    bad = 0
    for text, want in cases:
        got = [h[2] for h in scan_text(text)]
        if got != want:
            bad += 1
            print("selftest FAIL", repr(text), got, want)
    print(json.dumps({"selftest_cases": len(cases), "failed": bad}))
    return 1 if bad else 0


def main(argv):
    if "--selftest" in argv:
        return selftest()
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    args = list(argv)
    if "--root" in args:
        i = args.index("--root")
        root = os.path.abspath(args[i + 1])
        del args[i:i + 2]
    out = args[0] if args else None
    lay, mk = layout(root)
    files, unresolved, inc, r54p1 = shipped(root, mk)
    occ = []
    for f in files:
        if f in unresolved:
            continue
        for line, tok, g, src in scan_text(open(os.path.join(root, f), errors="replace").read()):
            occ.append({"file": f, "line": line, "token": tok, "guarded": g, "text": src})
    ung = [o for o in occ if not o["guarded"]]
    res = {"experiment": "E035 Linux-portability lint of the shipped OBTM <= 52 C++ sources",
           "tool": "scripts/e035_portability_lint.py (standard library only)",
           "layout": lay, "makefile": os.path.relpath(mk, root), "r54_dir": r54p1,
           "generated_prefixes": inc, "tokens": TOKENS,
           "rule": "a token is guarded iff it lies in a preprocessor branch implying __APPLE__ (comments ignored; the "
                   "#else of an __APPLE__ test is not guarded)",
           "files_scanned": len(files), "files": files,
           "third_party_files": [f for f in files if f.startswith("third_party/")],
           "files_with_tokens": sorted({o["file"] for o in occ}),
           "occurrences": len(occ), "guarded": len(occ) - len(ung), "unguarded": len(ung),
           "unresolved": unresolved, "occurrence_list": occ,
           "status": "PASS" if not ung and not unresolved and files else "FAIL"}
    if out:
        os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
        with open(out, "w") as fo:
            json.dump(res, fo, indent=1)
            fo.write("\n")
    print(json.dumps({k: res[k] for k in ("layout", "files_scanned", "occurrences", "guarded", "unguarded", "status")}))
    for o in ung:
        print(f"UNGUARDED {o['file']}:{o['line']}: {o['token']}: {o['text']}", file=sys.stderr)
    for u in unresolved:
        print(f"UNRESOLVED {u}", file=sys.stderr)
    return 0 if res["status"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
