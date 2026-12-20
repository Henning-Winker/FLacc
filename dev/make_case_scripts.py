# Step-by-step R scripts of the FLacc case studies (inst/scripts/), made from the user guide pages.
# Headings become numbered steps, prose becomes comments, code chunks are copied; chunks with `eval: false` are kept
# as commented examples. Rerun after editing a case-study page:  python3 dev/make_case_scripts.py
import re, textwrap

SITE = "https://henning-winker.github.io/FLacc/"
CASES = [  # (script, guide page)
    ("01_emperor", "data-moderate/emperor"),
    ("02_rabbitfish", "data-moderate/rabbitfish"),
    ("03_snapper", "data-moderate/snapper"),
    ("04_sole", "age-based/sole"),
    ("05_herring", "age-based/herring"),
    ("06_pacific_hake", "age-based/pacific-hake"),
    ("07_pandalus", "integrated/pandalus"),
    ("08_anglerfish", "integrated/anglerfish"),
]


def strip_md(t):
    t = re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", t)          # links -> text
    t = t.replace("**", "").replace("`", "")
    t = re.sub(r"(?<![\w*])\*([^*\n]+)\*(?!\w)", r"\1", t)  # *italic*
    return t


def comment_block(lines, width=116):
    out = []
    para = []

    def flush():
        if para:
            txt = strip_md(" ".join(l.strip() for l in para))
            out.extend("# " + w for w in textwrap.wrap(txt, width - 2))
            para.clear()

    for l in lines:
        s = re.sub(r"^>\s?", "", l.rstrip())                 # callout / block quote
        if not s.strip():
            flush(); out.append("#") if out and out[-1] != "#" else None; continue
        if s.lstrip().startswith(("- ", "* ")) or re.match(r"^\s*\d+\.\s", s):
            flush(); para.append(s.lstrip("-* ").strip()); flush(); out[-1] = "#  - " + out[-1][2:] if out else None
            continue
        if s.startswith("|"):                                  # markdown table row: keep as is
            flush()
            if re.match(r"^\|[\s\-|:]+\|$", s): continue
            out.append("# " + strip_md(s)); continue
        if s.startswith(":::") or s.startswith("{{<"):
            flush(); continue
        para.append(s)
    flush()
    while out and out[-1] == "#": out.pop()
    while out and out[0] == "#": out.pop(0)
    return out


def convert(script, page):
    src = open(f"guide/{page}.qmd").read()
    m = re.match(r"^---\n(.*?)\n---\n", src, re.S)
    yaml = m.group(1) if m else ""
    title = re.search(r'title:\s*"?(.*?)"?\s*$', yaml, re.M).group(1)
    sub = re.search(r'subtitle:\s*"?(.*?)"?\s*$', yaml, re.M)
    body = src[m.end():] if m else src
    out = ["# " + "=" * 114,
           f"# FLacc case study: {title}",
           *(["# " + s for s in textwrap.wrap(sub.group(1), 112)] if sub else []),
           "#",
           f"# Step-by-step script of the FLacc user guide page {SITE}{page}.html",
           "# The data ship with FLacc: system.file(\"extdata\", ..., package = \"FLacc\"). Run the steps in order; the",
           "# longer ones (fits, retrospectives, forecasts) take seconds to a few minutes.",
           f"# Made from guide/{page}.qmd by dev/make_case_scripts.py; edit the page, not this file.",
           "# " + "=" * 114, ""]
    step = 0
    text = []
    lines = body.split("\n")
    i = 0
    while i < len(lines):
        l = lines[i]
        if l.startswith("```{r"):
            if text:
                out.extend(comment_block(text)); text = []
            j = i + 1; code = []; evalf = bool(re.search(r"eval\s*=\s*(FALSE|F)\b", l))
            while j < len(lines) and not lines[j].startswith("```"):
                if lines[j].startswith("#|"):
                    if re.match(r"#\|\s*(eval|include):\s*false", lines[j]): evalf = "eval" in lines[j]
                else:
                    code.append(lines[j])
                j += 1
            while code and not code[-1].strip(): code.pop()
            if evalf:
                out.append("# (example, not run)")
                out.extend("# " + c if c.strip() else "#" for c in code)
            else:
                out.extend(code)
            out.append("")
            i = j + 1
            continue
        h = re.match(r"^(#{1,4})\s+(.*)", l)
        if h:
            if text:
                out.extend(comment_block(text)); text = []
                out.append("")
            lev = len(h.group(1)); name = strip_md(h.group(2))
            if lev <= 2:
                step += 1
                out += ["", "# " + "-" * 114, f"# Step {step}: {name}", "# " + "-" * 114]
            else:
                out += ["", f"# --- {name} ---"]
            i += 1
            continue
        text.append(l)
        i += 1
    if text:
        out.extend(comment_block(text))
    s = "\n".join(out)
    s = re.sub(r"\n{3,}", "\n\n", s).rstrip() + "\n"
    open(f"inst/scripts/{script}.R", "w").write(s)
    return title, step


import os
os.makedirs("inst/scripts", exist_ok=True)
rows = []
for script, page in CASES:
    title, nstep = convert(script, page)
    rows.append((script, page, title))
    print(f"{script}.R  {nstep} steps  ({title})")
with open("inst/scripts/index.csv", "w") as f:
    f.write("script,page,title\n")
    for script, page, title in rows:
        f.write(f'{script}.R,{page},"{title}"\n')
