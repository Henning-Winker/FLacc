"""Convert FLaccWorld stock guides (knitr spin .R) into pages of the FLacc Quarto guide.

Run knitr::spin(knit = FALSE) first to get <stock>_guide.Rmd in a scratch folder; this script then
rewrites the front matter, data and fit paths and writes guide/<tab>/<page>.qmd.
Usage: python3 guide_convert.py <scratch dir>
"""
import re, sys, pathlib

SCRATCH = pathlib.Path(sys.argv[1])
GUIDE = pathlib.Path("/home/claude/flacc/guide")
PAGES = {  # stock: (tab, page, title, subtitle)
    "sol_274": ("age-based", "sole", "North Sea sole: age-based FLacc from the SS3 base run",
                "Catch, fishery and discard age compositions, two surveys, empirical weight at age"),
    "her_2532": ("age-based", "herring", "Central Baltic herring: age-based FLacc",
                 "Catch at age and surveys, compared with the assessment of record"),
    "phk_pac": ("age-based", "pacific-hake", "Pacific hake: age-based FLacc from the SS3 assessment",
                "Time-varying selectivity at age, an acoustic survey and recruitment variability"),
    "pra_3a4a": ("integrated", "pandalus", "Pandalus (pra.27.3a4a): the SS3 structure in FLacc",
                 "Seasons, sex change, retention and discards; reproducing SS3, then refitting"),
    "sbr_13": ("integrated", "seabream", "Blackspot seabream (Strait of Gibraltar): from SS3 to FLacc",
               "A simpler integrated model: one sex, length compositions, catch and CPUE"),
}

for stock, (tab, page, title, subtitle) in PAGES.items():
    src = SCRATCH / f"{stock}_guide.Rmd"
    s = src.read_text()
    # front matter: title and subtitle only (format from _quarto.yml)
    s = re.sub(r"\A---\n.*?\n---\n", f'---\ntitle: "{title}"\nsubtitle: "{subtitle}"\n---\n', s, count=1, flags=re.S)
    # the knitr set-up chunk (chunk options come from _quarto.yml)
    s = re.sub(r"```\{r setup, include = FALSE\}\n.*?```\n", "", s, count=1, flags=re.S)
    # data, fits and outputs
    s = s.replace(f'"{stock}/data/', f'"data/{stock}/')
    s = s.replace(f"`{stock}/data/`", f"`data/{stock}/`")
    s = s.replace(f'"{stock}/output/fits/guide"', f'"fits/{stock}"')
    s = s.replace(f"{stock}/output/fits/guide/", f"fits/{stock}/")
    s = s.replace(f'"{stock}/output/ss3_runtimes.csv"', f'"data/{stock}/ss3_runtimes.csv"')
    s = s.replace(f'"{stock}/output/ss3_runtime.txt"', f'"data/{stock}/ss3_runtime.txt"')
    s = re.sub(rf'fwrite\(rt, "{stock}/output/runtime_base.csv"\)\n', "", s)
    s = s.replace("isTRUE(params$refit)", 'identical(Sys.getenv("REFIT"), "true")')
    s = s.replace("params$refit", 'identical(Sys.getenv("REFIT"), "true")')
    # notes on running from the FLaccWorld root
    s = re.sub(r"#\s*Run line by line from the repository root.*?\n(#.*?\n)*", "", s)
    s = s.replace("FLaccWorld", "FLaccWorld (github.com/henning-winker/flaccworld)", 1)
    out = GUIDE / tab / f"{page}.qmd"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(s)
    left = re.findall(rf"{stock}/", s)
    print(f"{stock} -> {out.relative_to(GUIDE)}  ({len(s.splitlines())} lines; leftover '{stock}/' refs: {len(left)})")
