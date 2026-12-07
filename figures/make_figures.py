#!/usr/bin/env python3
r"""
make_figures.py -- build the figure PDFs of the Manifold Asymptotics papers.

Each figure has its own TikZ/pgfplots source in this folder,
Manifold_Asymptotics_<name>.tex, which loads the packages, notation and
figure styling shared by all of them from figure_preamble.tex.  main.tex and
cnf-template.tex include the PDFs built from these sources.  To change a
figure, edit its source and run this script, which writes next to it

    Manifold_Asymptotics_<name>.pdf    the figure, cropped to its painted
                                       area plus a 1.5 bp margin
    Manifold_Asymptotics_<name>.png    the same figure at 1200 dpi
                                       (--dpi, --no-png)
    Manifold_Asymptotics_Figures.pdf   every figure, one per page (when all
                                       figures are built)
    figure_citations.tex               the numbers main.tex's bibliography
                                       gives the references cited inside
                                       figures (the legend of the regime map)

Usage (from any directory):

    python make_figures.py                    # every figure
    python make_figures.py Chevron Regime     # only these figures
    python make_figures.py --outdir new_figs  # write the PDFs somewhere else
    python make_figures.py --crop tikz        # keep the TikZ bounding boxes
    python make_figures.py --dpi 600          # PNGs at 600 dpi instead of 1200
    python make_figures.py --no-png           # PDFs only
    python make_figures.py --keep-build       # keep the LaTeX build folder

Requires Python 3.8+ and a TeX distribution (TeX Live or MiKTeX) whose
pdflatex and bibtex are on the PATH, with pgfplots and the standalone class.
No Python packages are needed.  If Ghostscript is found (gswin64c, gs, or
TeX Live's rungs), each figure is cropped to its painted area plus a 1.5 bp
margin; otherwise to its TikZ bounding box.  The PNGs are rendered from the
cropped PDFs by Ghostscript or, failing that, by pdftoppm (Poppler); with
neither on the PATH only the PDFs are written.

A source can also be compiled on its own with pdflatex for a quick look; the
PDF is then cropped to the TikZ bounding box rather than to the painted area.
To add, remove or rename a figure, edit the FIGURES list below.

The PDRs_<name>.pdf files in this folder are not built here: they are the
solutions of the two-dimensional manifold equations, drawn by
pdrs/tools/paper_copies.py from pdrs/results and the run directories.
"""

import argparse
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

PREFIX = "Manifold_Asymptotics_"
COMBINED = PREFIX + "Figures"
CITATIONS = "figure_citations.tex"

# The figures, in the page order of Manifold_Asymptotics_Figures.pdf.
# Each name has its source PREFIX + name + ".tex" in this folder.
FIGURES = [
    "S_Curve_generic",
    "BS_Structure",
    "linear_ref",
    "nonlinear_ref",
    "Balance",
    "S_Curve_gamma_0",
    "Power_law",
    "Power_law_compact",
    "S_Curve",
    "coefficients",
    "Blowup",
    "Chevron",
    "Regime",
    "Balance_compact",
    "S_Curve_compact",
    "coefficients_compact",
]


class FigureError(Exception):
    pass


# ---------------------------------------------------------------------------
# Reading TeX
# ---------------------------------------------------------------------------

def matching(text, pos, open_ch, close_ch):
    """Index just past the group that opens at text[pos] (nesting aware)."""
    if pos >= len(text) or text[pos] != open_ch:
        raise FigureError("expected %r at position %d" % (open_ch, pos))
    depth, i = 0, pos
    while i < len(text):
        ch = text[i]
        if ch == "\\":                 # skip the escaped character (\{, \\)
            i += 2
            continue
        if ch == open_ch:
            depth += 1
        elif ch == close_ch:
            depth -= 1
            if depth == 0:
                return i + 1
        i += 1
    raise FigureError("unbalanced %r starting at position %d" % (open_ch, pos))


def strip_comments(text):
    """Remove every %-comment.  An escaped \\% is not one, nor is a % inside
    the URL of \\href or \\url (e.g. Burke%E2%80%93Schumann)."""
    out = []
    for line in text.split("\n"):
        in_url = set()
        for m in re.finditer(r"\\(?:href|url)\s*\{", line):
            try:
                in_url.update(range(m.end(), matching(line, m.end() - 1, "{", "}")))
            except FigureError:
                pass
        backslashes = 0
        for i, ch in enumerate(line):
            if ch == "\\":
                backslashes += 1
                continue
            if ch == "%" and backslashes % 2 == 0 and i not in in_url:
                line = line[:i]
                break
            backslashes = 0
        out.append(line)
    return "\n".join(out)


def cite_keys(text):
    keys = []
    for m in re.finditer(r"\\(?:no)?cite[a-zA-Z]*\*?\s*(?:\[[^\]]*\]\s*){0,2}"
                         r"\{([^}]*)\}", text):
        for k in m.group(1).split(","):
            k = k.strip()
            if k and k not in keys:
                keys.append(k)
    return keys


# ---------------------------------------------------------------------------
# Running TeX
# ---------------------------------------------------------------------------

def run(cmd, cwd):
    return subprocess.run(cmd, cwd=str(cwd), stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, universal_newlines=True,
                          encoding="utf-8", errors="replace")


def pdflatex(texfile, cwd, outdir=None, passes=1):
    """Compile texfile (in cwd); with outdir, the PDF and the auxiliary files
    go there and cwd keeps only the sources."""
    cmd = ["pdflatex", "-interaction=nonstopmode", "-halt-on-error",
           "-file-line-error"]
    if outdir:
        cmd.append("-output-directory=%s" % outdir)
    for _ in range(passes):
        r = run(cmd + [texfile], cwd)
        if r.returncode != 0:
            log = Path(outdir or cwd) / (Path(texfile).stem + ".log")
            tail = log.read_text(encoding="utf-8", errors="replace") \
                if log.exists() else r.stdout
            raise FigureError("pdflatex failed on %s:\n%s"
                              % (texfile, "\n".join(tail.splitlines()[-40:])))


GHOSTSCRIPT = ("gswin64c", "gswin32c", "gs", "rungs", "mgs")


def find_ghostscript():
    for exe in GHOSTSCRIPT:
        path = shutil.which(exe)
        if path:
            return path
    return None


def ink_box(gs, pdf, cwd):
    """Bounding box (bp) of everything painted on a one-page PDF."""
    r = run([gs, "-q", "-dSAFER", "-dNOPAUSE", "-dBATCH", "-sDEVICE=bbox",
             pdf], cwd)
    boxes = re.findall(r"%%HiResBoundingBox:\s*([-\d.]+)\s+([-\d.]+)\s+"
                       r"([-\d.]+)\s+([-\d.]+)", r.stdout)
    return tuple(float(v) for v in boxes[0]) if len(boxes) == 1 else None


def render_png(pdf, png, dpi, gs, cwd):
    """Rasterize a one-page PDF to an RGB PNG on a white background, with
    anti-aliased text and line art.  Ghostscript is preferred; pdftoppm is
    the fallback.  Returns the tool used, or None if neither is available."""
    if gs:
        r = run([gs, "-q", "-dSAFER", "-dBATCH", "-dNOPAUSE",
                 "-sDEVICE=png16m", "-r%d" % dpi,
                 "-dTextAlphaBits=4", "-dGraphicsAlphaBits=4",
                 "-sOutputFile=%s" % png, pdf], cwd)
        if r.returncode == 0 and (Path(cwd) / png).exists():
            return Path(gs).name
    tool = shutil.which("pdftoppm")
    if tool:
        stem = Path(png).with_suffix("").name
        r = run([tool, "-png", "-r", str(dpi), "-singlefile", "-aa", "yes",
                 "-aaVector", "yes", pdf, stem], cwd)
        if r.returncode == 0 and (Path(cwd) / png).exists():
            return Path(tool).name
    return None


# ---------------------------------------------------------------------------
# Citations inside figures
# ---------------------------------------------------------------------------

def citation_file(keys, main_tex, build):
    """Text of figure_citations.tex: \\bibcite for each key, numbered as in
    main.tex's bibliography (bibtex is run on main.tex's citations)."""
    text = strip_comments(main_tex.read_text(encoding="utf-8"))
    main_keys = cite_keys(text)
    style = re.search(r"\\bibliographystyle\s*\{([^}]*)\}", text)
    bibs = re.search(r"\\bibliography\s*\{([^}]*)\}", text)
    labels = {}
    if main_keys and style and bibs and shutil.which("bibtex"):
        bibnames = [b.strip() for b in bibs.group(1).split(",") if b.strip()]
        for b in bibnames:
            src = main_tex.parent / (b if b.endswith(".bib") else b + ".bib")
            if src.exists():
                shutil.copy(src, build / src.name)
        bst = main_tex.parent / (style.group(1).strip() + ".bst")
        if bst.exists():
            shutil.copy(bst, build / bst.name)
        aux = ["\\relax"] + ["\\citation{%s}" % k for k in main_keys]
        aux += ["\\bibstyle{%s}" % style.group(1).strip(),
                "\\bibdata{%s}" % ",".join(Path(b).stem for b in bibnames)]
        (build / "citeorder.aux").write_text("\n".join(aux) + "\n",
                                             encoding="utf-8")
        run(["bibtex", "citeorder"], build)
        bbl = build / "citeorder.bbl"
        if bbl.exists():
            n = 0
            for m in re.finditer(r"\\bibitem\s*(?:\[([^\]]*)\])?\s*\{([^}]*)\}",
                                 bbl.read_text(encoding="utf-8",
                                               errors="replace")):
                n += 1
                labels[m.group(2).strip()] = m.group(1) if m.group(1) else str(n)
    # main.tex prints citations in its hyperref citecolor
    color = None
    hyper = re.search(r"\\usepackage\s*\[([^\]]*)\]\s*\{[^}]*hyperref[^}]*\}",
                      text)
    if hyper and re.search(r"colorlinks\s*(=\s*true)?\s*(,|$)", hyper.group(1)):
        c = re.search(r"citecolor\s*=\s*([^,\s]+)", hyper.group(1))
        color = c.group(1) if c else "green"          # hyperref's default
    lines = ["% figure_citations.tex: written by make_figures.py; changes made "
             "here are overwritten.",
             "%% The numbers %s's bibliography gives the references cited "
             "inside figures." % main_tex.name,
             "\\makeatletter"]
    if color:
        lines.append("\\def\\@cite@ofmt#1{\\hbox{\\color{%s}#1}}" % color)
    for k in keys:
        if k in labels:
            lines.append("\\bibcite{%s}{%s}" % (k, labels[k]))
        else:
            print("warning: %s is cited in a figure but not numbered by %s's "
                  "bibliography" % (k, main_tex.name))
    lines.append("\\makeatother")
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------

def build_figures(names, src_dir, outdir, main_tex, crop="auto", margin=1.5,
                  keep_build=False, dpi=1200):
    src_dir, outdir = Path(src_dir).resolve(), Path(outdir).resolve()
    if not shutil.which("pdflatex"):
        raise FigureError("pdflatex is not on the PATH; install TeX Live or "
                          "MiKTeX first")
    sources = []
    for n in names:
        f = src_dir / (PREFIX + n + ".tex")
        if not f.exists():
            raise FigureError("no source %s in %s" % (f.name, src_dir))
        sources.append(f)
    gs_found = find_ghostscript()
    gs = gs_found if crop in ("auto", "ink") else None
    if crop == "ink" and not gs:
        raise FigureError("--crop ink needs Ghostscript (%s) on the PATH"
                          % ", ".join(GHOSTSCRIPT))

    build = Path(tempfile.mkdtemp(prefix="ma_figures_"))
    try:
        # Citations inside figures get main.tex's numbering.  All sources
        # are read, so that the file serves every figure.
        keys = []
        for f in sorted(src_dir.glob(PREFIX + "*.tex")):
            for k in cite_keys(strip_comments(f.read_text(encoding="utf-8"))):
                if k not in keys:
                    keys.append(k)
        if keys:
            if not main_tex.exists():
                raise FigureError("figures cite %s, numbered from main.tex's "
                                  "bibliography, but %s does not exist (use "
                                  "--main)" % (", ".join(keys), main_tex))
            cit = citation_file(keys, main_tex, build)
            target = src_dir / CITATIONS
            if not target.exists() or target.read_text(encoding="utf-8") != cit:
                target.write_text(cit, encoding="utf-8")

        print("compiling %d figure%s ..." % (len(sources),
                                            "" if len(sources) == 1 else "s"))
        for f in sources:
            body = strip_comments(f.read_text(encoding="utf-8"))
            # a second pass resolves \label/\ref and pgfplots' refstyle
            passes = 2 if re.search(r"\\label|\\ref|refstyle", body) else 1
            pdflatex(f.name, src_dir, outdir=str(build), passes=passes)
            print("  " + f.stem)

        if gs:
            print("cropping to the painted area + %g bp (Ghostscript: %s)"
                  % (margin, Path(gs).name))
        else:
            print("cropping to the TikZ bounding boxes")
        crop_dir = build / "cropped"
        crop_dir.mkdir()
        for f in sources:
            box = ink_box(gs, f.stem + ".pdf", build) if gs else None
            if gs and box is None:
                print("warning: no painted area found for %s; using its TikZ "
                      "bounding box" % f.stem)
            if box is None:
                shutil.copy(build / (f.stem + ".pdf"), crop_dir / (f.stem + ".pdf"))
                continue
            x0, y0, x1, y1 = box
            job = "crop_" + f.stem
            (build / (job + ".tex")).write_text(
                "\\documentclass[border=0pt]{standalone}\n"
                "\\usepackage{graphicx}\n"
                "\\begin{document}\n"
                "\\includegraphics[viewport=%.3f %.3f %.3f %.3f,clip]{%s.pdf}\n"
                "\\end{document}\n" % (x0 - margin, y0 - margin, x1 + margin,
                                       y1 + margin, f.stem), encoding="utf-8")
            pdflatex(job + ".tex", build)
            shutil.move(str(build / (job + ".pdf")), str(crop_dir / (f.stem + ".pdf")))

        written = [f.stem + ".pdf" for f in sources]
        if [f.stem for f in sources] == [PREFIX + n for n in FIGURES]:
            (crop_dir / (COMBINED + ".tex")).write_text(
                "\\documentclass[border=0pt,multi=figpage]{standalone}\n"
                "\\usepackage{graphicx}\n"
                "\\newenvironment{figpage}{}{}\n"
                "\\begin{document}\n"
                + "".join("\\begin{figpage}\\includegraphics{%s.pdf}"
                          "\\end{figpage}\n" % f.stem for f in sources)
                + "\\end{document}\n", encoding="utf-8")
            pdflatex(COMBINED + ".tex", crop_dir)
            written.append(COMBINED + ".pdf")

        if dpi:
            print("rendering PNGs at %d dpi ..." % dpi)
            tool = None
            for f in sources:
                tool = render_png(f.stem + ".pdf", f.stem + ".png", dpi,
                                  gs_found, crop_dir)
                if not tool:
                    print("warning: neither Ghostscript nor pdftoppm is on the "
                          "PATH; writing PDFs only")
                    break
                written.append(f.stem + ".png")
            if tool:
                print("  (%s)" % tool)

        outdir.mkdir(parents=True, exist_ok=True)
        for name in written:
            shutil.copy(crop_dir / name, outdir / name)
        print("wrote %d files to %s" % (len(written), outdir))
        for name in written:
            print("  " + name)
    finally:
        if keep_build:
            print("build folder kept: %s" % build)
        else:
            shutil.rmtree(build, ignore_errors=True)


def main(argv=None):
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(
        description="Build the Manifold Asymptotics figure PDFs (and PNGs) "
                    "from their TikZ sources in this folder.")
    ap.add_argument("figures", nargs="*", metavar="NAME",
                    help="figures to build, e.g. Chevron or "
                         "Manifold_Asymptotics_Chevron.tex (default: all)")
    ap.add_argument("--main", default=str(here.parent / "main.tex"),
                    help="main.tex, whose bibliography numbers the citations "
                         "inside figures (default: ../main.tex)")
    ap.add_argument("--outdir", default=str(here),
                    help="where to write the PDFs (default: this folder)")
    ap.add_argument("--crop", choices=("auto", "ink", "tikz"), default="auto",
                    help="ink: painted area + margin (needs Ghostscript); "
                         "tikz: TikZ bounding box; auto (default): ink if "
                         "Ghostscript is found, else tikz")
    ap.add_argument("--margin", type=float, default=1.5,
                    help="white margin around the painted area, in bp "
                         "(default 1.5)")
    ap.add_argument("--keep-build", action="store_true",
                    help="keep the temporary LaTeX build folder")
    ap.add_argument("--dpi", type=int, default=1200,
                    help="resolution of the PNG copies (default 1200)")
    ap.add_argument("--no-png", action="store_true",
                    help="write the PDFs only")
    args = ap.parse_args(argv)
    names = []
    for n in args.figures or FIGURES:
        n = Path(n).name
        n = n[:-4] if n.endswith(".tex") else n
        n = n[len(PREFIX):] if n.startswith(PREFIX) else n
        names.append(n)
    try:
        build_figures(names, here, args.outdir, Path(args.main).resolve(),
                      args.crop, args.margin, args.keep_build,
                      dpi=0 if args.no_png else args.dpi)
    except FigureError as exc:
        sys.exit("make_figures.py: %s" % exc)


if __name__ == "__main__":
    main()
