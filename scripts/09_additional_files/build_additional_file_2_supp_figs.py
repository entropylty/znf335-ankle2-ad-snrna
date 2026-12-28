"""Write the eight-page figure source only; never run TeX or edit artwork.
Run in the pack with Python 3.10+. Use --relative for MiKTeX installations
that cannot open Unicode absolute paths. Compile from additional_files.
Use --pick S1=relative/path.pdf etc. only to resolve ambiguous frozen assets.
"""
import argparse
import hashlib
import re
import struct
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parents[1]
ART = RESULTS / "ZNF335_ANKLE2_publication_figures_v1_20261201"
DEST = HERE / "Additional_file_2_Supplementary_Figures.tex"

# Source keys are not the final supplementary numbers. Preserve whole pages.
FIGURES = (
    ("S1", "Cohort provenance and PsychAD sample composition",
     r"The matrix identifies the brain regions and analyses contributed by "
     r"each resource. Baseline distributions and inhibitory-neuron subtype "
     r"coverage describe the samples underlying the PsychAD comparisons. The "
     r"596 donors in the primary analysis and the 694 donors in the five-group "
     r"analysis belong to overlapping sets. Nucleus counts measure coverage; "
     r"donors are the units of inference."),
    ("S2", "Co-expression in temporal and prefrontal cortex",
     r"Scatterplots show the donor-level relationship between \textit{ZNF335} "
     r"and \textit{ANKLE2} in HVS middle temporal gyrus and GSE183068 "
     r"prefrontal cortex. The forest plot separates cell substates. "
     r"Leave-one-out estimates show how much the association changes when "
     r"one donor is omitted. Substates from the same donors do not constitute "
     r"independent replications."),
    ("S3", "Matching and sequencing-depth sensitivity in PsychAD",
     r"D1 compares covariate balance for the matched analysis (169 pairs) "
     r"with balance before matching. D2 shows the target-gene contrasts "
     r"after capped downsampling across 20 random seeds. Variation across "
     r"seeds reflects repeated sampling from the same material, not variation "
     r"across 20 cohorts. Both analyses assess the primary disease contrast."),
    ("S4", "Co-expression and local neuropathology",
     r"The PsychAD estimates compare donor-level co-expression across "
     r"adjustment specifications. The SEA-AD analyses assess associations "
     r"with local amyloid-\(\beta\) and phosphorylated tau measurements. "
     r"The latter are pathology associations, not tests of whether either "
     r"lesion mediates the relationship between the two transcripts."),
    ("S5", "Evidence from 5xFAD mice and ancillary analyses",
     r"The three mouse series provide six planned comparisons for "
     r"\textit{Zfp335} and \textit{Ankle2}. AU4 and AU5 are shown separately "
     r"from the mouse comparisons. The evidence matrix distinguishes the "
     r"questions addressed by each analysis. An unavailable comparison "
     r"does not indicate a measured effect of zero."),
    ("ChIP", "Embryonic mouse brain chromatin immunoprecipitation",
     r"The two antibody profiles show ChIP-seq signal at the \textit{Ankle2} "
     r"promoter in embryonic day 14.5 mouse brain. The \textit{Rest} locus "
     r"provides a control for interpreting promoter enrichment. The tissue "
     r"profiles do not identify the cells producing the signal or demonstrate "
     r"regulation in adult human inhibitory neurons."),
    ("S8", "Continuous pathology and expression-program context",
     r"The complete four-panel view includes the SEA-AD continuous "
     r"pseudoprogression score (CPS) analysis and the positions of expression "
     r"programs in their reference distributions. The continuous pathology "
     r"analysis did not support the proposed association. Program percentiles "
     r"are relative ranks, not effect sizes or probabilities of mediation. "
     r"Panels shared with the main figures represent the same analyses."),
    ("S9", "Rank residuals and individual program genes in Mathys 2023",
     r"The full four-panel view includes marginal densities for the "
     r"rank residuals in the 416-donor prefrontal cortex analysis. Each "
     r"density describes one adjusted expression variable; the joint "
     r"distribution informs partial rank correlation. Gene-level estimates "
     r"show how the individual components relate to the program-level "
     r"pattern. Repeated panels do not add an independent sample."),
)

PREAMBLE = r"""\documentclass[10pt,a4paper]{article}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{lmodern}
\usepackage[margin=15mm,footskip=9mm]{geometry}
\usepackage{graphicx,xcolor,microtype}
\usepackage[hidelinks]{hyperref}
\hypersetup{pdftitle={Additional file 2: Supplementary Figures}}
\definecolor{ink}{HTML}{173858}
\definecolor{sea}{HTML}{006D70}
\setlength{\parindent}{0pt}
\setlength{\emergencystretch}{3em}
\raggedbottom
\begin{document}
"""
HEADER = r"""{\sffamily\bfseries\color{sea}ADDITIONAL FILE 2\hfill Supplementary Figures\par}
{\color{sea}\rule{\linewidth}{.7pt}}\par\medskip
"""

def validate(path):
    path = path.resolve(strict=True)
    if not path.is_file() or not path.is_relative_to(ART.resolve(strict=True)):
        raise ValueError(f"Not a frozen asset: {path}")
    with path.open("rb") as f:
        if path.suffix.lower() == ".pdf":
            if not f.read(5) == b"%PDF-":
                raise ValueError(f"Invalid PDF: {path}")
        elif path.suffix.lower() == ".png":
            if f.read(8) != b"\x89PNG\r\n\x1a\n":
                raise ValueError(f"Invalid PNG: {path}")
            while True:
                chunk = f.read(8)
                if len(chunk) != 8:
                    raise ValueError(f"Incomplete PNG: {path}")
                size, kind = struct.unpack(">I4s", chunk)
                if kind in (b"IDAT", b"IEND"):
                    raise ValueError(f"No verifiable PNG resolution: {path}")
                if kind == b"pHYs" and size == 9:
                    x, y, units = struct.unpack(">IIB", f.read(9))
                    if units != 1 or min(x, y) * 0.0254 < 599.9:
                        raise ValueError(f"PNG below 600 dpi: {path}")
                    break
                f.seek(size + 4, 1)
        else:
            raise ValueError(f"Unsupported format: {path}")
    return path

def choose(key, files, picks):
    rx = re.compile(r"^SuppFig[_ -]?" + re.escape(key) + r"(?![0-9])", re.I)
    matches = [p for p in files if rx.match(p.stem)]
    if key in picks:
        path = (ART / picks[key]).resolve(strict=True)
        if path not in {p.resolve() for p in matches}:
            raise ValueError(f"Selection inconsistent with {key}: {path}")
        return validate(path)
    for suffix in (".pdf", ".png"):
        same = [p for p in matches if p.suffix.lower() == suffix]
        if len(same) == 1:
            return validate(same[0])
        if same:
            raise ValueError(f"Specify --pick {key}=... from {same}")
    raise FileNotFoundError(f"SuppFig_{key} PDF/PNG under {ART}")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--relative", action="store_true")
    parser.add_argument("--pick", action="append", default=[])
    args = parser.parse_args()
    picks = {}
    for arg in args.pick:
        key, sep, name = arg.partition("=")
        if not sep or not name or key not in {r[0] for r in FIGURES} or key in picks:
            parser.error(f"Bad or repeated selection: {arg}")
        picks[key] = name
    files = sorted(p for p in ART.resolve(strict=True).rglob("*")
                   if p.is_file() and p.suffix.lower() in {".pdf", ".png"}
                   and ".collision-audit." not in p.name)
    pages, errors, seen = [], [], set()
    for i, (key, title, caption) in enumerate(FIGURES, 1):
        try:
            p = choose(key, files, picks)
            digest = hashlib.sha256(p.read_bytes()).hexdigest()
            if digest in seen:
                raise ValueError(f"Repeated artwork: {p}")
            seen.add(digest)
            name = ("../../" + p.relative_to(RESULTS).as_posix()
                    if args.relative else p.as_posix())
            if any(c in name for c in "%#{}~^\"\n\r\t"):
                raise ValueError(f"TeX-unsafe path: {name}; try --relative")
            print(f"Additional Fig. S{i} <- {p.as_posix()}  sha256={digest}")
            pages.append(HEADER + r"\noindent\begin{minipage}{\linewidth}" + "\n"
                         + r"\centering\includegraphics[width=\linewidth,height=.735\textheight,"
                         + r"keepaspectratio]{\detokenize{" + name + "}}\n"
                         + r"\par\bigskip\raggedright\small\textbf{\color{ink}Additional Fig. S"
                         + str(i) + ". " + title + ".} " + caption + "\n"
                         + r"\end{minipage}" + "\n")
        except (ValueError, OSError, struct.error) as exc:
            errors.append(f"{key}: {exc}")
    if errors:
        raise SystemExit("\n".join(errors))
    source = PREAMBLE + "\\clearpage\n".join(pages) + "\\end{document}\n"
    if DEST.exists():
        if DEST.read_text(encoding="utf-8") != source:
            raise FileExistsError(f"Archive the old generated source first: {DEST}")
    else:
        with DEST.open("x", encoding="utf-8", newline="\n") as out:
            out.write(source)
    if DEST.read_text(encoding="utf-8") != source:
        raise IOError(DEST)
    print(DEST, "Review all eight captions against v1.2 and inspect all PDF pages before release.")

if __name__ == "__main__":
    main()
