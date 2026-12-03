# Rank-six revision 20261203b: pdfLaTeX build receipt

The source compiled successfully with pdfTeX 1.40.26 in three passes. The final
PDF has 612 pages, zero overfull boxes, no undefined citations or references, and
no request for another pass. Six underfull-box diagnostics remain; none is a
layout overflow. Shell escape was disabled throughout.

The source and PDF hashes, file size, log checks, and comparison to the original
archive PDF are recorded in `BUILD_RECEIPT.json`. The build used the installed
TeX inputs; it required no download, package installation, privileged operation,
or change to a system directory. The installed `ls-R` database links were
missing, so searchable TEXMF paths were used instead of database-only paths.
The font map was copied from the already-cached Tectonic bundle.

## Exact working commands

These commands were run from `/workspace/scratch/7e472b032e32`.

```sh
mkdir -p audit_new/pdflatex_build/texmf-var audit_new/pdflatex_build/texmf-config

env TEXMF='{.//,/usr/share/texlive/texmf-dist,/usr/share/texmf,/etc/texmf}' \
  TEXMFVAR='/workspace/scratch/7e472b032e32/audit_new/pdflatex_build/texmf-var' \
  TEXMFCONFIG='/workspace/scratch/7e472b032e32/audit_new/pdflatex_build/texmf-config' \
  pdftex -ini -etex -progname=pdflatex -jobname=pdflatex \
  -interaction=nonstopmode -halt-on-error \
  -output-directory=audit_new/pdflatex_build pdflatex.ini \
  > audit_new/pdflatex_build/format.stdout.log 2>&1

cp /home/agent/.cache/tectonic/bundles/data/6ffe055852f8faf66c0acbe1a7fb27f87b869a90bad1204f3bf4d9683f597c7c/pdftex.map \
  audit_new/pdflatex_build/pdftex.map
```

The following command was run three times, retaining its standard output in
`pass1.stdout.log`, `pass2.stdout.log`, and `pass3.stdout.log` respectively:

```sh
env TEXMF='{/usr/share/texlive/texmf-dist,/usr/share/texmf,/etc/texmf}' \
  TEXMFVAR='/workspace/scratch/7e472b032e32/audit_new/pdflatex_build/texmf-var' \
  TEXMFCONFIG='/workspace/scratch/7e472b032e32/audit_new/pdflatex_build/texmf-config' \
  TEXFORMATS='/workspace/scratch/7e472b032e32/audit_new/pdflatex_build:' \
  TEXFONTMAPS='/workspace/scratch/7e472b032e32/audit_new/pdflatex_build:/usr/share/texlive/texmf-dist/fonts/map//:/usr/share/texmf/fonts/map//:' \
  pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error \
  -output-directory=/workspace/scratch/7e472b032e32/audit_new/pdflatex_build \
  /workspace/scratch/7e472b032e32/rank6_work/rank6.tex
```

## Comparison and visual inspection

The original PDF was read directly from `recovered/Rank6_General_20261203a.zip`.
Both PDFs have 612 pages. After normalizing revision `20261203a` to `20261203b`,
all extracted page text agrees except PDF page 189. Its sole content change is
the corrected companion filename `rank6_models_round12.json` to
`rank6_models.json` in Proposition 5.31. All word text and coordinates agree to
0.001 point on every page except pages 1 and 189.

Both changed pages were rendered and visually inspected. The title, author,
human-verification disclaimer, date, and revision block on page 1 are aligned
and readable. The corrected filename and subsequent lines on page 189 wrap
cleanly in the text block. No clipping, overlap, collision, or margin overflow
was observed. This is a build and layout check, not a new verification of every
proof in the manuscript.
