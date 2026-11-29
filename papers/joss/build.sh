#!/bin/sh
# Compile the JOSS paper with the JOSS template of the R package rticles
# (same layout as the published smmR paper: sidebar, logo, citation box).
# The outputs shown in paper.md come from the commands of its "Example" section.
cd "$(dirname "$0")"
Rscript -e 'rmarkdown::render("paper.md", output_file = "paper.pdf", quiet = TRUE)'
rm -f paper.tex paper.log
