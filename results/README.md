# results/

Default output location for `tissue-sim run` (`results/<project>-seed<seed>/`) and
`tissue-sim sweep` (`results/<project>-sweep/`). Everything in this directory except
this file is ignored by git. Every run directory holds the `project.yaml` it was run
with, so raw outputs are reproducible and not committed. Curated figures and numbers
from the Graner & Glazier case study are in `docs/case-studies/graner-glazier-1992/`.
