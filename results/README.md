# results/

Default output location for `tissue-sim run | reproduce | sweep`. Everything in this
directory except this file is ignored by git: runs are reproducible from the saved
`config.json` + seed, so raw outputs are not committed. Curated figures and numbers
from the reference reproduction live in `experiments/graner-glazier-1992/`.
