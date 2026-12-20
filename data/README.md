# Example data

`example/`: a small simulated admixture data set for the example analysis in
`analyses.yml` and the smoke run. Reference panel: 10 diploid individuals
from each of two source populations (`popA`, `popB`); query: 5 individuals
from a population formed 30 generations ago from both. Chromosomes chr1 and
chr2 (2 Mb) and chrX (1 Mb, simulated as an autosome), a uniform genetic map
of 1 cM/Mb, the rfmix sample map and the query sample list.
`example/make_example.py` made them with msprime (seeded; the command is in
its docstring).

Small example data belongs here, so that CI can run the whole workflow. Real
data does not: refer to it by path in analyses.yml, or download it in a
target that checks its sha256 (see the docs page on reproducibility).
