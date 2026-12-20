"""
Simulate the small example data set in this folder with msprime.

Two source populations, A and B, split 4,000 generations ago; population C
formed 30 generations ago from both in equal parts. The reference panel is
10 diploid individuals from each of A and B; the query is 5 individuals
from C. Three chromosomes: chr1 and chr2 (autosomes, 2 Mb) and chrX (1 Mb,
simulated as diploid like the others: it only exercises a second set).

Writes chr1.vcf.gz, chr2.vcf.gz, chrX.vcf.gz, sample_map.tsv,
query_samples.txt and genetic_map.tsv. Rerun with:

    pixi exec -c conda-forge -c bioconda \\
        --spec "msprime=1.3" --spec "bcftools=1.22" \\
        python data/example/make_example.py data/example
"""

import subprocess
import sys
from pathlib import Path

import msprime

SEED = 11
RECOMBINATION_RATE = 1e-8  # per base per generation: 1 cM per Mb
MUTATION_RATE = 1.25e-8
CHROMOSOMES = {"chr1": 2_000_000, "chr2": 2_000_000, "chrX": 1_000_000}
N_REFERENCE = 10
N_QUERY = 5


def demography():
    d = msprime.Demography()
    d.add_population(name="A", initial_size=10_000)
    d.add_population(name="B", initial_size=10_000)
    d.add_population(name="C", initial_size=5_000)
    d.add_population(name="AB", initial_size=10_000)
    d.add_admixture(time=30, derived="C", ancestral=["A", "B"],
                    proportions=[0.5, 0.5])
    d.add_population_split(time=4_000, derived=["A", "B"], ancestral="AB")
    return d


def main(outdir):
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    samples = {"A": N_REFERENCE, "B": N_REFERENCE, "C": N_QUERY}
    names = [f"{pop}{i + 1}" for pop, n in samples.items() for i in range(n)]

    for i, (chrom, length) in enumerate(CHROMOSOMES.items()):
        ts = msprime.sim_ancestry(
            samples=samples, demography=demography(), sequence_length=length,
            recombination_rate=RECOMBINATION_RATE, random_seed=SEED + i)
        ts = msprime.sim_mutations(ts, rate=MUTATION_RATE, random_seed=SEED + i,
                                   model=msprime.BinaryMutationModel())
        vcf = out / f"{chrom}.vcf"
        with open(vcf, "w") as f:
            ts.write_vcf(f, contig_id=chrom, individual_names=names,
                         position_transform=lambda x: [int(p) + 1 for p in x])
        subprocess.run(["bcftools", "view", "-Oz", "-o", f"{vcf}.gz", str(vcf)],
                       check=True)
        vcf.unlink()

    with open(out / "sample_map.tsv", "w") as f:
        for name in names:
            if not name.startswith("C"):
                print(name, f"pop{name[0]}", sep="\t", file=f)
    (out / "query_samples.txt").write_text(
        "".join(f"{n}\n" for n in names if n.startswith("C")))

    # rfmix's format: chromosome, position, cM; tab-separated, no header
    with open(out / "genetic_map.tsv", "w") as f:
        for chrom, length in CHROMOSOMES.items():
            for pos in range(1, length + 1, 100_000):
                print(chrom, pos, round(pos * RECOMBINATION_RATE * 100, 4),
                      sep="\t", file=f)
            print(chrom, length, round(length * RECOMBINATION_RATE * 100, 4),
                  sep="\t", file=f)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).parent)
