# rfmix

Local ancestry inference with RFMix as a gwf module

A [gwf](https://gwf.app/) analysis module made from the
[munch-group-tool](https://github.com/munch-group/munch-group-tool) template.
It runs on its own and as a git submodule of a larger gwf project, and its
results are reproducible from a commit: the environments are locked, specs
are stamped so targets rerun when scripts or environments change, and every
run records its provenance.

📖 Documentation: [munch-group.github.io/rfmix](https://munch-group.github.io/rfmix/)

## Run it on its own

```bash
pixi install --frozen
pixi run install-envs                  # the tool environment jobs run in
pixi run gwf config set backend slurm  # on a Slurm cluster
pixi run gwf run
```

Edit `analyses.yml` to choose the analyses; its example runs on the small
simulated data set in `data/example/`. For each analysis and set of
chromosomes the workflow extracts the reference panel and the query samples
into BCF files with bcftools and runs RFMix on each chromosome. Outputs land
in `steps/rfmix/`. `pixi run smoke` runs the whole example with the local
backend (a few minutes).

## Use it in a project

```bash
git submodule add https://github.com/munch-group/rfmix.git modules/rfmix
```

and list it in the project's `analyses.yml`:

```yaml
modules:
  rfmix:
    path: modules/rfmix
    analyses:
      - name: baboons
        sample_map: data/ref_names.txt          # reference sample <tab> population
        query_samples: data/query_samples.txt   # one per line, or a YAML list
        sets:
          - name: aut
            vcfs: [vcf/chr1.vcf.gz, vcf/chr2.vcf.gz]
            chromosomes: [chr1, chr2]
            genetic_map: data/autosome_map.tsv
```

See [docs/configuration.qmd](docs/configuration.qmd) for every key, and
[docs/submodule.qmd](docs/submodule.qmd) for the parent project's files and
for references between modules.

Parent workflows written for the earlier version call
`rfmix_workflow(gwf, analyzes, output_dir, vcf_files, ...)`. That still
works, but import it from `rfmix_workflow` now: `workflow.py` has become the
standalone entry point.

## Develop

`rfmix_workflow.py` (schema and targets), `analyses.yml`, `data/`,
`pixi.toml` and `test/` are yours; `workflow.py`, `_gwfmodule.py` and
`tools/` belong to the template. See [docs/developing.qmd](docs/developing.qmd).

```bash
pixi run test
pixi run smoke
pixi run lint            # and `pixi run format`
pixi run docs            # render the documentation site into docs/_build
pixi run commit          # commit staged changes with a message written by Claude
pixi run release-check   # the checks before a release
pixi run release minor   # checks, then commits the new version; push main and CI releases it
```

To release a version, run `pixi run release minor` (or `major`, `patch`, an
exact version) on `main` with everything committed. It runs the release
check and commits the new version in `pixi.toml` as "Release vX.Y.Z". Push
`main` (`git push`, or `walls push main` outside the box if walls boxes are
used in this folder) and that is all: once the tests
pass, the Tests workflow creates the tag and the GitHub release. The script
also prints how to move a parent project to the new version.

The `notebook` environment (`pixi shell -e notebook`) has Jupyter, seaborn,
sgkit and tskit for working with the results.
