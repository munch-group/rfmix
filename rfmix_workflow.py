"""
rfmix: local ancestry inference with RFMix as a gwf module

This file is the module's entry point. It defines `SCHEMA`, the
configuration the module accepts, and `build()`, which adds the module's
targets to a gwf Workflow. The standalone `workflow.py` and parent projects
both call `build()` through `_gwfmodule.workflow_from_yaml`, with the
module's section of an analyses.yml as `config`.

Each analysis has a reference panel (the samples of a sample map, with their
populations), query samples, and one or more sets of chromosomes. For each
set, `prep` extracts the reference and query samples from the set's VCF
files into two BCF files, and `rfmix` runs RFMix on each chromosome of the
set.

`rfmix_workflow()` at the end keeps the module's earlier Python interface
working.

Rules for this file (see the template's README for why):

- Import only the standard library, PyYAML and gwf here. This file runs in
  the parent project's Python; the analysis software belongs in the `tool`
  environment in pixi.toml and runs in the targets' specs via `m.run`.
- Do no work at import time, and keep no global state.
- Name targets with `m.target_name(step, analysis)` and write outputs only
  under `m.path(...)`.
- Give every AnonymousTarget `working_dir=m.workdir`. gwf's default, ".",
  is the folder gwf was started from, not the workflow's folder.
- Start every spec with `m.stamp(...)` of the scripts and configuration files
  it reads, so targets rerun when they change.
"""

import hashlib
import importlib.util
import os
import shlex
import sys
from collections import defaultdict
from pathlib import Path

from gwf import AnonymousTarget

COMPONENT_DIR = Path(__file__).parent.resolve()


def _helpers():
    """This module's own copy of _gwfmodule.py, under a name unique to it."""
    path = COMPONENT_DIR / "_gwfmodule.py"
    name = "_gwfmodule_" + hashlib.sha256(str(path).encode()).hexdigest()[:12]
    if name not in sys.modules:
        spec = importlib.util.spec_from_file_location(name, path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        sys.modules[name] = module
    return sys.modules[name]


gm = _helpers()

DEFAULT_PREFIX = "rfmix"
DEFAULT_OUTPUT_DIR = "steps/rfmix"
STEPS = ("prep", "rfmix")

#: Files RFMix writes for each run, by output name.
RFMIX_OUTPUTS = {"msp": "msp.tsv", "fb": "fb.tsv", "Q": "rfmix.Q", "sis": "sis.tsv"}

_RESOURCES = {
    "type": "object", "additionalProperties": False,
    "properties": {step: gm.RESOURCES_SCHEMA for step in (*STEPS, "notebooks")},
}

#: Settings given for the module as a whole and overridable per analysis.
_SETTINGS = {
    "min_maf": {
        "type": ["number", "null"], "minimum": 0, "maximum": 0.5,
        "description": "keep sites whose minor allele frequency in the "
                       "reference panel, and separately in the query, is at "
                       "least this (bcftools view -q MAF:minor); null keeps all",
    },
    "em_iterations": {
        "type": "integer", "minimum": 0,
        "description": "RFMix -e: maximum number of EM iterations",
    },
    "generations": {
        "type": "number", "minimum": 0,
        "description": "RFMix -G: average number of generations since admixture",
    },
    "reanalyze_reference": {
        "type": "boolean",
        "description": "RFMix --reanalyze-reference: in EM, reclassify the "
                       "reference panel too",
    },
    "random_seed": {
        "type": ["integer", "null"],
        "description": "RFMix --random-seed; null uses RFMix's default",
    },
    "rfmix_args": {
        "type": "string",
        "description": "further RFMix options, added to the command line as "
                       "given, e.g. '--crf-spacing=0.2 --trees=200'",
    },
}

_DEFAULTS = {"min_maf": 0.01, "em_iterations": 3, "generations": 100,
             "reanalyze_reference": True, "random_seed": None, "rfmix_args": ""}

_SAMPLES = {
    "type": ["array", "string"], "items": {"type": "string"},
}

#: The module's configuration: one entry per analysis, plus module-wide
#: settings. Every key has a description; defaults are filled in.
SCHEMA = {
    "type": "object",
    "required": ["analyses"],
    "additionalProperties": False,
    "properties": {
        **{key: {**schema, "default": _DEFAULTS[key]}
           for key, schema in _SETTINGS.items()},
        "resources": {**_RESOURCES,
                      "description": "gwf options per step (prep, rfmix) for all analyses"},
        "notebooks": gm.NOTEBOOKS_SCHEMA,
        "analyses": {
            "type": "array", "minItems": 1,
            "items": {
                "type": "object",
                "required": ["name", "sample_map", "query_samples", "sets"],
                "additionalProperties": False,
                "properties": {
                    "name": {
                        "type": "string", "pattern": r"^[A-Za-z0-9_.-]+$",
                        "description": "label used in target names and output folders",
                    },
                    "sample_map": {
                        "type": "string",
                        "description": "RFMix sample map: reference sample and "
                                       "population, tab-separated, one per line",
                    },
                    "reference_samples": {
                        **_SAMPLES,
                        "description": "reference samples to extract: a list, or "
                                       "a file with one per line; default: the "
                                       "samples in the sample map",
                    },
                    "query_samples": {
                        **_SAMPLES,
                        "description": "query samples: a list, or a file with "
                                       "one per line",
                    },
                    "sets": {
                        "type": "array", "minItems": 1,
                        "description": "sets of chromosomes, each prepared from "
                                       "its own VCF files (e.g. autosomes, chrX)",
                        "items": {
                            "type": "object",
                            "required": ["name", "vcfs", "chromosomes", "genetic_map"],
                            "additionalProperties": False,
                            "properties": {
                                "name": {
                                    "type": "string", "pattern": r"^[A-Za-z0-9_.-]+$",
                                    "description": "label used in target and file names",
                                },
                                "vcfs": {
                                    "type": ["array", "string"], "minItems": 1,
                                    "items": {"type": "string"},
                                    "description": "VCF/BCF file(s) with the reference "
                                                   "and query samples, concatenated "
                                                   "in this order",
                                },
                                "chromosomes": {
                                    "type": "array", "minItems": 1,
                                    "items": {"type": "string"},
                                    "description": "chromosomes to keep and run RFMix on, "
                                                   "as named in the VCFs",
                                },
                                "genetic_map": {
                                    "type": "string",
                                    "description": "RFMix genetic map: chromosome, "
                                                   "position, cM; tab-separated",
                                },
                                "output_prefix": {
                                    "type": "string", "pattern": r"^[A-Za-z0-9_.-]*$",
                                    "description": "prefix of the RFMix output files "
                                                   "(default: '<set name>_')",
                                },
                            },
                        },
                    },
                    **_SETTINGS,
                    "resources": {**_RESOURCES,
                                  "description": "gwf options per step for this analysis"},
                },
            },
        },
    },
}


# ---------------------------------------------------------------------------
# Target templates
# ---------------------------------------------------------------------------

def _q(values):
    return " ".join(shlex.quote(str(v)) for v in values)


def _sample_file(samples, path):
    """Shell line writing `samples` (a list, or a file name) to `path`."""
    if isinstance(samples, str):
        return f"grep -v '^[[:space:]]*$' {shlex.quote(samples)} | awk '{{print $1}}' > {path}"
    return f"printf '%s\\n' {_q(samples)} > {path}"


def prep(m, vcfs, chromosomes, sample_map, reference_samples, query_samples,
         reference, query, min_maf, options):
    """
    The reference and query samples of a set of chromosomes -> two indexed
    BCF files.
    """
    cores = options.get("cores", 1)
    maf = f"-q {min_maf}:minor " if min_maf is not None else ""
    if reference_samples is None:
        reference_samples = sample_map
    inputs = {"vcfs": list(vcfs)}
    if reference_samples is sample_map:
        inputs["sample_map"] = sample_map
    elif isinstance(reference_samples, str):
        inputs["reference_samples"] = reference_samples
    if isinstance(query_samples, str):
        inputs["query_samples"] = query_samples

    def extract(samples, output):
        return f"""{_sample_file(samples, f"{output}.samples")}
bcftools concat --threads {cores} -Ou {_q(vcfs)} \\
  | bcftools view --threads {cores} -t {shlex.quote(",".join(chromosomes))} \\
      -S {output}.samples --force-samples {maf}-Ob -o {output}.tmp
bcftools index -f {output}.tmp
rm {output}.samples
mv {output}.tmp {output}
mv {output}.tmp.csi {output}.csi"""

    spec = f"""
{m.stamp()}
set -euo pipefail
mkdir -p $(dirname {reference}) $(dirname {query})
{m.run} bash -euo pipefail -c {shlex.quote(extract(reference_samples, reference))}
{m.run} bash -euo pipefail -c {shlex.quote(extract(query_samples, query))}
"""
    return AnonymousTarget(
        inputs=inputs,
        outputs={"reference": reference, "reference_index": reference + ".csi",
                 "query": query, "query_index": query + ".csi"},
        options=options, spec=spec, working_dir=m.workdir)


def rfmix(m, chromosome, query, reference, sample_map, genetic_map, output,
          settings, options):
    """RFMix on one chromosome -> {output}.msp.tsv, .fb.tsv, .rfmix.Q, .sis.tsv"""
    args = [f"-e {settings['em_iterations']}", f"-G {settings['generations']}"]
    if settings["reanalyze_reference"]:
        args.append("--reanalyze-reference")
    if settings["random_seed"] is not None:
        args.append(f"--random-seed={settings['random_seed']}")
    args.append(f"--n-threads={options.get('cores', 1)}")
    if settings["rfmix_args"]:
        args.append(settings["rfmix_args"])
    moves = "\n".join(f"mv {output}.tmp.{ext} {output}.{ext}"
                      for ext in RFMIX_OUTPUTS.values())
    spec = f"""
{m.stamp()}
set -euo pipefail
mkdir -p $(dirname {output})
{m.run} rfmix -f {query} -r {reference} -m {sample_map} -g {genetic_map} \\
    -o {output}.tmp --chromosome={shlex.quote(chromosome)} {" ".join(args)}
{moves}
"""
    return AnonymousTarget(
        inputs={"query": query, "reference": reference,
                "sample_map": sample_map, "genetic_map": genetic_map},
        outputs={key: f"{output}.{ext}" for key, ext in RFMIX_OUTPUTS.items()},
        options=options, spec=spec, working_dir=m.workdir)


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def build(gwf, config, *, prefix=DEFAULT_PREFIX, output_dir=DEFAULT_OUTPUT_DIR,
          run_prefix=None):
    """
    Add this module's targets to `gwf` and return them as
    {step: [target, ...]}, for parents to depend on by name.

    Steps and their outputs, per analysis and set:

    - `prep` (target `<prefix>_prep_<analysis>_<set>`): `reference`,
      `query` and their indexes `reference_index`, `query_index`:
      {output_dir}/{analysis}/{set}_ref.bcf and {set}_query.bcf (+ .csi)
    - `rfmix` (target `<prefix>_rfmix_<analysis>_<set>_<chromosome>`), one per
      chromosome: `msp`, `fb`, `Q`, `sis`:
      {output_dir}/{analysis}/{output_prefix}{chromosome}.msp.tsv, .fb.tsv,
      .rfmix.Q, .sis.tsv

    `notebooks` (`notebook`) runs the module's standard notebooks for each
    analysis: {output_dir}/notebooks/{analysis}/nb01_summary.ipynb, ...

    `config` is the module's section of analyses.yml (see SCHEMA). Target
    names start with `prefix`. `run_prefix` replaces the command prefix that
    runs the tools in this module's pixi `tool` environment.
    """
    m = gm.Module(COMPONENT_DIR, gwf, config, SCHEMA, prefix=prefix,
                  output_dir=output_dir, run_prefix=run_prefix)
    targets = defaultdict(list)

    for analysis in m.config["analyses"]:
        name = analysis["name"]
        settings = {key: analysis.get(key, m.config[key]) for key in _SETTINGS}
        set_names = [s["name"] for s in analysis["sets"]]
        dupes = sorted({s for s in set_names if set_names.count(s) > 1})
        if dupes:
            raise gm.ConfigError(f"{prefix}: analysis {name}: set names must "
                                 f"be unique: {dupes}")

        results = {key: defaultdict(dict) for key in RFMIX_OUTPUTS}
        for chrom_set in analysis["sets"]:
            set_name = chrom_set["name"]
            vcfs = chrom_set["vcfs"]
            vcfs = [vcfs] if isinstance(vcfs, str) else vcfs
            chromosomes = chrom_set["chromosomes"]

            prepared = gwf.target_from_template(
                m.target_name("prep", name, set_name),
                prep(m, vcfs, chromosomes, analysis["sample_map"],
                     analysis.get("reference_samples"), analysis["query_samples"],
                     m.path(name, f"{set_name}_ref.bcf"),
                     m.path(name, f"{set_name}_query.bcf"),
                     settings["min_maf"],
                     m.resources("prep", analysis, cores=2, memory="8g",
                                 walltime="04:00:00")))
            targets["prep"].append(prepared)

            output_prefix = chrom_set.get("output_prefix", f"{set_name}_")
            for chromosome in chromosomes:
                run = gwf.target_from_template(
                    m.target_name("rfmix", name, set_name, chromosome),
                    rfmix(m, chromosome, prepared.outputs["query"],
                          prepared.outputs["reference"], analysis["sample_map"],
                          chrom_set["genetic_map"],
                          m.path(name, f"{output_prefix}{chromosome}"), settings,
                          m.resources("rfmix", analysis, cores=10, memory="200g",
                                      walltime="12:00:00")))
                targets["rfmix"].append(run)
                for key in results:
                    results[key][set_name][chromosome] = run.outputs[key]

        files = {key: analysis[key] for key in ("sample_map", "reference_samples", "query_samples")
                 if isinstance(analysis.get(key), str)}
        targets["notebooks"] += m.notebooks(analysis, {
            "nb01_summary.ipynb": {**files, **results},
        }, memory="4g", walltime="00:30:00")

    return dict(targets)


# ---------------------------------------------------------------------------
# Earlier interface
# ---------------------------------------------------------------------------

def rfmix_workflow(gwf=None, analyzes=None, output_dir=None, vcf_files=None,
                   autosome_rec_map=None, x_rec_map=None, *,
                   autosomes=None, account=None, prefix=DEFAULT_PREFIX):
    """
    The module's earlier Python interface, kept for parent workflows that
    still use it; new ones should list the module in their analyses.yml.

    `analyzes`: [{"analysis": name, "ref_samples": [...],
    "query_samples": [...]}, ...]. `vcf_files` maps chr1..chr20 (or
    `autosomes`), "chrX" (females only) and "chrX_all" to VCF files. The
    sample map must be at {output_dir}/{analysis}/ref_names.txt, as before.
    Output files and the keys of the returned dict are as before; target
    names are new.

    Returns (gwf, {"prep_auto", "prep_x_female", "prep_x_all", "rfmix_auto",
    "rfmix_x_female", "rfmix_x_all": [targets]}).
    """
    from gwf import Workflow

    if gwf is None:
        gwf = Workflow(working_dir=os.getcwd())
    output_dir = (output_dir or DEFAULT_OUTPUT_DIR).rstrip("/")
    autosomes = autosomes or [f"chr{i}" for i in range(1, 21)]
    resources = {"prep": {"cores": 2, "memory": "30g", "walltime": "4:00:00"},
                 "rfmix": {"cores": 10, "memory": "200g", "walltime": "12:00:00"}}
    if account:
        for options in resources.values():
            options["account"] = account

    analyses = []
    for a in analyzes or []:
        name = a["analysis"]
        analyses.append({
            "name": name,
            "sample_map": f"{output_dir}/{name}/ref_names.txt",
            "reference_samples": list(a["ref_samples"]),
            "query_samples": list(a["query_samples"]),
            "sets": [
                {"name": "aut", "vcfs": [vcf_files[c] for c in autosomes],
                 "chromosomes": autosomes, "genetic_map": autosome_rec_map,
                 "output_prefix": ""},
                {"name": "X_female", "vcfs": [vcf_files["chrX"]],
                 "chromosomes": ["chrX"], "genetic_map": x_rec_map,
                 "output_prefix": "female_"},
                {"name": "X_all", "vcfs": [vcf_files["chrX_all"]],
                 "chromosomes": ["chrX"], "genetic_map": x_rec_map,
                 "output_prefix": "all_"},
            ],
        })
    built = build(gwf, {"analyses": analyses, "resources": resources, "notebooks": False},
                  prefix=prefix, output_dir=output_dir)

    keys = {}
    for a in analyses:
        for chrom_set, suffix in zip(a["sets"], ("auto", "x_female", "x_all")):
            keys[gm.target_name(prefix, "prep", a["name"], chrom_set["name"])] = f"prep_{suffix}"
            for chromosome in chrom_set["chromosomes"]:
                keys[gm.target_name(prefix, "rfmix", a["name"], chrom_set["name"],
                                    chromosome)] = f"rfmix_{suffix}"
    targets = defaultdict(list)
    for step_targets in built.values():
        for target in step_targets:
            targets[keys[target.name]].append(target)
    return gwf, targets
