"""
Tests for the module's configuration and targets, and for _gwfmodule.

They build the workflow in a temporary folder (nothing runs). Run them with
`pixi run test`. Keep the tests of _gwfmodule as they are (they belong to the
template) and change the rest to fit your analysis.
"""

import contextlib
import importlib.util
import json
import os
import subprocess
import sys
import warnings
from pathlib import Path

import pytest
import yaml
from gwf import Workflow

ROOT = Path(__file__).parent.parent.resolve()


def _load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


ENTRY = _load(ROOT / "rfmix_workflow.py", "_test_entry")
gm = ENTRY.gm


@pytest.fixture(autouse=True)
def allow_dirty(monkeypatch):
    # Tests run on working trees with uncommitted changes.
    monkeypatch.setenv(gm.ALLOW_DIRTY_VAR, "1")


EXAMPLE = "data/example"


def example_section():
    config = yaml.safe_load((ROOT / "analyses.yml").read_text())
    section = dict(config["modules"]["rfmix"])
    for key in ("path", "output_dir", "run_prefix"):
        section.pop(key, None)
    # paths in a temporary working dir: point them back at the repository
    for analysis in section["analyses"]:
        for key in ("sample_map", "query_samples", "reference_samples"):
            if isinstance(analysis.get(key), str):
                analysis[key] = str(ROOT / analysis[key])
        for s in analysis["sets"]:
            vcfs = s["vcfs"]
            s["vcfs"] = ([str(ROOT / v) for v in vcfs] if isinstance(vcfs, list)
                         else str(ROOT / vcfs))
            s["genetic_map"] = str(ROOT / s["genetic_map"])
    return section


def one_analysis(**changes):
    analysis = {
        "name": "a",
        "sample_map": str(ROOT / EXAMPLE / "sample_map.tsv"),
        "query_samples": ["C1", "C2"],
        "sets": [{"name": "aut",
                  "vcfs": [str(ROOT / EXAMPLE / "chr1.vcf.gz"),
                           str(ROOT / EXAMPLE / "chr2.vcf.gz")],
                  "chromosomes": ["chr1", "chr2"],
                  "genetic_map": str(ROOT / EXAMPLE / "genetic_map.tsv")}],
    }
    analysis.update(changes)
    return analysis


def build(tmp_path, section=None, **kwargs):
    gwf = Workflow(working_dir=str(tmp_path))
    with _nowarn():
        targets = ENTRY.build(gwf, section or example_section(),
                              prefix="mod", output_dir="steps/mod", **kwargs)
    return gwf, targets


@contextlib.contextmanager
def _nowarn():
    # e.g. "tool environment not installed" in a fresh checkout
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        yield


# -- this module ---------------------------------------------------------

def test_example_config_is_valid():
    gm.validate(example_section(), ENTRY.SCHEMA)


def test_example_data_matches_its_config():
    samples = [line.split("\t")[0] for line in
               (ROOT / EXAMPLE / "sample_map.tsv").read_text().splitlines()]
    query = (ROOT / EXAMPLE / "query_samples.txt").read_text().split()
    assert len(samples) == 20 and len(query) == 5
    assert not set(samples) & set(query)
    chroms = {line.split("\t")[0] for line in
              (ROOT / EXAMPLE / "genetic_map.tsv").read_text().splitlines()}
    assert chroms == {"chr1", "chr2", "chrX"}


def test_targets_are_prefixed_and_write_under_output_dir(tmp_path):
    gwf, targets = build(tmp_path)
    assert set(targets) == {"prep", "rfmix", "notebooks"}
    assert sorted(gwf.targets) == [
        "mod_notebooks_example_nb01_summary", "mod_prep_example_X", "mod_prep_example_aut",
        "mod_rfmix_example_X_chrX", "mod_rfmix_example_aut_chr1",
        "mod_rfmix_example_aut_chr2"]
    for name, target in gwf.targets.items():
        for path in target.flattened_outputs():
            assert (tmp_path / path).resolve().is_relative_to((tmp_path / "steps/mod").resolve())


def test_output_paths(tmp_path):
    gwf, targets = build(tmp_path)
    prep = gwf.targets["mod_prep_example_aut"]
    assert prep.outputs == {
        "reference": "steps/mod/example/aut_ref.bcf",
        "reference_index": "steps/mod/example/aut_ref.bcf.csi",
        "query": "steps/mod/example/aut_query.bcf",
        "query_index": "steps/mod/example/aut_query.bcf.csi"}
    run = gwf.targets["mod_rfmix_example_X_chrX"]
    assert run.outputs == {
        "msp": "steps/mod/example/X_chrX.msp.tsv",
        "fb": "steps/mod/example/X_chrX.fb.tsv",
        "Q": "steps/mod/example/X_chrX.rfmix.Q",
        "sis": "steps/mod/example/X_chrX.sis.tsv"}
    assert run.inputs["query"] == "steps/mod/example/X_query.bcf"
    assert run.inputs["reference"] == "steps/mod/example/X_ref.bcf"


def test_output_prefix(tmp_path):
    analysis = one_analysis()
    analysis["sets"][0]["output_prefix"] = ""
    gwf, targets = build(tmp_path, {"analyses": [analysis]})
    assert gwf.targets["mod_rfmix_a_aut_chr1"].outputs["msp"] == "steps/mod/a/chr1.msp.tsv"


def test_specs_run_in_tool_env_and_are_stamped(tmp_path):
    gwf, targets = build(tmp_path)
    for target in gwf.targets.values():
        if target in targets["notebooks"]:
            continue  # they have an environment of their own
        assert "run --frozen" in target.spec and "-e tool" in target.spec
        assert "pixi.lock sha256" in target.spec


def test_specs_do_not_depend_on_location(tmp_path):
    # Specs must not contain the absolute path of the project, or gwf would
    # rerun everything when the project is moved or cloned elsewhere.
    gwf, targets = build(tmp_path, run_prefix=None)
    for target in gwf.targets.values():
        assert str(tmp_path) not in target.spec


def test_outputs_are_moved_into_place(tmp_path):
    gwf, targets = build(tmp_path)
    prep = gwf.targets["mod_prep_example_aut"].spec
    assert "-o steps/mod/example/aut_ref.bcf.tmp" in prep
    assert "mv steps/mod/example/aut_ref.bcf.tmp steps/mod/example/aut_ref.bcf" in prep
    run = gwf.targets["mod_rfmix_example_aut_chr1"].spec
    assert "-o steps/mod/example/aut_chr1.tmp " in run
    for ext in ("msp.tsv", "fb.tsv", "rfmix.Q", "sis.tsv"):
        assert f"mv steps/mod/example/aut_chr1.tmp.{ext} steps/mod/example/aut_chr1.{ext}" in run


def test_prep_command(tmp_path):
    gwf, targets = build(tmp_path)
    spec = gwf.targets["mod_prep_example_aut"].spec
    assert "chr1.vcf.gz" in spec and "chr2.vcf.gz" in spec
    assert "-t chr1,chr2" in spec
    assert "-q 0.01:minor" in spec
    # reference samples from the sample map, query samples from the file
    assert "sample_map.tsv | awk" in spec and "query_samples.txt | awk" in spec
    inputs = gwf.targets["mod_prep_example_aut"].inputs
    assert set(inputs) == {"vcfs", "sample_map", "query_samples"}


def test_inline_samples_and_no_maf_filter(tmp_path):
    analysis = one_analysis(reference_samples=["A1", "B1"], min_maf=None)
    gwf, targets = build(tmp_path, {"analyses": [analysis]})
    spec = gwf.targets["mod_prep_a_aut"].spec
    assert "printf" in spec and "A1 B1" in spec and "C1 C2" in spec
    assert ":minor" not in spec
    assert set(gwf.targets["mod_prep_a_aut"].inputs) == {"vcfs"}


def test_rfmix_command_settings(tmp_path):
    gwf, targets = build(tmp_path)
    spec = gwf.targets["mod_rfmix_example_aut_chr2"].spec
    assert "--chromosome=chr2" in spec
    assert "-e 3 -G 30 --reanalyze-reference --n-threads=1" in spec
    assert "-m " in spec and "sample_map.tsv" in spec
    assert "-g " in spec and "genetic_map.tsv" in spec

    analysis = one_analysis(reanalyze_reference=False, random_seed=7,
                            rfmix_args="--trees=50",
                            resources={"rfmix": {"cores": 4}})
    gwf, targets = build(tmp_path, {"analyses": [analysis], "em_iterations": 1})
    spec = gwf.targets["mod_rfmix_a_aut_chr1"].spec
    assert "-e 1 -G 100 --random-seed=7 --n-threads=4 --trees=50" in spec
    assert "--reanalyze-reference" not in spec


def test_resources(tmp_path):
    gwf, targets = build(tmp_path, {"analyses": [one_analysis()],
                                    "resources": {"prep": {"memory": "16g"}}})
    assert gwf.targets["mod_prep_a_aut"].options["memory"] == "16g"
    assert gwf.targets["mod_prep_a_aut"].options["cores"] == 2
    assert gwf.targets["mod_rfmix_a_aut_chr1"].options["cores"] == 10


def test_unknown_key_is_rejected(tmp_path):
    section = example_section()
    section["analyses"][0]["generation"] = 5
    with pytest.raises(gm.ConfigError, match="unknown key 'generation'"):
        build(tmp_path, section)


def test_missing_keys_are_reported(tmp_path):
    analysis = one_analysis()
    del analysis["sample_map"]
    del analysis["sets"][0]["genetic_map"]
    with pytest.raises(gm.ConfigError) as e:
        build(tmp_path, {"analyses": [analysis]})
    assert "'sample_map'" in str(e.value) and "'genetic_map'" in str(e.value)


def test_duplicate_names_are_rejected(tmp_path):
    section = {"analyses": [one_analysis(), one_analysis()]}
    with pytest.raises(gm.ConfigError, match="unique"):
        build(tmp_path, section)
    analysis = one_analysis()
    analysis["sets"].append(dict(analysis["sets"][0]))
    with pytest.raises(gm.ConfigError, match="set names must be unique"):
        build(tmp_path, {"analyses": [analysis]})


def test_records_are_written(tmp_path):
    build(tmp_path)
    out = tmp_path / "steps/mod"
    assert (out / "config.yml").exists()
    assert (out / "provenance.json").exists()
    history = (out / "provenance-history.jsonl").read_text().splitlines()
    build(tmp_path)  # unchanged: no new history line
    assert (out / "provenance-history.jsonl").read_text().splitlines() == history


def test_earlier_interface(tmp_path):
    autosomes = ["chr1", "chr2"]
    vcf_files = {c: f"vcf/{c}.vcf.gz" for c in [*autosomes, "chrX", "chrX_all"]}
    with _nowarn():
        gwf, targets = ENTRY.rfmix_workflow(
            gwf=Workflow(working_dir=str(tmp_path)),
            analyzes=[{"analysis": "baboons", "ref_samples": ["r1", "r2"],
                       "query_samples": ["q1"]}],
            output_dir="steps/rfmix/", vcf_files=vcf_files,
            autosome_rec_map="maps/aut.txt", x_rec_map="maps/x.txt",
            autosomes=autosomes, account="myaccount")
    assert {k: len(v) for k, v in targets.items()} == {
        "prep_auto": 1, "prep_x_female": 1, "prep_x_all": 1,
        "rfmix_auto": 2, "rfmix_x_female": 1, "rfmix_x_all": 1}
    prep = targets["prep_auto"][0]
    assert prep.outputs["reference"] == "steps/rfmix/baboons/aut_ref.bcf"
    assert prep.outputs["query"] == "steps/rfmix/baboons/aut_query.bcf"
    assert prep.options["memory"] == "30g" and prep.options["account"] == "myaccount"
    assert [t.outputs["msp"] for t in targets["rfmix_auto"]] == [
        "steps/rfmix/baboons/chr1.msp.tsv", "steps/rfmix/baboons/chr2.msp.tsv"]
    assert targets["rfmix_x_female"][0].outputs["msp"] == "steps/rfmix/baboons/female_chrX.msp.tsv"
    assert targets["rfmix_x_all"][0].outputs["msp"] == "steps/rfmix/baboons/all_chrX.msp.tsv"
    assert targets["rfmix_x_all"][0].inputs["sample_map"] == "steps/rfmix/baboons/ref_names.txt"
    assert targets["prep_x_all"][0].inputs["vcfs"] == ["vcf/chrX_all.vcf.gz"]


# -- _gwfmodule (template) -----------------------------------------------

def test_validate_fills_defaults_and_reports_all_errors():
    schema = {"type": "object", "required": ["a"],
              "properties": {"a": {"type": "integer", "minimum": 1},
                             "b": {"type": "string", "default": "x"}},
              "additionalProperties": False}
    assert gm.validate({"a": 2}, schema) == {"a": 2, "b": "x"}
    with pytest.raises(gm.ConfigError) as e:
        gm.validate({"a": 0, "c": 1}, schema)
    assert "less than 1" in str(e.value) and "unknown key 'c'" in str(e.value)
    with pytest.raises(gm.ConfigError, match="expected integer"):
        gm.validate({"a": True}, schema)


def test_write_if_changed(tmp_path):
    p = tmp_path / "f.txt"
    assert gm.write_if_changed(p, "a")
    assert not gm.write_if_changed(p, "a")
    assert gm.write_if_changed(p, "b")


def test_stamp_changes_with_content(tmp_path):
    gwf = Workflow(working_dir=str(tmp_path))
    with _nowarn():
        m = gm.Module(ROOT, gwf, {}, {"type": "object"}, prefix="x", output_dir="out")
    f = tmp_path / "script.py"
    f.write_text("print(1)")
    before = m.stamp(f)
    f.write_text("print(2)")
    assert m.stamp(f) != before


def test_dirty_repository_is_refused(tmp_path, monkeypatch):
    monkeypatch.delenv(gm.ALLOW_DIRTY_VAR)
    state = {"dirty": True, "changes": [" M file.py"]}
    with pytest.raises(gm.DirtyRepositoryError):
        gm._check_clean("Module x", state)
    gm._check_clean("Module x", {"dirty": False, "changes": []})


def test_target_name_is_valid():
    assert gm.target_name("my-mod", "gc", "a b") == "my_mod_gc_a_b"
    assert gm.target_name("1x") == "_1x"


def test_workflow_from_yaml_with_references(tmp_path):
    (tmp_path / "analyses.yml").write_text(yaml.safe_dump({
        "modules": {
            "first": {"path": str(ROOT), "analyses": [one_analysis()]},
            "second": {"path": str(ROOT), "output_dir": "steps/second",
                       "analyses": [one_analysis(
                           name="b", sample_map="@first:prep/a_aut:query")]},
        }}))
    with _nowarn():
        gwf, targets = gm.workflow_from_yaml(tmp_path / "analyses.yml")
    query = targets["first"]["prep"][0].outputs["query"]
    assert targets["second"]["rfmix"][0].inputs["sample_map"] == query
    assert "first_prep_a_aut" in gwf.targets and "second_rfmix_b_aut_chr2" in gwf.targets


def test_bad_reference_is_reported():
    with pytest.raises(gm.ConfigError, match="no module"):
        gm.resolve_refs("@nope:gc", {})
    assert gm.resolve_refs("@@literal", {}) == "@literal"


def test_workflow_from_yaml_with_root(tmp_path):
    # e.g. a smoke-run configuration in a subfolder (GWF_ANALYSES), whose
    # paths are relative to the workflow folder
    (tmp_path / "smoke").mkdir()
    (tmp_path / "smoke/analyses.yml").write_text(yaml.safe_dump({
        "modules": {"m": {"path": str(ROOT), "output_dir": "steps/m",
                          "analyses": [one_analysis(
                              sample_map="data/example/sample_map.tsv")]}}}))
    with _nowarn():
        gwf, targets = gm.workflow_from_yaml(tmp_path / "smoke/analyses.yml",
                                             root=tmp_path)
    assert gwf.working_dir == str(tmp_path)
    assert (tmp_path / "steps/m/provenance.json").exists()


def summary_params(tmp_path, analysis="example"):
    return json.loads((tmp_path / f"steps/mod/notebooks/{analysis}/nb01_summary.json").read_text())


def test_summary_notebook(tmp_path):
    gwf, targets = build(tmp_path)
    assert [t.name for t in targets["notebooks"]] == ["mod_notebooks_example_nb01_summary"]
    inputs = summary_params(tmp_path)["inputs"]
    assert inputs["sample_map"].endswith("sample_map.tsv")
    assert inputs["Q"]["aut"] == {c: f"steps/mod/example/aut_{c}.rfmix.Q" for c in ("chr1", "chr2")}
    assert set(inputs["msp"]) == {"aut", "X"}
    assert not build(tmp_path, {**example_section(), "notebooks": False})[1]["notebooks"]


# A module whose targets follow from a table, and a project step that makes
# the table: what Module.table is for.
TABLE_MODULE = """
import importlib.util
from pathlib import Path

from gwf import AnonymousTarget

HERE = Path(__file__).parent.resolve()
spec = importlib.util.spec_from_file_location("_gm_of_" + HERE.name, {helpers!r})
gm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gm)


def build(gwf, config, *, prefix, output_dir, run_prefix=None):
    m = gm.Module(HERE, gwf, config, {{"type": "object"}}, prefix=prefix,
                  output_dir=output_dir, run_prefix="")

    def target(step, name, inputs, output):
        return gwf.target_from_template(m.target_name(step, name), AnonymousTarget(
            inputs=inputs, outputs={{"out": m.path(output)}}, options={{}}, spec="",
            working_dir=m.workdir))

    if "record" in m.config:
        return {{"table": [target("table", "all", [m.config["record"]], "table.txt")]}}
    targets = {{}}
    for a in m.config["analyses"]:
        rows = m.table(a["table"], read=lambda p: Path(p).read_text().split(),
                       analysis=a["name"])
        for row in rows or []:
            targets.setdefault("row", []).append(
                target("row", f"{{a['name']}}_{{row}}", [a["table"]], f"{{a['name']}}/{{row}}"))
    return targets
"""


@pytest.fixture
def tables(tmp_path):
    """Defines a workflow of such modules; returns ({module: targets}, warnings)."""
    for name in ("maker", "user"):
        (tmp_path / name).mkdir()
        (tmp_path / name / f"{name}_workflow.py").write_text(
            TABLE_MODULE.format(helpers=str(ROOT / "_gwfmodule.py")))
    (tmp_path / "record.txt").write_text("")

    def define(**modules):
        config = {"modules": {"maker": {"path": "maker", "record": "record.txt"}, **modules}}
        (tmp_path / "analyses.yml").write_text(yaml.safe_dump(config, sort_keys=False))
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            _, targets = gm.workflow_from_yaml(tmp_path / "analyses.yml")
        return targets, [str(w.message) for w in caught if "waits" in str(w.message)]

    return define


def _write(path, text, mtime):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    os.utime(path, (mtime, mtime))


MADE = "steps/maker/table.txt"
USER = {"path": "user", "analyses": [{"name": "a", "table": MADE}]}


def test_table_is_waited_for_until_it_is_made(tables, tmp_path):
    targets, waits = tables(user=USER)
    assert targets["user"] == {} and "table" in targets["maker"]
    assert len(waits) == 1
    assert "user: analysis a waits" in waits[0]
    assert f"{MADE} does not exist yet: maker_table_all makes it" in waits[0]

    _write(tmp_path / "record.txt", "", 1000)
    _write(tmp_path / MADE, "x y", 1000)
    targets, waits = tables(user=USER)
    assert [t.name for t in targets["user"]["row"]] == ["user_row_a_x", "user_row_a_y"]
    assert not waits


def test_outdated_table_is_waited_for(tables, tmp_path):
    _write(tmp_path / MADE, "x", 1000)
    _write(tmp_path / "record.txt", "", 1001)
    targets, waits = tables(user=USER)
    assert targets["user"] == {} and "out of date" in waits[0]


def test_table_made_from_an_outdated_table_is_waited_for(tables, tmp_path):
    second = {"path": "maker", "record": MADE}
    user = {"path": "user", "analyses": [{"name": "a", "table": "steps/second/table.txt"}]}
    _write(tmp_path / MADE, "x", 1000)
    _write(tmp_path / "steps/second/table.txt", "x", 1002)
    _write(tmp_path / "record.txt", "", 1001)
    assert tables(second=second, user=user)[0]["user"] == {}
    _write(tmp_path / "record.txt", "", 999)
    assert "row" in tables(second=second, user=user)[0]["user"]


def test_table_that_nothing_makes_is_read_or_an_error(tables, tmp_path):
    user = {"path": "user", "analyses": [{"name": "a", "table": "mine.txt"}]}
    # a ValueError: the module raises the ConfigError of its own copy
    with pytest.raises(ValueError, match="user: analysis a: mine.txt does not exist"):
        tables(user=user)
    _write(tmp_path / "mine.txt", "x", 1000)
    targets, waits = tables(user=user)
    assert len(targets["user"]["row"]) == 1 and not waits


def test_references_to_waiting_targets_wait(tables, tmp_path):
    _write(tmp_path / "mine.txt", "x", 1000)
    user = {"path": "user", "analyses": [{"name": "a", "table": MADE},
                                         {"name": "b", "table": "mine.txt"}]}
    _write(tmp_path / "steps/user/b/x", "z", 1000)
    later = {"path": "user", "analyses": [
        {"name": "of_a", "table": "@user:row/a_x:out"},
        {"name": "of_b", "table": "@user:row/b_x:out"}]}
    every = {"path": "maker", "record": "@user:row:out"}  # of a and b: incomplete
    last = {"path": "user", "analyses": [{"name": "c", "table": "@later:row/of_a_z:out"}]}
    targets, waits = tables(user=user, later=later, every=every, last=last)
    assert [t.name for t in targets["later"]["row"]] == ["later_row_of_b_z"]
    assert targets["every"] == {} and targets["last"] == {}
    assert len(waits) == 4 and all("maker_table_all makes it" in w for w in waits)


def test_wrong_reference_is_an_error_when_nothing_waits(tables, tmp_path):
    _write(tmp_path / "mine.txt", "x", 1000)
    user = {"path": "user", "analyses": [{"name": "b", "table": "mine.txt"}]}
    later = {"path": "user", "analyses": [{"name": "c", "table": "@user:row/nope:out"}]}
    with pytest.raises(gm.ConfigError, match="no target user_row_nope"):
        tables(user=user, later=later)


# -- notebooks -----------------------------------------------------------

def _notebook(path, *sources, outputs=(), text="Title"):
    path.parent.mkdir(parents=True, exist_ok=True)
    cells = [{"cell_type": "markdown", "id": "t", "metadata": {}, "source": [text]}]
    cells += [{"cell_type": "code", "id": f"c{i}", "metadata": {}, "source": [s],
               "execution_count": None, "outputs": list(outputs)}
              for i, s in enumerate(sources)]
    path.write_text(json.dumps({"cells": cells, "metadata": {}, "nbformat": 4,
                                "nbformat_minor": 5}))


STREAM = {"output_type": "stream", "name": "stdout", "text": ["1"]}


def test_every_standard_notebook_must_be_named(tmp_path):
    module = tmp_path / "module"
    (module / "tools").mkdir(parents=True)
    (module / "tools/run_notebook.py").write_text("")
    for name in ("nb02_b", "nb01_a", "scratch"):
        _notebook(module / f"notebooks/{name}.ipynb", "1")
    gwf = Workflow(working_dir=str(tmp_path))
    with _nowarn():
        m = gm.Module(module, gwf, {"rate": 1}, {"type": "object"}, prefix="x",
                      output_dir="steps/x")
        with pytest.raises(gm.ConfigError, match="nb02_b"):
            m.notebooks({"name": "a"}, {"nb01_a.ipynb": {}})
        first, second = m.notebooks({"name": "a"}, {
            "nb02_b.ipynb": {}, "nb01_a.ipynb": {"t": ["one", "two"], "none": None}})
    assert first.name == "x_notebooks_a_nb01_a"
    assert first.inputs["files"] == ["one", "two"] and first.inputs["earlier"] == []
    assert second.inputs["earlier"] == [first.outputs["notebook"]]
    params = json.loads((tmp_path / "steps/x/notebooks/a/nb01_a.json").read_text())
    assert params["config"] == {"rate": 1, "name": "a"}


def test_notebook_names(tmp_path):
    for name in ("nb10_c", "nb02_b", "example"):
        _notebook(tmp_path / f"{name}.ipynb")
    assert gm.find_notebooks(tmp_path) == ["nb02_b.ipynb", "nb10_c.ipynb"]
    _notebook(tmp_path / "nb3_x.ipynb")
    with pytest.raises(gm.ConfigError, match="nb3_x"):
        gm.find_notebooks(tmp_path)


def test_notebook_hash_is_of_the_code(tmp_path):
    runner = _load(ROOT / "tools/run_notebook.py", "_test_runner")
    a, b = tmp_path / "a.ipynb", tmp_path / "b.ipynb"
    _notebook(a, "x = 'æ'")
    _notebook(b, "x = 'æ'", outputs=[STREAM], text="Other text")
    assert gm.notebook_hash(a) == gm.notebook_hash(b) == runner.code_hash(runner.read(a))
    _notebook(b, "x = 2")
    assert gm.notebook_hash(a) != gm.notebook_hash(b)


def _git(folder, *args):
    subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@example.com",
                    "-C", str(folder), *args], check=True, capture_output=True)


def test_new_outputs_of_a_notebook_are_not_changes(tmp_path):
    nb = tmp_path / "notebooks/nb01_a.ipynb"
    _notebook(nb, "print(1)")
    _git(tmp_path, "init", "-q")
    _git(tmp_path, "add", "-A")
    _git(tmp_path, "commit", "-qm", "x")
    _notebook(nb, "print(1)", outputs=[STREAM])
    assert not gm.git_state(tmp_path)["dirty"]
    _git(tmp_path, "add", "-A")
    assert not gm.git_state(tmp_path)["dirty"]
    _notebook(nb, "print(1)", outputs=[STREAM], text="Other text")
    assert gm.git_state(tmp_path)["dirty"]
    _notebook(nb, "print(2)")
    assert gm.git_state(tmp_path)["dirty"]


@pytest.fixture
def project(tmp_path):
    """Defines a project that uses this module and has its own notebooks."""
    (tmp_path / "tools").mkdir()
    (tmp_path / "tools/run_notebook.py").write_text("")

    def define(entries, names=("nb01_a", "nb02_b"), **section):
        for name in names:
            _notebook(tmp_path / f"notebooks/{name}.ipynb", "1")
        config = {"modules": {"mod": {"path": str(ROOT), **example_section(), **section}}}
        if entries is not None:
            config["notebooks"] = entries
        (tmp_path / "analyses.yml").write_text(yaml.safe_dump(config))
        with _nowarn():
            return gm.workflow_from_yaml(tmp_path / "analyses.yml")[0].targets

    return define


def test_project_notebooks_run_in_place_in_order(project, tmp_path):
    entries = {"nb02_b.ipynb": {"inputs": {"s": "@mod:notebooks:notebook"}},
               "nb01_a.ipynb": {"inputs": {}}}
    targets = project(entries)
    first, second = targets["notebooks_nb01_a"], targets["notebooks_nb02_b"]
    assert second.inputs["earlier"] == [first.outputs["done"]]
    standard = gm.find_notebooks(ROOT / "notebooks")
    assert len(second.inputs["files"]) == len(example_section()["analyses"]) * len(standard)
    assert "--in-place" in first.spec and str(tmp_path) not in first.spec
    # the notebook changes when it runs, so gwf must not follow the file
    assert not any(p.endswith("nb01_a.ipynb") for p in
                   first.flattened_inputs() + first.flattened_outputs())
    _notebook(tmp_path / "notebooks/nb01_a.ipynb", "1", outputs=[STREAM])
    assert project(entries, names=())["notebooks_nb01_a"].spec == first.spec
    _notebook(tmp_path / "notebooks/nb01_a.ipynb", "2")
    assert project(entries, names=())["notebooks_nb01_a"].spec != first.spec


def test_a_shared_sample_table_goes_to_all_notebooks(tmp_path):
    def define(**config):
        (tmp_path / "analyses.yml").write_text(yaml.safe_dump(
            {"modules": {"mod": {"path": str(ROOT), **example_section()}}, **config}))
        with _nowarn():
            return gm.workflow_from_yaml(tmp_path / "analyses.yml")[0].targets

    (tmp_path / "tools").mkdir()
    (tmp_path / "tools/run_notebook.py").write_text("")
    _notebook(tmp_path / "notebooks/nb01_a.ipynb", "1")
    entries = {"notebooks": {"nb01_a.ipynb": {}}}
    without = define(**entries)
    targets = define(**entries, sample_table={"path": "samples.tsv", "columns": {"sample": "ID"}})
    changed = {n for n in targets if targets[n].spec != without[n].spec}
    assert changed == {n for n in targets if "notebooks_" in n}  # the analyses do not rerun
    assert all("samples.tsv" in targets[n].inputs["files"] for n in changed)
    params = json.loads((tmp_path / "steps/notebooks/nb01_a.json").read_text())
    assert params["inputs"] == {"sample_table": "samples.tsv"}
    assert params["sample_columns"] == {"sample": "ID"}
    define(**entries, sample_table="samples.tsv")
    params = json.loads((tmp_path / "steps/notebooks/nb01_a.json").read_text())
    assert params["sample_columns"] == {}
    with pytest.raises(gm.ConfigError, match="sample_table"):
        define(**entries, sample_table={"columns": {}})


@pytest.mark.parametrize("entries, message", [
    (None, "nb01_a.ipynb, nb02_b.ipynb"),
    ({"nb01_a.ipynb": {}}, "nb02_b.ipynb read"),
    ({"nb01_a.ipynb": {}, "nb02_b.ipynb": {}, "nb03_c.ipynb": {}}, "nb03_c"),
    ({"nb01_a.ipynb": {"like": "mod/nope/nb01_x"}, "nb02_b.ipynb": {}}, "no such standard"),
])
def test_wrong_project_notebooks_are_errors(project, entries, message):
    with pytest.raises(gm.ConfigError, match=message):
        project(entries)


@pytest.mark.filterwarnings("ignore")
def test_project_notebooks_wait_with_their_inputs(tables, tmp_path):
    (tmp_path / "tools").mkdir()
    (tmp_path / "tools/run_notebook.py").write_text("")
    tables(user=USER)  # writes analyses.yml
    for name in ("nb01_a", "nb02_b", "nb03_c"):
        _notebook(tmp_path / f"notebooks/{name}.ipynb", "1")
    config = yaml.safe_load((tmp_path / "analyses.yml").read_text())
    config["notebooks"] = {"nb01_a.ipynb": {}, "nb03_c.ipynb": {},
                           "nb02_b.ipynb": {"inputs": {"rows": "@user:row:out"}}}
    (tmp_path / "analyses.yml").write_text(yaml.safe_dump(config, sort_keys=False))
    with pytest.warns(UserWarning, match="nb02_b .and the later ones. waits"):
        gwf, _ = gm.workflow_from_yaml(tmp_path / "analyses.yml")
    assert [n for n in gwf.targets if n.startswith("notebooks_")] == ["notebooks_nb01_a"]


# -- tools/gwf2dot.py ------------------------------------------------------

def _arrows(text):
    return {tuple(line.strip(" ;").replace('"', "").split(" -> "))
            for line in text.splitlines() if " -> " in line}


def _drawn(needs, modules, **kwargs):
    class Target:
        spec = ""

        def __init__(self, name):
            self.name = name
    modules = {m: {s: [Target(n) for n in names] for s, names in steps.items()}
               for m, steps in modules.items()}
    return _load(ROOT / "tools/gwf2dot.py", "_test_gwf2dot").dot(needs, modules, **kwargs)


def test_graph_of_steps():
    needs = {"a1": set(), "a2": set(), "b1": {"a1"}, "b2": {"a2"}, "c": {"a1", "b1", "b2"},
             "notebooks_nb01_x": {"c"}}
    modules = {"one": {"a": ["a1", "a2"], "b": ["b1", "b2"]}, "two": {"c": ["c"]}}
    text = _drawn(needs, modules)
    assert '"one/a" [label="a (2)"];' in text and '"two/c" [label="c"];' in text
    assert 'subgraph "cluster_one"' in text and 'subgraph "cluster_notebooks"' in text
    # a -> c is left out: a -> b -> c says the same
    assert _arrows(text) == {("one/a", "one/b"), ("one/b", "two/c"),
                             ("two/c", "notebooks/nb01_x")}
    each = _drawn(needs, modules, per_target=True)
    assert ("one/a1", "one/b1") in _arrows(each) and ("one/a1", "two/c") not in _arrows(each)


def test_graph_of_steps_that_take_turns():
    needs = {"in": set(), "x1": {"in"}, "y1": {"x1", "in"}, "x2": {"y1", "in"},
             "y2": {"x2", "in"}, "end": {"y2"}}
    text = _drawn(needs, {"m": {"in": ["in"], "x": ["x1", "x2"], "y": ["y1", "y2"],
                                "end": ["end"]}})
    assert "subgraph" not in text  # one module needs no frame
    assert _arrows(text) == {("m/in", "m/x"), ("m/x", "m/y"), ("m/y", "m/x"), ("m/y", "m/end")}


def test_graph_of_nothing_and_of_a_long_chain():
    assert "no analyses yet" in _drawn({}, {})
    chain = {str(i): {str(i - 1)} if i else set() for i in range(5000)}
    assert _arrows(_drawn(chain, {"m": {"s": list(chain)}})) == set()


def test_graph_figure_is_as_high_as_its_levels():
    draw = _load(ROOT / "tools/gwf2dot.py", "_test_gwf2dot")

    def height(needs):
        page = draw.figure(_drawn(needs, {"m": {n: [n] for n in needs}}))
        assert page.startswith("```{dot}\n") and page.endswith("}\n```\n")
        return float(page.split("fig-height: ")[1].split("\n")[0])
    chain = {"a": set(), "b": {"a"}, "c": {"b"}}
    assert height({}) == height({"a": set()}) == 0.5
    assert height(chain) == height({**chain, "d": {"a"}}) == 2.2
    rounds = {"x1": set(), "y1": {"x1"}, "x2": {"y1"}, "y2": {"x2"}}
    text = _drawn(rounds, {"m": {"x": ["x1", "x2"], "y": ["y1", "y2"]}})
    assert "fig-height: 1.35" in draw.figure(text)  # two levels, although in a circle
