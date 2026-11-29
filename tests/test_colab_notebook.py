import json
import subprocess
import sys
import time
from pathlib import Path
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[1]
BOOK = ROOT / "Colab_APPRAISE.ipynb"


def source(cell_id):
    cell, = (c for c in json.loads(BOOK.read_text())["cells"] if c["id"] == cell_id)
    return "".join(cell["source"])


def test_readme_opens_the_single_public_notebook():
    url = "https://colab.research.google.com/github/xz-ding/APPRAISE/blob/main/Colab_APPRAISE.ipynb"
    assert f"[Open Colab-APPRAISE]({url})" in (ROOT / "README.md").read_text()
    assert not list((ROOT / "notebooks").glob("Colab_APPRAISE*.ipynb"))


def test_cpu_setup_skips_all_folding_installs(tmp_path):
    namespace = dict(engine="reference", fresh=False, project=tmp_path, workflow="Published six-nanobody measurements",
                     Path=Path, subprocess=subprocess, sys=sys, time=time, json=json)
    receipt = json.dumps({"source": "PyPI", "version": "1.5.0", "python": "3.12"})
    with patch("subprocess.run", return_value=subprocess.CompletedProcess([], 0)) as calls, patch("subprocess.check_output", return_value=receipt):
        exec(compile(source("install"), "install", "exec"), namespace)
    args = [str(arg) for call in calls.call_args_list for arg in call.args[0]]
    assert not any("alphafold3-colabfold" in arg or "sokrypton" in arg or "pymol" in arg for arg in args)
    assert f"appraise=={namespace['release']}" in args
    assert json.loads(next(tmp_path.rglob("installation.json")).read_text())["source"] == "PyPI"


def test_run_cell_invokes_real_shared_command_and_resumes(tmp_path):
    namespace = dict(python=sys.executable, run_dir=tmp_path / "notebook", example="b2ar-reference",
                     fresh=False, subprocess=subprocess, json=json)
    code = compile(source("run"), "run", "exec")
    exec(code, namespace)
    first = namespace["result"]
    assert first["status"] == "complete" and first["completed_measurements"] == 360
    exec(code, namespace)
    assert "resume" in namespace["command"]
    assert namespace["result"]["run_id"] == first["run_id"]
    assert namespace["result"]["artifacts"] == first["artifacts"]


def test_public_notebook_installs_the_exact_pypi_release_and_runs_saved_example(tmp_path):
    project = tmp_path / "public"
    namespace = dict(engine="saved", fresh=False, project=project, workflow="Saved structures on CPU",
                     Path=Path, subprocess=subprocess, sys=sys, time=time, json=json)
    receipt = json.dumps({"version": "1.5.0", "source": "PyPI", "python": "3.12"})
    with patch("subprocess.run", return_value=subprocess.CompletedProcess([], 0)) as calls, patch(
        "subprocess.check_output", return_value=receipt
    ):
        exec(compile(source("install"), "public install", "exec"), namespace)
    requirements = [cmd for cmd in calls.call_args_list if "appraise[structures]==1.5.0" in cmd.args[0]]
    assert len(requirements) == 1
    assert "https://pypi.org/simple" in requirements[0].args[0]
    assert "--no-cache-dir" in requirements[0].args[0]
    assert json.loads(next(project.rglob("installation.json")).read_text())["source"] == "PyPI"

    namespace.update(python=sys.executable, run_dir=tmp_path / "saved", example="b2ar-saved")
    exec(compile(source("run"), "public run", "exec"), namespace)
    result = namespace["result"]
    assert result["status"] == "complete" and result["completed_measurements"] == 20
    assert {"ranking.csv", "heatmap.png"} <= set(result["artifacts"])


def test_hosted_notebook_passes_secret_only_to_child_environment(tmp_path, monkeypatch):
    import contextlib
    import os
    from types import SimpleNamespace

    token = "japanfold-notebook-test-secret"
    key_requests = []
    userdata = SimpleNamespace(get=lambda name: key_requests.append(name) or token,
                               SecretNotFoundError=KeyError, NotebookAccessError=PermissionError)
    monkeypatch.setitem(sys.modules, "google.colab", SimpleNamespace(userdata=userdata))
    monkeypatch.delenv("JAPANFOLD_API_KEY", raising=False)
    calls = []

    def execute(command, *, stdout, stderr, text, env):
        calls.append(command)
        assert token not in repr(command)
        assert env["JAPANFOLD_API_KEY"] == token
        assert os.environ.get("JAPANFOLD_API_KEY") is None
        json.dump({"status": "complete", "completed_predictions": 2, "completed_measurements": 4}, stdout)
        return contextlib.nullcontext(SimpleNamespace(stderr=(), returncode=0))

    config = dict(python=sys.executable, run_dir=tmp_path / "hosted", example="b2ar-two", engine="japanfold",
                  fresh=True, subprocess=subprocess, json=json,
                  japanfold_args=["--japanfold-model", "esmfold2-fast", "--japanfold-max-spend-usd", "0.25"],
                  japanfold_limits=["--japanfold-max-spend-usd", "0.25"])
    cell = compile(source("run"), "hosted run", "exec")
    with patch("subprocess.Popen", execute):
        exec(cell, config)
        config["run_dir"].mkdir()
        (config["run_dir"] / "run_manifest.json").write_text("{}")
        exec(cell, config)
    assert key_requests == ["JAPANFOLD_API_KEY", "JAPANFOLD_API_KEY"]
    assert calls[0][3] == "run" and "--japanfold-model" in calls[0]
    assert calls[1][3] == "resume" and "--japanfold-model" not in calls[1]
    assert all("--japanfold-max-spend-usd" in cmd for cmd in calls)


def test_hosted_colab_preview_has_no_local_folding_dependencies(tmp_path, capsys):
    run_dir = tmp_path / "run"
    namespace = dict(engine="japanfold", fresh=True, example="b2ar-two", run_dir=run_dir, project=tmp_path,
                     workflow="JapanFold (hosted, billed)", Path=Path, subprocess=subprocess, sys=sys, time=time, json=json,
                     japanfold_args=["--japanfold-model", "esmfold2-fast", "--japanfold-max-spend-usd", "0.25"])
    preview = {"expected_jobs": 2, "expected_predictions": 2, "expected_measurements": 4, "max_complex_residues": 554,
               "selection_reason": "Hosted folding", "japanfold": {"estimated_total_usd": 0.004, "cap_micros": 250_000,
               "parallel_limit": 2, "reserve_micros_per_job": 112667}}

    def execute(command, **kwargs):
        return subprocess.CompletedProcess(command, 0, json.dumps(preview) if "--preview" in command else "")

    receipt = json.dumps({"source": "PyPI", "version": "1.5.0", "python": "3.12"})
    with patch("subprocess.run", side_effect=execute) as calls, patch("subprocess.check_output", return_value=receipt):
        exec(compile(source("install"), "hosted setup", "exec"), namespace)
    assert not any("alphafold3-colabfold" in repr(c) or "sokrypton" in repr(c) or "jax" in repr(c) for c in calls.call_args_list)
    assert any("--preview" in c.args[0] for c in calls.call_args_list)
    text = capsys.readouterr().out
    assert "Estimated JapanFold charge" in text and "JapanFold bills actual processor time" in text
