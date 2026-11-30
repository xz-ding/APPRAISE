"""The interactive Colab entry point for ranking a user's own protein binders."""

import csv
import hashlib
import json
import os
import subprocess
import tempfile
from html import escape
from pathlib import Path

from .colab_runtime import prepare
from .competition_inputs import receptor as read_receptor
from .compute_preview import duration, estimates
from .nanobody import panel
from .panel_inputs import chain_ids, sequences_from_text
from .runner import DEFAULT_STARTING_SEED, RunConfig, preflight


COLAB_PROJECTS = Path("/content/APPRAISE")
FOLDING_PROVIDERS = (("Colab GPU", "colab"), ("JapanFold (paid)", "japanfold"))


def _widgets():
    import ipywidgets as widgets

    return widgets


def _disclosure(label, children):
    """Colab supports the checkbox and box widgets across its hosted frontends."""
    w = _widgets()
    toggle = w.Checkbox(description=label, value=False, indent=False, layout=w.Layout(width="98%"))
    body = w.VBox(children)
    body.layout.display = "none"
    toggle.observe(
        lambda change: setattr(body.layout, "display", "" if change["new"] else "none"), names="value"
    )
    return w.VBox([toggle, body])


def _upload_text(upload):
    items = list(upload.values()) if isinstance(upload, dict) else list(upload)
    return bytes(items[0]["content"]).decode("utf-8-sig") if items else ""


def _write_csv(path, rows):
    import io
    from .run_files import write

    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
    write(path, stream.getvalue().encode())


def run_command(python, args, key, progress):
    env = dict(os.environ)
    if key:
        env["JAPANFOLD_API_KEY"] = key
    with tempfile.TemporaryFile(mode="w+t", encoding="utf-8") as result:
        with subprocess.Popen(
            [str(python), "-m", "appraise", *args], env=env, text=True, stdout=result, stderr=subprocess.PIPE
        ) as child:
            for line in child.stderr:
                if line.strip():
                    progress(line.strip())
        result.seek(0)
        try:
            status = json.load(result)
        except ValueError as exc:
            raise RuntimeError(
                f"The worker exited with code {child.returncode}. See run.log in the run folder."
            ) from exc
    if status["status"] != "complete":
        raise RuntimeError(f"{status.get('error', status['status'])} {status.get('next_action', '')}")
    return status


def _key():
    if os.environ.get("JAPANFOLD_API_KEY"):
        return os.environ["JAPANFOLD_API_KEY"]
    from google.colab import userdata

    try:
        return userdata.get("JAPANFOLD_API_KEY")
    except (userdata.SecretNotFoundError, userdata.NotebookAccessError):
        raise ValueError(
            "Enable notebook access for JAPANFOLD_API_KEY in the Colab Secrets sidebar."
        ) from None


def _results(folder, binders):
    from IPython.display import Image, display
    import pandas as pd
    from google.colab import files

    w = _widgets()
    rank = pd.read_csv(folder / "ranking.csv", keep_default_na=False, dtype={"peptide_name": str})
    coverage = pd.read_csv(folder / "coverage.csv", keep_default_na=False, dtype={"peptide_name": str})
    ranks = rank.merge(coverage, on="peptide_name", suffixes=("", "_coverage"))
    if len(ranks) == 1:
        columns = ["peptide_name", "mean_B_POI", "observed_opponents"]
        display(
            w.HTML(
                "<h3>Single-binder assessment</h3><p>A second binder is needed for a competitive rank.</p>"
            )
        )
    else:
        columns = [
            "rank",
            "peptide_name",
            "Delta_B",
            "observed_opponents",
            "expected_opponents",
            "competitive_models",
        ]
        display(w.HTML("<h3>Binder ranking</h3>"))
    display(
        ranks[columns]
        .rename(
            columns={
                "peptide_name": "Binder",
                "rank": "Rank",
                "Delta_B": "Mean ΔB",
                "mean_B_POI": "Mean individual B",
                "observed_opponents": "Opponents compared",
                "expected_opponents": "Opponents planned",
                "competitive_models": "Models per binder",
            }
        )
        .style.hide(axis="index")
        .format({"Rank": "{:.0f}", "Mean ΔB": "{:+.2f}", "Mean individual B": "{:.2f}"})
    )
    if len(ranks) > 1:
        display(Image(filename=str(folder / "heatmap.png"), width=min(920, 410 + len(ranks) * 13)))
        display(
            w.HTML("Blue is positive for the row binder. Red is negative. Gray marks an untested comparison.")
        )

    def download(name, label):
        button = w.Button(description=label, layout=w.Layout(width="auto"))
        button.on_click(lambda _: files.download(str(folder / name)))
        return button

    display(
        w.HBox(
            [
                download("ranking.csv", "Ranking CSV"),
                download("score_matrix.csv", "Score matrix CSV"),
                download("heatmap.png", "Heatmap PNG"),
            ]
        )
    )
    selection = w.SelectMultiple(
        options=list(rank.peptide_name),
        description="Binders",
        rows=min(7, len(rank)),
        layout=w.Layout(width="95%"),
    )
    export = w.Button(description="Download selected binders", layout=w.Layout(width="auto"))

    def export_selected(_):
        if selection.value:
            chosen = rank[rank.peptide_name.isin(selection.value)].copy()
            chosen["sequence"] = chosen.peptide_name.map(binders)
            chosen.to_csv(folder / "selected_binders.csv", index=False)
            files.download(str(folder / "selected_binders.csv"))

    export.on_click(export_selected)
    selection.observe(lambda e: setattr(export, "disabled", not e["new"]), names="value")
    export.disabled = True
    display(w.HTML("<h4>Select binders for follow-up</h4>"), selection, export)
    models = pd.read_csv(folder / "model_confidence_summary.csv")
    if models.eligible_models.any():
        labels = {"mean_plddt": "Mean pLDDT", "complex_ptm": "Mean pTM", "complex_iptm": "Mean ipTM"}
        lines = []
        for row in models.itertuples():
            value = f"{row.mean:.3f}" if pd.notna(row.mean) else "Unavailable"
            lines.append(
                f"{labels[row.metric]} <b>{value}</b> ({row.models_with_value}/{row.eligible_models} models)"
            )
        display(w.HTML("<h4>Whole-complex confidence</h4>" + " &nbsp; · &nbsp; ".join(lines)))
    stats = pd.read_csv(folder / "confidence_summary.csv")
    stats["observed / eligible"] = (
        stats.models_with_value.astype(str) + " / " + stats.eligible_models.astype(str)
    )
    table = stats.pivot(index="metric", columns="outcome", values=["mean", "observed / eligible"])
    display(
        w.HTML("<h4>Confidence across competitive models</h4>"),
        table.rename(
            index={
                "mean_plddt": "Mean binder pLDDT (0–100)",
                "chain_ptm": "Chain pTM",
                "chain_iptm": "Chain-to-rest ipTM",
                "binder_receptor_iptm": "Binder–receptor pair ipTM",
            }
        ).style.format(precision=3, na_rep="Unavailable"),
    )
    display(
        w.HTML(
            "Each model contributes once per outcome. Ties, self-comparisons and single-binder models are excluded. Counts show how many eligible models supplied each metric."
        )
    )
    detail = pd.read_csv(
        folder / "competition_results.csv",
        keep_default_na=False,
        dtype={"model": str, "chain": str, "protein": str},
    )
    lookup = w.Text(placeholder="Filter by binder, chain, or model name", layout=w.Layout(width="95%"))
    out = w.Output()

    def filter_rows(change=None):
        term = lookup.value.strip().casefold()
        selected = (
            detail
            if not term
            else detail[
                detail[["protein", "chain", "model"]]
                .apply(lambda col: col.str.casefold().str.contains(term, regex=False))
                .any(axis=1)
            ]
        )
        with out:
            out.clear_output(wait=True)
            display(selected.head(50).replace("", "—").style.hide(axis="index"))
            print(f"Showing {min(50, len(selected))} of {len(selected)} chain rows.")

    lookup.observe(filter_rows, names="value")
    extras = _disclosure(
        "Detailed competition results and downloads",
        [
            lookup,
            out,
            download("competition_results.csv", "All chain results CSV"),
            download("chain_interfaces.csv", "Individual chain interfaces CSV"),
            download("confidence_summary.csv", "Binder confidence statistics CSV"),
            download("model_confidence_summary.csv", "Whole-complex statistics CSV"),
            download("measurements.csv", "All APPRAISE measurements CSV"),
        ],
    )
    display(extras)
    filter_rows()


class RankingForm:
    def __init__(self):
        w = _widgets()
        wide = w.Layout(width="98%")

        def text(**kw):
            return w.Text(layout=wide, style={"description_width": "initial"}, **kw)

        def choice(**kw):
            return w.Dropdown(layout=wide, style={"description_width": "initial"}, **kw)

        self.receptor = w.Textarea(
            placeholder="Paste a receptor sequence or a named FASTA record", layout=wide
        )
        self.binders = w.Textarea(
            rows=4, placeholder="Paste named multi-FASTA or a CSV with name,sequence columns", layout=wide
        )
        self.receptor_file = w.FileUpload(
            accept=".fa,.faa,.fasta,.txt,.csv", description="Upload receptor", layout=w.Layout(width="175px")
        )
        self.binder_file = w.FileUpload(
            accept=".fa,.faa,.fasta,.txt,.csv", description="Upload binders", layout=w.Layout(width="175px")
        )
        self.example = choice(
            description="Load an example",
            options=[("My own sequences", ""), ("2 nanobodies · starter", "b2ar-saved"),
                     ("6 nanobodies · paper benchmark", "b2ar-reference")],
        )
        self._published = None
        self._own_inputs = {}
        self._loading_example = False
        self.provider = w.ToggleButtons(options=FOLDING_PROVIDERS)
        self.parallel = w.BoundedIntText(
            value=2, min=1, max=10000, description="Parallel jobs", style={"description_width": "initial"}
        )
        self.cap = text(value="0", description="JapanFold cap (USD)")
        self.key_help = _disclosure("How to set up a JapanFold API key", [w.HTML(
            '<ol><li>Open the <a href="https://japanfold.aiand.com/account/token" target="_blank" '
            'rel="noopener noreferrer">JapanFold account page</a>. Enter your email and the six-digit code '
            'JapanFold sends you. Your first sign-in creates your account.</li>'
            '<li>Copy the API key JapanFold shows once. If you already have an account, you can create '
            'a new key on the same page and name it <b>APPRAISE Colab</b>.</li>'
            '<li>In this Colab notebook, open <b>Secrets</b> (the key icon on the left) and click '
            '<b>Add new secret</b>. Enter <code>JAPANFOLD_API_KEY</code> as the <b>Name</b> and paste '
            'the key into <b>Value</b>.</li>'
            '<li>Switch on <b>Notebook access</b> for that secret. Back in the form, set your parallel '
            'job limit and spending cap, then click <b>Preview run</b>.</li></ol>'
            '<a href="https://japanfold.aiand.com/docs/authentication/" target="_blank" '
            'rel="noopener noreferrer">JapanFold authentication guide</a>'
        )])
        self.hosted = w.VBox(
            [
                w.HTML(
                    "JapanFold bills processor time. Enable <code>JAPANFOLD_API_KEY</code> in Colab Secrets."
                ),
                self.key_help,
                self.parallel,
                self.cap,
            ]
        )
        self.multichain = w.Checkbox(
            value=False, description="Allow physical chains separated by a colon within a protein"
        )
        self.scoring = choice(
            options=[
                ("Sequence only · energetic score + pocket depth (fitted receptor size)", "soluble"),
                ("Scoring v1.0 · energetic score (contacts and clashes)", "contacts"),
                ("Scoring v1.1 · energetic score + binding angle", "angle"),
                ("Scoring v1.2 · energetic score + binding angle + pocket depth", "membrane"),
            ],
            description="Receptor scoring",
        )
        self.anchor = text(placeholder="N-term, C-term, or a 1-based residue number", description="Anchor")
        self.dmax = text(description="Maximum dimension (Å)")
        self.axial = text(description="Axial ratio")
        self.radius = text(description="Minor radius (Å)")
        self.dimensions = w.VBox([self.dmax, self.axial, self.radius])
        self.geometry = w.VBox([self.anchor, self.dimensions])
        self.engine = choice(
            options=[
                ("Recommended for panel size", "auto"),
                ("AlphaFold2-multimer", "colabfold"),
                ("ESMFold2-Fast", "esmfold2-fast"),
            ],
            description="Colab engine",
        )
        self.checkpoint = choice(
            options=[("ESMFold2-Fast", "esmfold2-fast"), ("ESMFold2 Standard", "esmfold2")],
            description="JapanFold model",
        )
        self.repeats = w.BoundedIntText(
            value=5, min=1, max=5, description="Predictions per order", style={"description_width": "initial"}
        )
        self.seed = w.BoundedIntText(
            value=DEFAULT_STARTING_SEED, min=0, max=2**31 - 5, description="Starting seed",
            style={"description_width": "initial"}
        )
        self.imported = w.Checkbox(value=False, description="Score existing structure files on CPU")
        self.structures = text(description="Structure folder")
        self.producer = text(description="Folding method")
        self.chain_order = text(
            description="Physical chain IDs",
            placeholder="Optional, comma-separated in binder then receptor order",
        )
        self.confirm_plddt = w.Checkbox(
            description="The structure B-factors are model pLDDT on a 0–100 scale"
        )
        self.import_fields = w.VBox([self.structures, self.producer, self.chain_order, self.confirm_plddt])
        self.saved = text(
            description="Resume project",
            placeholder="Optional existing APPRAISE run folder in Drive or /content",
        )
        self.disk = w.Checkbox(value=False, description="Save resumable project in Google Drive")
        self.storage = w.VBox([self.disk])
        self.preview_button = w.Button(description="Preview run", button_style="primary")
        self.launch = w.Button(description="Rank binders", button_style="success", disabled=True)
        self.preview_output = w.Output()
        self.results_output = w.Output()
        self.status = w.HTML()
        self.plan = None
        self.preview_button.on_click(self.preview)
        self.launch.on_click(self.run)
        self.advanced = _disclosure(
            "Advanced settings and saved projects",
            [
                self.multichain,
                self.scoring,
                self.geometry,
                self.repeats,
                self.seed,
                self.engine,
                self.checkpoint,
                self.imported,
                self.import_fields,
                self.saved,
            ],
        )
        controls = [
            self.receptor,
            self.binders,
            self.receptor_file,
            self.binder_file,
            self.provider,
            self.parallel,
            self.cap,
            self.multichain,
            self.scoring,
            self.anchor,
            self.dmax,
            self.axial,
            self.radius,
            self.engine,
            self.checkpoint,
            self.repeats,
            self.seed,
            self.imported,
            self.structures,
            self.producer,
            self.chain_order,
            self.confirm_plddt,
            self.saved,
        ]
        for widget in controls:
            widget.observe(self.invalidate, names="value")
        self.example.observe(self._load_example, names="value")
        self.invalidate()

    def _load_example(self, change):
        fields = ("receptor", "binders", "scoring", "anchor", "dmax", "axial", "radius", "multichain",
                  "repeats", "seed", "engine", "checkpoint", "saved", "imported", "provider")
        self._loading_example = True
        try:
            if not change["old"]:
                self._own_inputs = {name: getattr(self, name).value for name in fields}
            if not change["new"]:
                self._published = None
                self.provider.options = FOLDING_PROVIDERS
                for name, value in self._own_inputs.items():
                    getattr(self, name).value = value
                self._own_inputs.clear()
                return
            self._published = preflight(RunConfig(example=change["new"]))
            settings = self._published["settings"]
            receptor = settings["receptor"]
            self.receptor.value = f">{receptor['name']}\n{receptor['sequence']}"
            self.binders.value = "\n".join(f">{name}\n{seq}" for name, seq in settings["sequences"].items())
            self.multichain.value = self.imported.value = False
            self.saved.value = ""
            self.scoring.value = "membrane"
            self.anchor.value = str(receptor["anchor"])
            self.dmax.value = str(receptor["dmax_angstrom"])
            self.axial.value = str(receptor["axial_ratio"])
            self.radius.value = str(receptor["rminor_angstrom"])
            self.repeats.value = settings["predictions_per_input"]
            self.seed.value = DEFAULT_STARTING_SEED
            self.engine.value, self.checkpoint.value = "auto", "esmfold2-fast"
            self.provider.options = (("Published data (CPU)", "published"), *FOLDING_PROVIDERS)
            self.provider.value = "published"
        finally:
            self._loading_example = False
            self.invalidate()

    def invalidate(self, change=None):
        if self._loading_example:
            return
        self.plan = None
        self.launch.disabled = True
        self.hosted.layout.display = (
            "" if self.provider.value == "japanfold" and not self.imported.value else "none"
        )
        self.geometry.layout.display = "" if self.scoring.value in {"angle", "membrane"} else "none"
        self.dimensions.layout.display = "" if self.scoring.value == "membrane" else "none"
        self.seed.layout.display = "none" if self.provider.value == "published" or self.imported.value else ""
        self.receptor_file.layout.display = self.binder_file.layout.display = "none" if self._published else ""
        self.import_fields.layout.display = "" if self.imported.value else "none"
        self.storage.layout.display = "none"
        self.preview_output.clear_output()

    def show(self):
        from IPython.display import display

        w = _widgets()
        display(
            w.VBox(
                [
                    w.HTML("<h3>1. Add your sequences</h3><b>Receptor</b>"),
                    self.receptor,
                    self.receptor_file,
                    w.HTML("<b>Binders</b> · one named entry per candidate"),
                    self.binders,
                    self.binder_file,
                    self.example,
                    w.HTML(
                        '<h3>2. Review compute and rank</h3>For longer runs, we recommend JapanFold or a <a href="https://colab.research.google.com/signup" target="_blank">paid Colab plan</a> for stability.'
                    ),
                    self.provider,
                    self.hosted,
                    self.advanced,
                    self.preview_button,
                    self.preview_output,
                    self.storage,
                    self.launch,
                    self.status,
                    self.results_output,
                ]
            )
        )

    def inputs(self):
        receptor, binders, _ = self._inputs_and_geometry()
        return receptor, binders

    def _inputs_and_geometry(self):
        def read(field, upload, receptor=False):
            # The original upload widgets retain the user's files while an example is open.
            uploaded = "" if self._published else _upload_text(upload.value)
            if uploaded and field.value.strip():
                raise ValueError(
                    "Use either upload or paste for each input. Clear the other input before preview."
                )
            return sequences_from_text(
                uploaded or field.value, receptor=receptor, multichain=self.multichain.value
            )

        binders = read(self.binders, self.binder_file)
        name, seq = next(iter(read(self.receptor, self.receptor_file, True).items()))
        receptor = dict(receptor_name=name, receptor_seq=seq, scoring_mode=self.scoring.value)
        if self.scoring.value in {"angle", "membrane"}:
            receptor["anchor_site"] = self.anchor.value
        if self.scoring.value == "membrane":
            receptor.update(
                dmax_angstrom=self.dmax.value,
                axial_ratio=self.axial.value,
                rminor_angstrom=self.radius.value,
            )
        with tempfile.TemporaryDirectory() as tmp:
            test = Path(tmp) / "receptor.csv"
            _write_csv(test, [receptor])
            geometry = read_receptor(test, None, panel()["receptor"])
        sizes = sorted([len(s.split(":")) for s in binders.values()], reverse=True)
        chain_ids(sum(sizes[:2]) + len(seq.split(":")))
        return receptor, binders, geometry

    def preview(self, _=None):
        from IPython.display import display
        import pandas as pd

        self.invalidate()
        with self.preview_output:
            try:
                if self.saved.value.strip():
                    path = Path(self.saved.value.strip()).expanduser()
                    if (
                        str(path).startswith("/content/drive/")
                        and not Path("/content/drive/MyDrive").is_dir()
                    ):
                        from google.colab import drive

                        drive.mount("/content/drive")
                    manifest = json.loads((path / "run_manifest.json").read_text())
                    self.plan = dict(
                        resume=path,
                        engine=manifest["settings"]["engine"],
                        binders=manifest["settings"]["sequences"],
                    )
                    print(
                        f"Resume {path.name} · {len(self.plan['binders'])} binders · {self.plan['engine']}."
                    )
                    if self.plan["engine"] == "japanfold":
                        self.hosted.layout.display = ""
                        print(
                            f"JapanFold cap on resume USD {self.cap.value}. Parallel jobs {self.parallel.value}."
                        )
                    self.launch.disabled = False
                    return
                receptor, binders, geometry = self._inputs_and_geometry()
                n = len(binders)
                published = self._published
                settings = published["settings"] if published else None
                matches = False
                if settings:
                    original = settings["receptor"]
                    matches = (
                        geometry == original
                        and list(binders.items()) == list(settings["sequences"].items())
                        and self.repeats.value == settings["predictions_per_input"]
                    )
                    if (
                        geometry["sequence"] != original["sequence"]
                        and self.scoring.value == "membrane"
                        and all(geometry[k] == original[k] for k in ("anchor", "dmax_angstrom", "axial_ratio", "rminor_angstrom"))
                    ):
                        raise ValueError("The loaded membrane dimensions belong to the example receptor. "
                                         "Choose sequence-only scoring or enter geometry for your receptor in Advanced.")
                if self.provider.value == "published" and not self.imported.value:
                    if not matches:
                        raise ValueError("Published data use the original sequences, Scoring v1.2 geometry and five "
                                         "predictions per order. Choose Colab GPU or JapanFold to fold your edited inputs.")
                    engine = settings["engine"]
                    if engine == "saved":
                        print(f"APPRAISE will measure {published['expected_predictions']} published AlphaFold2-multimer "
                              f"structures in {published['expected_jobs']} chain orders, then rank the two binders.")
                    else:
                        print(f"APPRAISE will rank the six binders from {published['expected_measurements']} published "
                              f"measurements of {published['expected_predictions']} models in {published['expected_jobs']} "
                              "chain orders, including six self-comparisons.")
                    print("Scoring v1.2 · published membrane anchor and pocket geometry. Runs on a standard CPU. "
                          "New folding jobs: 0. JapanFold charge: USD 0.")
                    self.plan = dict(receptor=receptor, binders=binders, engine=engine, example=self.example.value)
                    self.storage.layout.display = ""
                    self.launch.disabled = False
                    return
                example = "custom"
                if matches and not self.imported.value:
                    example = "b2ar-six" if settings["self_pairs"] else "b2ar-two"
                local = (
                    self.engine.value
                    if self.engine.value != "auto"
                    else ("esmfold2-fast" if n > 10 else "colabfold")
                )
                engine = (
                    "structures"
                    if self.imported.value
                    else (local if self.provider.value == "colab" else "japanfold")
                )
                if engine == "structures" and not (
                    Path(self.structures.value).is_dir()
                    and self.structures.value.strip()
                    and self.confirm_plddt.value
                    and self.producer.value.strip()
                ):
                    raise ValueError(
                        "Choose an existing structure folder, enter its folding method and confirm model pLDDT."
                    )
                plan = estimates(
                    binders,
                    receptor["receptor_seq"],
                    self.repeats.value,
                    backend=local,
                    parallel=self.parallel.value,
                    cap=self.cap.value if engine == "japanfold" else "0",
                    hosted_model=self.checkpoint.value,
                    quote_hosted=engine != "structures",
                    self_pairs=example == "b2ar-six",
                )
                print(
                    f"{n} binder(s) · {plan['comparisons']} distinct comparisons · {plan['jobs']} chain orders · {plan['predictions']:,} models · up to {plan['max_residues']} residues per complex."
                )
                if n == 1:
                    print(
                        "Single-binder assessment. A second binder is needed for an opponent, winner, or relative rank."
                    )
                if example == "b2ar-six":
                    print("The paper benchmark also includes six self-comparisons.")
                if n > 10:
                    print(
                        "Strongly recommended for speed: JapanFold ESMFold2-Fast with parallel jobs. ESMFold2-Fast is experimental for ranking accuracy."
                    )
                print(
                    {
                        "soluble": "The sequence-only score uses energetic contacts and pocket depth with a fitted receptor size.",
                        "contacts": "Scoring v1.0 (ΔB₀) uses energetic contacts and clashes.",
                        "angle": "Scoring v1.1 (ΔB₁) adds the binding angle relative to the membrane anchor.",
                        "membrane": "Scoring v1.2 (ΔB₂) uses energetic contacts, binding angle and pocket depth.",
                    }[self.scoring.value]
                )
                can_launch = True
                if engine != "structures":
                    print(f"Starting seed {self.seed.value}.")
                    print(f"Paid Colab estimates · {local} · Google bills compute units")
                    display(
                        pd.DataFrame(
                            [
                                {
                                    "GPU": g["gpu"],
                                    "Use": g["use"],
                                    "Estimated time": duration(g["hours"]),
                                    "Estimated CU": f"{g['compute_units'][0]:.1f}–{g['compute_units'][1]:.1f}",
                                }
                                for g in plan["gpus"]
                            ]
                        ).style.hide(axis="index")
                    )
                    print(
                        "Timing uses measured T4 runs for all GPUs. L4 and A100 use the same planning allowance. Check the current CU/hour rate in Colab Resources."
                    )
                    quote = plan["hosted_quote"]
                    if quote:
                        amount = quote["estimated_total_usd"]
                        estimate = f"USD {amount:.4f}" if amount is not None else "unavailable"
                        print(
                            f"JapanFold · estimated charge {estimate} · estimated elapsed time {duration(plan['hosted_hours'])} at up to {plan['effective_parallel'] or min(plan['predictions'], self.parallel.value)} parallel jobs. JapanFold bills actual processor time; queues can extend the estimate."
                        )
                        if engine == "japanfold":
                            print(
                                f"Run cap USD {self.cap.value}. Initial reservation per job USD {quote['reserve_micros_per_job'] / 1e6:.6f}."
                            )
                            if quote["cap_micros"] < quote["reserve_micros_per_job"]:
                                can_launch = False
                                print(
                                    "To start on JapanFold, enter a cap that covers at least one reservation and preview again."
                                )
                    elif engine == "japanfold":
                        can_launch = False
                        print(f"JapanFold estimate unavailable. {plan['quote_error']}")
                    else:
                        print(f"JapanFold estimate unavailable. {plan['quote_error']}")
                else:
                    print("Imported structures are scored on CPU. Folding charge USD 0.")
                timing = plan["hosted_hours"] if engine == "japanfold" else plan["local_hours"]
                self.storage.layout.display = ""
                if (engine != "structures" and timing and timing[1] >= 0.75) or (
                    engine == "structures" and plan["predictions"] >= 400
                ):
                    print(
                        "This run may outlast a session. We recommend saving a resumable project in Google Drive."
                    )
                self.plan = dict(receptor=receptor, binders=binders, engine=engine, example=example)
                self.launch.disabled = not can_launch
            except (OSError, ValueError, KeyError, RuntimeError) as exc:
                print(str(exc))

    def run(self, _=None):
        if not self.plan or self.launch.disabled:
            return
        plan = self.plan
        self.launch.disabled = self.preview_button.disabled = True
        self.results_output.clear_output()
        self.status.value = ""
        try:
            engine = plan["engine"]
            key = _key() if engine == "japanfold" else None
            if "resume" in plan:
                folder = plan["resume"]
                args = ["resume", "--run-dir", str(folder)]
            else:
                base = COLAB_PROJECTS
                if self.disk.value:
                    from google.colab import drive

                    drive.mount("/content/drive")
                    base = Path("/content/drive/MyDrive/APPRAISE")
                binders, receptor = plan["binders"], plan["receptor"]
                example = plan.get("example", "custom")
                archived = engine in {"saved", "reference"}
                signature = [
                    receptor,
                    list(binders.items()),
                    engine,
                    self.repeats.value,
                    0 if archived or engine == "structures" else self.seed.value,
                    self.checkpoint.value if engine == "japanfold" else "",
                    [self.structures.value, self.producer.value, self.chain_order.value]
                    if engine == "structures"
                    else [],
                ]
                if example != "custom":
                    signature.append(example)
                digest = hashlib.sha256(json.dumps(signature, sort_keys=True).encode()).hexdigest()[:16]
                project = base / f"{receptor['receptor_name']}-{digest}"
                project.mkdir(parents=True, exist_ok=True)
                folder = project / "run"
                if (folder / "run_manifest.json").is_file():
                    args = ["resume", "--run-dir", str(folder)]
                else:
                    args = [
                        "score" if archived or engine == "structures" else "run",
                        "--example", example,
                        "--output",
                        str(folder),
                        "--predictions-per-input",
                        str(self.repeats.value),
                    ]
                    if example == "custom":
                        _write_csv(project / "receptor.csv", [receptor])
                        _write_csv(project / "binders.csv", [dict(peptide_name=k, peptide_seq=v) for k, v in binders.items()])
                        args += ["--receptor-csv", str(project / "receptor.csv"),
                                 "--candidates-csv", str(project / "binders.csv")]
                    if engine == "structures":
                        args += [
                            "--structures",
                            self.structures.value,
                            "--model-source",
                            self.producer.value,
                            "--confidence",
                            "plddt-100",
                        ]
                        if self.chain_order.value.strip():
                            args += ["--structure-chains", self.chain_order.value.strip()]
                    elif not archived:
                        args += ["--engine", engine, "--seed", str(self.seed.value)]
                        if engine == "japanfold":
                            args += ["--japanfold-model", self.checkpoint.value]
            if engine == "japanfold":
                args += [
                    "--japanfold-max-parallel-jobs",
                    str(self.parallel.value),
                    "--japanfold-max-spend-usd",
                    self.cap.value,
                ]
            self.status.value = (
                f"Preparing the scoring environment. Project <code>{escape(str(folder))}</code>"
            )
            python = prepare(engine, COLAB_PROJECTS / "setup")
            result = run_command(python, args, key, lambda msg: setattr(self.status, "value", escape(msg)))
            models = result["completed_predictions"]
            measurements = result["completed_measurements"]
            if engine == "reference":
                summary = f"{models} archived models · {measurements} published measurements"
            elif engine == "saved":
                summary = f"{models} published structures · {measurements} measurements"
            else:
                summary = f"{models} models · {measurements} measurements"
            self.status.value = f"Complete · {summary}. Project <code>{escape(str(folder))}</code>"
            if "japanfold" in result:
                self.status.value += (
                    f" · JapanFold charged USD {result['japanfold']['settled_micros'] / 1e6:.6f}."
                )
            with self.results_output:
                self.results_output.clear_output(wait=True)
                _results(folder, plan["binders"])
        except (OSError, ValueError, KeyError, RuntimeError, subprocess.SubprocessError) as exc:
            self.status.value = escape(str(exc)) + (
                f" · Project <code>{escape(str(folder))}</code>" if "folder" in locals() else ""
            )
        finally:
            self.launch.disabled = self.preview_button.disabled = False


def open_ranking():
    form = RankingForm()
    form.show()
    return form
