import gzip
import json

import pandas as pd
import pytest

from appraise import colab_ui, japanfold
from appraise.competition_results import native_confidence
from appraise.compute_preview import estimates
from appraise.nanobody import panel, resource
from appraise.panel_inputs import sequences_from_text
from appraise.runner import RunConfig, resume, run


def test_sequence_inputs_and_advanced_chains():
    assert sequences_from_text(" AcD\n E ", receptor=True) == {"Receptor": "ACDE"}
    assert sequences_from_text(">First\nACD\nEF\n>Second\nMQS") == {"First": "ACDEF", "Second": "MQS"}
    assert sequences_from_text("name,sequence\n01,acde\nNA,mqs") == {"01": "ACDE", "NA": "MQS"}
    with pytest.raises(ValueError, match="Duplicate"):
        sequences_from_text(">one\nACD\n>ONE\nMMD")
    with pytest.raises(ValueError, match="Advanced"):
        sequences_from_text(">Complex\nAC:DE")
    assert sequences_from_text(">Complex\nAC:DE", multichain=True) == {"Complex": "AC:DE"}
    for invalid in (">", ">x\nAX", ">x\nACD\n>"):
        with pytest.raises(ValueError):
            sequences_from_text(invalid)


@pytest.mark.parametrize("n,comparisons,models", [(1, 0, 5), (10, 45, 450), (11, 55, 550), (50, 1225, 12250)])
def test_preview_counts_rates_and_provider(n, comparisons, models, monkeypatch):
    def quote(client, model, length, count, parallel, cap):
        assert length == (12 if n == 1 else 15) and count == models
        return dict(
            estimated_total_usd=count * 0.002,
            reserve_micros_per_job=100_000,
            rate_usd_per_processor_hour=0.26,
            cap_micros=cap,
        )

    monkeypatch.setattr(japanfold, "quote", quote)
    plan = estimates(
        {str(i): "A:CD" for i in range(n)},
        "ACDEFGHIK",
        5,
        backend="colabfold",
        parallel=5,
        cap=".25",
        quote_client=object(),
    )
    assert (plan["comparisons"], plan["predictions"], plan["effective_parallel"]) == (comparisons, models, 2)
    assert plan["hosted_hours"][1] > plan["hosted_hours"][0] > 0
    for row in plan["gpus"]:
        assert row["compute_units"][1] == pytest.approx(row["hours"][1] * row["cu_per_hour"])


def test_native_sidecars_keep_chain_and_pair_confidence_separate():
    ids = list("ABC")
    hosted = {
        "chains_ptm": {"B": 0.6},
        "pair_chains_iptm": {"B": {"C": 0.7}, "C": {"B": 0.2}},
        "ptm": 0.8,
        "iptm": 0.9,
    }
    assert native_confidence(hosted, ids) == ({"B": 0.6}, {}, {("B", "C"): 0.7, ("C", "B"): 0.2})
    local = {
        "chain_ids": ["C", "C", "A", "B"],
        "chain_ptm": [0.8, 0.5, 0.4],
        "chain_iptm": [0.9, 0.6, 0.5],
        "chain_pair_iptm": [[1, 0.4, 0.8], [0.1, 1, 0.2], [0.3, 0.4, 1]],
    }
    ptm, iptm, pairs = native_confidence(local, ids)
    assert (ptm["C"], iptm["C"], pairs["C", "A"], pairs["A", "C"]) == (0.8, 0.9, 0.4, 0.1)
    ptm, iptm, pairs = native_confidence({"per_chain_ptm": {"A": 0.8}, "pairwise_iptm": {"A-B": 0.5}}, ids)
    assert (ptm, iptm, pairs) == ({"A": 0.8}, {}, {("A", "B"): 0.5, ("B", "A"): 0.5})


@pytest.mark.parametrize("single,split", [(True, False), (False, True)])
def test_real_saved_models_from_sequence_inputs(tmp_path, single, split):
    pytest.importorskip("pymol")
    spec = panel()
    names = ["Nb6B9"] if single else ["Nb6B9", "Nb80"]
    receptor = tmp_path / "receptor.csv"
    binders = tmp_path / "binders.csv"
    seq = spec["receptor"]["sequence"]
    colab_ui._write_csv(receptor, [dict(receptor_name="Construct", receptor_seq=seq, scoring_mode="soluble")])
    sequences = {name: spec["candidates"][name] for name in names}
    if split:
        candidate = sequences["Nb6B9"]
        sequences["Nb6B9"] = candidate[:60] + ":" + candidate[60:]
    colab_ui._write_csv(binders, [dict(peptide_name=n, peptide_seq=s) for n, s in sequences.items()])
    source = tmp_path / "structures"
    source.mkdir()
    orders = [("Nb6B9", "Nb80")] if single else [("Nb6B9", "Nb80"), ("Nb80", "Nb6B9")]
    for left, right in orders:
        job = f"Construct_and_{left}" if single else f"Construct_and_{left}_vs_{right}"
        target = source / (job + "_unrelaxed_model_1.pdb")
        template = f"b2AR_and_{left}_vs_{right}_unrelaxed_rank_1_model_1.pdb.gz"
        atoms = []
        for line in gzip.decompress(resource(template).read_bytes()).decode().splitlines():
            if not line.startswith("ATOM") or (single and line[21] == "C"):
                continue
            if split and line[21] == ("B" if left == "Nb6B9" else "C") and int(line[22:26]) > 60:
                line = line[:21] + "E" + line[22:]
            atoms.append(line)
        target.write_text("\n".join([*atoms, "END", ""]))
        ids = sorted({line[21] for line in atoms})
        sidecar = dict(
            chains_ptm={c: 0.7 for c in ids},
            pair_chains_iptm={c: {d: 0.6 for d in ids if c != d} for c in ids},
            ptm=0.8,
            iptm=0.9,
        )
        target.with_suffix(".confidence.json").write_text(json.dumps(sidecar))
    folder = tmp_path / "rank"
    result = run(
        RunConfig(
            example="custom",
            engine="structures",
            candidates_csv=binders,
            receptor_csv=receptor,
            structures_dir=source,
            confidence="plddt-100",
            model_source="AF2",
            predictions_per_input=1,
            output_dir=folder,
        )
    )
    assert result["status"] == "complete", result
    assert resume(folder)["artifacts"] == result["artifacts"]
    ranks = pd.read_csv(folder / "ranking.csv")
    detail = pd.read_csv(folder / "competition_results.csv")
    stats = pd.read_csv(folder / "confidence_summary.csv")
    overall = pd.read_csv(folder / "model_confidence_summary.csv").set_index("metric")
    assert overall.eligible_models.eq(0 if single else 2).all()
    if not single:
        assert overall.loc["complex_ptm", "mean"] == pytest.approx(0.8)
    assert len(detail) == (2 if single else 8) and detail.mean_plddt.between(0, 100).all()
    assert detail.chain_iptm.isna().all() and (detail.chain_ptm == 0.7).all()
    assert detail[detail.role != "receptor"].binder_receptor_iptm.eq(0.6).all()
    if single:
        assert ranks["rank"].isna().all() and ranks.observed_opponents.tolist() == [0]
        assert ranks.mean_B_POI.notna().all() and stats.eligible_models.eq(0).all()
    else:
        assert (
            set(detail.chain) == set("BCDE") and detail.loc[detail.chain == "E", "protein"].eq("Nb6B9").all()
        )
        assert ranks.observed_opponents.eq(1).all() and ranks.competitive_models.eq(2).all()
        assert set(detail.outcome) == {"winner", "loser", "receptor"}
        assert stats[stats.metric == "chain_iptm"].models_with_value.eq(0).all()
        assert stats[stats.metric == "chain_ptm"].models_with_value.eq(2).all()


def test_form_defaults_preview_invalidates_and_recommends_for_larger_inputs(monkeypatch, capsys):
    form = colab_ui.RankingForm()
    toggle, body = form.advanced.children
    assert not toggle.value and body.layout.display == "none"
    assert not form.multichain.value and form.launch.disabled
    toggle.value = True
    assert body.layout.display == "" and form.multichain in body.children
    toggle.value = False
    assert body.layout.display == "none"
    form.receptor.value = "ACDE"
    form.binders.value = "\n".join(f">Binder{i}\nMKA" for i in range(11))

    def offline(*args, **kwargs):
        return estimates(*args, **dict(kwargs, quote_hosted=False))

    monkeypatch.setattr(colab_ui, "estimates", offline)
    form.preview()
    assert "Strongly recommended for speed" in capsys.readouterr().out
    assert form.plan["engine"] == "esmfold2-fast" and not form.launch.disabled
    assert form.storage.layout.display == "" and not form.disk.value
    form.status.value = "Complete · previously ranked panel"
    form.results_output.append_stdout("Previously ranked binders")
    form.binders.value = ">Single\nMKA"
    assert form.status.value.startswith("Complete")
    assert form.results_output.outputs[-1]["text"] == "Previously ranked binders"
    assert form.launch.disabled and form.plan is None
    form.preview()
    assert form.plan["engine"] == "colabfold"


def test_widget_uploads_feed_the_same_validated_sequences():
    text = b"name,sequence\n01,ACDE\nBinder-2,MMN\n"
    upload = {"content": memoryview(text)}
    for value in ({"binders.csv": upload}, (upload,)):
        parsed = sequences_from_text(colab_ui._upload_text(value))
        assert parsed == {"01": "ACDE", "Binder-2": "MMN"}
    form = colab_ui.RankingForm()
    import ipywidgets

    if ipywidgets.__version__.startswith("7."):
        form.binder_file.set_state(
            {
                "metadata": [{"name": "binders.csv", "type": "text/csv", "size": len(text)}],
                "data": [memoryview(text)],
                "_counter": 1,
            }
        )
    else:
        from datetime import datetime, timezone

        form.binder_file.value = (
            dict(
                name="binders.csv",
                type="text/csv",
                size=len(text),
                content=memoryview(text),
                last_modified=datetime.now(timezone.utc),
            ),
        )
    form.receptor.value = "MKLG"
    _, binders = form.inputs()
    assert binders == {"01": "ACDE", "Binder-2": "MMN"}
