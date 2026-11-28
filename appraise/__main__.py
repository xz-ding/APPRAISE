"""Command-line interface to the shared APPRAISE runner."""

import argparse
import json
import subprocess
import sys
from contextlib import redirect_stdout

from .runner import RunConfig, preflight, resume, run


def main(argv=None):
    parser = argparse.ArgumentParser(prog="python -m appraise")
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("run", "score"):
        cmd = commands.add_parser(name, help="Model pairwise competitions" if name == "run" else "Score saved evidence on CPU")
        examples = ["b2ar-two", "b2ar-six", "b2ar-panel"] if name == "run" else ["b2ar-saved", "b2ar-reference"]
        cmd.add_argument("--example", default=examples[0], choices=[*examples, "custom"])
        cmd.add_argument("--output", required=True, dest="output_dir")
        cmd.add_argument("--predictions-per-input", default=5, type=int)
        cmd.add_argument("--candidates-csv")
        cmd.add_argument("--receptor-csv")
        cmd.add_argument("--receptor-name", help="Select a row by name when the receptor CSV has several rows")
        cmd.add_argument("--preview", action="store_true", help="Validate settings and count jobs without starting a run")
        if name == "run":
            cmd.add_argument("--engine", default="auto", choices=["auto", "colabfold", "esmfold2-fast"])
            cmd.add_argument("--seed", default=0, type=int)
        else:
            cmd.add_argument("--structures", dest="structures_dir")
            cmd.add_argument("--confidence", choices=["plddt-100"], help="Declare model pLDDT in the B-factor field")
            cmd.add_argument("--model-source", help="Name the engine that produced the saved predictions")
            cmd.add_argument("--structure-chains", help="Ordered chain IDs for candidate 1, candidate 2 and receptor")
    commands.add_parser("resume", help="Verify and resume a run").add_argument("--run-dir", required=True)
    args = vars(parser.parse_args(argv))
    command = args.pop("command")
    preview = args.pop("preview", False)
    if command == "score" and args["example"] == "custom":
        args["engine"] = "structures"
    if preview:
        try:
            result = preflight(RunConfig(**args))
        except (OSError, ValueError, subprocess.SubprocessError) as exc:
            print(json.dumps({"status": "failed", "failure_code": "configuration_error", "error": str(exc)}))
            return 1
        print(json.dumps(result, indent=2, allow_nan=False))
        return 0

    def progress(event):
        if event["stage"] == "preflight":
            print(f"{event['selected_engine']} · {event['selection_reason']}", file=sys.stderr, flush=True)
        print(f"{event['stage']} {event.get('active_input') or ''} "
              f"{event['completed_predictions']}/{event['expected_predictions']} · {event['elapsed_seconds']:.0f}s",
              file=sys.stderr, flush=True)
    # Setup libraries can print diagnostics before returning a result.
    with redirect_stdout(sys.stderr):
        result = resume(args["run_dir"], progress=progress) if command == "resume" else run(RunConfig(**args), progress=progress)
    print(json.dumps(result, indent=2, allow_nan=False))
    return {"complete": 0, "failed": 1, "blocked": 3, "interrupted": 130}[result["status"]]


if __name__ == "__main__":
    sys.exit(main())
