"""CLI for synthetic cases and user-supplied reference and result tables."""

from __future__ import annotations

import json
import math
from pathlib import Path

from . import __version__
from .studio import HEADERS, compare, parse_table, score, suite, table
from .studio_cases import cases


def studio_html():
    """Build the same portable page for the installed CLI and GitHub Pages."""
    root = Path(__file__).parent
    payload = dict(version=__version__, headers=HEADERS, cases=cases())
    return (root.joinpath("studio.html").read_text(encoding="utf8")
            .replace("/*STUDIO_CODE*/", root.joinpath("studio.js").read_text(encoding="utf8"))
            .replace("/*STUDIO_DATA*/", json.dumps(payload).replace("<", r"\u003c")))


def add_studio_parser(sub):
    parser = sub.add_parser("studio", help="Compare result tables or explore 16 synthetic cases.")
    commands = parser.add_subparsers(dest="action", required=True)
    for name, help_text in [
        ("list", "List questions and case IDs."),
        ("run", "Score both bundled methods, one row per case."),
        ("export", "Write a new directory containing the reference and both methods."),
        ("report", "Create a portable interactive HTML studio."),
        ("validate", "Check table formats and key alignment."),
        ("score", "Report metrics, errors and family-specific diagnostics."),
        ("compare", "Compare A and B on the same reference."),
        ("sweep", "Score peaks across reciprocal overlap cutoffs."),
        ("guard", "Exit 2 when B regresses against A beyond the allowed drop."),
    ]:
        cmd = commands.add_parser(name, help=help_text, description=help_text)
        if name in {"list", "run"}:
            cmd.add_argument("--family", choices=HEADERS)
        elif name == "report":
            cmd.add_argument("output", type=Path)
        elif name == "export":
            cmd.add_argument("case", choices=[c["id"] for c in cases()])
            cmd.add_argument("output", type=Path)
        else:
            if name == "sweep":
                cmd.set_defaults(family="peaks")
                cmd.add_argument("--at", type=float, action="append", help="Repeat for multiple cutoffs.")
            else:
                cmd.add_argument("family", choices=HEADERS)
            cmd.add_argument("reference", type=Path)
            cmd.add_argument("a", metavar="A", type=Path)
            if name in {"compare", "guard"}:
                cmd.add_argument("b", metavar="B", type=Path)
            if name == "guard":
                cmd.add_argument("--max-drop", default=0.0, type=float)
            if name not in {"sweep", "validate"}:
                cmd.add_argument("--cutoff", type=float, help="Peak reciprocal overlap (default 0.5).")
        if name not in {"report", "export"}:
            cmd.add_argument("--json", dest="lab_report_path", type=Path, help="Write a new report file.")


def run_studio_command(args):
    if args.action == "report":
        with args.output.open("x", encoding="utf8", newline="\n") as out:
            out.write(studio_html())
        return {"report": str(args.output), "cases": len(cases())}
    if args.action == "export":
        case = next(c for c in cases() if c["id"] == args.case)
        args.output.mkdir(parents=True)
        for k in ("reference", "A", "B"):
            path = args.output / f"{k}.tsv"
            path.write_text(table(case["family"], case[k]), encoding="utf8", newline="\n")
        return {"case": args.case, "family": case["family"], "directory": str(args.output)}
    family = args.family
    if args.action == "list":
        return [{k: c[k] for k in ("id", "title", "family", "question")}
                for c in cases() if not family or c["family"] == family]
    if args.action == "run":
        return suite(family)

    reference, a = (p.read_text(encoding="utf8") for p in (args.reference, args.a))
    if args.action == "sweep":
        cutoffs = args.at or [0.1, 0.25, 0.5, 0.75, 0.9, 1]
        return [dict(cutoff=c, **score(family, reference, a, cutoff=c)["metrics"]) for c in cutoffs]
    cutoff = getattr(args, "cutoff", None)
    if cutoff is not None and family != "peaks":
        raise ValueError("--cutoff applies only to peaks")
    opts = {} if cutoff is None else {"cutoff": cutoff}
    if args.action in {"score", "validate"}:
        result = score(family, reference, a, **opts)
        if args.action == "score":
            return result
        return dict(status="valid", reference_rows=result["rows"],
                    prediction_rows=len(parse_table(family, a, prediction=True)))
    result = compare(family, reference, a, args.b.read_text(encoding="utf8"), **opts)
    if args.action == "guard":
        if not math.isfinite(args.max_drop) or args.max_drop < 0:
            raise ValueError("--max-drop must be finite and nonnegative")
        result["max_drop"] = args.max_drop
        result["status"] = "fail" if result["improvement"] < -args.max_drop else "pass"
    return result
