"""Command-line entry point for saved-array RCMES analysis."""

from __future__ import annotations

import argparse
from pathlib import Path

from rcmes.analysis.pipeline import compute_saved_relative_risk
from rcmes.config import GridSpec, StudyConfig
from rcmes.io.netcdf import sha256_file, write_relative_risk_netcdf


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="rcmes")
    commands = parser.add_subparsers(dest="command", required=True)
    analyze = commands.add_parser(
        "analyze", help="analyze MATLAB-produced saved arrays"
    )
    analyses = analyze.add_subparsers(dest="analysis", required=True)
    relative_risk = analyses.add_parser(
        "relative-risk", help="derive full-grid relative-risk maps"
    )
    relative_risk.add_argument("--input-mat", type=Path, required=True)
    relative_risk.add_argument("--output", type=Path, required=True)
    relative_risk.add_argument("--start-year", type=int, default=2001)
    relative_risk.add_argument("--end-year", type=int, default=2023)
    relative_risk.add_argument("--flavor", type=int)
    relative_risk.add_argument("--south", type=float, default=25.0)
    relative_risk.add_argument("--north", type=float, default=50.0)
    relative_risk.add_argument("--west", type=float, default=-125.0)
    relative_risk.add_argument("--east", type=float, default=-100.0)
    relative_risk.add_argument("--resolution", type=float, default=0.25)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    study = StudyConfig(
        start_year=args.start_year,
        end_year=args.end_year,
        grid=GridSpec(
            south=args.south,
            north=args.north,
            west=args.west,
            east=args.east,
            resolution_degrees=args.resolution,
        ),
    )
    results = compute_saved_relative_risk(args.input_mat, study)
    output = write_relative_risk_netcdf(
        results,
        args.input_mat,
        args.output,
        study,
        flavor=args.flavor,
    )
    print(f"Wrote {output} (sha256: {sha256_file(output)})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
