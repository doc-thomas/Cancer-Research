"""Command-line entry points for independent extraction, fitting and application."""

import argparse
import json
from pathlib import Path
import tomllib

from .core import aggregate_habitats, assign_habitats, fit_habitats, read_subregions, write_model


def arguments(argv=None):
    parser = argparse.ArgumentParser(prog="habitat", description="ROI-based imaging habitat analysis")
    commands = parser.add_subparsers(dest="command", required=True)
    extract = commands.add_parser("extract", help="Extract SLIC labels and subregion features")
    extract.add_argument("--cases", type=Path, required=True)
    extract.add_argument("--config", type=Path, required=True)
    extract.add_argument("--out", type=Path, required=True)
    extract.add_argument("--radiomics-parameters", type=Path, help="Private or user-supplied PyRadiomics parameter file")
    fit = commands.add_parser("fit", help="Fit a GMM per region using the configured training cohort")
    fit.add_argument("--config", type=Path, required=True)
    fit.add_argument("--model", type=Path, required=True)
    transform = commands.add_parser("transform", help="Apply a frozen model and summarize per-case habitats")
    transform.add_argument("--model", type=Path, required=True)
    transform.add_argument("--out", type=Path, required=True)
    transform.add_argument("--labels-dir", type=Path, help="Optional labels/ directory from extract")
    for command in (fit, transform):
        command.add_argument("--features", type=Path, required=True)
        command.add_argument("--case-column", default="case_id")
        command.add_argument("--cohort-column", default="cohort")
    return parser, parser.parse_args(argv)


def read_config(path, section):
    with path.open("rb") as stream:
        return tomllib.load(stream)[section]


def main(argv=None):
    parser, args = arguments(argv)
    try:
        if args.command == "extract":
            from .images import extract_manifest

            settings = read_config(args.config, "extract")
            extract_manifest(args.cases, settings, args.out, args.radiomics_parameters)
            with (args.out / "extraction_settings.json").open("w", encoding="utf-8") as stream:
                json.dump(settings, stream, indent=2, allow_nan=False)
            return
        frame = read_subregions(args.features, args.case_column, args.cohort_column)
        if args.command == "fit":
            write_model(args.model, fit_habitats(frame, read_config(args.config, "fit")))
            return
        with args.model.open(encoding="utf-8") as stream:
            model = json.load(stream)
        assigned = assign_habitats(frame, model)
        summary = aggregate_habitats(assigned, model)
        args.out.mkdir(parents=True, exist_ok=False)
        if args.labels_dir is not None:
            from .images import map_habitats

            map_habitats(assigned, args.labels_dir, args.out / "habitat_maps")
        assigned.to_csv(args.out / "subregion_assignments.csv", index=False)
        summary.to_csv(args.out / "case_habitat_summary.csv", index=False)
    except ModuleNotFoundError as exc:
        parser.exit(1, f"habitat: missing dependency {exc.name!r}; install the image extra for NIfTI commands\n")
    except (KeyError, ValueError, RuntimeError, OSError) as exc:
        parser.exit(1, f"habitat: {exc}\n")


if __name__ == "__main__":
    main()
