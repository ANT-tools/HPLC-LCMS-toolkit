from __future__ import annotations

import argparse
from pathlib import Path

from lcms_toolkit.io.agilent_sequence import load_agilent_sequence, cleanup_sequence
from lcms_toolkit.processing.aggregate import aggregate_channel
from lcms_toolkit.analysis.oligohunter import run_oligohunter


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Inspect native Agilent ChemStation LC-MS data")
    p.add_argument("path", help="Sequence ZIP, sequence folder, or .D injection")
    p.add_argument("--sample", help="Sample-name substring to select for OligoHunter")
    p.add_argument("--polarity", choices=["positive", "negative"], default="positive")
    p.add_argument("--aggregate", choices=["mean", "sum", "median", "max"], default="mean")
    p.add_argument("--monomer-mass", type=float, help="Run OligoHunter with this neutral monomer mass")
    p.add_argument("--n-min", type=int, default=2)
    p.add_argument("--n-max", type=int, default=12)
    p.add_argument("--tolerance", type=float, default=0.3)
    p.add_argument("--tolerance-unit", choices=["Da", "ppm"], default="Da")
    p.add_argument("--csv", help="Optional output CSV path for OligoHunter results")
    return p


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    seq = load_agilent_sequence(args.path)
    try:
        print(f"Sequence: {seq.name}")
        print(f"Injections: {len(seq.injections)}")
        for i, inj in enumerate(seq.injections, start=1):
            print(f"  {i}. {inj.sample_name} [{inj.name}] vial={inj.vial or '-'} method={inj.method or '-'}")
            for pol, ch in inj.channels.items():
                print(f"     {pol:8s}: {ch.scan_count} scans, time={ch.time_range}")

        if args.monomer_mass is None:
            return 0

        candidates = seq.injections
        if args.sample:
            needle = args.sample.lower()
            candidates = [inj for inj in candidates if needle in inj.sample_name.lower()]
        if not candidates:
            raise SystemExit("No matching sample found")
        inj = candidates[0]
        ch = inj.get_channel(args.polarity)
        spec = aggregate_channel(ch, args.aggregate)
        result = run_oligohunter(
            spec,
            ch,
            monomer_mass=args.monomer_mass,
            n_min=args.n_min,
            n_max=args.n_max,
            polarity=args.polarity,
            tolerance=args.tolerance,
            tolerance_unit=args.tolerance_unit,
        )
        df = result.dataframe()
        print("\nOligoHunter:")
        print(df.to_string(index=False))
        if args.csv:
            Path(args.csv).parent.mkdir(parents=True, exist_ok=True)
            df.to_csv(args.csv, index=False)
            print(f"\nSaved: {args.csv}")
        return 0
    finally:
        cleanup_sequence(seq)


if __name__ == "__main__":
    raise SystemExit(main())
