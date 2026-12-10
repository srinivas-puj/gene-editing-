"""Command line entry point.

    python -m dnastore reproduce [--runs N] [--jobs N]
    python -m dnastore serve [--host H] [--port N]
    python -m dnastore archive FILE [--copies R] [--u U] [--s S] ...
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="dnastore", description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)

    rp = sub.add_parser("reproduce", help="rerun the report's experiments")
    rp.add_argument("--runs", type=int, default=200, help="runs per configuration (default 200)")
    rp.add_argument("--jobs", type=int, default=None, help="worker processes")

    sp = sub.add_parser("serve", help="start the local dashboard")
    sp.add_argument("--host", default="127.0.0.1")
    sp.add_argument("--port", type=int, default=8000)

    ar = sub.add_parser("archive", help="store a file in a simulated population and read it back")
    ar.add_argument("file", type=Path)
    ar.add_argument("--copies", type=int, default=2)
    ar.add_argument("--u", type=float, default=1e-6)
    ar.add_argument("--s", type=float, default=0.0)
    ar.add_argument("--coverage", type=float, default=30.0)
    ar.add_argument("--parity", type=int, default=0)
    ar.add_argument("--decoder", choices=("paper", "crc"), default="crc")
    ar.add_argument("--generations", type=int, nargs="+", default=[0, 600, 1500, 3000])
    ar.add_argument("--seed", type=int, default=7)

    args = ap.parse_args(argv)
    if args.cmd == "reproduce":
        from .experiments import RESULTS_FILE, print_report, run_all

        payload = run_all(runs=args.runs, jobs=args.jobs)
        print_report(payload)
        print(f"\nSaved {RESULTS_FILE} ({payload['runtime_seconds']} s)")
    elif args.cmd == "serve":
        from .server import serve

        serve(args.host, args.port)
    else:
        from .archive import ArchiveConfig, run

        res = run(
            args.file.read_bytes(),
            ArchiveConfig(
                u=args.u, s=args.s, copies=args.copies, coverage=args.coverage,
                parity=args.parity, decoder=args.decoder,
                readouts=tuple(args.generations), seed=args.seed,
            ),
        )
        print(f"{res['bytes']} bytes -> {res['fragments']} fragments x {args.copies} copies"
              f" ({res['density']} bits/base)")
        for snap in res["snapshots"]:
            print(f"gen {snap['generation']:>5}: recovered {snap['recovered_fraction']:.3f}"
                  f"  corrupt {snap['corrupt_blocks']}  exact={snap['exact']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
