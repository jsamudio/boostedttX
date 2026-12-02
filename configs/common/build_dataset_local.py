#!/usr/bin/env python3
"""
Build a pocket-coffea dataset JSON from local NanoAOD files given by a glob (privately made NanoAOD, e.g.
the 2024 SMEFT samples under /cms/data/store/user/ttxeft, which are in no DAS dataset). Same format as
build-datasets with --local-prefix: dataset <name>, metadata as strings, files with the prefix. nevents
is read from the files (uproot); empty or unreadable files are left out and listed.

    python3 ../common/build_dataset_local.py \\
        --files '/cms/data/store/user/ttxeft/NanoAODv15/2024/TTZ_Central/TTZ-Run3-NanoAODv15_*.root' \\
        --dataset TTZ-SMEFT_2024 --sample ttZSMEFT --year 2024 --xsec <pb> -o datasets/ttZSMEFT.json

Run where uproot is available (the container). --das-name records the MiniAOD parent in the metadata.
"""
import argparse
import glob
import json
import os
import re


def natural_key(path):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", path)]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--files", required=True, help="glob of the local .root files (quote it)")
    ap.add_argument("--dataset", required=True, help="dataset name, e.g. TTZ-SMEFT_2024")
    ap.add_argument("--sample", required=True)
    ap.add_argument("--year", required=True)
    ap.add_argument("--xsec", required=True, type=float, help="cross section in pb")
    ap.add_argument("--data", action="store_true", help="isMC = False")
    ap.add_argument("--das-name", default="", help="parent dataset, for the record")
    ap.add_argument("--local-prefix", default="file:")
    ap.add_argument("-o", "--output", required=True)
    args = ap.parse_args()

    import uproot
    paths = sorted(glob.glob(args.files), key=natural_key)
    if not paths:
        raise SystemExit(f"No file matches {args.files}")
    files, bad, nevents, size = [], [], 0, 0
    for path in paths:
        if os.path.getsize(path) == 0:
            bad.append((path, "empty file"))
            continue
        try:
            with uproot.open(path) as f:
                n = f["Events"].num_entries
        except Exception as err:                 # noqa: BLE001  (report the file, keep going)
            bad.append((path, f"unreadable ({str(err).splitlines()[0][:80]})"))
            continue
        nevents += n
        size += os.path.getsize(path)
        files.append(args.local_prefix + os.path.abspath(path))
    if not files:
        raise SystemExit("No readable file")
    meta = {"das_names": str([args.das_name] if args.das_name else []), "sample": args.sample,
            "year": args.year, "isMC": str(not args.data), "xsec": args.xsec, "nevents": nevents, "size": size}
    out = {args.dataset: {"metadata": {k: str(v) for k, v in meta.items()}, "files": files}}
    with open(args.output, "w") as f:
        json.dump(out, f, indent=2)
    print(f"{args.dataset}: {len(files)} files, {nevents} events -> {args.output}; left out {len(bad)}")
    for path, why in bad:
        print(f"    {why}: {path}")


if __name__ == "__main__":
    main()
