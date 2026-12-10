#!/usr/bin/env python3
"""Merge EFT scaling JSONs (eft_scaling_ttlf.py) of several runs into one, for a combined card.

combineCards.py prefixes every channel with its label (SR13=card.txt -> SR13_Zhpt1), so the channel
names of each run's JSON are rewritten with a format: {region} and {channel} are the parts of the
original name before and after the first '_' (SR_Zhpt1 -> SR, Zhpt1), {name} the whole name.

    python3 merge_eft_scaling.py -o combine_scaling_ttlf0p2_Run2_2024.json \\
        'Run2/combine_scaling_ttlf0p2_2018.json:{region}13_{channel}' \\
        'Run3/combine_scaling_ttlf0p2_2024.json:{region}13p6_{channel}' \\
        --card datacard_eft_Run2_2024.txt

With --card, every (channel, process) of the merged JSON must exist in the card (else it stops), and the
EFT-scaled signal columns of the card without an entry are listed. Each run keeps its own scaling (13 or
13.6 TeV); the WCs are those of the inputs (a warning if they differ between them).
"""
import argparse
import json
import sys


def rename(name, fmt):
    region, _, channel = name.partition("_")
    if not channel:
        region, channel = "", name
    return fmt.format(region=region, channel=channel, name=name)


def card_columns(path):
    """{(bin, process)} of the process columns, and the signal ones (process index <= 0)."""
    lines = [l.split() for l in open(path) if l.strip() and not l.startswith("#")]
    bins = [l for l in lines if l[0] == "bin"]
    procs = [l for l in lines if l[0] == "process"]
    if len(bins) < 2 or len(procs) < 2:
        raise SystemExit(f"{path}: no bin/process lines found")
    names, idx = (procs[0], procs[1]) if not procs[0][1].lstrip("-").isdigit() else (procs[1], procs[0])
    cols = list(zip(bins[1][1:], names[1:], idx[1:]))
    return {(b, p) for b, p, _ in cols}, {(b, p) for b, p, i in cols if int(i) <= 0}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("inputs", nargs="+", help="JSON:FORMAT, e.g. combine_scaling_2018.json:{region}13_{channel}")
    ap.add_argument("-o", "--output", required=True)
    ap.add_argument("--card", help="combined card to check the channel / process names against")
    args = ap.parse_args()

    merged, wcs = [], {}
    for item in args.inputs:
        path, sep, fmt = item.partition(":")
        if not sep or "{" not in fmt:
            raise SystemExit(f"'{item}': expected JSON:FORMAT with {{region}}, {{channel}} or {{name}}")
        entries = json.load(open(path))
        for e in entries:
            e = dict(e, channel=rename(e["channel"], fmt))
            merged.append(e)
            wcs.setdefault(path, set()).update(e["parameters"])
        print(f"{path}: {len(entries)} entries, channels -> {sorted({rename(e['channel'], fmt) for e in entries})}")
    if len({frozenset(w) for w in wcs.values()}) > 1:
        print("[WARNING] the inputs have different WCs: " + "; ".join(f"{p}: {sorted(w)}" for p, w in wcs.items()))
    keys = [(e["channel"], e["process"]) for e in merged]
    dup = {k for k in keys if keys.count(k) > 1}
    if dup:
        raise SystemExit(f"duplicate (channel, process) after renaming: {sorted(dup)}")

    if args.card:
        columns, signals = card_columns(args.card)
        missing = sorted(set(keys) - columns)
        if missing:
            raise SystemExit(f"not in {args.card}: {missing[:10]}{' ...' if len(missing) > 10 else ''} "
                             f"({len(missing)} of {len(keys)}); check the formats against the combineCards labels")
        unscaled = sorted(signals - set(keys))
        print(f"{args.card}: all {len(keys)} entries found; signal columns without scaling: {len(unscaled)}"
              + (f" {unscaled[:10]}{' ...' if len(unscaled) > 10 else ''}" if unscaled else ""))

    with open(args.output, "w") as f:
        json.dump(merged, f, indent=1)
    print(f"Wrote {len(merged)} entries to {args.output}")


if __name__ == "__main__":
    sys.exit(main())
