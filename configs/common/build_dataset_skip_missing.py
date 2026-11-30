#!/usr/bin/env python3
"""
Build a pocket-coffea dataset JSON from the files that are on local storage, skipping the files that are not.

pocket-coffea's build-datasets stops when a file of a dataset has no replica at the allowed sites ("No SITE
available for N/M file(s)"), and it has no option to leave such files out. Some files have no replica
anywhere (lost; e.g. 5/544 of TTBB-TTtoLNu2Q ext1, 2026-11-30), so their Rucio rule never completes. This
script lists each DAS dataset of a definitions entry (dasgoclient), keeps the files present under
--local-root, reads nevents from the files (uproot) and writes the json_output of the entry in the format of
build-datasets with --local-prefix (dataset <key>_<year>, metadata as strings, files with the prefix).

Leaving files out is safe for the normalization: outputToPkl divides by the sum of sign(genWeight) of the
processed events (and theory_sums), not by the dataset's nevents. It only lowers the MC statistics.

    python3 ../common/build_dataset_skip_missing.py --cfg datasets/ttbb_remade_definitions.json -k TTBBtoLNu2Q

DAS (dasgoclient) and uproot are usually not in the same place (host vs container): then in two steps,
    host:      python3 ../common/build_dataset_skip_missing.py --cfg ... -k TTBBtoLNu2Q --write-lfn-lists das_lists
    container: python3 ../common/build_dataset_skip_missing.py --cfg ... -k TTBBtoLNu2Q --lfn-lists das_lists
(the first only queries DAS and writes one text file of LFNs per DAS dataset; no uproot needed).
"""
import argparse
import json
import os
import subprocess


def das_files(das_name):
    out = subprocess.run(["dasgoclient", "-query", f"file dataset={das_name}"],
                         capture_output=True, text=True, check=True).stdout.split()
    if not out:
        raise SystemExit(f"No files in DAS for {das_name}")
    return sorted(set(out))


def lfn_list_path(directory, das_name):
    return os.path.join(directory, das_name.strip("/").replace("/", "__") + ".txt")


def build_entry(key, entry, local_root, prefix, list_files=das_files):
    import uproot
    datasets = {}
    for block in entry["files"]:
        meta = dict(block["metadata"])
        name = f"{key}_{meta['year']}"
        files, skipped, bad, nevents, size = [], [], [], 0, 0
        for das_name in block["das_names"]:
            for lfn in list_files(das_name):
                path = os.path.join(local_root, lfn.lstrip("/"))
                if not os.path.exists(path):
                    skipped.append(lfn)
                    continue
                # present but empty or unreadable (e.g. left by a failed transfer): left out too, listed apart
                if os.path.getsize(path) == 0:
                    bad.append((lfn, "empty file"))
                    continue
                try:
                    with uproot.open(path) as f:
                        n = f["Events"].num_entries
                except Exception as err:                 # noqa: BLE001  (report the file, keep going)
                    bad.append((lfn, f"unreadable ({str(err).splitlines()[0][:80]})"))
                    continue
                nevents += n
                size += os.path.getsize(path)
                files.append(prefix + lfn)
        if not files:
            raise SystemExit(f"{name}: no file of {block['das_names']} under {local_root}")
        meta.update({"das_names": str(block["das_names"]), "sample": entry["sample"],
                     "nevents": nevents, "size": size})
        datasets[name] = {"metadata": {k: str(v) for k, v in meta.items()}, "files": files}
        print(f"{name}: {len(files)} files, {nevents} events; left out: {len(skipped)} not on local storage, "
              f"{len(bad)} empty or unreadable")
        for lfn in skipped:
            print(f"    missing: {lfn}")
        for lfn, why in bad:
            print(f"    {why}: {lfn}")
    return datasets


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cfg", required=True, help="dataset definitions JSON (as for build-datasets)")
    ap.add_argument("-k", "--keys", nargs="+", required=True)
    ap.add_argument("--local-root", default="/cms/data", help="where /store/... is mounted")
    ap.add_argument("--local-prefix", default="file:/cms/data", help="prefix of the file names in the JSON")
    ap.add_argument("--write-lfn-lists", metavar="DIR", help="only query DAS and write the LFN lists to DIR (host)")
    ap.add_argument("--lfn-lists", metavar="DIR", help="read the LFN lists from DIR instead of DAS (container)")
    args = ap.parse_args()

    cfg = json.load(open(args.cfg))
    if args.write_lfn_lists:
        os.makedirs(args.write_lfn_lists, exist_ok=True)
        for key in args.keys:
            for block in cfg[key]["files"]:
                for das_name in block["das_names"]:
                    lfns = das_files(das_name)
                    path = lfn_list_path(args.write_lfn_lists, das_name)
                    with open(path, "w") as f:
                        f.write("\n".join(lfns) + "\n")
                    print(f"{das_name}: {len(lfns)} files -> {path}")
        return
    if args.lfn_lists:
        def list_files(das_name):
            path = lfn_list_path(args.lfn_lists, das_name)
            if not os.path.exists(path):
                raise SystemExit(f"No LFN list {path} (write it on the host with --write-lfn-lists)")
            return sorted(set(open(path).read().split()))
    else:
        list_files = das_files
    for key in args.keys:
        entry = cfg[key]
        out = build_entry(key, entry, args.local_root, args.local_prefix, list_files=list_files)
        path = entry["json_output"]
        with open(path, "w") as f:
            json.dump(out, f, indent=2)
        print(f"Saved {path}")


if __name__ == "__main__":
    main()
