"""Check the disk amplitudes in amplitudes/ and report their counts.

usage: python3 scripts/check_amplitudes.py               (run from the repository root; needs NumPy only)
       python3 scripts/check_amplitudes.py --write-tsv   (also regenerates amplitudes/channels.tsv)

The script
  1. recomputes the content hash wave_sha256 of every set of external states from the stored momenta and
     polarisations and compares it with the stored hash and with index.csv,
  2. checks that every record of index.csv points to a stored wave, and that its canonical value is the one stored
     in the .npz file,
  3. recomputes every residual |A[S] - A_disk| / max(1, |A[S]|, |A_disk|) from the stored prediction A[S] and value,
  4. checks the SHA-256 of the amplitude files listed in SHA256SUMS,
  5. reproduces the record counts of the paper (four fields: 19,112 direct records, 1,439 reserved records in all 61
     assignments, excluding 14 controls, and 934 reserved neutral transfers) and prints counts per channel and split.
The action is not re-evaluated: the predictions are those stored with the records.
"""
import collections
import csv
import hashlib
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
AMP = ROOT / "amplitudes"
SPLITS = ("fit", "heldout", "pole_or_control", "other")


def load_index():
    with open(AMP / "index.csv", newline="") as f:
        return list(csv.DictReader(f))


def legs(d, i):
    """Momenta (n, 10) and the list of flattened polarisations of wave i of an opened .npz file."""
    off = d["pol_offsets"][i]
    pol = d["pol_data"]
    return d["k"][i], [pol[off[j]:off[j + 1]] for j in range(len(off) - 1)]


def wave_hash(species, k, pols):
    return hashlib.sha256(species.encode() + np.ascontiguousarray(k).tobytes()
                          + b"".join(np.ascontiguousarray(p).tobytes() for p in pols)).hexdigest()


def scaled(a, b):
    return abs(a - b) / max(1.0, abs(a), abs(b))


def cnum(re, im):
    return complex(float(re), float(im)) if re != "" else None


def main():
    index = load_index()
    fail = []
    files = sorted({r["file"] for r in index})
    stored = {}
    n_waves = 0
    for name in files:
        with np.load(AMP / name, allow_pickle=False) as d:
            arr = {k: d[k] for k in d.files}
        for i, (h, sp) in enumerate(zip(arr["wave_sha256"], arr["species"])):
            k, pols = legs(arr, i)
            if wave_hash(str(sp), k, pols) != h:
                fail.append(f"{name} row {i}: wave_sha256 mismatch")
        stored[name] = arr
        n_waves += len(arr["wave_sha256"])

    n_res = 0
    for r in index:
        arr = stored[r["file"]]
        row = int(r["row"])
        if arr["wave_sha256"][row] != r["wave_sha256"] or arr["species"][row] != r["species"]:
            fail.append(f"{r['record_id']}: index does not match {r['file']} row {row}")
            continue
        v = cnum(r["value_re"], r["value_im"])
        if r["canonical"] == "yes":
            col = "disk" if r["kind"] == "direct" else "neutral_transfer"
            if arr[col][row] != v:
                fail.append(f"{r['record_id']}: canonical value differs from {r['file']}[{col}][{row}]")
        p = cnum(r["prediction_re"], r["prediction_im"])
        if p is not None:
            n_res += 1
            for col, t in (("residual", v), ("residual_stored", cnum(r["stored_re"], r["stored_im"]))):
                if abs(scaled(p, t) - float(r[col])) > 5e-4 * float(r[col]) + 1e-300:
                    fail.append(f"{r['record_id']}: {col} not reproduced")

    sums = {}
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        h, name = line.split(maxsplit=1)
        if name.startswith("amplitudes/"):
            sums[name] = h
    for name, h in sorted(sums.items()):
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != h:
            fail.append(f"SHA256SUMS: {name} differs")
    for name in ["amplitudes/index.csv"] + ["amplitudes/" + f for f in files]:
        if name not in sums:
            fail.append(f"SHA256SUMS: {name} not listed")

    # ------------------------------------------------------------------ counts
    four = [r for r in index if r["n_fields"] == "4" and r["inventory"] == "replay"]
    direct = [r for r in four if r["kind"] == "direct"]
    by = collections.Counter((r["kind"], r["split"]) for r in four)
    reserved = [r for r in direct if r["split"] == "heldout" and r["role"] != "sealed Z"]
    controls = [r for r in direct if r["split"] == "heldout" and r["role"] == "sealed Z"]
    worst = collections.defaultdict(float)
    for r in reserved:
        worst[r["source_channel"]] = max(worst[r["source_channel"]], float(r["residual_stored"]))
    expect = {("direct", "fit"): 7779, ("direct", "heldout"): 1453, ("direct", "pole_or_control"): 3752,
              ("direct", "other"): 6128, ("neutral_transfer", "fit"): 3233, ("neutral_transfer", "heldout"): 934,
              ("neutral_transfer", "other"): 22}
    for key, n in expect.items():
        if by[key] != n:
            fail.append(f"four fields {key}: {by[key]} records, per_record_split.csv has {n}")
    checks = [(len(direct), 19112), (len(reserved), 1439), (len(controls), 14),
              (len({r["source_channel"] for r in reserved}), 61), (by[("neutral_transfer", "heldout")], 934),
              (sum(v < 1e-10 for v in worst.values()), 46), (sum(v < 1e-8 for v in worst.values()), 59)]
    if any(a != b for a, b in checks):
        fail.append(f"paper counts not reproduced: {checks}")

    print(f"{len(index)} records on {n_waves} sets of external states in {len(files)} files; "
          f"{n_res} residuals recomputed.")
    print(f"Four fields: {len(direct)} direct records, of which {len(reserved)} reserved in "
          f"{len({r['source_channel'] for r in reserved})} assignments (plus {len(controls)} controls); "
          f"{by[('neutral_transfer', 'heldout')]} reserved neutral transfers.")
    print(f"Largest reserved residual below 1e-10 in {checks[5][0]} and below 1e-8 in {checks[6][0]} assignments; "
          "above 1e-8: " + ", ".join(f"{c} {v:.1e}" for c, v in sorted(worst.items(), key=lambda t: -t[1])
                                     if v >= 1e-8) + ".")
    print()
    table = channel_table(index)
    w = max(len(t[1]) for t in table)
    print(f"{'n':>2} {'channel':<{w}} " + " ".join(f"{s:>15}" for s in SPLITS) + f" {'transfer':>9} {'amplitudes':>10}")
    for n, ch, codes, cnt, tr, amps in table:
        print(f"{n:>2} {ch:<{w}} " + " ".join(f"{cnt[s]:>15}" for s in SPLITS) + f" {tr:>9} {amps:>10}")
    if "--write-tsv" in sys.argv:
        with open(AMP / "channels.tsv", "w") as f:
            f.write("n_fields\tchannel\tsource_channels\t" + "\t".join(SPLITS)
                    + "\tneutral_transfer\tdistinct_amplitudes\n")
            for n, ch, codes, cnt, tr, amps in table:
                f.write(f"{n}\t{ch}\t{codes}\t" + "\t".join(str(cnt[s]) for s in SPLITS) + f"\t{tr}\t{amps}\n")
    print()
    if fail:
        print(f"FAILED ({len(fail)}):")
        for x in fail[:50]:
            print("  " + x)
        sys.exit(1)
    print("All checks passed.")


def channel_table(index):
    rows = collections.defaultdict(list)
    for r in index:
        rows[(int(r["n_fields"]), r["channel"])].append(r)
    out = []
    for (n, ch), rs in sorted(rows.items()):
        d = [r for r in rs if r["kind"] == "direct"]
        cnt = collections.Counter(r["split"] for r in d)
        tr = sum(r["kind"] == "neutral_transfer" for r in rs)
        codes = ",".join(sorted({r["source_channel"] for r in rs}))
        amps = sum(r["canonical"] == "yes" for r in rs)
        out.append((n, ch, codes, cnt, tr, amps))
    return out


if __name__ == "__main__":
    main()
