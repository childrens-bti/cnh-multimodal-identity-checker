#!/usr/bin/env python3
"""Resolve the EPIC 'rs' identity-probe IDs to GRCh38 coordinates.

Coordinates are fetched from the Ensembl REST API rather than hardcoded, so
they are verifiable and tied to a named assembly. Result is cached; delete
outputs/rs_positions_hg38.tsv to refetch.

  python3 -I scripts/rs_positions_hg38.py outputs/rs_probe_ids.txt
"""
import json, sys, time, urllib.request, urllib.error, os

SERVER = "https://rest.ensembl.org"
OUT = "outputs/rs_positions_hg38.tsv"


def fetch(rsids):
    """POST in batches; Ensembl caps variation POST at 200 ids."""
    out = {}
    for i in range(0, len(rsids), 200):
        chunk = rsids[i:i + 200]
        req = urllib.request.Request(
            f"{SERVER}/variation/homo_sapiens",
            data=json.dumps({"ids": chunk}).encode(),
            headers={"Content-Type": "application/json",
                     "Accept": "application/json"})
        for attempt in range(4):
            try:
                with urllib.request.urlopen(req, timeout=60) as r:
                    out.update(json.load(r))
                break
            except urllib.error.HTTPError as e:
                if e.code == 429 and attempt < 3:
                    time.sleep(2 ** attempt); continue
                print(f"  HTTP {e.code} for batch {i}", file=sys.stderr); break
            except Exception as e:
                if attempt < 3:
                    time.sleep(2 ** attempt); continue
                print(f"  failed batch {i}: {e}", file=sys.stderr)
    return out


def main():
    ids_file = sys.argv[1] if len(sys.argv) > 1 else "outputs/rs_probe_ids.txt"
    rsids = [l.strip() for l in open(ids_file) if l.strip().startswith("rs")]
    if not rsids:
        sys.exit(f"no rs ids in {ids_file}")

    if os.path.exists(OUT):
        print(f"==> using cached {OUT} (delete to refetch)")
        return

    print(f"==> resolving {len(rsids)} rs ids against Ensembl GRCh38")
    data = fetch(rsids)

    rows, missing = [], []
    for rs in rsids:
        rec = data.get(rs)
        placed = False
        if rec:
            for m in rec.get("mappings", []):
                # Primary assembly only -- skip patches/haplotypes.
                if m.get("assembly_name") == "GRCh38" and "_" not in str(m.get("seq_region_name", "")):
                    rows.append((rs, f"chr{m['seq_region_name']}", m["start"],
                                 m.get("allele_string", "")))
                    placed = True
                    break
        if not placed:
            missing.append(rs)

    os.makedirs("outputs", exist_ok=True)
    with open(OUT, "w") as fh:
        fh.write("rsid\tchrom\tpos\talleles\n")
        for r in sorted(rows, key=lambda x: (x[1], x[2])):
            fh.write("\t".join(map(str, r)) + "\n")
    with open("outputs/rs_sites_hg38.bed", "w") as fh:
        for rs, c, p, _ in sorted(rows, key=lambda x: (x[1], x[2])):
            fh.write(f"{c}\t{p-1}\t{p}\t{rs}\n")

    print(f"==> resolved {len(rows)}/{len(rsids)} -> {OUT}")
    if missing:
        print(f"==> UNRESOLVED ({len(missing)}): {' '.join(missing)}", file=sys.stderr)


if __name__ == "__main__":
    main()
