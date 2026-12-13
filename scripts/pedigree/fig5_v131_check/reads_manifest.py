#!/usr/bin/env python3
"""Manifest of every WGS read file of the four WashU pedigree people (user 2026-12-05: last restart, all reads).

usage: reads_manifest.py ENA_RUNS_TSV PRESENT_TXT > reads_manifest.tsv
ENA_RUNS_TSV: ENA read_run search (run, sample_accession, sample_alias, platform, model, strategy, layout, reads, bases, study, first_public)
for sample aliases HG06803/4/7/8 and *_blood; Hi-C, RAD-Seq and other samples are dropped (counted on stderr). PRESENT_TXT: run accessions
already on moosefs. Per run the NCBI SDL locator (s3.us-east-1) gives the files: the SRA-normalized file, or the submitted FASTQ when SRA
has no normalized file (Element AVITI). Every file must have size and md5.
out columns: person, hg, run, platform, model, bases, file, bytes, md5, url, on_moosefs
"""
import json, sys, time, urllib.request, collections
P = {"HG06803": "PAN010", "HG06804": "PAN011", "HG06807": "PAN027", "HG06808": "PAN028"}
present = set(l.strip() for l in open(sys.argv[2]) if l.strip()); drop = collections.Counter()
print("person\thg\trun\tplatform\tmodel\tbases\tfile\tbytes\tmd5\turl\ton_moosefs")
for l in open(sys.argv[1]):
    r = l.rstrip("\n").split("\t"); hg = r[2].split("_")[0]
    if hg not in P or r[5] != "WGS": drop[(r[2], r[5])] += 1; continue
    for t in range(5):
        try: d = json.load(urllib.request.urlopen(f"https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc={r[0]}&location=s3.us-east-1", timeout=120)); break
        except Exception as e: print(f"retry {r[0]}: {e!r}", file=sys.stderr); time.sleep(20)
    else: sys.exit(f"ERROR SDL failed for {r[0]}")
    fs = d["result"][0].get("files", [])
    if not fs: sys.exit(f"ERROR no files for {r[0]}: {d['result'][0].get('msg')}")
    sra = [f for f in fs if f.get("type") == "sra"]; fs = sra if sra else fs
    for f in fs:
        if not f.get("md5") or not f.get("size"): sys.exit(f"ERROR {r[0]} {f.get('name')}: no size or md5")
        print("\t".join([P[hg], r[2], r[0], r[3], r[4], r[8] or "0", f["name"], str(f["size"]), f["md5"], f["locations"][0]["link"], "yes" if r[0] in present else "no"]))
for k, v in sorted(drop.items()): print(f"dropped {k}: {v} runs", file=sys.stderr)
