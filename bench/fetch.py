#!/usr/bin/env python3
"""Download benchmark mitogenome datasets from NCBI (E-utilities).

Datasets:
  suina, animals10       : copied from the vgOrient repository (Alexandra's sets)
  apes6, mammals22       : Andre Jorgensen's Medium and Hard sets (accessions below)
  hominoidea ... sarcopterygii : Alexandra Balicki's NCBI queries (thesis App. G),
                           randomly sub-sampled (fixed seed) to her dataset sizes.

usage: fetch.py OUTDIR [dataset ...] [--vgorient DIR] [--from-json DIR]

--from-json DIR re-downloads the exact accessions listed in DIR/<dataset>.json (as written
by an earlier run; the repository ships them in bench_data/empirical). Without it, the
taxon datasets are re-queried and re-sampled, which gives a different set as NCBI grows.
suina and animals10 are read from a local clone of the vgOrient repository (--vgorient,
its datasets/ directory) unless --from-json is given.
"""
import argparse
import json
import os
import random
import shutil
import sys
import time
import urllib.parse
import urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TOOL = "pandia-benchmark"

APES6 = ["GU189665.1", "JN191188.1", "KF914214.1", "KU308539.1", "NC_002083.1", "NC_011120.1"]
MAMMALS22 = APES6 + ["AJ421451.1", "NC_012771.1", "EF545592.1", "MW538294.1", "JN632613.1", "NC_020690.1",
                     "KC572708.1", "LC726588.1", "MW242801.1", "NC_014047.1", "MW733805.1", "NC_050682.1",
                     "OQ199689.1", "OQ199690.1", "NC_002765.1", "NC_040292.1"]

QUERY = ("((((((({taxon} [Organism] AND mitochondrion AND complete genome[Title] NOT isolate[Title] "
         "NOT voucher[Title] NOT strain[Title] NOT clone[Title] NOT haplotype[Title] NOT haplogroup[Title] "
         "NOT breed[Title] NOT UNVERIFIED[Title])) AND 16000:20000[Sequence Length]) NOT homo sapiens[Title])) "
         "NOT sp.[Title]))")
TAXA = {"hominoidea": ("Hominoidea", 18), "haplorrhini": ("Haplorrhini", 134), "eutheria": ("Eutheria", 115),
        "mammalia": ("Mammalia", 111), "tetrapoda": ("Tetrapoda", 123), "sarcopterygii": ("Sarcopterygii", 136)}


def _get(url, params, tries=4):
    params = dict(params, tool=TOOL)
    data = urllib.parse.urlencode(params).encode()
    for t in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, data=data), timeout=120) as r:
                return r.read().decode()
        except Exception as e:  # noqa: BLE001
            if t == tries - 1:
                raise
            time.sleep(2 + 3 * t)
    return ""


def efetch(accs):
    out = []
    for i in range(0, len(accs), 100):
        out.append(_get(EUTILS + "efetch.fcgi", {"db": "nuccore", "id": ",".join(accs[i:i + 100]),
                                                 "rettype": "fasta", "retmode": "text"}))
        time.sleep(0.4)
    return "".join(out)


def esearch_all(term):
    r = json.loads(_get(EUTILS + "esearch.fcgi", {"db": "nuccore", "term": term, "retmax": 100000,
                                                   "retmode": "json", "idtype": "acc"}))
    return r["esearchresult"]["idlist"]


def write(outdir, name, fasta, meta):
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, f"{name}.fasta"), "w") as fh:
        fh.write(fasta if fasta.endswith("\n") else fasta + "\n")
    with open(os.path.join(outdir, f"{name}.json"), "w") as fh:
        json.dump(meta, fh, indent=1)
    n = fasta.count(">")
    print(f"{name}: {n} sequences", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description="Download the benchmark mitogenome datasets.")
    ap.add_argument("outdir")
    ap.add_argument("datasets", nargs="*", help="datasets to fetch (default: all)")
    ap.add_argument("--vgorient", help="datasets/ directory of a vgOrient repository clone "
                                       "(source of suina and animals10 without --from-json)")
    ap.add_argument("--from-json", metavar="DIR",
                    help="re-download the accessions listed in DIR/<dataset>.json instead of "
                         "re-querying NCBI or reading vgOrient")
    a = ap.parse_args()
    outdir = a.outdir
    which = a.datasets or ["suina", "animals10", "apes6", "mammals22"] + list(TAXA)
    for name in which:
        if os.path.exists(os.path.join(outdir, f"{name}.fasta")):
            print(f"{name}: exists, skipped", file=sys.stderr)
            continue
        js = os.path.join(a.from_json, f"{name}.json") if a.from_json else None
        if js and os.path.exists(js):
            with open(js) as fh:
                meta = json.load(fh)
            if not meta.get("accessions"):
                sys.exit(f"{js}: no accession list")
            write(outdir, name, efetch(meta["accessions"]), meta)
        elif name in ("suina", "animals10"):
            if not a.vgorient:
                sys.exit(f"{name}: pass --vgorient (vgOrient datasets/ directory) or --from-json")
            d = os.path.join(a.vgorient, "suina" if name == "suina" else "10_animals")
            fa = "".join(open(os.path.join(d, f)).read().strip() + "\n"
                         for f in sorted(os.listdir(d)) if f.endswith((".fasta", ".fa", ".fna")))
            accs = [line[1:].split()[0] for line in fa.splitlines() if line.startswith(">")]
            sub = os.path.basename(os.path.normpath(d))
            write(outdir, name, fa, {"source": f"vgOrient repository, datasets/{sub}", "accessions": accs})
        elif name in ("apes6", "mammals22"):
            accs = APES6 if name == "apes6" else MAMMALS22
            write(outdir, name, efetch(accs), {"source": "Jorgensen 2024 thesis", "accessions": accs})
        elif name in TAXA:
            taxon, n = TAXA[name]
            term = QUERY.format(taxon=taxon)
            hits = sorted(esearch_all(term))
            rng = random.Random(f"pandia-{name}")
            pick = sorted(rng.sample(hits, min(n, len(hits))))
            write(outdir, name, efetch(pick), {"source": "Balicki 2022 thesis App. G query", "query": term,
                                               "n_hits": len(hits), "date": time.strftime("%Y-%m-%d"),
                                               "accessions": pick})
        else:
            sys.exit(f"unknown dataset {name}")


if __name__ == "__main__":
    main()
