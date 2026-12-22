#!/usr/bin/env python
"""Simulate two diploid samples with known SNVs, and check the calls.

  make_toy_data.py DIR          write reference, reads, targets, config and truth.tsv
  make_toy_data.py DIR --check  compare DIR/results with truth.tsv
"""
import argparse
import gzip
import random
import subprocess
from pathlib import Path

CONTIGS = {"chr1": 30000, "chr2": 20000}
READ, FRAG, DEPTH = 100, 300, 40
COMP = str.maketrans("ACGT", "TGCA")


def make(out):
    rng = random.Random(11)
    out.mkdir(parents=True, exist_ok=True)
    ref = {c: "".join(rng.choices("ACGT", k=n)) for c, n in CONTIGS.items()}
    (out / "genome.fa").write_text("".join(f">{c}\n{s}\n" for c, s in ref.items()))
    targets = [(c, s, s + 1500) for c, n in CONTIGS.items() for s in range(2000, n - 3000, 5000)]
    (out / "targets.bed").write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in targets))
    truth, rows = [], ["sample,R1,R2"]
    sites = [(c, p) for c, n in CONTIGS.items() for p in range(1000, n - 1000, 997)]
    alts = {(c, p): rng.choice([b for b in "ACGT" if b != ref[c][p]]) for c, p in sites}
    for sample in ("sampleA", "sampleB"):
        haps = [{c: list(s) for c, s in ref.items()} for _ in range(2)]
        for c, p in sites:
            gt = rng.choice([(0, 0), (0, 1), (1, 1)])
            for h, allele in zip(haps, gt):
                if allele:
                    h[c][p] = alts[c, p]
            truth.append((sample, c, p + 1, ref[c][p], alts[c, p], sum(gt)))
        r1, r2 = out / f"{sample}_R1.fastq.gz", out / f"{sample}_R2.fastq.gz"
        rows.append(f"{sample},{r1},{r2}")
        with gzip.open(r1, "wt") as f1, gzip.open(r2, "wt") as f2:
            n = 0
            for c, length in CONTIGS.items():
                hap = ["".join(h[c]) for h in haps]
                for _ in range(length * DEPTH // (2 * READ)):
                    s = rng.randrange(length - FRAG)
                    frag = rng.choice(hap)[s:s + FRAG]
                    if rng.random() < 0.5:
                        frag = frag.translate(COMP)[::-1]
                    n += 1
                    f1.write(f"@{sample}{n}/1\n{frag[:READ]}\n+\n{'I' * READ}\n")
                    f2.write(f"@{sample}{n}/2\n{frag[-READ:].translate(COMP)[::-1]}\n+\n{'I' * READ}\n")
    (out / "samples.csv").write_text("\n".join(rows) + "\n")
    (out / "truth.tsv").write_text("".join("\t".join(map(str, t)) + "\n" for t in truth))
    (out / "config.yaml").write_text(
        f"samples: {out}/samples.csv\noutdir: {out}/results\nreference: {out}/genome.fa\n"
        f"known_sites: []\ncontigs: [{', '.join(CONTIGS)}]\ntargets: {out}/targets.bed\ntarget_padding: 0\n")


def check(out, targets_only):
    targets = [l.split("\t") for l in (out / "targets.bed").read_text().splitlines()]
    def on_target(c, p):
        return any(c == t[0] and int(t[1]) < p <= int(t[2]) for t in targets)
    truth = {}
    for line in (out / "truth.tsv").read_text().splitlines():
        s, c, p, r, a, n = line.split("\t")
        if int(n) and (not targets_only or on_target(c, int(p))):
            truth[s, c, int(p), r, a] = int(n)
    vcf = out / "results/variants/cohort.filtered.vcf.gz"
    text = subprocess.run(["bcftools", "query", "-f", r"[%SAMPLE\t%CHROM\t%POS\t%REF\t%ALT\t%GT\n]",
                           "-i", 'GT="alt" && (FILTER="PASS" || FILTER=".")', str(vcf)],
                          check=True, capture_output=True, text=True).stdout
    calls = {}
    for line in text.splitlines():
        s, c, p, r, a, gt = line.split("\t")
        calls[s, c, int(p), r, a] = gt.replace("|", "/").split("/").count("1")
    found = sum(calls.get(k) == n for k, n in truth.items())
    false = len(set(calls) - set(truth))
    print(f"{found}/{len(truth)} true genotypes recovered, {false} false calls")
    assert found >= 0.95 * len(truth) and false <= 0.02 * len(truth) + 1


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("dir", type=Path)
    p.add_argument("--check", action="store_true")
    p.add_argument("--targets-only", action="store_true")
    a = p.parse_args()
    check(a.dir.resolve(), a.targets_only) if a.check else make(a.dir.resolve())
