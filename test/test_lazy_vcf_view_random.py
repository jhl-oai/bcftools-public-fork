#!/usr/bin/env python3
"""Deterministic differential checks for the lazy VCF FORMAT filter path."""

import os
import random
import subprocess
import sys
import tempfile
from pathlib import Path


def run(cmd, env=None):
    return subprocess.run(cmd, env=env, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, check=False)


def sample_value(rng):
    if rng.random() < 0.12:
        dp = "."
        ab = "."
        ad = "."
        pl = "."
    else:
        ref = rng.randint(0, 24)
        alt = rng.randint(0, 24)
        depth = ref + alt
        dp = str(depth)
        ab = "." if depth == 0 else f"{alt / depth:.3f}"
        if rng.random() < 0.18:
            ad = str(ref)
        else:
            ad = f"{ref},{alt}"
        if rng.random() < 0.18:
            pl = f"{rng.randint(0, 80)},{rng.randint(0, 80)}"
        else:
            pl = ",".join(str(rng.randint(0, 80)) for _ in range(3))

    gt = rng.choice(["0/0", "0/1", "1/1", "./."])
    ft = rng.choice(["PASS", "LowQual", "q10", "."])
    return f"{gt}:{dp}:{ab}:{ad}:{pl}:{ft}"


def write_vcf(path):
    rng = random.Random(20260513)
    samples = ["S1", "S2", "S3", "S4", "S5"]
    with path.open("w", encoding="ascii") as fh:
        fh.write("##fileformat=VCFv4.3\n")
        fh.write("##contig=<ID=1>\n")
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n')
        fh.write('##FORMAT=<ID=AB,Number=1,Type=Float,Description="Allele balance">\n')
        fh.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n')
        fh.write('##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Likelihoods">\n')
        fh.write('##FORMAT=<ID=FT,Number=1,Type=String,Description="Sample filter">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")
        fh.write("\t".join(samples))
        fh.write("\n")
        for pos in range(1, 31):
            qual = "." if pos % 11 == 0 else str(rng.randint(10, 400))
            row = ["1", str(pos), f"r{pos}", "A", "C", qual, "PASS", ".",
                   "GT:DP:AB:AD:PL:FT"]
            row.extend(sample_value(rng) for _ in samples)
            fh.write("\t".join(row))
            fh.write("\n")


def main():
    bcftools = os.environ.get("BCFTOOLS", "./bcftools")
    filters = [
        "FORMAT/DP>10",
        "FORMAT/AB>0.5 & FORMAT/DP>10",
        "FORMAT/AB>0.5 & FORMAT/DP>10 & FORMAT/AD[:1]>5",
        "FORMAT/DP>10 & FORMAT/DP<45",
        "FORMAT/DP[0]>10",
        "FORMAT/AD[]>8",
        "FORMAT/AD[:*]>8",
        "FORMAT/AD[:0,1]>8",
        "FORMAT/AD[:0-1]>8",
        "FORMAT/AD[:1-]>8",
        "FORMAT/PL[:0-2]<20",
        "FORMAT/FT=\"PASS\"",
        "FORMAT/FT!=\"PASS\"",
        "FORMAT/FT~\"PASS\"",
        "FORMAT/AB>0.5 | FORMAT/DP>20",
        "FORMAT/AB>0.5 || FORMAT/DP>20",
        "FORMAT/AB>0.5 && FORMAT/DP>20",
    ]

    with tempfile.TemporaryDirectory(prefix="bcftools-lazy-random.") as tmp:
        tmp_path = Path(tmp)
        vcf = tmp_path / "random-format.vcf"
        write_vcf(vcf)

        lazy_env = os.environ.copy()
        lazy_env["BCFTOOLS_LAZY_VCF"] = "1"
        lazy_env["BCFTOOLS_LAZY_VCF_STATS"] = "1"

        for expr in filters:
            base = run([bcftools, "view", "--no-version", "-Ou", "-i", expr,
                        str(vcf)])
            lazy = run([bcftools, "view", "--no-version", "-Ou", "-i", expr,
                        str(vcf)], env=lazy_env)
            if base.returncode != 0 or lazy.returncode != 0:
                sys.stderr.write(f"command failed for {expr!r}\n")
                sys.stderr.write(base.stderr.decode("utf-8", "replace"))
                sys.stderr.write(lazy.stderr.decode("utf-8", "replace"))
                return 1
            if base.stdout != lazy.stdout:
                sys.stderr.write(f"lazy output mismatch for {expr!r}\n")
                sys.stderr.write(lazy.stderr.decode("utf-8", "replace"))
                return 1
            if "FORMAT/FT" in expr:
                stderr = lazy.stderr.decode("utf-8", "replace")
                if "declined=filter_unsupported" not in stderr:
                    sys.stderr.write(f"expected lazy decline for {expr!r}\n")
                    sys.stderr.write(stderr)
                    return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
