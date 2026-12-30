#!/usr/bin/env python3
"""Parse hifiasm log diagnostics and detect purge_dups hom_cov collapse."""

from __future__ import annotations

import argparse
from pathlib import Path
import re
import shlex
import sys


PEAK_RE = re.compile(r"peak_hom:\s*(-?\d+);\s*peak_het:\s*(-?\d+)")
PURGE_HOM_RE = re.compile(r"homozygous read coverage threshold:\s*(\d+)")
PURGE_DUP_RE = re.compile(r"purge duplication coverage threshold:\s*(\d+)")
PRIM_RANGE_RE = re.compile(r"primary contig coverage range:\s*\[(\d+),")
DEDUP_RE = re.compile(r"dedup_base::(\d+),\s*miss_base::(\d+)")


def parse_hifiasm_log_text(
    text: str,
    *,
    ploidy: str = "diploid",
    retry_ratio: float = 0.65,
    explicit_hom_cov: bool = False,
) -> dict[str, object]:
    peak_hom = -1
    peak_het = -1
    max_peak_het = -1
    purge_hom_cov = -1
    purge_dup_cov = -1
    primary_cov_min = -1
    dedup_base = -1
    miss_base = -1

    for line in text.splitlines():
        m = PEAK_RE.search(line)
        if m:
            peak_hom = int(m.group(1))
            het = int(m.group(2))
            peak_het = het
            if het > max_peak_het:
                max_peak_het = het
            continue
        m = PURGE_HOM_RE.search(line)
        if m:
            purge_hom_cov = int(m.group(1))
            continue
        m = PURGE_DUP_RE.search(line)
        if m:
            purge_dup_cov = int(m.group(1))
            continue
        m = PRIM_RANGE_RE.search(line)
        if m:
            primary_cov_min = int(m.group(1))
            continue
        m = DEDUP_RE.search(line)
        if m:
            dedup_base = int(m.group(1))
            miss_base = int(m.group(2))
            continue

    effective_peak_het = max_peak_het if max_peak_het > 0 else peak_het
    warnings: list[str] = []
    should_retry = False
    recommended_hom_cov = -1

    if ploidy == "diploid":
        if peak_hom > 0 and purge_hom_cov > 0 and purge_hom_cov < retry_ratio * peak_hom:
            warnings.append("PURGE_HOM_COV_MISMATCH")
            if not explicit_hom_cov:
                should_retry = True
                recommended_hom_cov = peak_hom
        if max_peak_het <= 0 and peak_hom > 0:
            warnings.append("LIKELY_HOMOZYGOUS_OR_HAPLOID")
        if dedup_base >= 2_000_000:
            warnings.append("HIGH_DEDUP_BASE")

    return {
        "peak_hom": peak_hom,
        "peak_het": effective_peak_het,
        "purge_hom_cov": purge_hom_cov,
        "purge_dup_cov": purge_dup_cov,
        "primary_cov_min": primary_cov_min,
        "dedup_base": dedup_base,
        "miss_base": miss_base,
        "should_retry_hom_cov": "yes" if should_retry else "no",
        "recommended_hom_cov": recommended_hom_cov,
        "warnings": ";".join(warnings) if warnings else "OK",
    }


def write_stats_tsv(
    out_path: Path,
    *,
    sample_id: str,
    ploidy: str,
    stats: dict[str, object],
    retried: str = "no",
    effective_hom_cov: str = "",
) -> None:
    cols = [
        "sample_id",
        "ploidy",
        "peak_hom",
        "peak_het",
        "purge_hom_cov",
        "purge_dup_cov",
        "primary_cov_min",
        "dedup_base",
        "miss_base",
        "hom_cov_retried",
        "effective_hom_cov",
        "hifiasm_warnings",
    ]
    vals = [
        sample_id,
        ploidy,
        str(stats["peak_hom"]) if stats["peak_hom"] >= 0 else "NA",
        str(stats["peak_het"]) if stats["peak_het"] >= 0 else "NA",
        str(stats["purge_hom_cov"]) if stats["purge_hom_cov"] >= 0 else "NA",
        str(stats["purge_dup_cov"]) if stats["purge_dup_cov"] >= 0 else "NA",
        str(stats["primary_cov_min"]) if stats["primary_cov_min"] >= 0 else "NA",
        str(stats["dedup_base"]) if stats["dedup_base"] >= 0 else "NA",
        str(stats["miss_base"]) if stats["miss_base"] >= 0 else "NA",
        retried,
        effective_hom_cov if effective_hom_cov else "auto",
        str(stats["warnings"]),
    ]
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\t".join(cols) + "\n" + "\t".join(vals) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--log", required=True, type=Path)
    parser.add_argument("--sample-id", default="sample")
    parser.add_argument("--ploidy", default="diploid", choices=["haploid", "diploid"])
    parser.add_argument("--retry-ratio", type=float, default=0.65)
    parser.add_argument("--explicit-hom-cov", action="store_true")
    parser.add_argument("--retried", default="no", choices=["yes", "no"])
    parser.add_argument("--effective-hom-cov", default="")
    parser.add_argument("--out-tsv", type=Path)
    parser.add_argument("--shell", action="store_true")
    args = parser.parse_args()

    text = args.log.read_text(encoding="utf-8", errors="replace") if args.log.is_file() else ""
    stats = parse_hifiasm_log_text(
        text,
        ploidy=args.ploidy,
        retry_ratio=args.retry_ratio,
        explicit_hom_cov=args.explicit_hom_cov,
    )
    if args.out_tsv:
        write_stats_tsv(
            args.out_tsv,
            sample_id=args.sample_id,
            ploidy=args.ploidy,
            stats=stats,
            retried=args.retried,
            effective_hom_cov=args.effective_hom_cov,
        )
    if args.shell:
        for key in (
            "peak_hom",
            "peak_het",
            "purge_hom_cov",
            "purge_dup_cov",
            "primary_cov_min",
            "dedup_base",
            "miss_base",
            "should_retry_hom_cov",
            "recommended_hom_cov",
            "warnings",
        ):
            print(f"ha_{key}={shlex.quote(str(stats[key]))}")


if __name__ == "__main__":
    main()
