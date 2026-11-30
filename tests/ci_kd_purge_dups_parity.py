#!/usr/bin/env python3
"""Differential parity verification suite for kd-purge-dups (BasenjiPurge) vs stock purge_dups v1.2.6."""

from __future__ import annotations

import argparse
import gzip
import os
import random
import shutil
import subprocess
import tempfile
from pathlib import Path

NATIVE_TOOLS = ("pbcstat", "calcuts", "split_fa", "purge_dups", "get_seqs", "ngscstat")


def mutate_seq(seq: str, rate: float, rng: random.Random) -> str:
    bases = "ACGT"
    out = list(seq)
    for i in range(len(out)):
        if rng.random() < rate:
            alts = [b for b in bases if b != out[i]]
            out[i] = rng.choice(alts)
    return "".join(out)


def generate_purge_dups_fixture(
    out_dir: Path,
    seed: int = 2026,
    scale: int = 1,
) -> tuple[Path, Path]:
    """Generate a synthetic diploid draft assembly with a haplotig + overlap and matching long reads."""
    rng = random.Random(seed)
    bases = "ACGT"
    comp = str.maketrans("ACGT", "TGCA")

    p1_left = "".join(rng.choice(bases) for _ in range(70_000 * scale))
    p1_right = "".join(rng.choice(bases) for _ in range(70_000 * scale))
    # Contig 1 contains a 500 bp N-gap to exercise split_fa
    ctg_p1 = p1_left + ("N" * 500) + p1_right
    ctg_p2 = "".join(rng.choice(bases) for _ in range(120_000 * scale))
    # Alternate haplotig matching 45 kb region of p1_left (~1.2% divergence)
    hap_len = 45_000 * scale
    hap_start = 15_000 * scale
    ctg_hap1 = mutate_seq(p1_left[hap_start : hap_start + hap_len], 0.012, rng)
    # Contig with terminal overlap against end of ctg_p2
    ovlp_len = 25_000 * scale
    ctg_ovlp = mutate_seq(ctg_p2[-ovlp_len:], 0.010, rng) + "".join(rng.choice(bases) for _ in range(15_000 * scale))

    asm_fa = out_dir / "draft_asm.fa"
    with open(asm_fa, "w", encoding="utf-8") as fh:
        for name, seq in (
            ("ctg_primary_1", ctg_p1),
            ("ctg_primary_2", ctg_p2),
            ("ctg_haplotig_1", ctg_hap1),
            ("ctg_overlap_2", ctg_ovlp),
        ):
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")

    # Simulate long reads:
    # - 40x diploid depth across ctg_p1 (outside hap region) and ctg_p2 (outside ovlp)
    # - 20x haploid depth on the duplicated region of ctg_p1 and 20x on ctg_hap1 (bimodal peak!)
    # - 20x haploid depth on ctg_ovlp overlap region
    read_len = 6000
    reads_lines: list[str] = []
    rid = 0

    def sample_reads(source: str, depth: int, err: float = 0.002) -> None:
        nonlocal rid
        n_reads = max(20, (len(source) * depth) // read_len)
        max_start = max(1, len(source) - read_len)
        for _ in range(n_reads):
            st = rng.randrange(0, max_start)
            sub = source[st : st + read_len]
            if "N" in sub:
                continue
            s = mutate_seq(sub, err, rng)
            if rid % 2 == 1:
                s = s.translate(comp)[::-1]
            reads_lines.append(f"@sim_read_{rid:06d}\n{s}\n+\n{'~' * len(s)}\n")
            rid += 1

    # Diploid regions (~40x)
    sample_reads(p1_left[:hap_start], 40)
    sample_reads(p1_left[hap_start + hap_len :], 40)
    sample_reads(p1_right, 40)
    sample_reads(ctg_p2[:-ovlp_len], 40)
    # Haploid split regions (~20x each allele -> creates clear 20x haploid and 40x diploid peaks)
    sample_reads(p1_left[hap_start : hap_start + hap_len], 20)
    sample_reads(ctg_hap1, 20)
    sample_reads(ctg_p2[-ovlp_len:], 20)
    sample_reads(ctg_ovlp, 20)

    reads_gz = out_dir / "hifi_reads.fq.gz"
    reads_gz.write_bytes(gzip.compress("".join(reads_lines).encode("ascii"), compresslevel=4))
    return asm_fa, reads_gz


def run_cmd(cmd: list[str], stdout_path: Path | None = None, env: dict[str, str] | None = None, check: bool = True) -> subprocess.CompletedProcess[str]:
    if stdout_path is not None:
        with open(stdout_path, "wb") as out_fh:
            proc = subprocess.run(cmd, stdout=out_fh, stderr=subprocess.PIPE, env=env)
        if check and proc.returncode != 0:
            raise RuntimeError(f"Command failed (rc={proc.returncode}): {' '.join(cmd)}\nstderr:\n{proc.stderr.decode('utf-8', 'replace')}")
        return subprocess.CompletedProcess(cmd, proc.returncode, "", proc.stderr.decode("utf-8", "replace"))
    proc = subprocess.run(cmd, capture_output=True, text=True, env=env)
    if check and proc.returncode != 0:
        raise RuntimeError(f"Command failed (rc={proc.returncode}): {' '.join(cmd)}\nstdout:\n{proc.stdout}\nstderr:\n{proc.stderr}")
    return proc


def run_stock_pipeline(
    stock_bin_dir: Path,
    minimap2_bin: str,
    asm_fa: Path,
    reads_paf_gz: Path,
    out_dir: Path,
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    run_cmd([str(stock_bin_dir / "pbcstat"), "-O", str(out_dir), str(reads_paf_gz)])
    run_cmd([str(stock_bin_dir / "calcuts"), str(out_dir / "PB.stat")], stdout_path=out_dir / "cutoffs")
    run_cmd([str(stock_bin_dir / "split_fa"), str(asm_fa)], stdout_path=out_dir / "asm.split.fa")
    # Self-alignment
    p_self = run_cmd([minimap2_bin, "-x", "asm5", "-DP", "-t", "2", str(out_dir / "asm.split.fa"), str(out_dir / "asm.split.fa")])
    (out_dir / "asm.split.self.paf.gz").write_bytes(gzip.compress(p_self.stdout.encode("utf-8"), compresslevel=4))
    run_cmd(
        [
            str(stock_bin_dir / "purge_dups"),
            "-2",
            "-T",
            str(out_dir / "cutoffs"),
            "-c",
            str(out_dir / "PB.base.cov"),
            str(out_dir / "asm.split.self.paf.gz"),
        ],
        stdout_path=out_dir / "dups.bed",
    )
    run_cmd(
        [str(stock_bin_dir / "get_seqs"), "-p", str(out_dir / "purged"), str(out_dir / "dups.bed"), str(asm_fa)]
    )


def compare_outputs(ref_dir: Path, cand_dir: Path, label: str) -> None:
    files = [
        "PB.stat",
        "PB.base.cov",
        "PB.cov.wig",
        "cutoffs",
        "asm.split.fa",
        "dups.bed",
        "purged.purged.fa",
        "purged.hap.fa",
    ]
    for name in files:
        r = ref_dir / name
        c = cand_dir / name
        if not (r.is_file() and c.is_file()):
            raise AssertionError(f"[{label}] missing output {name}: ref={r.is_file()} cand={c.is_file()}")
        if r.read_bytes() != c.read_bytes():
            raise AssertionError(f"[{label}] byte diff detected in {name} (ref={r.stat().st_size} B, cand={c.stat().st_size} B)")


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify kd-purge-dups 0-diff parity against stock purge_dups v1.2.6.")
    parser.add_argument("--stock-dir", type=Path, required=True, help="Directory with stock purge_dups v1.2.6 binaries")
    parser.add_argument("--kd-dir", type=Path, required=True, help="Directory with kd-purge-dups binaries and CLI wrapper")
    parser.add_argument("--aligner", type=str, default=None, help="Path to minimap2 / kd-minimap2")
    args = parser.parse_args()

    stock_dir = args.stock_dir.resolve()
    kd_dir = args.kd_dir.resolve()
    kd_cli = kd_dir / "kd-purge-dups"
    assert kd_cli.is_file(), f"Missing CLI wrapper: {kd_cli}"

    aligner = args.aligner or shutil.which("minimap2")
    assert aligner, "minimap2 is required for differential purge_dups parity tests"

    # 1. Verify CLI diagnostics (--version, --doctor, tool pass-through, invalid --memory-budget)
    ver = run_cmd([str(kd_cli), "--version"])
    assert "1.2.6" in ver.stdout and "kd-purge-dups" in ver.stdout, f"Unexpected --version: {ver.stdout}"

    doc = run_cmd([str(kd_cli), "--doctor", "--aligner", aligner])
    assert "native_tools:      6/6 present" in doc.stdout, f"Unexpected --doctor:\n{doc.stdout}"

    bad = run_cmd(
        [str(kd_cli), "run", "-a", "a.fa", "-r", "r.fq", "-o", "/tmp/unused", "--memory-budget", "bogus", "--aligner", aligner],
        check=False,
    )
    assert bad.returncode != 0, "Expected non-zero exit on invalid --memory-budget"

    with tempfile.TemporaryDirectory(prefix="kd_purge_dups_ci_") as tmp:
        tmp_path = Path(tmp)
        asm_fa, reads_gz = generate_purge_dups_fixture(tmp_path)

        # Align reads once deterministically so stock vs kd C tools receive identical PAF input
        p_aln = run_cmd([aligner, "-x", "map-hifi", "-t", "2", str(asm_fa), str(reads_gz)])
        reads_paf_gz = tmp_path / "reads.paf.gz"
        reads_paf_gz.write_bytes(gzip.compress(p_aln.stdout.encode("utf-8"), compresslevel=4))

        # 2. Stock pipeline vs kd native C tools (libdeflate default)
        stock_out = tmp_path / "stock_out"
        kd_native_out = tmp_path / "kd_native_out"
        kd_zlib_out = tmp_path / "kd_zlib_out"

        run_stock_pipeline(stock_dir, aligner, asm_fa, reads_paf_gz, stock_out)
        run_stock_pipeline(kd_dir, aligner, asm_fa, reads_paf_gz, kd_native_out)
        compare_outputs(stock_out, kd_native_out, "native-tools-default")

        # 3. Verify KD_PURGE_DUPS_FORCE_ZLIB=1 fallback
        env_zlib = dict(os.environ, KD_PURGE_DUPS_FORCE_ZLIB="1")
        kd_zlib_out.mkdir(parents=True, exist_ok=True)
        run_cmd([str(kd_dir / "pbcstat"), "-O", str(kd_zlib_out), str(reads_paf_gz)], env=env_zlib)
        run_cmd([str(kd_dir / "calcuts"), str(kd_zlib_out / "PB.stat")], stdout_path=kd_zlib_out / "cutoffs", env=env_zlib)
        run_cmd([str(kd_dir / "split_fa"), str(asm_fa)], stdout_path=kd_zlib_out / "asm.split.fa", env=env_zlib)
        shutil.copyfile(kd_native_out / "asm.split.self.paf.gz", kd_zlib_out / "asm.split.self.paf.gz")
        run_cmd(
            [str(kd_dir / "purge_dups"), "-2", "-T", str(kd_zlib_out / "cutoffs"), "-c", str(kd_zlib_out / "PB.base.cov"), str(kd_zlib_out / "asm.split.self.paf.gz")],
            stdout_path=kd_zlib_out / "dups.bed",
            env=env_zlib,
        )
        run_cmd([str(kd_dir / "get_seqs"), "-p", str(kd_zlib_out / "purged"), str(kd_zlib_out / "dups.bed"), str(asm_fa)], env=env_zlib)
        compare_outputs(stock_out, kd_zlib_out, "force-zlib")

        # 4. Verify full end-to-end kd-purge-dups run CLI with --memory-budget 2G
        cli_out = tmp_path / "kd_cli_out"
        cli_proc = run_cmd([
            str(kd_cli), "run",
            "--assembly", str(asm_fa),
            "--reads", str(reads_gz),
            "--out-dir", str(cli_out),
            "--preset", "map-hifi",
            "-t", "2",
            "--memory-budget", "2G",
            "--aligner", aligner,
        ])
        assert "advisory --memory-budget=2G" in cli_proc.stderr, f"Missing advisory log:\n{cli_proc.stderr}"
        compare_outputs(stock_out, cli_out, "cli-run-memory-budget-2G")

        dups_lines = [ln for ln in (cli_out / "dups.bed").read_text(encoding="utf-8").splitlines() if ln.strip()]
        hap_fa_size = (cli_out / "purged.hap.fa").stat().st_size
        purged_fa_size = (cli_out / "purged.purged.fa").stat().st_size
        assert len(dups_lines) >= 1, "Expected purge_dups to flag at least 1 haplotig/overlap region"
        assert hap_fa_size > 0 and purged_fa_size > 0, f"Expected non-empty purged ({purged_fa_size} B) and hap ({hap_fa_size} B) FASTAs"

        print(
            f"kd-purge-dups differential parity PASS: all 8 pipeline artifacts "
            f"({len(dups_lines)} dups.bed record(s), purged={purged_fa_size} B, hap={hap_fa_size} B), "
            f"CLI run --memory-budget 2G & KD_PURGE_DUPS_FORCE_ZLIB=1, 0 diffs."
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
