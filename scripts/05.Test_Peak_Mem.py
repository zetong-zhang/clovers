import argparse
import csv
import os
import re
import subprocess
import tempfile

from Bio import SeqIO

DEFAULT_TOOLS = ["clovers", "mga", "prodigal"]
_PEAK_RE = re.compile(r"Maximum resident set size[^\d]*(\d+)")


def parse_args(argv=None):
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Benchmark peak memory (RSS) of gene-finding tools "
                    "(clovers/mga/prodigal) on a set of genomes.")
    parser.add_argument("--target", required=True,
                        help="File with one genome accession per line.")
    parser.add_argument("--gbff-dir", action="append", required=True,
                        dest="gbff_dirs", metavar="DIR",
                        help="Directory containing <acc>.gbff files; may be "
                             "repeated to search multiple directories.")
    parser.add_argument("--bin", default="bin",
                        help="Directory containing the tool executables "
                             "(default: bin).")
    parser.add_argument("--output", default=None,
                        help="Output CSV path "
                             "(default: peak_memory_benchmark.csv in cwd).")
    parser.add_argument("--tools", default=",".join(DEFAULT_TOOLS),
                        help="Comma-separated tools to benchmark "
                             "(default: clovers,mga,prodigal).")
    parser.add_argument("--threads", type=int, default=16,
                        help="Threads passed to clovers via -T "
                             "(default: 16).")
    parser.add_argument("--time-bin", default="/usr/bin/time",
                        help="GNU time executable (default: /usr/bin/time).")
    return parser.parse_args(argv)


def find_gbff(acc, gbff_dirs):
    for d in gbff_dirs:
        p = os.path.join(d, acc + ".gbff")
        if os.path.isfile(p):
            return p
    return None


def run_peak(cmd, time_bin, **kw):
    """Run a command under GNU time and return peak RSS in kB."""
    report = os.path.join(kw.get("cwd", "."), "time_report.txt")
    env = os.environ.copy()
    env["LC_ALL"] = "C"
    subprocess.run(
        [time_bin, "-v", "-o", report] + cmd,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        env=env,
        check=True,
        **kw
    )
    with open(report) as fh:
        match = _PEAK_RE.search(fh.read())
    if match is None:
        raise RuntimeError("peak RSS not found in GNU time report")
    return int(match.group(1))


def tool_command(tool, fasta, bin_dir, threads):
    exe = os.path.join(bin_dir, tool)
    if tool == "clovers":
        return [exe, "-i", fasta, "-o", os.devnull,
                "-T", str(threads), "-q"]
    if tool == "mga":
        return [exe, fasta, "-s"]
    if tool == "prodigal":
        return [exe, "-i", fasta, "-q", "-o", os.devnull]
    raise ValueError(f"unsupported tool: {tool}")


def benchmark(acc, gbff_dirs, bin_dir, tools, threads, time_bin):
    gbff = find_gbff(acc, gbff_dirs)
    if gbff is None:
        raise FileNotFoundError(acc)
    records = list(SeqIO.parse(gbff, "genbank"))
    size_bp = sum(len(r.seq) for r in records)
    row = {"Genome": acc, "Size_bp": size_bp}
    with tempfile.TemporaryDirectory() as wd:
        fasta = os.path.join(wd, "genome.fa")
        SeqIO.write(records, fasta, "fasta")
        for tool in tools:
            cmd = tool_command(tool, fasta, bin_dir, threads)
            row[f"{tool}_peak_kb"] = run_peak(
                cmd, time_bin, cwd=wd)
    return row


def main(argv=None):
    args = parse_args(argv)
    tools = [t.strip() for t in args.tools.split(",") if t.strip()]
    unknown = [t for t in tools if t not in DEFAULT_TOOLS]
    if unknown:
        raise SystemExit(
            f"unsupported tool(s): {', '.join(unknown)} "
            f"(choose from {', '.join(DEFAULT_TOOLS)})")

    out_csv = args.output or os.path.join(
        os.getcwd(), "peak_memory_benchmark.csv")
    os.makedirs(os.path.dirname(os.path.abspath(out_csv)), exist_ok=True)
    bin_dir = os.path.abspath(args.bin)

    with open(args.target) as fh:
        targets = [l.strip() for l in fh if l.strip()]

    done = set()
    if os.path.isfile(out_csv):
        with open(out_csv) as fh:
            done = {r["Genome"] for r in csv.DictReader(fh)}

    fields = ["Genome", "Size_bp"] + [t + "_peak_kb" for t in tools]
    with open(out_csv, "a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        if not done:
            w.writeheader()
        for i, acc in enumerate(targets, 1):
            if acc in done:
                continue
            try:
                row = benchmark(
                    acc, args.gbff_dirs, bin_dir, tools,
                    args.threads, args.time_bin)
            except Exception as e:  # noqa: BLE001 - keep the batch running
                print(f"[{i}/{len(targets)}] {acc} FAILED: {e}", flush=True)
                continue
            w.writerow(row)
            fh.flush()
            peaks = " ".join(
                f"{t}={row.get(t + '_peak_kb', '')}KB" for t in tools)
            print(f"[{i}/{len(targets)}] {acc} size={row['Size_bp']} "
                  f"{peaks}", flush=True)

    print(f"Done. results -> {out_csv}", flush=True)


if __name__ == "__main__":
    main()
