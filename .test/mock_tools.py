#!/usr/bin/env python3
"""Small deterministic command doubles for the integration tests."""

import gzip
import json
import os
from pathlib import Path
import re
import shutil
import sys
import time
import zipfile


RUN = re.compile(r"[SED]RR[0-9]+")
ARGS = sys.argv[1:]
TOOL = Path(sys.argv[0]).name


def opt(*flags):
    return ARGS[next(ARGS.index(flag) for flag in flags if flag in ARGS) + 1]


def accession(value):
    return RUN.search(str(value)).group()


def event(tool, run, **fields):
    log = os.environ.get("TEST_EVENTS")
    if log:
        entry = dict(tool=tool, run=run, time_ns=time.time_ns(), **fields)
        with Path(log).open("ab", buffering=0) as stream:
            stream.write((json.dumps(entry) + "\n").encode())


def fastq_text(run, role, reads):
    suffix = "/1" if role == "_1" else "/2" if role == "_2" else ""
    return "".join(f"@{run}.{index}{suffix}\nACGTACGT\n+\nIIIIIIII\n" for index in range(1, reads + 1))


def version(value):
    if any(flag in ARGS for flag in ("--version", "-version", "version", "-v", "-V")):
        print(value)
        return True
    return False


def prefetch():
    if version("prefetch : 2.11.0"):
        return
    run = accession(ARGS[-1])
    destination = Path(opt("-O", "--output-directory"))
    destination = destination if destination.name == run else destination / run
    destination.mkdir(parents=True, exist_ok=True)
    event(TOOL, run)
    if run == "SRR109":
        (destination / f"{run}.sra.tmp").write_text("partial read")
        print("simulated remote failure", file=sys.stderr)
        raise SystemExit(3)
    if run == "SRR190" and os.environ.get("TEST_WAIT_FOR_RUN"):
        expected = os.environ["TEST_WAIT_FOR_RUN"]
        events = Path(os.environ["TEST_EVENTS"])
        deadline = time.monotonic() + 25
        while time.monotonic() < deadline:
            if any(row["tool"] == "samba" and row["run"] == expected
                   for row in map(json.loads, events.read_text().splitlines())):
                break
            time.sleep(0.1)
        else:
            raise SystemExit("the independent project did not start saMBA")
    (destination / f"{run}.sra").write_text(run)


def validate():
    if version("vdb-validate : 2.11.0"):
        return
    path = Path(ARGS[-1])
    if not path.read_text():
        raise SystemExit("empty archive")


def fasterq():
    if version("fasterq-dump : 2.11.0"):
        return
    if "--split-3" not in ARGS:
        raise SystemExit("--split-3 is required")
    destination = Path(opt("-O", "--outdir", "--output-directory"))
    destination.mkdir(parents=True, exist_ok=True)
    values = [arg for arg in ARGS if arg.endswith((".sra", ".sralite"))]
    run = accession(values[0] if values else ARGS[0])
    event(TOOL, run)
    layouts = {
        "SRR102": {"_1": 2, "_2": 2},
        "SRR103": {"_1": 2, "_2": 2, "": 1},
        "SRR104": {"_1": 2},
        "SRR105": {"_2": 2},
        "SRR106": {"_1": 2, "_2": 1},
        "SRR107": {},
        "SRR116": {"_1": 2, "_2": 2},
        "SRR131": {"_1": 2, "_2": 2},
    }
    parts = layouts.get(run, {"": 2})
    for role, reads in parts.items():
        (destination / f"{run}{role}.fastq").write_text(fastq_text(run, role, reads))
    if run == "SRR191" and os.environ.get("TEST_PAUSE_CONVERT"):
        Path(os.environ["TEST_PAUSE_CONVERT"]).touch()
        time.sleep(90)


def compress():
    if version("gzip 1.12"):
        return
    args = [arg for arg in ARGS if not arg.startswith("-")]
    path = Path(args[-1])
    compressed = gzip.compress(path.read_bytes(), mtime=0)
    if accession(path) == "SRR108":
        compressed = compressed[:-5]
    if "-c" in ARGS or "--stdout" in ARGS:
        sys.stdout.buffer.write(compressed)
    else:
        path.with_name(path.name + ".gz").write_bytes(compressed)
        if "-k" not in ARGS:
            path.unlink()


def fastqc():
    assert "--noextract" not in ARGS
    if version("FastQC v0.13.0"):
        return
    source = Path(ARGS[-1])
    run = accession(source)
    event(TOOL, run, filename=source.name)
    out = Path(opt("-o", "--outdir"))
    out.mkdir(parents=True, exist_ok=True)
    prefix = source.name.removesuffix(".fastq.gz").removesuffix(".fastq") + "_fastqc"
    (out / f"{prefix}.html").write_text("<html><title>Mock FastQC</title></html>\n")
    if run == "SRR115":
        return
    flag = {"SRR110": "WARN", "SRR111": "FAIL"}.get(run, "PASS")
    with zipfile.ZipFile(out / f"{prefix}.zip", "w") as archive:
        archive.writestr(
            f"{prefix}/summary.txt",
            f"FAIL\tPer base sequence quality\t{source.name}\n"
            f"{flag}\tAdapter Content\t{source.name}\n",
        )
        archive.writestr(
            f"{prefix}/fastqc_data.txt",
            "##FastQC\t0.13.0\n>>Basic Statistics\tpass\n>>END_MODULE\n",
        )


def pimento():
    proportions = Path("all_standard_primer_proportions.txt")
    proportions.write_text("")
    if version("pimento, version 1.0.3"):
        return
    source = Path(opt("-i", "--input"))
    # The temporary reverse complement can have a generic filename. Its first
    # FASTQ header carries the original accession used by these fixtures.
    with gzip.open(source, "rt") as handle:
        run = accession(handle.readline())
    prefix = opt("-o", "--output")
    mode = {"std": "std", "are_there_primers": "atp", "auto": "auto"}[ARGS[0]]
    cases = json.loads(os.environ.get("TEST_PIMENTO_CASES", "{}"))
    case = cases.get(source.name, cases.get(run, {}))
    event("pimento_" + mode, run,
          merged="--merged" in ARGS, filename=source.name)
    if ARGS[0] == "std":
        assert opt("-m") == "0.50"
        matches = case.get("std", run == "SRR112" or run == "SRR116" and source.name.endswith("_1.fastq.gz"))
        if matches == "error":
            raise SystemExit("simulated STD failure")
        if run != "SRR114" and matches != "missing":
            # Preserve the genuine format and report size. Names and sequences
            # are invented and only serve to exercise parsing and gating.
            proportions.write_text("".join(
                f"V4;P{index}:{0.75 if index == 1 and matches else 0.0}\n"
                for index in range(1, 149)
            ))
        else:
            proportions.unlink()
        print("148 primers loaded")
        Path(prefix + "_std_primer_out.txt").write_text("V4\nP1: 0.75\n" if matches else "")
        Path(prefix + "_std_primers.fasta").write_text(">P1\nACGT\n" if matches else "")
    elif ARGS[0] == "are_there_primers":
        positive = case.get("atp", run == "SRR113" or run == "SRR103" and source.name == f"{run}.fastq.gz")
        if positive == "error":
            raise SystemExit("simulated ATP failure")
        if positive == "missing":
            return
        Path(prefix + "_general_primer_out.txt").write_text(f"{int(positive)}\n0\n")
    elif ARGS[0] == "auto":
        assert opt("-st") == "FR"
        assert not any(flag in ARGS for flag in ("--merged", "-m", "-t"))
        if case.get("auto_wait_for_run"):
            expected = case["auto_wait_for_run"]
            deadline = time.monotonic() + 25
            while time.monotonic() < deadline:
                records = map(json.loads, Path(os.environ["TEST_EVENTS"]).read_text().splitlines())
                if any(row["tool"] == "samba" and row["run"] == expected for row in records):
                    break
                time.sleep(0.1)
            else:
                raise SystemExit("saMBA incorrectly waited for the AUTO report branch")
        if case.get("auto") == "error":
            raise SystemExit("simulated AUTO failure")
        Path(prefix + "_bcv.tsv").write_text(
            "\t" + "\t".join(map(str, range(2, 25))) + "\n"
            + "".join(strand + "\t" + "\t".join(["0.9"] * 23) + "\n" for strand in ("F", "R")))
        Path(prefix + "_cutoffs.tsv").write_text("strand\tinf_point\nF\t10\nR\t12\n")
        Path(prefix + "_chosen_cutoffs.txt").write_text("F: 15\nR: 17\n")
        if case.get("auto") != "missing":
            Path(prefix + "_auto_primers.fasta").write_text(">F_auto\nACGT\n>R_auto\nACGT\n")
    else:
        raise SystemExit("unsupported PIMENTO mode")


def seqkit():
    if version("seqkit v2.14.0"):
        return
    assert ARGS[0] == "seq" and "-r" in ARGS and "-p" in ARGS
    assert opt("-j") in {"1", "2"} and "-t" not in ARGS
    source = Path(ARGS[-1])
    destination = Path(opt("-o"))
    with gzip.open(source, "rt") as inp, gzip.open(destination, "wt") as out:
        lines = inp.readlines()
        for index in range(0, len(lines), 4):
            header, sequence, plus, quality = lines[index:index + 4]
            bases = sequence.strip().translate(str.maketrans("ACGT", "TGCA"))[::-1]
            out.write(header + bases + "\n" + plus + quality.strip()[::-1] + "\n")


def multiqc():
    if version("multiqc, version 1.35"):
        return
    out = Path(opt("-o", "--outdir"))
    out.mkdir(parents=True, exist_ok=True)
    filename = opt("-n", "--filename") if "-n" in ARGS or "--filename" in ARGS else "multiqc_report.html"
    if not filename.endswith(".html"):
        filename += ".html"
    (out / filename).write_text("<html><title>Mock MultiQC</title></html>\n")
    (out / "multiqc_data").mkdir(exist_ok=True)


def rscript():
    print("R=4.3.3\nDADA2=1.30.0\ntidyverse=2.0.0")


def samba():
    assert int(os.environ["SAMBA_THREADS"]) > 0
    assert os.environ["OMP_NUM_THREADS"] == "1"
    analysis = Path(opt("-o"))
    lines = Path(opt("-i")).read_text().splitlines()
    assert ARGS.count("-a") == 1 and "-c" not in ARGS
    assert Path(opt("-r")).is_file() and lines[0].lower().split("\t") == ["project", "srr"]
    group = lines[1].split("\t")[0]
    members = [line.split("\t")[1] for line in lines[1:]]
    for run in members:
        event("samba", run, group=group, members=members)
    project = analysis / group
    output = project / "outputs"
    logs = project / "logs"
    track = project / "01.dada2"
    for directory in (output, logs, track):
        directory.mkdir(parents=True, exist_ok=True)
    paired = group.endswith("__PE")
    for run in members:
        expected = [f"{run}_1.fastq.gz", f"{run}_2.fastq.gz"] if paired else [f"{run}.fastq.gz"]
        assert all((project / "00.rawdata" / name).is_symlink() for name in expected)
    fail = "SRR130" in members
    fallback = "SRR131" in members
    qc_pass = "QC 1 - Read retention: TRUE\nQC 2 - Chimera check: TRUE\n"
    qc_fail = "QC 1 - Read retention: FALSE\nQC 2 - Chimera check: TRUE\n"
    (logs / "QC_report.log").write_text(qc_fail if fail or fallback else qc_pass)
    if fallback:
        (logs / "QC_report_rerun.log").write_text(qc_pass)
        (logs / "dada2_rerun.log").write_text("mock SE rerun\n")
    (logs / "dada2.log").write_text("mock DADA2\n")
    survived = [run for run in members if run != "SRR141"]
    if "SRR145" not in members:
        filename = (
            "track_reads_through_pipeline.tsv" if paired and not fallback
            else "SE_track_reads_through_pipeline.tsv"
        )
        columns = (
            ["input", "filtered", "denoisedF", "denoisedR", "merged", "nochim"]
            if paired and not fallback else ["input", "filtered", "denoisedF", "nochim"]
        )
        rows = ["\t".join(columns)] + [
            "\t".join([run] + ["2"] * len(columns)) for run in survived
        ]
        (track / filename).write_text("\n".join(rows) + "\n")
    if fail:
        return
    asv_header = "\t".join(survived + ["full_taxonomy", "sequence"])
    asv_counts = "\t".join(["2"] * len(survived) + ["Bacteria;Test", "ACGT"])
    (output / "ASV_count_table.tsv").write_text(f"{asv_header}\n{asv_counts}\n")
    (output / "ASVs.fa").write_text(">ASV1_whatever\nACGT\n")
    genus_header = "\t".join(["full_taxonomy"] + survived)
    genus_counts = "\t".join(["Bacteria;Test"] + ["2"] * len(survived))
    (output / "genus_count_table.tsv").write_text(f"{genus_header}\n{genus_counts}\n")



if __name__ == "__main__":
    handlers = {
        "prefetch": prefetch, "vdb-validate": validate, "fasterq-dump": fasterq,
        "gzip": compress, "fastqc": fastqc, "pimento": pimento, "seqkit": seqkit,
        "multiqc": multiqc, "Rscript": rscript,
    }
    if ARGS and ARGS[0] == "samba":
        ARGS.pop(0)
        samba()
    else:
        handlers[TOOL]()
