"""Matched Beagle 5.5 comparisons following tsls PR 49."""

import gzip
import hashlib
import json
import shutil
import subprocess
from contextlib import ExitStack
from pathlib import Path

import numpy as np

import rice

JAR = Path("data/beagle/beagle.jar")
SHA256 = "7319f4af9638be05c18dcc1bfb8fb41a58a09293507ebf0d54617d0e40df5a70"
PHASED = np.array([b"\t0|0", b"\t0|1", b"\t1|0", b"\t1|1"])
UNPHASED = np.array([b"\t0/0", b"\t0/1", b"\t1/1", b"\t./."])


def header(stream, chrom, prefix, count):
    names = "".join(f"\t{prefix}{j}" for j in range(count))
    stream.write(
        (
            f"##fileformat=VCFv4.2\n##contig=<ID={chrom}>\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT{names}\n"
        ).encode()
    )


def chromosome(panel):
    return "20" if panel.canadian else panel.arm[3]


def observations(panel, task):
    if task == "joint" and panel.observed is not None:
        return panel.observed
    return panel.truth[:, ::2] + panel.truth[:, 1::2]


def export_all(panel, folder, *, tuned=False):
    tasks = ["joint"]
    if panel.observed is None:
        tasks.extend(["imputation", "phasing"])
    write_inputs(panel, tasks, folder, tuned=tuned)


def export(panel, task, folder, *, tuned=False):
    write_inputs(panel, [task], folder, tuned=tuned)


def tuned_inputs(panel, tasks, folder):
    """Use the precomputed donor bref3, restricting the panel to queried sites."""
    chrom = chromosome(panel)
    positions = panel.ts.sites_position.astype(np.int64)
    rice.write_map(panel.arm, folder / "chr.map")
    for task in tasks:
        indices = (
            np.arange(len(positions))
            if task == "phasing"
            else np.flatnonzero(panel.typed)
        )
        with (folder / f"{task}.vcf").open("wb") as stream:
            header(stream, chrom, "Q", panel.truth.shape[1] // 2)
            if task == "imputation":
                codes = 2 * panel.truth[:, ::2] + panel.truth[:, 1::2]
                table = PHASED
            else:
                codes = observations(panel, task)
                table = UNPHASED
            for j in indices:
                a, b = panel.alleles[j]
                prefix = (
                    f"{chrom}\t{positions[j]}\t.\t{a}\t{b}\t.\tPASS\t.\tGT".encode()
                )
                stream.write(prefix + table[codes[j]].tobytes() + b"\n")
    region = f"{chrom}:{positions[0]}-{positions[-1]}"
    settings = {"arm": panel.arm, "region": region}
    (folder / "tuned.json").write_text(json.dumps(settings))


def write_inputs(panel, tasks, folder, *, tuned=False):
    if tuned:
        return tuned_inputs(panel, tasks, folder)
    (folder / "tuned.json").unlink(missing_ok=True)
    ts = panel.ts
    chrom = chromosome(panel)
    positions = ts.sites_position.astype(np.int64) + int(panel.canadian)
    if panel.canadian:
        shutil.copyfile("data/canadian/chr.map", folder / "chr.map")
    else:
        with (folder / "chr.map").open("w") as f:
            for j, p in enumerate(positions):
                print(chrom, j, f"{panel.cm[j]:.12f}", p, file=f)
    counts = {task: observations(panel, task) for task in tasks}
    with ExitStack() as stack:
        ref = stack.enter_context((folder / "ref.vcf").open("wb"))
        header(ref, chrom, "R", ts.num_samples // 2)
        queries = {}
        for task in tasks:
            stream = stack.enter_context((folder / f"{task}.vcf").open("wb"))
            header(stream, chrom, "Q", panel.truth.shape[1] // 2)
            queries[task] = stream
        for j, variant in enumerate(ts.variants()):
            alleles = variant.alleles
            g = variant.genotypes
            if variant.has_missing_data:
                raise ValueError(f"Missing donor call at {j}")
            if panel.alleles is not None:
                alleles = panel.alleles[j].tolist()
                recode = np.array(
                    [alleles.index(a) for a in variant.alleles], dtype=np.int8
                )
                g = recode[g]
            a, b = alleles
            prefix = f"{chrom}\t{positions[j]}\t.\t{a}\t{b}\t.\tPASS\t.\tGT".encode()
            ref.write(prefix + PHASED[2 * g[::2] + g[1::2]].tobytes() + b"\n")
            for task, stream in queries.items():
                if task != "phasing" and not panel.typed[j]:
                    continue
                if task == "imputation":
                    h = panel.truth[j]
                    calls = PHASED[2 * h[::2] + h[1::2]]
                else:
                    calls = UNPHASED[counts[task][j]]
                stream.write(prefix + calls.tobytes() + b"\n")


def execute(folder, task, *, gp=False):
    with JAR.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != SHA256:
            raise ValueError("Unexpected Beagle JAR")
    command = java_command(folder, task, gp=gp)
    with (folder / f"{task}.log").open("w") as f:
        subprocess.run(
            command, cwd=folder, stdout=f, stderr=subprocess.STDOUT, check=True
        )


def java_command(folder, task, *, gp=False):
    settings = folder / "tuned.json"
    reference = "ref.vcf"
    extra = []
    if settings.exists():
        config = json.loads(settings.read_text())
        reference = (rice.ROOT / config["arm"] / "donors.bref3").resolve()
        extra = [
            f"chrom={config['region']}",
            "seed=73",
            "em=false",
            "ne=3000000",
            "err=0.08",
            "cluster=0.0005",
            "imp-states=1600",
        ]
        if task == "phasing":
            extra.append("impute=false")
    command = [
        "java",
        "-XX:ActiveProcessorCount=1",
        "-Xmx8g",
        "-jar",
        str(JAR.resolve()),
        f"gt={task}.vcf",
        f"ref={reference}",
        "map=chr.map",
        f"out={task}-beagle",
        "nthreads=1",
    ]
    if task == "imputation":
        command.append("ap=true")
    if gp:
        command.append("gp=true")
    return command + extra


def read(panel, task, folder):
    """Check all coordinates, alleles and observed calls before scoring."""
    pairs = panel.truth.shape[1] // 2
    dosage = np.empty((panel.ts.num_sites, pairs))
    phase = np.empty_like(dosage, dtype=np.int8)
    gp = None
    if task == "imputation":
        prob = np.empty_like(panel.truth, dtype=float)
    typed = (
        np.ones(panel.ts.num_sites, dtype=bool) if task == "phasing" else panel.typed
    )
    counts = observations(panel, task)
    chrom = chromosome(panel)
    positions = panel.ts.sites_position
    with gzip.open(folder / f"{task}-beagle.vcf.gz", "rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                if line.split()[9:] != [f"Q{i}" for i in range(pairs)]:
                    raise ValueError("Unexpected Beagle target order")
                break
        for j, line in zip(range(panel.ts.num_sites), f, strict=True):
            fields = line.split()
            if panel.alleles is None:
                site = panel.ts.site(j)
                alleles = site.ancestral_state, site.mutations[0].derived_state
            else:
                alleles = tuple(panel.alleles[j])
            if (
                fields[0] != chrom
                or int(fields[1]) != positions[j] + int(panel.canadian)
                or tuple(fields[3:5]) != alleles
            ):
                raise ValueError(f"Unexpected Beagle marker at site {j}")
            if ("IMP" in fields[7].split(";")) == typed[j]:
                raise ValueError(f"Unexpected Beagle mask at site {j}")
            keys = fields[8].split(":")
            if j == 0 and "GP" in keys:
                gp = np.empty((*dosage.shape, 3), dtype=np.float32)
            if ("GP" in keys) != (gp is not None):
                raise ValueError(f"Inconsistent GP fields at site {j}")
            for i, call in zip(range(pairs), fields[9:], strict=True):
                values = dict(zip(keys, call.split(":"), strict=True))
                left, right = map(int, values["GT"].split("|"))
                dosage[j, i] = float(values.get("DS", left + right))
                phase[j, i] = left
                if gp is not None:
                    gp[j, i] = values["GP"].split(",")
                if not typed[j] and "DS" not in values:
                    raise ValueError("Missing imputed dosage")
                if typed[j] and counts[j, i] >= 0 and left + right != counts[j, i]:
                    raise ValueError(f"Changed observed genotype at site {j}")
                if task == "imputation":
                    prob[j, 2 * i] = float(values["AP1"])
                    prob[j, 2 * i + 1] = float(values["AP2"])
    if task == "imputation":
        np.testing.assert_array_equal(prob[typed], panel.truth[typed])
        np.testing.assert_allclose(
            prob[:, ::2] + prob[:, 1::2], dosage, atol=0.011, rtol=0
        )
        result = {"dosage": dosage, "probabilities": prob}
    else:
        result = {"dosage": dosage, "phase": phase}
    if gp is not None:
        for i in range(0, len(gp), 10000):
            block = gp[i : i + 10000]
            np.testing.assert_allclose(block.sum(axis=2), 1, atol=0.016, rtol=0)
        result["gp"] = gp
    return result
