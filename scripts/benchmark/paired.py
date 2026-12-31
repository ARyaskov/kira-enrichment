#!/usr/bin/env python3
"""Paired POSIX benchmark. All input generation and row comparisons are outside timing."""
import argparse
import hashlib
import json
from pathlib import Path
import random
import statistics
import tempfile
import sys

from run import host, measure

BASE = "569a25131b5c6201025648a39192f968cc137c2c21a81f137b837aca3645b891"
SIDES = ("baseline", "candidate")


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def digest(rows):
    data = json.dumps(rows, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(data.encode()).hexdigest()


def distribution(samples):
    med = statistics.median(samples)
    return dict(median=med, mad=statistics.median(abs(x-med) for x in samples),
                minimum=min(samples), maximum=max(samples))


def fixture(root, shape):
    root.mkdir()
    n, terms = (160, 16) if shape == "groups" else (2048, 128)
    rng = random.Random(104760)
    genes = [f"g{i:05}" for i in range(n)]
    partial = shape in ("dense", "mixed", "skew")
    background = [g for i, g in enumerate(genes) if not partial or i % 5]
    for name, values in (("genes", genes), ("universe", background),
                         ("fg", background[:len(background)//(3 if shape == "dense" else 25)])):
        (root/name).write_text("".join(g+"\n" for g in values))
    (root/"rank").write_text("".join(f"{g}\t{len(background)//2-i//3*3}\n"
                                     for i, g in enumerate(background)))
    edges = 0
    with (root/"sets.gmt").open("w") as out:
        for t in range(terms):
            size = 6 + t % 13
            if shape == "dense" or (shape == "mixed" and t % 3 == 0):
                size = 400 + t
            if shape == "skew" and t % 32 == 0:
                size = 1200
            members = rng.sample(genes, size)
            if shape == "skew":
                members[0] = background[0]
            members = sorted(set(members))
            edges += len(members)
            print(f"T{t:04}", "Synthetic", *members, sep="\t", file=out)
    return dict(genes=n, terms=terms, edges=edges, population=len(background),
                foreground=len((root/"fg").read_text().splitlines()),
                sha256={p.name: sha(p) for p in sorted(root.iterdir())})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("baseline", "candidate", "output"):
        parser.add_argument("--"+flag, type=Path, required=True)
    parser.add_argument("--baseline-revision", default=BASE)
    parser.add_argument("--candidate-revision", required=True)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--cpu")
    parser.add_argument("--ram-bytes", type=int)
    parser.add_argument("--controls-dir", type=Path, help="Optional local pinned GO and Reactome files")
    args = parser.parse_args()
    builds = [args.baseline.resolve(), args.candidate.resolve()]
    cli = [d/"kira-enrichment" for d in builds]
    metadata = host()
    if args.cpu:
        metadata["processor"] = args.cpu
    if args.ram_bytes:
        metadata["total_memory"] = args.ram_bytes
    controls = args.controls_dir.resolve() if args.controls_dir else None
    data = dict(host=metadata, full=args.full, revisions=[args.baseline_revision, args.candidate_revision],
                binaries=[{name: sha(d/name) for name in ("kira-enrichment", "examples/ora_measure",
                          "examples/gsea_measure")} for d in builds],
                order=list(SIDES), fixtures={}, cases={})
    if args.output.exists():
        parser.error("output already exists")

    with tempfile.TemporaryDirectory(prefix="kira-paired-") as tmp:
        directory = Path(tmp)
        work = [directory/s for s in SIDES]
        for path in work:
            path.mkdir()

        def pair(name, commands, metric="wall_ms", units=1, heavy=False, check=True,
                 profile=False, separate=False, bundle=False, build_db=False):
            count = (3 if heavy else 7) if args.full else 1
            result = {"metric": metric, "units": units, "pairs": count, "runs": [[], []],
                      "argv": [[str(x).replace(tmp, "$WORK").replace(str(builds[i]), "$BUILD")
                                .replace(str(controls) if controls else "$NO_RESOURCE", "$RESOURCES")
                                .replace(str(Path.cwd()), "$REPO")
                                for x in cmd] for i, cmd in enumerate(commands)]}
            expected = None
            for trial in range(-1, count):
                for i in ([0, 1] if trial % 2 == 0 else [1, 0]):
                    cmd = commands[i]
                    outdir = work[i]/f"result-{name}-{trial}"
                    extra = ["--out", outdir] if bundle else ["--output", outdir] if build_db else []
                    output, stats = measure(cmd + extra, work[i])
                    if build_db:
                        if sha(outdir) != sha(db[i]):
                            raise ValueError("non-deterministic snapshot")
                        outdir.unlink()
                    stats["wall_ms"] = stats["process_wall_s"]*1000
                    raw = json.loads(output) if output else {}
                    if metric != "wall_ms":
                        stats.update(raw)
                    elif check:
                        if bundle:
                            rows = {str(p.relative_to(outdir)): json.loads(p.read_bytes())
                                    for p in sorted(outdir.rglob("results.json"))}
                            if len(rows) != 3:
                                raise ValueError("missing split bundle results")
                        else:
                            rows = raw["groups" if "groups" in raw else "results"]
                        value = digest(rows)
                        if expected is None:
                            expected = value
                        if expected != value and not separate:
                            raise ValueError(f"{name}: row mismatch {expected} {value}")
                        result.setdefault("scientific_sha256", {})[SIDES[i]] = value
                    if trial == -1:
                        result.setdefault("first_process", []).append(dict(side=SIDES[i], **stats))
                    else:
                        result["runs"][i].append(stats)
            if profile:
                profile_path = work[1]/(name+".json")
                measure([*commands[1], "--profile-json", profile_path], work[1])
                result["profile"] = json.loads(profile_path.read_bytes())
            for i, runs in enumerate(result["runs"]):
                result[SIDES[i]] = {k: distribution([x[k] for x in runs])
                                   for k in dict.fromkeys([metric, "wall_ms", "peak_rss_kib",
                                       "process_user_s", "process_system_s", "minor_faults", "major_faults"])}
                result[SIDES[i]]["units_per_second"] = 1000*units/result[SIDES[i]][metric]["median"]
            if not separate:
                result["paired_baseline_over_candidate"] = distribution(
                    [b[metric]/c[metric] for b, c in zip(*result["runs"])])
            data["cases"][name] = result
            print(name, *[round(result[s][metric]["median"], 3) for s in SIDES], flush=True)

        for shape in ("groups", "sparse", "dense", "mixed", "skew", "scg"):
            if not args.full and shape in ("sparse", "skew"):
                continue
            if shape == "scg":
                root = Path("tests/fixtures").resolve()
                genes = root/"universe.tsv"
                info = {"sha256": {"genes": sha(genes), "sets": sha(root/"sets.gmt"),
                                   "manifest": sha(root/"scg/manifest.json")}}
            else:
                root = directory/shape
                info = fixture(root, shape)
                genes = root/"genes"
            data["fixtures"][shape] = info
            db = [p/(shape+".kenrich") for p in work]
            build = ["db", "build", "--species", "Homo sapiens", "--taxonomy-id", "9606",
                     "--resource-release", "synthetic-v1", "--id-type", "fixture",
                     "--gmt", root/"sets.gmt", "--genes", genes]
            info["snapshots"] = []
            for i in range(2):
                _, stats = measure([cli[i], *build, "--output", db[i]], work[i])
                info["snapshots"].append({"sha256": sha(db[i]), "file_bytes": db[i].stat().st_size,
                                          "build": stats})
            def command(sub, flags):
                return [[cli[i], sub, "--db", db[i], *flags] for i in range(2)]
            if shape == "scg":
                pair("scg_split", command("run", ["--bundle", root/"scg", "--method", "both",
                     "--max-marker-padj", "0.05", "--direction", "split", "--exclude-undefined",
                     "--min-size", "1", "--scope", "global", "--threads", "4"]), bundle=True)
                continue
            if shape == "mixed":
                pair("build", [[c,*build] for c in cli], build_db=True,check=False)
                for action in ("inspect", "validate"):
                    pair(action, [[cli[i], "db", action, db[i]] for i in range(2)], check=False, profile=True)
                info["sections"] = json.loads(measure([cli[1], "db", "inspect", db[1]], work[1])[0])
            flags = ["--universe", root/"universe", "--threads", "4", "--min-size", "1"]
            ora = command("ora", [*flags, "--genes", root/"fg"])
            pair("ora_"+shape, ora, profile=True)
            if shape == "dense":
                for policy in ("none", "significant"):
                    pair("evidence_"+policy, [ora[0], [*ora[1], "--evidence", policy]], separate=True)
            if shape != "groups":
                continue
            for method in ("simple", "multilevel"):
                pair("rank_"+method, command("gsea", [*flags, "--ranking", root/"rank",
                     "--method", method, "--seed", "42", "--permutations", "1000"]), profile=True)
            varying = root/"varying"
            varying.write_text("group\tgenes\tuniverse\n"+"".join(
                f"g{j:04}\tfg\tu{j}\n" for j in range(8)))
            genes_in = (root/"universe").read_text().splitlines()
            for j in range(8):
                (root/f"u{j}").write_text("\n".join(genes_in[:-(1+j)])+"\n")
            pair("distinct_8", command("compare", ["--manifest", varying, "--scope", "global"]),
                 units=8, profile=True)
            ranked = root/"ranked"
            ranked.write_text("group\tranking\tuniverse\n"+"".join(
                f"g{j:04}\trank\tuniverse\n" for j in range(8)))
            for method in ("gsea-simple", "gsea-multilevel"):
                pair(method+"_8",command("compare",["--method",method,"--manifest",ranked,
                     "--threads","4","--scope","global","--seed","42","--permutations","1000"]),
                     units=8, profile=True)
            for size in ([1, 8, 32, 128, 1024] if args.full else [8]):
                manifest = root/f"manifest-{size}"
                manifest.write_text("group\tgenes\tuniverse\n"+"".join(
                    f"g{j:04}\tfg\tuniverse\n" for j in range(size)))
                for scope in ["per-group", "global"]:
                    cmds = command("compare", ["--manifest", manifest, "--scope", scope,
                                               "--threads", "4", "--min-size", "1"])
                    pair(f"{scope}_{size}", cmds, units=size, heavy=size>=128, profile=True)
                    if scope == "global" and size in (8, 1024):
                        pair(f"spill_{size}", [cmds[0], [*cmds[1], "--adjustment-buffer-bytes",
                             "512", "--temp-dir", work[1]]], units=size, heavy=size>=128, profile=True)
        if controls:
            sys.path.insert(0, str(Path("tools").resolve()))
            from validate_go_release import read_ontology, members_for_targets
            obo = controls/"go-basic.obo"
            gaf = controls/"YEAST-mod.gaf.gz"
            mapping = controls/"NCBI2Reactome.txt"
            for shape in ("yeast", "reactome"):
                if shape == "yeast":
                    expected = json.loads(Path("benchmarks/yeast-go-2026-08-05.json").read_bytes())
                    if {"obo":sha(obo),"gaf":sha(gaf)} != expected["resource_sha256"]:
                        raise ValueError("GO release mismatch")
                    bg, fg, _ = members_for_targets(read_ontology(obo), gaf)
                    build = ["--species","Saccharomyces cerevisiae","--taxonomy-id","559292",
                             "--id-type","sgd-qualified","--go-obo",obo,"--go-gaf",gaf]
                else:
                    expected = json.loads(Path("benchmarks/reactome-98.json").read_bytes())
                    if sha(mapping) != expected["resource_sha256"]:
                        raise ValueError("Reactome release mismatch")
                    bg, fg = set(), set()
                    with mapping.open() as stream:
                        for line in stream:
                            gene, term, _, _, _, species = line.rstrip("\r\n").split("\t")
                            if species == "Homo sapiens":
                                bg.add(gene)
                                if term == "R-HSA-72702":
                                    fg.add(gene)
                    build = ["--species","Homo sapiens","--taxonomy-id","9606",
                             "--id-type","ncbi-gene","--reactome",mapping]
                root = directory/shape
                root.mkdir()
                for key, genes in [("universe",bg),("fg",fg)]:
                    (root/key).write_text("\n".join(sorted(genes))+"\n")
                db = [p/(shape+".kenrich") for p in work]
                build = ["db","build",*build,"--resource-release",expected["release"]]
                info = dict(resource_sha256=expected["resource_sha256"], snapshots=[],
                            population=len(bg), foreground=len(fg))
                data["fixtures"][shape] = info
                for i in range(2):
                    _, stats = measure([cli[i],*build,"--output",db[i]],work[i])
                    info["snapshots"].append({"sha256":sha(db[i]),"file_bytes":db[i].stat().st_size,"build":stats})
                pair(shape+"_build", [[c,*build] for c in cli], check=False, build_db=True, heavy=True)
                for action in ("inspect", "validate"):
                    pair(shape+"_"+action, [[cli[i],"db",action,db[i]] for i in range(2)],
                         check=False, profile=True, heavy=action=="validate")
                info["sections"] = json.loads(measure([cli[1],"db","inspect",db[1]],work[1])[0])
                flags = ["--genes",root/"fg","--universe",root/"universe","--min-size","10","--max-size","500"]
                pair(shape+"_ora",command("ora",flags),heavy=True,profile=True)
                if shape=="yeast":
                    pair("yeast_cc",command("ora",[*flags,"--collections","go-cc"]),heavy=True,profile=True)
        for workers in ([1, 2, 4, 8, 12, 16] if args.full else [1]):
            for kind in ["ora", "gsea"]:
                cmds = []
                for i, d in enumerate(builds):
                    flags = ["--temp-database", work[i]/"warm.db"] if kind == "ora" else ["simple"]
                    cmds.append([d/"examples"/(kind+"_measure"), *flags, "--threads", str(workers)])
                if kind == "ora" and workers == 1:
                    pair("single", [[*c, "--groups", "1"] for c in cmds], "ora_ms", heavy=True)
                pair(f"{kind}_{workers}", cmds, "ora_ms" if kind == "ora" else "analysis_ms",
                     32 if kind == "ora" else 1, heavy=workers not in [1, 4])
    with args.output.open("x") as f:
        text = json.dumps(data, sort_keys=True, indent=2).replace(tmp, "$WORK")
        if controls:
            text = text.replace(str(controls), "$RESOURCES")
        f.write(text)
        f.write("\n")


if __name__ == "__main__":
    main()
