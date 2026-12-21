"""Run cohort_70 differential abundance (Pooled IBD vs Control) with the team's R scripts.

Run from anywhere inside the repo:
  python scripts/run_da.py --denoisers Deblur UNOISE3
  python scripts/run_da.py --denoisers DADA2 Mothur --drive "G:\\My Drive\\MicrobiomePilot"
Needs: pandas, numpy, Rscript (with the DA packages); blastn + makeblastdb for GTDB.
Outputs go to results/da_run/.
"""
import argparse, os, re, shutil, subprocess, sys
from pathlib import Path
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "results" / "da_run"
META = OUT / "inputs" / "metadata_ibd_vs_control.csv"
REPO_COUNTS = {
    "Deblur": "outputs_deblur_full/deblur/cohort_70/forward/runs/cohort_70_forward_full_cohort_20261212T193717898356Z/deblur_output/feature_table.tsv",
    "UNOISE3": "part_4/results/pilot/zotu_table.tsv",
}
DEBLUR_SILVA = "outputs_deblur_full/silva/cohort_70/forward/silva_138.2_20261215/taxonomy_silva.tsv"
MOTHUR = "cohort_70.trim.contigs.good.unique.precluster.denovo.vsearch.dgc"

ap = argparse.ArgumentParser()
ap.add_argument("--denoisers", nargs="+", default=["DADA2", "Mothur", "Deblur", "UNOISE3"],
                choices=["DADA2", "Mothur", "Deblur", "UNOISE3"])
ap.add_argument("--drive", help="MicrobiomePilot Drive folder (needed for DADA2, Mothur and SILVA)")
ap.add_argument("--rscript", default=os.environ.get("MM_RSCRIPT") or shutil.which("Rscript"))
ap.add_argument("--only", nargs="+", choices=["gtdb", "silva", "DESeq2", "LinDA", "MaAsLin2", "ANCOM-BC2", "ALDEx2", "LEfSe"],
                help="run only these steps and reuse earlier results for the rest")
a = ap.parse_args()
if not a.rscript:
    sys.exit("Rscript not found: pass --rscript <path to Rscript.exe>")
DRIVE = Path(a.drive) if a.drive else None
status = []

def log_status(den, step, state, note=""):
    status.append(dict(denoiser=den, step=step, status=state, note=note))
    print(f"{den:8s} {step:18s} {state} {note}")

def run(den, step, cmd):
    log = OUT / "logs" / f"{den}_{step}.log"
    with open(log, "w") as f:
        rc = subprocess.run([str(c) for c in cmd], cwd=REPO, stdout=f, stderr=subprocess.STDOUT).returncode
    log_status(den, step, "SUCCESS" if rc == 0 else "FAILED", "" if rc == 0 else str(log))
    return rc == 0

def fresh(path):
    shutil.rmtree(path, ignore_errors=True)
    return path

def wanted(step):
    return not a.only or step in a.only

def read_fasta(path):
    recs, head = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            head = line[1:]; recs[head] = ""
        elif line:
            recs[head] += line.replace("-", "").replace(".", "")
    return recs

def metadata():
    m = pd.read_csv(REPO / "part_4" / "sample_metadata.csv")
    m["center"] = m.notes.str.split("|").str[0].str.strip()
    m["subtype"] = m.group
    m["group"] = m.group.map({"Control": "Control", "Crohns": "IBD", "Ulcerative_colitis": "IBD"})
    assert m.group.value_counts().to_dict() == {"IBD": 50, "Control": 20}, "unexpected group sizes"
    m[["sample_id", "group", "subtype", "age_years", "sex", "center"]].to_csv(META, index=False)
    return m

def prepare(den, samples):
    """Return (counts_tsv, {feature_id: sequence})."""
    if den in REPO_COUNTS:
        t = pd.read_csv(REPO / REPO_COUNTS[den], sep="\t", index_col=0)
        if den == "Deblur":
            seqs = {s: s for s in t.index}
        else:
            raw = read_fasta(REPO / "part_4/results/pilot/zotus_no_chimeras.fasta")
            seqs = {k.split(";")[0]: v for k, v in raw.items()}
    else:
        if not DRIVE:
            raise FileNotFoundError("needs --drive")
        base = DRIVE / "results" / "sequence_processing" / den.lower()
        if den == "DADA2":
            t = pd.read_csv(base / "feature_table.csv", index_col=0)
            seqs = {k.split()[0]: v for k, v in read_fasta(base / "representative_sequences.fasta").items()}
        else:
            s = pd.read_csv(base / f"{MOTHUR}.shared", sep="\t")
            t = s.set_index("Group")[[c for c in s.columns if c.startswith("Otu")]].T
            raw = read_fasta(base / f"{MOTHUR}.0.03.rep.fasta")
            seqs = {re.search(r"Otu\d+", k).group(0): v for k, v in raw.items()}
    assert set(t.columns) == set(samples), f"{den}: sample IDs do not match metadata"
    t = t[samples]
    assert (t.values >= 0).all() and (t.values == t.values.astype(int)).all(), f"{den}: not raw counts"
    missing = set(t.index) - set(seqs)
    assert not missing, f"{den}: {len(missing)} features lack a sequence"
    t.index.name = "feature_id"
    path = OUT / "inputs" / f"{den}_counts.tsv"
    t.astype(int).to_csv(path, sep="\t")
    log_status(den, "prepare", "SUCCESS", f"{t.shape[0]} features x {t.shape[1]} samples")
    return path, {i: seqs[i] for i in t.index}

def taxonomy(den, seqs):
    found = {}
    alias = {f"F{i:05d}": f for i, f in enumerate(seqs, 1)}
    fasta, idmap = OUT / "inputs" / f"{den}.fasta", OUT / "inputs" / f"{den}_idmap.csv"
    fasta.write_text("".join(f">{k}\n{seqs[v]}\n" for k, v in alias.items()))
    pd.DataFrame({"alias_id": list(alias), "feature_id": list(alias.values())}).to_csv(idmap, index=False)

    gtdb = OUT / "taxonomy" / f"{den}_gtdb.tsv"
    if not wanted("gtdb"):
        if gtdb.exists():
            found["gtdb"] = gtdb
    elif shutil.which("blastn") and shutil.which("makeblastdb"):
        if run(den, "gtdb", [sys.executable, "part_4/gtdb/classify_gtdb.py", "--fasta", fasta, "--id-map", idmap,
                             "--out", gtdb, "--blast-out", OUT / "taxonomy" / f"{den}_gtdb_blast.tsv"]):
            found["gtdb"] = gtdb
    else:
        log_status(den, "gtdb", "SKIPPED", "blastn/makeblastdb not on PATH")

    silva_db = DRIVE / "data" / "silva" / "dada2" if DRIVE else None
    if den == "Deblur":
        found["silva"] = REPO / DEBLUR_SILVA
        log_status(den, "silva", "EXISTING_VALID", "Nada's table")
    elif not wanted("silva"):
        previous = OUT / "taxonomy" / f"{den}_silva" / "taxonomy_silva.tsv"
        if previous.exists():
            found["silva"] = previous
    elif silva_db and silva_db.exists():
        odir = fresh(OUT / "taxonomy" / f"{den}_silva")
        # run_silva.R gets the real feature IDs as FASTA headers
        real = OUT / "inputs" / f"{den}_realid.fasta"
        real.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
        if run(den, "silva", [a.rscript, "part_3/silva/run_silva.R", "--fasta", real, "--out", odir,
                              "--genus-db", silva_db / "silva_nr99_v138.2_toGenus_trainset.fa.gz",
                              "--species-db", silva_db / "silva_v138.2_assignSpecies.fa.gz"]):
            found["silva"] = odir / "taxonomy_silva.tsv"
    else:
        log_status(den, "silva", "SKIPPED", "SILVA database not found (use --drive)")
    return found

def differential(den, counts, tax):
    d = OUT / den
    d.mkdir(parents=True, exist_ok=True)
    R, common = a.rscript, ["--counts", counts, "--metadata", META, "--prevalence", "0.10"]
    steps = {
        "DESeq2": ("deseq2", "IBD_vs_Control.csv", ["part_4/deseq2/run_deseq2.R", "--analysis", "unadjusted"]),
        "LinDA": ("linda", "groupIBD.csv", ["part_4/linda/run_linda.R", "--analysis", "unadjusted"]),
        "MaAsLin2": ("maaslin2", "maaslin2_results_with_original_ids.tsv", ["part_3/maaslin2/run_maaslin2.R", "--analysis", "unadjusted_all"]),
        "ANCOM-BC2": ("ancombc2", "ancombc2_main_results.csv", ["part_3/ancombc2/run_ancombc2.R", "--analysis", "unadjusted_all", "--p-adjust", "holm"]),
        "ALDEx2": ("aldex2", "native_results/aldex2_native_tests.csv", ["part_3/aldex2/01_aldex2_pipeline.R",
                   "--sequence-method", den.upper(), "--feature-type", "OTU" if den == "Mothur" else "ASV",
                   "--input-format", "FEATURES_BY_SAMPLES_CSV"]),
    }
    ok = {}
    for name, (folder, result, script) in steps.items():
        if wanted(name):
            ok[name] = run(den, name, [R, script[0], *common, "--out", fresh(d / folder), *script[1:]])
        else:
            ok[name] = (d / folder / result).exists()
    for db, path in (tax.items() if wanted("LEfSe") else []):
        run(den, f"LEfSe_{db}", [R, "part_3/lefse/LEfSe.R", *common, "--out", fresh(d / f"lefse_{db}"),
            "--sequence-method", den.upper(), "--input-format", "FEATURES_BY_SAMPLES_CSV",
            "--taxonomy-classifier", db.upper(), "--taxonomy", path, "--lda-threshold", "2.0", "--no-plots"])
    return ok

def collect(den, ok):
    d, rows = OUT / den, []
    def add(method, ids, effect, q, sig):
        rows.append(pd.DataFrame(dict(denoiser=den, method=method, feature_id=list(ids),
            effect_positive_means_higher_in_IBD=np.asarray(effect, float), q=np.asarray(q, float),
            significant=np.asarray(sig, bool))))
    if ok.get("DESeq2"):
        x = pd.read_csv(d / "deseq2/IBD_vs_Control.csv"); add("DESeq2", x.feature_id, x.log2FoldChange, x.padj, x.padj < 0.05)
    if ok.get("LinDA"):
        x = pd.read_csv(d / "linda/groupIBD.csv"); add("LinDA", x.feature_id, x.log2FoldChange, x.padj, x.reject)
    if ok.get("MaAsLin2"):
        x = pd.read_csv(d / "maaslin2/maaslin2_results_with_original_ids.tsv", sep="\t")
        x = x[(x.metadata == "group") & (x.value == "IBD")]; add("MaAsLin2", x.feature_id, x.coef, x.qval, x.qval < 0.05)
    if ok.get("ANCOM-BC2"):
        x = pd.read_csv(d / "ancombc2/ancombc2_main_results.csv")
        add("ANCOM-BC2", x.taxon, x.lfc_groupIBD, x.q_groupIBD, x.diff_robust_groupIBD)
        add("ANCOM-BC2 (no sensitivity filter)", x.taxon, x.lfc_groupIBD, x.q_groupIBD, x.diff_groupIBD)
    if ok.get("ALDEx2"):
        t = pd.read_csv(d / "aldex2/native_results/aldex2_native_tests.csv", index_col=0)
        e = pd.read_csv(d / "aldex2/native_results/aldex2_native_effects.csv", index_col=0).loc[t.index]
        add("ALDEx2", t.index, e.effect, t["wi.eBH"], t["wi.eBH"] < 0.05)
    return rows

for sub in ("inputs", "logs", "taxonomy"):
    (OUT / sub).mkdir(parents=True, exist_ok=True)
samples = list(metadata().sample_id)
for den in a.denoisers:
    try:
        counts, seqs = prepare(den, samples)
    except (FileNotFoundError, AssertionError) as err:
        log_status(den, "prepare", "MISSING", str(err))
        continue
    tax = taxonomy(den, seqs)
    rows = collect(den, differential(den, counts, tax))
    if rows:
        res = pd.concat(rows, ignore_index=True)
        for db, path in tax.items():
            tx = pd.read_csv(path, sep="\t")
            res = res.merge(tx[["feature_id", "Genus", "Species"]].rename(
                columns={"Genus": f"Genus_{db}", "Species": f"Species_{db}"}), on="feature_id", how="left")
        res.to_csv(OUT / den / "all_methods_annotated.csv", index=False)

# Summaries are rebuilt from every denoiser finished so far
done = sorted(OUT.glob("*/all_methods_annotated.csv"))
if done:
    A = pd.concat([pd.read_csv(p) for p in done], ignore_index=True)
    A["up"] = A.significant & (A.effect_positive_means_higher_in_IBD > 0)
    A["down"] = A.significant & (A.effect_positive_means_higher_in_IBD < 0)
    S = A.groupby(["denoiser", "method"]).agg(tested=("feature_id", "size"), significant=("significant", "sum"),
                                             higher_in_IBD=("up", "sum"), higher_in_Control=("down", "sum"))
    S.to_csv(OUT / "summary.csv"); print("\n" + S.to_string())
pd.DataFrame(status).to_csv(OUT / f"status_{'_'.join(a.denoisers)}.csv", index=False)
sys.exit(1 if any(s["status"] in ("FAILED", "MISSING") for s in status) else 0)
