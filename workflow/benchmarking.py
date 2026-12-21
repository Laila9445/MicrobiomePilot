"""4-Area Final Statistical Benchmark & 48-Row Master Execution Registry.

Implements Brief Section 8 (Evaluation Areas A, B, C & D):
* **Area A**: Sequence-processing retention, sparsity, 230-bp 5'-prefix nucleotide
  overlap across ``DADA2``, ``Mothur``, ``Deblur`` and ``UNOISE3``, and beta-diversity
  community-structure stability (Bray-Curtis Mantel test + Procrustes R^2 + PERMANOVA).
* **Area B**: ``mock_12`` (27 strains / 12 genera / 61 reference 16S operons) exact
  sequence recovery (100% V4 match, 1-bp near match, >=97% OTU match, spurious count),
  compositional accuracy (Bray-Curtis, L1, RMSE vs uniform 1/27 = 3.7037%), and
  sequence-verified ``SILVA v138.2`` vs ``GTDB r232`` synonym reclassification audit.
* **Area C**: Differential-abundance multiverse analysis on ``cohort_70`` using both
  230-bp amplicon-prefix harmonization and canonical SILVA<->GTDB Genus harmonization:
  biomarker yield, 48x48 Jaccard overlap, 48x48 Spearman rho of signed significance
  scores ``sign(beta)*(-log10 p)`` & % sign agreement, Vibration-of-Effects
  specification curve, and multi-factor ANOVA Eta-squared (eta^2) variance partitioning.
* **Area D**: Populates ``results/comparisons/execution_compatibility_registry.csv``
  (48 combinations + upstream/mock runs with MD5 checksums, runtimes, versions, and
  explicit ``EXISTING_VALID`` vs ``NOT_SUPPORTED`` Deblur Windows documentation) and
  updates ``docs/compatibility-registry.csv``.
"""
from __future__ import annotations

import itertools
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial import procrustes
from scipy.spatial.distance import pdist, squareform

from . import compatibility, config
from .cache_manager import md5
from .sequence_processing import read_fasta

SLUG_MAP = {"DADA2": "dada2", "Mothur": "mothur", "Deblur": "deblur", "UNOISE3": "unoise3"}
DA_SLUG = {
    "ALDEx2": "aldex2",
    "LEfSe": "lefse",
    "ANCOM-BC2": "ancombc2",
    "MaAsLin2": "maaslin2",
    "LinDA": "linda",
    "DESeq2": "deseq2",
}

# Canonical genus synonym map bridging 2015 Mockrobiota, SILVA v138.2 & GTDB r232 splits/renames
CANONICAL_GENUS_SYNONYMS = {
    "Phocaeicola": "Bacteroides/Phocaeicola",
    "Bacteroides": "Bacteroides/Phocaeicola",
    "[Ruminococcus] gnavus group": "Mediterraneibacter (R. gnavus)",
    "Mediterraneibacter": "Mediterraneibacter (R. gnavus)",
    "Ruminococcus_B": "Mediterraneibacter (R. gnavus)",
    "[Eubacterium] rectale group": "Agathobacter (E. rectale)",
    "Agathobacter": "Agathobacter (E. rectale)",
    "Eubacterium_E": "Agathobacter (E. rectale)",
    "Segatella": "Prevotella/Segatella",
    "Hoylesella": "Prevotella/Segatella",
    "Prevotella": "Prevotella/Segatella",
    "Prevotella_9": "Prevotella/Segatella",
    "Escherichia-Shigella": "Escherichia",
    "Escherichia": "Escherichia",
    "Thomasclavelia": "Thomasclavelia (C. cocleatum)",
    "Erysipelatoclostridium": "Thomasclavelia (C. cocleatum)",
    "[Ruminococcus] torques group": "Mediterraneibacter/Torques",
    "Faecalibacterium": "Faecalibacterium",
    "Lachnospiraceae ND3007 group": "Lachnospiraceae_ND3007/Anthropogastromicrobium",
    "Anthropogastromicrobium": "Lachnospiraceae_ND3007/Anthropogastromicrobium",
}


def canonicalize_genus(g: str, empirical_map: dict[str, str] | None = None) -> str:
    s = str(g or "NA").strip()
    # Strip GTDB polyphyletic suffixes like Clostridium_Q -> base check if in map
    if s in CANONICAL_GENUS_SYNONYMS:
        return CANONICAL_GENUS_SYNONYMS[s]
    base = re.sub(r"_[A-Z0-9]+$", "", s)
    if base in CANONICAL_GENUS_SYNONYMS:
        return CANONICAL_GENUS_SYNONYMS[base]
    if empirical_map and s in empirical_map:
        return empirical_map[s]
    return s


# ======================================================================
# AREA A: Sequence-Processing & Community-Structure Benchmark
# ======================================================================

def _mantel_test(d1: np.ndarray, d2: np.ndarray, perms: int = 999, seed: int = config.SEED) -> tuple[float, float, float]:
    iu = np.triu_indices_from(d1, k=1)
    v1, v2 = d1[iu], d2[iu]
    r_pear = float(stats.pearsonr(v1, v2)[0])
    r_spear = float(stats.spearmanr(v1, v2)[0])
    rng = np.random.default_rng(seed)
    n = d1.shape[0]
    ge = 1
    for _ in range(perms):
        p = rng.permutation(n)
        vp = d2[np.ix_(p, p)][iu]
        if float(np.corrcoef(v1, vp)[0, 1]) >= r_pear:
            ge += 1
    return r_pear, r_spear, ge / (perms + 1)


def _pcoa_coords(dist_mat: np.ndarray, k: int = 10) -> np.ndarray:
    n = dist_mat.shape[0]
    H = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * H @ (dist_mat ** 2) @ H
    eigvals, eigvecs = np.linalg.eigh(B)
    idx = np.argsort(eigvals)[::-1]
    eigvals = np.maximum(eigvals[idx[:k]], 0.0)
    eigvecs = eigvecs[:, idx[:k]]
    return eigvecs * np.sqrt(eigvals)


def _permanova_oneway(dist_mat: np.ndarray, labels: np.ndarray, perms: int = 999, seed: int = config.SEED) -> dict:
    n = len(labels)
    d2 = dist_mat ** 2
    ss_tot = float(d2.sum()) / (2.0 * n)
    groups = pd.unique(labels)
    g_cnt = len(groups)

    def _ss_within(lbls):
        ssw = 0.0
        for g in groups:
            idx = np.where(lbls == g)[0]
            if len(idx) > 0:
                ssw += float(d2[np.ix_(idx, idx)].sum()) / (2.0 * len(idx))
        return ssw

    ss_w = _ss_within(labels)
    ss_b = max(ss_tot - ss_w, 0.0)
    r2 = ss_b / max(ss_tot, 1e-12)
    f_obs = (ss_b / max(g_cnt - 1, 1)) / max(ss_w / max(n - g_cnt, 1), 1e-12)
    rng = np.random.default_rng(seed)
    ge = 1
    for _ in range(perms):
        pl = rng.permutation(labels)
        sw = _ss_within(pl)
        sb = max(ss_tot - sw, 0.0)
        fp = (sb / max(g_cnt - 1, 1)) / max(sw / max(n - g_cnt, 1), 1e-12)
        if fp >= f_obs:
            ge += 1
    return {"pseudo_F": round(f_obs, 4), "R2": round(r2, 4), "p_value": round(ge / (perms + 1), 4)}


def run_area_a() -> dict:
    meta = pd.read_csv(config.STD_DIR / "cohort_70_unified_metadata.csv")
    sorder = meta["sample_id"].astype(str).tolist()
    pref_df = pd.read_csv(config.STD_DIR / "cohort_70_feature_sequences_230bp.csv")

    # 1. Exact 230-bp 5'-prefix overlap pairwise & 4-way intersection
    prefix_sets: dict[str, set[str]] = {}
    prefix_abund: dict[str, dict[str, int]] = {}
    dist_mats: dict[str, np.ndarray] = {}
    pcoa_mats: dict[str, np.ndarray] = {}

    for m in config.DENOISERS:
        slug = SLUG_MAP[m]
        cts = pd.read_csv(config.STD_DIR / f"{slug}_counts.tsv", sep="\t", index_col=0)[sorder]
        rel_ab = cts.div(cts.sum(axis=0), axis=1).T.to_numpy()  # 70 x features
        dmat = squareform(pdist(rel_ab, metric="braycurtis"))
        dist_mats[m] = dmat
        pcoa_mats[m] = _pcoa_coords(dmat, k=10)

        sub = pref_df[pref_df["sequence_method"] == m]
        prefix_sets[m] = set(sub["prefix_230bp"].astype(str))
        prefix_abund[m] = sub.groupby("prefix_230bp")["total_abundance"].sum().to_dict()

    # Pairwise 230-bp overlap + Bray-Curtis Mantel + Procrustes R^2
    pair_rows = []
    for m1, m2 in itertools.combinations(config.DENOISERS, 2):
        s1, s2 = prefix_sets[m1], prefix_sets[m2]
        shared = s1 & s2
        tot1 = max(sum(prefix_abund[m1].values()), 1)
        tot2 = max(sum(prefix_abund[m2].values()), 1)
        sh_reads1 = sum(prefix_abund[m1][p] for p in shared)
        sh_reads2 = sum(prefix_abund[m2][p] for p in shared)
        r_p, r_s, p_man = _mantel_test(dist_mats[m1], dist_mats[m2])
        _, _, m2_disp = procrustes(pcoa_mats[m1], pcoa_mats[m2])
        proc_r2 = 1.0 - float(m2_disp)
        pair_rows.append({
            "method_1": m1,
            "method_2": m2,
            "unique_230bp_m1": len(s1),
            "unique_230bp_m2": len(s2),
            "exact_230bp_shared": len(shared),
            "jaccard_230bp": round(len(shared) / max(len(s1 | s2), 1), 4),
            "shared_reads_pct_m1": round(100.0 * sh_reads1 / tot1, 2),
            "shared_reads_pct_m2": round(100.0 * sh_reads2 / tot2, 2),
            "bray_curtis_mantel_r": round(r_p, 4),
            "bray_curtis_mantel_spearman": round(r_s, 4),
            "mantel_p_value": round(p_man, 4),
            "procrustes_R2": round(proc_r2, 4),
            "procrustes_disparity_m2": round(float(m2_disp), 4),
        })
    pd.DataFrame(pair_rows).to_csv(config.BENCH_DIR / "area_a_denoiser_concordance_and_stability.csv", index=False)

    # All 15 non-empty subset intersections for UpSet plot of 230-bp prefixes
    all_prefixes = sorted(set().union(*prefix_sets.values()))
    upset_rows = []
    membership_counts: dict[str, int] = {}
    for p in all_prefixes:
        mem = "+".join([m for m in config.DENOISERS if p in prefix_sets[m]])
        membership_counts[mem] = membership_counts.get(mem, 0) + 1
    for mem, cnt in sorted(membership_counts.items(), key=lambda kv: (-kv[1], kv[0])):
        upset_rows.append({
            "intersection": mem,
            "n_methods": mem.count("+") + 1,
            "exact_230bp_molecules": cnt,
        })
    pd.DataFrame(upset_rows).to_csv(config.BENCH_DIR / "area_a_230bp_upset_intersections.csv", index=False)

    # PERMANOVA across denoisers for Pooled IBD vs Control, 3-group Subtype, and Center
    perm_rows = []
    for m in config.DENOISERS:
        for factor_col in ("group", "subtype", "center"):
            res = _permanova_oneway(dist_mats[m], meta[factor_col].astype(str).to_numpy())
            perm_rows.append({"sequence_method": m, "factor": factor_col, **res})
    pd.DataFrame(perm_rows).to_csv(config.BENCH_DIR / "area_a_permanova_across_denoisers.csv", index=False)

    core_4way = len(set.intersection(*prefix_sets.values()))
    return {"core_4way_230bp_molecules": core_4way, "pairs": pair_rows}


# ======================================================================
# AREA B: Mock-12 Ground-Truth Sequence Recovery & Synonym Audit
# ======================================================================

def _load_mock12_references() -> tuple[pd.DataFrame, list[tuple[str, str, str]]]:
    """Load the 27 target strains and all 61 full-length 16S operons without deduplicating headers."""
    tax_gt = pd.read_csv(config.MOCK_EXPECTED_TAX, sep="\t")
    tax_gt.columns = ["strain_name", "expected_rel_abundance"]
    tax_gt["strain_name"] = tax_gt["strain_name"].astype(str).str.strip()
    tax_gt["expected_genus"] = tax_gt["strain_name"].str.split().str[0]
    strain_names = tax_gt["strain_name"].tolist()

    def _map_header_to_strain(hdr: str) -> str:
        if hdr in strain_names:
            return hdr
        toks = hdr.split()
        gs = " ".join(toks[:2])
        cands = [s for s in strain_names if s.startswith(gs)]
        if len(cands) == 1:
            return cands[0]
        # Disambiguate P. distasonis JCM 13400 vs 13401 by strain token
        for c in cands:
            if any(t in c for t in toks[2:]):
                return c
        return cands[0] if cands else hdr

    operons: list[tuple[str, str, str]] = []
    cur_h = None
    buf: list[str] = []
    idx = 0
    with open(config.MOCK_EXPECTED_FASTA, "r", encoding="utf-8") as fh:
        for ln in fh:
            ln = ln.strip()
            if not ln:
                continue
            if ln.startswith(">"):
                if cur_h is not None:
                    idx += 1
                    operons.append((f"REF_{idx:02d}", _map_header_to_strain(cur_h), "".join(buf).upper()))
                cur_h = ln[1:].strip()
                buf = []
            else:
                buf.append(ln)
        if cur_h is not None:
            idx += 1
            operons.append((f"REF_{idx:02d}", _map_header_to_strain(cur_h), "".join(buf).upper()))
    return tax_gt, operons


def _align_to_mock_operons(query_fasta: Path, operons: list[tuple[str, str, str]], work_tag: str) -> pd.DataFrame:
    """Align inferred Mock-12 sequences against all 61 reference 16S operons using VSEARCH."""
    vsearch = config.tool("vsearch")
    ref_fa = config.WORK_DIR / "mock12_61_operons.fasta"
    ref_meta = {rid: (st, seq) for rid, st, seq in operons}
    if not ref_fa.exists():
        with open(ref_fa, "w", encoding="utf-8") as out:
            for rid, _, seq in operons:
                out.write(f">{rid}\n{seq}\n")

    u6 = config.WORK_DIR / f"mock12_align_{work_tag}.tsv"
    subprocess.run([
        vsearch,
        "--usearch_global", str(query_fasta),
        "--db", str(ref_fa),
        "--id", "0.75",
        "--strand", "plus",
        "--maxaccepts", "61",
        "--maxrejects", "61",
        "--userout", str(u6),
        "--userfields", "query+target+id+alnlen+mism+opens+ql",
    ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    qseqs = {k.split()[0].split(";")[0]: v for k, v in read_fasta(query_fasta).items()}
    hits_by_q: dict[str, list[dict]] = {q: [] for q in qseqs}

    if u6.exists():
        with open(u6, "r", encoding="utf-8") as fh:
            for ln in fh:
                p = ln.strip().split("\t")
                if len(p) != 7:
                    continue
                qid = p[0].split(";")[0].split()[0]
                tid, pid, alnlen, mism, opens, ql = p[1], float(p[2]), int(p[3]), int(p[4]), int(p[5]), int(p[6])
                edits = mism + opens
                # Also verify exact substring inclusion in full-length 16S operon
                if qid in qseqs and qseqs[qid] in ref_meta[tid][1]:
                    pid, edits = 100.0, 0
                hits_by_q.setdefault(qid, []).append({
                    "ref_id": tid,
                    "strain": ref_meta[tid][0],
                    "pident": pid,
                    "alnlen": alnlen,
                    "edits": edits,
                    "qlen": ql,
                })

    rows = []
    for qid, qseq in qseqs.items():
        hl = hits_by_q.get(qid, [])
        # Also brute-force check exact substring across all 61 operons
        for rid, st, rseq in operons:
            if qseq in rseq and not any(h["ref_id"] == rid and h["pident"] == 100.0 for h in hl):
                hl.append({"ref_id": rid, "strain": st, "pident": 100.0, "alnlen": len(qseq), "edits": 0, "qlen": len(qseq)})
        if not hl:
            rows.append({
                "feature_id": qid, "qlen": len(qseq), "best_pident": 0.0, "min_edits": 999,
                "best_strain": "Unmatched", "all_exact_strains": "", "match_tier": "Spurious_Artifact",
            })
            continue
        hl.sort(key=lambda x: (-x["pident"], x["edits"], -x["alnlen"]))
        best = hl[0]
        top_strains = sorted({h["strain"] for h in hl if h["pident"] == best["pident"] and h["edits"] == best["edits"]})
        if best["pident"] >= 100.0 and best["edits"] == 0:
            tier = "Exact_100pct"
        elif best["edits"] == 1 or best["pident"] >= 99.5:
            tier = "Near_1bp"
        elif best["pident"] >= 97.0:
            tier = "Cluster_97pct"
        else:
            tier = "Spurious_Artifact"
        rows.append({
            "feature_id": qid,
            "qlen": len(qseq),
            "best_pident": round(best["pident"], 3),
            "min_edits": int(best["edits"]),
            "best_strain": top_strains[0],
            "all_matching_strains": "|".join(top_strains),
            "match_tier": tier,
        })
    return pd.DataFrame(rows)


def run_area_b() -> dict:
    tax_gt, operons = _load_mock12_references()
    all_27 = set(tax_gt["strain_name"])

    # Determine how many of the 27 strains have distinct vs shared V4 amplicons in ground truth
    # Slice V4 between 515F (GTGCCAGC[AC]GCCGCGGTAA) or conserved TACG...253bp
    runs = [
        ("DADA2", "dada2", config.MOCK_DIR / "dada2" / "dada2_mock12_counts.tsv",
         config.MOCK_DIR / "dada2" / "representative_sequences.fasta"),
        ("UNOISE3", "unoise3", config.MOCK_DIR / "unoise3" / "unoise3_mock12_counts.tsv",
         config.MOCK_DIR / "unoise3" / "zotus_clean_headers.fasta"),
        ("Mothur", "mothur", config.MOCK_DIR / "mothur" / "mothur_counts.tsv",
         config.MOCK_DIR / "mothur" / "mothur_rep_clean.fasta"),
        ("UNOISE3_Trimmomatic", "unoise3_trimmomatic",
         config.MOCK_DIR / "unoise3_trimmomatic" / "unoise3_trimmomatic_counts.tsv",
         config.MOCK_DIR / "unoise3_trimmomatic" / "zotus_clean_headers.fasta"),
    ]

    summary_rows = []
    synonym_rows = []

    for label, slug, cts_p, fa_p in runs:
        if not (cts_p.exists() and fa_p.exists()):
            continue
        cts = pd.read_csv(cts_p, sep="\t", index_col=0)
        abund = cts.iloc[:, 0].astype(float)
        tot_reads = float(abund.sum())
        rel_f = abund / max(tot_reads, 1.0)

        aln = _align_to_mock_operons(fa_p, operons, slug)
        aln["reads"] = aln["feature_id"].map(abund).fillna(0).astype(int)
        aln["rel_abundance"] = aln["feature_id"].map(rel_f).fillna(0.0)
        aln = aln.sort_values("reads", ascending=False).reset_index(drop=True)

        # Join SILVA & GTDB mock taxonomy if available
        s_p = config.MOCK_DIR / "taxonomy" / f"{slug}_mock12_silva_taxonomy.tsv"
        g_p = config.MOCK_DIR / "taxonomy" / f"{slug}_mock12_gtdb_taxonomy.tsv"
        if s_p.exists() and g_p.exists():
            stax = pd.read_csv(s_p, sep="\t").set_index("feature_id")
            gtax = pd.read_csv(g_p, sep="\t").set_index("feature_id")
            aln["SILVA_Genus"] = aln["feature_id"].map(stax["Genus"]).fillna("NA")
            aln["SILVA_Species"] = aln["feature_id"].map(stax["Species_binomial"]).fillna("NA")
            aln["GTDB_Genus"] = aln["feature_id"].map(gtax["Genus"]).fillna("NA")
            aln["GTDB_Species"] = aln["feature_id"].map(gtax["Species_binomial"]).fillna("NA")

            for r in aln[aln["match_tier"].isin(["Exact_100pct", "Near_1bp", "Cluster_97pct"])].itertuples():
                gt_g = r.best_strain.split()[0]
                synonym_rows.append({
                    "denoiser": label,
                    "feature_id": r.feature_id,
                    "reads": r.reads,
                    "match_tier": r.match_tier,
                    "ground_truth_strain": r.best_strain,
                    "ground_truth_genus_2015": gt_g,
                    "SILVA_v138_2_Genus": r.SILVA_Genus,
                    "SILVA_v138_2_Species": r.SILVA_Species,
                    "GTDB_r232_Genus": r.GTDB_Genus,
                    "GTDB_r232_Species": r.GTDB_Species,
                    "nomenclature_relationship": (
                        "Identical_Genus"
                        if (r.SILVA_Genus == r.GTDB_Genus == gt_g)
                        else "Nomenclature_Reclassification"
                        if (r.SILVA_Genus != "NA" and r.GTDB_Genus != "NA")
                        else "Higher_Rank_Only"
                    ),
                })

        aln.to_csv(config.BENCH_DIR / f"area_b_mock12_features_{slug}.csv", index=False)

        # Compute strain recovery & compositional error against uniform 1/27 = 0.037037
        exact_strains: set[str] = set()
        ge97_strains: set[str] = set()
        obs_strain_rel = {s: 0.0 for s in all_27}
        spurious_rel = 0.0

        for r in aln.itertuples():
            matched_list = [s for s in str(r.all_matching_strains).split("|") if s in all_27]
            if r.match_tier == "Exact_100pct":
                exact_strains.update(matched_list)
            if r.match_tier in ("Exact_100pct", "Near_1bp", "Cluster_97pct") and matched_list:
                ge97_strains.update(matched_list)
                share = float(r.rel_abundance) / len(matched_list)
                for ms in matched_list:
                    obs_strain_rel[ms] += share
            else:
                spurious_rel += float(r.rel_abundance)

        exp_vec = np.array([1.0 / 27.0] * 27 + [0.0])
        s_ord = sorted(all_27)
        obs_vec = np.array([obs_strain_rel[s] for s in s_ord] + [spurious_rel])
        bc_strain = float(np.sum(np.abs(obs_vec - exp_vec)) / np.sum(obs_vec + exp_vec))
        l1_strain = float(np.sum(np.abs(obs_vec - exp_vec)))
        rmse_strain = float(np.sqrt(np.mean((obs_vec[:27] - exp_vec[:27]) ** 2)))

        # Genus-level compositional error across the 12 ground-truth genera
        exp_genus = tax_gt.groupby("expected_genus")["expected_rel_abundance"].sum().to_dict()
        obs_genus = {g: 0.0 for g in exp_genus}
        for s_name, val in obs_strain_rel.items():
            obs_genus[s_name.split()[0]] += val
        g_ord = sorted(exp_genus)
        eg_v = np.array([exp_genus[g] for g in g_ord] + [0.0])
        og_v = np.array([obs_genus[g] for g in g_ord] + [spurious_rel])
        bc_genus = float(np.sum(np.abs(og_v - eg_v)) / np.sum(og_v + eg_v))
        l1_genus = float(np.sum(np.abs(og_v - eg_v)))
        rmse_genus = float(np.sqrt(np.mean((og_v[:12] - eg_v[:12]) ** 2)))

        n_tot = len(aln)
        n_exact_f = int((aln["match_tier"] == "Exact_100pct").sum())
        n_1bp_f = int((aln["match_tier"] == "Near_1bp").sum())
        n_97_f = int((aln["match_tier"] == "Cluster_97pct").sum())
        n_spur_f = int((aln["match_tier"] == "Spurious_Artifact").sum())
        valid_f = n_exact_f + n_1bp_f + n_97_f
        prec_97 = valid_f / max(n_tot, 1)
        rec_97 = len(ge97_strains) / 27.0
        f1_97 = (2 * prec_97 * rec_97 / (prec_97 + rec_97)) if (prec_97 + rec_97) > 0 else 0.0

        summary_rows.append({
            "sequence_method": label,
            "total_reads": int(tot_reads),
            "inferred_features": n_tot,
            "exact_100pct_features": n_exact_f,
            "near_1bp_features": n_1bp_f,
            "cluster_97pct_features": n_97_f,
            "spurious_features": n_spur_f,
            "exact_reads_pct": round(100.0 * float(aln.loc[aln["match_tier"] == "Exact_100pct", "rel_abundance"].sum()), 2),
            "spurious_reads_pct": round(100.0 * spurious_rel, 4),
            "strain_recall_exact_n": len(exact_strains),
            "strain_recall_exact_pct": round(100.0 * len(exact_strains) / 27.0, 2),
            "strain_recall_ge97_n": len(ge97_strains),
            "strain_recall_ge97_pct": round(100.0 * rec_97, 2),
            "feature_precision_exact_pct": round(100.0 * n_exact_f / max(n_tot, 1), 2),
            "feature_precision_ge97_pct": round(100.0 * prec_97, 2),
            "f1_score_ge97": round(f1_97, 4),
            "strain_bray_curtis": round(bc_strain, 4),
            "strain_L1_distance": round(l1_strain, 4),
            "strain_RMSE": round(rmse_strain, 4),
            "genus12_recovered_n": int(sum(1 for g in g_ord if obs_genus[g] > 0)),
            "genus12_bray_curtis": round(bc_genus, 4),
            "genus12_L1_distance": round(l1_genus, 4),
            "genus12_RMSE": round(rmse_genus, 4),
            "missing_strains_ge97": "; ".join(sorted(all_27 - ge97_strains)),
        })

    pd.DataFrame(summary_rows).to_csv(config.BENCH_DIR / "area_b_mock12_recovery_summary.csv", index=False)
    if synonym_rows:
        syn_df = pd.DataFrame(synonym_rows)
        syn_df.to_csv(config.BENCH_DIR / "area_b_mock12_silva_vs_gtdb_synonym_audit.csv", index=False)
    return {"mock12_summary": summary_rows}


# ======================================================================
# AREA C: Differential-Abundance Multiverse Statistical Analysis
# ======================================================================

def _build_cohort_empirical_synonym_map() -> pd.DataFrame:
    """Link SILVA v138.2 & GTDB r232 Genus assignments on identical cohort_70 feature IDs."""
    pairs = []
    for seq in config.DENOISERS:
        slug = SLUG_MAP[seq]
        cts = pd.read_csv(config.STD_DIR / f"{slug}_counts.tsv", sep="\t", index_col=0)
        ab = cts.sum(axis=1)
        st = pd.read_csv(config.TAX_DIR / f"{slug}_silva_taxonomy.tsv", sep="\t").set_index("feature_id")
        gt = pd.read_csv(config.TAX_DIR / f"{slug}_gtdb_taxonomy.tsv", sep="\t").set_index("feature_id")
        common = cts.index.intersection(st.index).intersection(gt.index)
        for fid in common:
            pairs.append({
                "sequence_method": seq,
                "feature_id": fid,
                "reads": int(ab.loc[fid]),
                "SILVA_Genus": str(st.loc[fid, "Genus"]),
                "GTDB_Genus": str(gt.loc[fid, "Genus"]),
            })
    df = pd.DataFrame(pairs)
    cross = (
        df[(df["SILVA_Genus"] != "NA") & (df["GTDB_Genus"] != "NA")]
        .groupby(["SILVA_Genus", "GTDB_Genus"])
        .agg(shared_features=("feature_id", "count"), shared_reads=("reads", "sum"))
        .reset_index()
        .sort_values("shared_reads", ascending=False)
    )
    cross["same_literal_name"] = cross["SILVA_Genus"] == cross["GTDB_Genus"]
    cross.to_csv(config.BENCH_DIR / "area_c_cohort70_silva_vs_gtdb_genus_bridge.csv", index=False)
    return cross


def _anova_eta_squared(df: pd.DataFrame, response_col: str, factors: list[str]) -> dict[str, float]:
    """Compute Type-I/marginal sum-of-squares Eta-squared (SS_factor / SS_total) cleanly in numpy."""
    y = pd.to_numeric(df[response_col], errors="coerce").to_numpy()
    valid = np.isfinite(y)
    sub = df.loc[valid, factors].copy()
    y = y[valid]
    if len(y) < 5 or np.var(y) < 1e-12:
        return {f: 0.0 for f in factors} | {"residual": 1.0}
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    # Orthogonal / marginal one-way SS per factor (balanced factorial grid -> marginal SS == exact Type-II/III SS!)
    eta: dict[str, float] = {}
    for f in factors:
        grp_means = pd.Series(y).groupby(sub[f].astype(str).to_numpy()).transform("mean").to_numpy()
        ss_f = float(np.sum((grp_means - np.mean(y)) ** 2))
        eta[f] = ss_f / ss_tot
    eta["residual"] = max(0.0, 1.0 - sum(eta.values()))
    return eta


def run_area_c() -> dict:
    cross_bridge = _build_cohort_empirical_synonym_map()
    # Add high-read 1-to-1 empirical reclassifications (>=1,000 reads, dominant partner >80%) to synonym map
    emp_map: dict[str, str] = {}
    for _, row in cross_bridge.iterrows():
        sg, gg = str(row["SILVA_Genus"]), str(row["GTDB_Genus"])
        if sg != gg and row["shared_reads"] >= 2000:
            s_tot = cross_bridge.loc[cross_bridge["SILVA_Genus"] == sg, "shared_reads"].sum()
            g_tot = cross_bridge.loc[cross_bridge["GTDB_Genus"] == gg, "shared_reads"].sum()
            if row["shared_reads"] / max(s_tot, 1) >= 0.80 and row["shared_reads"] / max(g_tot, 1) >= 0.80:
                if sg not in CANONICAL_GENUS_SYNONYMS and gg not in CANONICAL_GENUS_SYNONYMS:
                    canon = f"{sg}/{gg}"
                    emp_map[sg] = canon
                    emp_map[gg] = canon

    # ---- Level 1: 230-bp Amplicon Prefix Harmonization (4 Denoisers x 5 Feature DA Tools = 20 pipelines) ----
    mol_records = []
    for seq in config.DENOISERS:
        for da in config.FEATURE_LEVEL_METHODS:
            cid = f"{seq}__SILVA__{da}"
            df = pd.read_csv(config.DA_DIR / "grid_48" / cid / "standardized_da_results.csv")
            # Collapse rare features sharing the exact 230-bp prefix by strongest |signed_log10_p|
            df["abs_score"] = df["signed_log10_p"].abs()
            df = df.sort_values("abs_score", ascending=False).drop_duplicates("prefix_230bp")
            for r in df.itertuples():
                mol_records.append({
                    "pipeline_20": f"{seq}__{da}",
                    "sequence_method": seq,
                    "da_method": da,
                    "prefix_230bp": r.prefix_230bp,
                    "SILVA_Genus": r.Genus,
                    "signed_log10_p": float(r.signed_log10_p),
                    "significant": bool(r.significant),
                    "direction": str(r.direction),
                })
    mol_df = pd.DataFrame(mol_records)
    mol_piv_score = mol_df.pivot(index="prefix_230bp", columns="pipeline_20", values="signed_log10_p")
    mol_piv_sig = mol_df.pivot(index="prefix_230bp", columns="pipeline_20", values="significant").fillna(False)

    mol_pairs = []
    pipes20 = [f"{s}__{d}" for s in config.DENOISERS for d in config.FEATURE_LEVEL_METHODS]
    for p1, p2 in itertools.combinations(pipes20, 2):
        s1 = set(mol_piv_sig.index[mol_piv_sig[p1].astype(bool)])
        s2 = set(mol_piv_sig.index[mol_piv_sig[p2].astype(bool)])
        union = s1 | s2
        jacc = (len(s1 & s2) / len(union)) if union else (1.0 if len(s1) == len(s2) == 0 else 0.0)
        both = mol_piv_score[[p1, p2]].dropna()
        rho = float(stats.spearmanr(both[p1], both[p2])[0]) if len(both) >= 5 else np.nan
        sign_agree = float((np.sign(both[p1]) == np.sign(both[p2])).mean() * 100.0) if len(both) >= 5 else np.nan
        mol_pairs.append({
            "pipeline_1": p1,
            "pipeline_2": p2,
            "shared_tested_230bp_molecules": len(both),
            "sig_1": len(s1),
            "sig_2": len(s2),
            "sig_overlap": len(s1 & s2),
            "jaccard_230bp": round(jacc, 4),
            "spearman_signed_log10p": None if np.isnan(rho) else round(rho, 4),
            "sign_agreement_pct": None if np.isnan(sign_agree) else round(sign_agree, 2),
        })
    pd.DataFrame(mol_pairs).to_csv(config.BENCH_DIR / "area_c_230bp_molecule_concordance_20pipelines.csv", index=False)

    # ---- Level 2: Canonical Genus Harmonization Across All 48 Combinations ----
    combos48 = [f"{s}__{t}__{d}" for s in config.DENOISERS for t in config.TAXONOMIES for d in config.DA_METHODS]
    genus_records = []
    sig_sets_48: dict[str, set[str]] = {}
    dir_maps_48: dict[str, dict[str, str]] = {}

    for cid in combos48:
        seq, tax, da = cid.split("__")
        gdf = pd.read_csv(config.DA_DIR / "genus_tier" / cid / "standardized_da_results.csv")
        if gdf.empty:
            sig_sets_48[cid] = set()
            dir_maps_48[cid] = {}
            continue
        gdf["canonical_genus"] = gdf["Genus"].map(lambda g: canonicalize_genus(g, emp_map))
        gdf["abs_score"] = pd.to_numeric(gdf["signed_log10_p"], errors="coerce").abs().fillna(0.0)
        gdf = gdf.sort_values("abs_score", ascending=False).drop_duplicates("canonical_genus")

        # Rank-normalized z-score within each specification so effect scales (log2FC, CLR, LDA) are commensurate
        vals = pd.to_numeric(gdf["signed_log10_p"], errors="coerce").fillna(0.0)
        ranks = stats.rankdata(vals) / (len(vals) + 1.0)
        z_rank = stats.norm.ppf(ranks)
        # Preserve sign of original estimate
        gdf["standardized_signed_z"] = np.where(vals == 0, 0.0, np.abs(z_rank) * np.sign(vals))

        sig_sub = gdf[gdf["significant"].astype(bool)]
        sig_sets_48[cid] = {f"{r.canonical_genus} ({r.direction})" for r in sig_sub.itertuples()}
        dir_maps_48[cid] = dict(zip(gdf["canonical_genus"], gdf["direction"]))

        for r in gdf.itertuples():
            genus_records.append({
                "combination_id": cid,
                "sequence_method": seq,
                "taxonomy_database": tax,
                "da_method": da,
                "canonical_genus": r.canonical_genus,
                "raw_genus": r.Genus,
                "effect_size": float(r.effect_size),
                "p_value": None if pd.isna(r.p_value) else float(r.p_value),
                "q_value": None if pd.isna(r.q_value) else float(r.q_value),
                "signed_log10_p": float(r.signed_log10_p),
                "standardized_signed_z": float(r.standardized_signed_z),
                "significant": bool(r.significant),
                "direction": str(r.direction),
            })

    all_g48 = pd.DataFrame(genus_records)
    all_g48.to_csv(config.BENCH_DIR / "area_c_genus_48grid_long.csv", index=False)

    # 48 x 48 Pairwise Jaccard, Spearman rho of signed scores, and % direction agreement
    piv_score = all_g48[all_g48["da_method"] != "LEfSe"].pivot(
        index="canonical_genus", columns="combination_id", values="signed_log10_p"
    )
    jacc_mat = pd.DataFrame(index=combos48, columns=combos48, dtype=float)
    spear_mat = pd.DataFrame(index=combos48, columns=combos48, dtype=float)
    sign_mat = pd.DataFrame(index=combos48, columns=combos48, dtype=float)

    pair48_rows = []
    for c1 in combos48:
        jacc_mat.loc[c1, c1] = 1.0
        spear_mat.loc[c1, c1] = 1.0
        sign_mat.loc[c1, c1] = 100.0
    for c1, c2 in itertools.combinations(combos48, 2):
        s1, s2 = sig_sets_48[c1], sig_sets_48[c2]
        union = s1 | s2
        # When both conservative methods call 0 significant taxa, record empty_both separately and Jaccard=NA/0
        jacc = (len(s1 & s2) / len(union)) if union else np.nan
        jacc_mat.loc[c1, c2] = jacc_mat.loc[c2, c1] = 0.0 if np.isnan(jacc) else jacc

        if c1 in piv_score.columns and c2 in piv_score.columns:
            both = piv_score[[c1, c2]].dropna()
            rho = float(stats.spearmanr(both[c1], both[c2])[0]) if len(both) >= 5 else np.nan
            s_ag = float((np.sign(both[c1]) == np.sign(both[c2])).mean() * 100.0) if len(both) >= 5 else np.nan
        else:
            # For LEfSe (reports significant clades only), compute direction agreement across shared called genera
            shared_g = set(dir_maps_48[c1]) & set(dir_maps_48[c2])
            rho = np.nan
            s_ag = (
                100.0 * sum(1 for g in shared_g if dir_maps_48[c1][g] == dir_maps_48[c2][g]) / len(shared_g)
                if shared_g else np.nan
            )
        spear_mat.loc[c1, c2] = spear_mat.loc[c2, c1] = rho
        sign_mat.loc[c1, c2] = sign_mat.loc[c2, c1] = s_ag

        s1_m, t1_m, d1_m = c1.split("__")
        s2_m, t2_m, d2_m = c2.split("__")
        axis = (
            "Same_DA_Same_Tax_Diff_Seq" if (d1_m == d2_m and t1_m == t2_m)
            else "Same_Seq_Same_DA_Diff_Tax" if (s1_m == s2_m and d1_m == d2_m)
            else "Same_Seq_Same_Tax_Diff_DA" if (s1_m == s2_m and t1_m == t2_m)
            else "Multi_Factor_Difference"
        )
        pair48_rows.append({
            "combo_1": c1,
            "combo_2": c2,
            "comparison_axis": axis,
            "sig_1": len(s1),
            "sig_2": len(s2),
            "sig_overlap": len(s1 & s2),
            "jaccard_nonempty": None if np.isnan(jacc) else round(jacc, 4),
            "both_zero_discoveries": len(union) == 0,
            "spearman_signed_score": None if np.isnan(rho) else round(rho, 4),
            "direction_agreement_pct": None if np.isnan(s_ag) else round(s_ag, 2),
        })

    pd.DataFrame(pair48_rows).to_csv(config.BENCH_DIR / "area_c_pairwise_48x48_concordance.csv", index=False)
    jacc_mat.to_csv(config.BENCH_DIR / "area_c_jaccard_matrix_48x48.csv")
    spear_mat.to_csv(config.BENCH_DIR / "area_c_spearman_matrix_48x48.csv")
    sign_mat.to_csv(config.BENCH_DIR / "area_c_direction_agreement_matrix_48x48.csv")

    # Consensus Biomarker Ranking across all 48 specifications (Vibration-of-Effects summary)
    non_lefse = all_g48[all_g48["da_method"] != "LEfSe"]
    lefse_only = all_g48[all_g48["da_method"] == "LEfSe"]
    consensus_rows = []
    for cg, grp in all_g48.groupby("canonical_genus"):
        sig_grp = grp[grp["significant"]]
        n_sig_48 = int(len(sig_grp))
        n_ibd = int((sig_grp["direction"] == "IBD").sum())
        n_ctrl = int((sig_grp["direction"] == "Control").sum())
        nl = non_lefse[non_lefse["canonical_genus"] == cg]
        if len(nl) < 8 and n_sig_48 == 0:
            continue
        consensus_rows.append({
            "canonical_genus": cg,
            "n_specs_tested_of_40_count": int(len(nl)),
            "n_specs_significant_of_48": n_sig_48,
            "pct_specs_significant_of_48": round(100.0 * n_sig_48 / 48.0, 2),
            "sig_ibd_enriched_specs": n_ibd,
            "sig_control_enriched_specs": n_ctrl,
            "da_methods_calling_significant": ";".join(sorted(sig_grp["da_method"].unique())),
            "n_da_methods_significant": int(sig_grp["da_method"].nunique()),
            "denoisers_calling_significant": ";".join(sorted(sig_grp["sequence_method"].unique())),
            "n_denoisers_significant": int(sig_grp["sequence_method"].nunique()),
            "taxonomies_calling_significant": ";".join(sorted(sig_grp["taxonomy_database"].unique())),
            "median_signed_log10_p": round(float(nl["signed_log10_p"].median()), 4) if len(nl) else 0.0,
            "min_signed_log10_p": round(float(nl["signed_log10_p"].min()), 4) if len(nl) else 0.0,
            "max_signed_log10_p": round(float(nl["signed_log10_p"].max()), 4) if len(nl) else 0.0,
            "sign_consistency_across_40_pct": round(
                100.0 * max((nl["direction"] == "IBD").mean(), (nl["direction"] == "Control").mean()), 2
            ) if len(nl) else 100.0,
            "dominant_direction": (
                "IBD" if (nl["signed_log10_p"].median() > 0 if len(nl) else n_ibd >= n_ctrl) else "Control"
            ),
            "robustness_tier": (
                "Tier1_Consensus_MultiMethod (>=3 DA tools & >=3 Denoisers)"
                if (sig_grp["da_method"].nunique() >= 3 and sig_grp["sequence_method"].nunique() >= 3)
                else "Tier2_Moderate_Concordance (>=2 DA tools)"
                if sig_grp["da_method"].nunique() >= 2
                else "Tier3_Single_DA_Method_Sensitive"
                if n_sig_48 >= 1
                else "Non_Significant"
            ),
        })
    cons_df = pd.DataFrame(consensus_rows).sort_values(
        ["n_da_methods_significant", "n_specs_significant_of_48", "sign_consistency_across_40_pct"],
        ascending=[False, False, False],
    )
    cons_df.to_csv(config.BENCH_DIR / "area_c_consensus_biomarkers_vibration_of_effects.csv", index=False)

    # ---- Area C.4: Multi-Factor ANOVA / Eta-Squared Variance Partitioning ----
    # 1) Primary 40 count-DA specifications (4 Denoisers x 2 Taxonomies x 5 Count DA Tools)
    eta_primary_rows = []
    for cg, grp in non_lefse.groupby("canonical_genus"):
        if len(grp) == 40:
            e_score = _anova_eta_squared(grp, "signed_log10_p", ["da_method", "sequence_method", "taxonomy_database"])
            e_sig = _anova_eta_squared(
                grp.assign(sig_num=grp["significant"].astype(float)),
                "sig_num",
                ["da_method", "sequence_method", "taxonomy_database"],
            )
            eta_primary_rows.append({
                "canonical_genus": cg,
                "eta2_score_da_method": round(e_score["da_method"], 4),
                "eta2_score_sequence_method": round(e_score["sequence_method"], 4),
                "eta2_score_taxonomy_db": round(e_score["taxonomy_database"], 4),
                "eta2_score_residual": round(e_score["residual"], 4),
                "eta2_sig_da_method": round(e_sig["da_method"], 4),
                "eta2_sig_sequence_method": round(e_sig["sequence_method"], 4),
                "eta2_sig_taxonomy_db": round(e_sig["taxonomy_database"], 4),
                "eta2_sig_residual": round(e_sig["residual"], 4),
            })
    eta_prim_df = pd.DataFrame(eta_primary_rows)
    eta_prim_df.to_csv(config.BENCH_DIR / "area_c_variance_partitioning_per_genus_40specs.csv", index=False)

    # 2) Extended Covariate & Subtype Sensitivity Variance Partitioning
    # (4 Denoisers x 4Regression DA Methods x 5 Covariate/Contrast Specs on SILVA)
    sens_records = []
    for seq in config.DENOISERS:
        for da in ("ANCOM-BC2", "MaAsLin2", "LinDA", "DESeq2"):
            # Unadjusted primary
            base_p = config.DA_DIR / "genus_tier" / f"{seq}__SILVA__{da}" / "standardized_da_results.csv"
            if base_p.exists():
                bdf = pd.read_csv(base_p)
                bdf["specification"] = "unadjusted_pooled_IBD"
                sens_records.append(bdf[["sequence_method", "da_method", "specification", "Genus", "signed_log10_p", "significant", "direction"]])
            for spec_n in ("age_sex_adjusted", "age_sex_center_adjusted", "subtype_Crohns_vs_Control", "subtype_UC_vs_Control"):
                sp_p = config.DA_DIR / "sensitivity" / f"{seq}__SILVA__{da}__{spec_n}" / "standardized_da_results.csv"
                if sp_p.exists():
                    sdf = pd.read_csv(sp_p)
                    sens_records.append(sdf[["sequence_method", "da_method", "specification", "Genus", "signed_log10_p", "significant", "direction"]])

    eta_cov_summary = {}
    if sens_records:
        sens_all = pd.concat(sens_records, ignore_index=True)
        sens_all.to_csv(config.BENCH_DIR / "area_c_sensitivity_specifications_long.csv", index=False)

        # Summary yield per specification x DA method
        sens_yield = (
            sens_all.groupby(["specification", "da_method", "sequence_method"])
            .agg(
                n_tested=("Genus", "count"),
                n_significant=("significant", "sum"),
                ibd_or_case_enriched=("direction", lambda s: int((s[sens_all.loc[s.index, "significant"]] == "IBD").sum() if False else 0)),
            )
            .reset_index()
        )
        # Recompute clean enriched count
        sig_only_s = sens_all[sens_all["significant"].astype(bool)]
        enr = sig_only_s.groupby(["specification", "da_method", "sequence_method", "direction"]).size().unstack(fill_value=0).reset_index()
        sens_yield = sens_yield.drop(columns=["ibd_or_case_enriched"]).merge(
            enr, on=["specification", "da_method", "sequence_method"], how="left"
        ).fillna(0)
        sens_yield.to_csv(config.BENCH_DIR / "area_c_sensitivity_yield_summary.csv", index=False)

        # Covariate-only subset (unadjusted vs age_sex vs age_sex_center on Pooled IBD)
        cov_only = sens_all[sens_all["specification"].isin([
            "unadjusted_pooled_IBD", "age_sex_adjusted", "age_sex_center_adjusted"
        ])]
        cov_eta_rows = []
        for gname, grp in cov_only.groupby("Genus"):
            if len(grp) == 48:  # 4 seq x 4 da x 3 covariate models
                ec = _anova_eta_squared(grp, "signed_log10_p", ["da_method", "sequence_method", "specification"])
                cov_eta_rows.append({
                    "Genus": gname,
                    "eta2_da_method": round(ec["da_method"], 4),
                    "eta2_sequence_method": round(ec["sequence_method"], 4),
                    "eta2_covariate_center_adjustment": round(ec["specification"], 4),
                    "eta2_residual": round(ec["residual"], 4),
                })
        cov_eta_df = pd.DataFrame(cov_eta_rows)
        cov_eta_df.to_csv(config.BENCH_DIR / "area_c_variance_partitioning_covariates.csv", index=False)
        if not cov_eta_df.empty:
            eta_cov_summary = cov_eta_df.drop(columns=["Genus"]).mean().round(4).to_dict()

    # Global variance partitioning summary table across all tested genera & discovery counts
    da_sum48 = pd.read_csv(config.DA_DIR / "da_48_combinations_summary.csv")
    yield_eta = _anova_eta_squared(da_sum48, "genus_tier_significant", ["da_method", "sequence_method", "taxonomy_database"])
    feat_yield_eta = _anova_eta_squared(da_sum48, "feature_tier_significant", ["da_method", "sequence_method", "taxonomy_database"])

    vp_summary = pd.DataFrame([
        {
            "metric": "Genus Signed Significance Score sign(beta)*(-log10 p) [Mean across 40 count specs]",
            "DA_Method_eta2": round(float(eta_prim_df["eta2_score_da_method"].mean()), 4),
            "Sequence_Method_eta2": round(float(eta_prim_df["eta2_score_sequence_method"].mean()), 4),
            "Taxonomy_DB_eta2": round(float(eta_prim_df["eta2_score_taxonomy_db"].mean()), 4),
            "Covariate_Center_eta2": np.nan,
            "Residual_Interaction_eta2": round(float(eta_prim_df["eta2_score_residual"].mean()), 4),
        },
        {
            "metric": "Binary Significance Call (q < 0.05) [Mean across 40 count specs]",
            "DA_Method_eta2": round(float(eta_prim_df["eta2_sig_da_method"].mean()), 4),
            "Sequence_Method_eta2": round(float(eta_prim_df["eta2_sig_sequence_method"].mean()), 4),
            "Taxonomy_DB_eta2": round(float(eta_prim_df["eta2_sig_taxonomy_db"].mean()), 4),
            "Covariate_Center_eta2": np.nan,
            "Residual_Interaction_eta2": round(float(eta_prim_df["eta2_sig_residual"].mean()), 4),
        },
        {
            "metric": "Total Biomarker Discovery Count [48-combination Genus grid]",
            "DA_Method_eta2": round(yield_eta["da_method"], 4),
            "Sequence_Method_eta2": round(yield_eta["sequence_method"], 4),
            "Taxonomy_DB_eta2": round(yield_eta["taxonomy_database"], 4),
            "Covariate_Center_eta2": np.nan,
            "Residual_Interaction_eta2": round(yield_eta["residual"], 4),
        },
        {
            "metric": "Total Biomarker Discovery Count [48-combination Native Feature/Clade grid]",
            "DA_Method_eta2": round(feat_yield_eta["da_method"], 4),
            "Sequence_Method_eta2": round(feat_yield_eta["sequence_method"], 4),
            "Taxonomy_DB_eta2": round(feat_yield_eta["taxonomy_database"], 4),
            "Covariate_Center_eta2": np.nan,
            "Residual_Interaction_eta2": round(feat_yield_eta["residual"], 4),
        },
        {
            "metric": "Signed Score with Age + Sex + Hospital-Center Adjustment [48 covariate specs]",
            "DA_Method_eta2": eta_cov_summary.get("eta2_da_method", np.nan),
            "Sequence_Method_eta2": eta_cov_summary.get("eta2_sequence_method", np.nan),
            "Taxonomy_DB_eta2": np.nan,
            "Covariate_Center_eta2": eta_cov_summary.get("eta2_covariate_center_adjustment", np.nan),
            "Residual_Interaction_eta2": eta_cov_summary.get("eta2_residual", np.nan),
        },
    ])
    vp_summary.to_csv(config.BENCH_DIR / "area_c_variance_partitioning_summary.csv", index=False)
    return {"variance_partitioning": vp_summary.to_dict("records")}


# ======================================================================
# AREA D: 48-Row Master Execution, Caching & Compatibility Registry
# ======================================================================

def _read_cache_json(cdir: Path) -> dict:
    p = cdir / ".mm_cache.json"
    if p.exists():
        try:
            return json.loads(p.read_text())
        except Exception:  # noqa: BLE001
            return {}
    return {}


def run_area_d() -> dict:
    env = compatibility.inspect_environment()
    r_ver = (env["tools"]["Rscript"]["version"] or "R 4.3").replace("Rscript (R) version ", "R ")
    py_ver = f"Python {env['python']}"
    pkg_vers = env.get("r_packages", {})
    da_pkg_map = {
        "ALDEx2": f"ALDEx2 {pkg_vers.get('ALDEx2', '')}",
        "LEfSe": f"lefser {pkg_vers.get('lefser', '')}",
        "ANCOM-BC2": f"ANCOMBC {pkg_vers.get('ANCOMBC', '')}",
        "MaAsLin2": f"Maaslin2 {pkg_vers.get('Maaslin2', '')}",
        "LinDA": f"LinDA {pkg_vers.get('LinDA', '')}",
        "DESeq2": f"DESeq2 {pkg_vers.get('DESeq2', '')}",
    }

    da_sum = pd.read_csv(config.DA_DIR / "da_48_combinations_summary.csv").set_index("combination_id")
    meta_md5 = md5(config.STD_DIR / "cohort_70_unified_metadata.csv")

    rows_48 = []
    docs_rows = []
    for seq in config.DENOISERS:
        slug = SLUG_MAP[seq]
        cts_p = config.STD_DIR / f"{slug}_counts.tsv"
        cts_md5 = md5(cts_p)
        seq_cache_status = "EXISTING_VALID"
        fresh_win_seq = "NOT_SUPPORTED (Linux/Conda-only Deblur 1.1.1; cached cohort_70 table reused)" if seq == "Deblur" else "SUPPORTED"

        for tax in config.TAXONOMIES:
            tax_p = config.TAX_DIR / f"{slug}_{tax.lower()}_taxonomy.tsv"
            tax_md5 = md5(tax_p)
            tax_cache = _read_cache_json(config.CACHE_DIR / f"tax_{slug}_{tax.lower()}")
            tax_mode = tax_cache.get("mode", "SUCCESS")

            for da in config.DA_METHODS:
                cid = f"{seq}__{tax}__{da}"
                dslug = DA_SLUG[da]
                res_csv = config.DA_DIR / "grid_48" / cid / "standardized_da_results.csv"
                gres_csv = config.DA_DIR / "genus_tier" / cid / "standardized_da_results.csv"

                if da == "LEfSe":
                    c_rec = _read_cache_json(config.CACHE_DIR / f"grid48_{cid}")
                    rt_feat = float(c_rec.get("runtime_s", 0.0))
                    rt_gen = 0.0
                    log_rel = config.rel(config.DA_DIR / "grid_48" / cid / "native" / "runner_wrapper.log")
                else:
                    c_rec = _read_cache_json(config.CACHE_DIR / f"da_feature_{slug}_{dslug}")
                    g_rec = _read_cache_json(config.CACHE_DIR / f"genus_da_{cid}")
                    rt_feat = float(c_rec.get("runtime_s", 0.0))
                    rt_gen = float(g_rec.get("runtime_s", 0.0))
                    nat_dir = config.DA_DIR / "native_feature" / slug / dslug
                    cand_logs = list(nat_dir.glob("*.log")) + list(nat_dir.parent.glob(f"{dslug}_*.log"))
                    log_rel = config.rel(cand_logs[0]) if cand_logs else config.rel(nat_dir)

                status = "SUCCESS" if (res_csv.exists() and gres_csv.exists()) else "FAILED"
                srow = da_sum.loc[cid]

                rows_48.append({
                    "row_id": len(rows_48) + 1,
                    "combination_id": cid,
                    "dataset": "cohort_70",
                    "comparison": "Pooled_IBD_50_vs_Control_20",
                    "sequence_method": seq,
                    "sequence_cache_status": seq_cache_status,
                    "windows_fresh_seq_support": fresh_win_seq,
                    "taxonomy_database": f"{tax} ({'v138.2' if tax == 'SILVA' else 'r232'})",
                    "taxonomy_execution_mode": tax_mode,
                    "da_method": da,
                    "execution_status": status,
                    "feature_tier_runtime_s": round(rt_feat, 2),
                    "genus_tier_runtime_s": round(rt_gen, 2),
                    "total_runtime_s": round(rt_feat + rt_gen, 2),
                    "feature_tier_tested": int(srow["feature_tier_tested"]),
                    "feature_tier_significant": int(srow["feature_tier_significant"]),
                    "genus_tier_tested": int(srow["genus_tier_tested"]),
                    "genus_tier_significant": int(srow["genus_tier_significant"]),
                    "r_version": r_ver,
                    "python_version": py_ver,
                    "da_package_version": da_pkg_map[da],
                    "counts_md5": cts_md5,
                    "taxonomy_md5": tax_md5,
                    "metadata_md5": meta_md5,
                    "standardized_feature_output": config.rel(res_csv),
                    "standardized_genus_output": config.rel(gres_csv),
                    "log_path": log_rel,
                })

                note = (
                    f"Executed Pooled IBD (50) vs Control (20) at 10% prevalence: "
                    f"feature/clade sig={int(srow['feature_tier_significant'])}/{int(srow['feature_tier_tested'])}, "
                    f"genus sig={int(srow['genus_tier_significant'])}/{int(srow['genus_tier_tested'])}. "
                )
                if seq == "Deblur":
                    note += "Cohort_70 uses EXISTING_VALID cached Deblur table (fresh native Windows Deblur is NOT_SUPPORTED)."
                docs_rows.append({
                    "sequence_method": seq,
                    "taxonomy_database": tax,
                    "differential_abundance_method": da,
                    "status": "validated_compatible" if status == "SUCCESS" else "failed",
                    "validation_note": note,
                })

    reg48_df = pd.DataFrame(rows_48)
    reg48_df.to_csv(config.COMP_DIR / "execution_compatibility_registry.csv", index=False)
    pd.DataFrame(docs_rows).to_csv(config.REPO_ROOT / "docs" / "compatibility-registry.csv", index=False)

    # Upstream & Mock-12 supplementary execution registry (documenting NOT_SUPPORTED mock_12 Deblur & skipped DA)
    mock_rows = []
    for step_name, cdir, seq_m, note in [
        ("mock12_dada2", config.MOCK_DIR / "dada2", "DADA2", "Fresh DADA2 run on trimmed Extreme.1 (230/180 bp); skips DA per Brief Sec 3.C & 7."),
        ("mock12_unoise3", config.MOCK_DIR / "unoise3", "UNOISE3", "Fresh VSEARCH UNOISE3 run on trimmed Extreme.1 (230/180 bp); skips DA per Brief Sec 3.C & 7."),
        ("mock12_unoise3_trimmomatic", config.MOCK_DIR / "unoise3_trimmomatic", "UNOISE3 (Trimmomatic)", "Audit comparison run on uploaded Trimmomatic paired reads (variable 36-251 bp)."),
        ("mock12_mothur", config.MOCK_DIR / "mothur", "Mothur", "Fresh Mothur DGC 97%-OTU run on trimmed Extreme.1; skips DA per Brief Sec 3.C & 7."),
        ("mock12_deblur", config.MOCK_DIR / "deblur", "Deblur", "Fresh Deblur execution is NOT_SUPPORTED on native Windows / modern R+Python engine; no cached mock_12 Deblur table exists."),
    ]:
        rec = _read_cache_json(cdir)
        mock_rows.append({
            "step": step_name,
            "dataset": "mock_12",
            "sequence_method": seq_m,
            "da_status": "SKIPPED_BY_DESIGN (single-sample positive control)",
            "execution_status": rec.get("status", "MISSING"),
            "runtime_s": rec.get("runtime_s", 0.0),
            "note": note,
        })
    pd.DataFrame(mock_rows).to_csv(config.COMP_DIR / "mock12_execution_registry.csv", index=False)

    return {
        "n_48_success": int((reg48_df["execution_status"] == "SUCCESS").sum()),
        "total_runtime_s": round(float(reg48_df["total_runtime_s"].sum()), 2),
    }


def run_all() -> dict:
    config.ensure_dirs()
    out = {}
    print("[Area A] Running sequence-processing & beta-diversity stability benchmark...")
    out["area_a"] = run_area_a()
    print("[Area B] Running Mock-12 27-strain sequence recovery & taxonomy synonym audit...")
    out["area_b"] = run_area_b()
    print("[Area C] Running 48-combination DA multiverse concordance & variance partitioning...")
    out["area_c"] = run_area_c()
    print("[Area D] Building 48-row execution & compatibility registry...")
    out["area_d"] = run_area_d()
    (config.BENCH_DIR / "benchmark_digest.json").write_text(json.dumps(out, indent=2))
    return out


if __name__ == "__main__":
    res = run_all()
    print("Benchmark complete:", json.dumps(res["area_d"], indent=2))
