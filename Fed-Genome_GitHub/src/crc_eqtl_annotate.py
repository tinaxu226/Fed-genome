"""Position-based GTEx annotation for Figure 2 only. Does not change decisions."""
import gzip, os
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
SCRATCH = HERE
EQTL_FILES = {
    "Colon_Sigmoid":   os.path.join(SCRATCH, "Colon_Sigmoid.v8.signif_variant_gene_pairs.txt.gz"),
    "Colon_Transverse":os.path.join(SCRATCH, "Colon_Transverse.v8.signif_variant_gene_pairs.txt.gz"),
}
LOCI = os.path.join(HERE, "crc_sovereignty_gate_loci.csv")

# ---- 1. load lead loci, build chr:pos keys ----
loci = pd.read_csv(LOCI)
loci["chr"] = loci["chr"].astype(str)
loci["key"] = "chr" + loci["chr"] + "_" + loci["pos"].astype(int).astype(str)
keyset = set(loci["key"])
print(f"[loci] {len(loci)} lead loci, {len(keyset)} unique chr:pos keys")

# ---- 2. scan each colon eQTL file, keep only rows whose chr:pos hits a lead locus ----
# variant_id = chr8_127400902_C_T_b38  -> key = chr8_127400902
def variant_key(vid):
    p = vid.split("_")
    return p[0] + "_" + p[1], p[2], p[3]   # key, ref, alt

hits = []   # (key, tissue, gene_id, ref, alt, slope, pval_nominal, pval_beta)
for tissue, path in EQTL_FILES.items():
    n = 0
    with gzip.open(path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        ci = {c: i for i, c in enumerate(header)}
        for line in fh:
            n += 1
            f = line.rstrip("\n").split("\t")
            vid = f[ci["variant_id"]]
            # cheap prefix filter before splitting fully
            key, ref, alt = variant_key(vid)
            if key in keyset:
                hits.append((key, tissue, f[ci["gene_id"]], ref, alt,
                             float(f[ci["slope"]]), float(f[ci["pval_nominal"]]),
                             float(f[ci["pval_beta"]])))
    print(f"[{tissue}] scanned {n:,} signif pairs")

hitdf = pd.DataFrame(hits, columns=["key","tissue","gene_id","g_ref","g_alt",
                                    "slope","pval_nominal","pval_beta"])
print(f"[eQTL] {len(hitdf)} significant colon cis-eQTL pairs matched to lead loci")

# ---- 3. collapse per locus ----
def summarise(g):
    tissues = sorted(g["tissue"].unique())
    genes   = sorted(g["gene_id"].str.split(".").str[0].unique())
    best    = g.loc[g["pval_nominal"].idxmin()]
    return pd.Series({
        "colon_eqtl": True,
        "eqtl_tissues": "|".join(t.replace("Colon_","") for t in tissues),
        "eqtl_n_genes": len(genes),
        "eqtl_genes": "|".join(genes[:5]),
        "eqtl_best_gene": best["gene_id"].split(".")[0],
        "eqtl_best_slope": round(best["slope"], 4),
        "eqtl_best_pnom": best["pval_nominal"],
        "eqtl_g_ref": best["g_ref"], "eqtl_g_alt": best["g_alt"],
    })

if len(hitdf):
    per = hitdf.groupby("key").apply(summarise, include_groups=False).reset_index()
else:
    per = pd.DataFrame(columns=["key","colon_eqtl"])

out = loci.merge(per, on="key", how="left")
out["colon_eqtl"] = out["colon_eqtl"].fillna(False).astype(bool)
# allele concordance flag (GTEx alt vs our alt, either orientation)
def allele_ok(r):
    if not r["colon_eqtl"]: return ""
    a = {str(r["ref"]).upper(), str(r["alt"]).upper()}
    b = {str(r["eqtl_g_ref"]).upper(), str(r["eqtl_g_alt"]).upper()}
    return "match" if a == b else "diff_repr"
out["eqtl_allele"] = out.apply(allele_ok, axis=1)

out.drop(columns=["key"]).to_csv(
    os.path.join(HERE, "crc_sovereignty_gate_loci_eqtl.csv"), index=False)
