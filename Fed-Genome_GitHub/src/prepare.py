"""Prepare inputs for this CRC analysis. No downloads; outputs stay in the run directory."""
import gzip
import os
import tarfile
import shutil
from pathlib import Path
import pandas as pd
from pyliftover import LiftOver

ROOT = Path(__file__).resolve().parent
RAW = Path(os.environ["FED_INPUTS"])
CHAIN = Path(os.environ.get("FED_CHAIN", RAW / "hg38ToHg19.over.chain.gz"))

def leads():
    columns = ["#chrom","pos","ref","alt","rsids","pval","beta","sebeta","af_alt"]
    parts = []
    for chunk in pd.read_csv(RAW / "finngen_R12_C3_COLORECTAL_EXALLC.gz", sep="\t",
            usecols=columns, dtype={"#chrom":str}, chunksize=250000):
        parts.append(chunk[chunk.pval < 1e-4].copy())
    x = pd.concat(parts, ignore_index=True)
    x["chr"] = x["#chrom"].str.replace("chr","",regex=False)
    x["rsid"] = x.rsids.str.split(",").str[0].str.strip()
    x = x[x.rsid.str.startswith("rs",na=False)]
    selected = []
    for _, group in x.groupby(x["chr"].astype(int), sort=True):
        chosen = []
        # Preserve the original per-chromosome tie order (see pinned dependencies).
        for ix,r in group.sort_values("pval",kind="quicksort").iterrows():
            if all(abs(int(r.pos)-p)>500000 for p in chosen):
                chosen.append(int(r.pos))
                selected.append(ix)
    c = x.loc[selected].reset_index(drop=True)
    print("Candidates:",len(c),"; genome-wide significant:",sum(c.pval<5e-8),flush=True)
    c.to_csv(ROOT/"candidate_loci_relaxed.csv",index=False)
    if len(c)!=898 or sum(c.pval<5e-8)!=26 or not c.rsid.is_unique:
        raise ValueError("Unexpected FinnGen lead panel; check the source release")

def pan():
    l = pd.read_csv(ROOT/"crc_sovereignty_gate_loci.csv")
    lift = LiftOver(str(CHAIN))
    keys = {}
    for r in l.itertuples():
        hit = lift.convert_coordinate("chr"+str(r.chr),int(r.pos))
        if hit:
            key = (hit[0][0].removeprefix("chr"),int(hit[0][1]),frozenset([r.ref,r.alt]))
            keys[key]=r
    found=[]
    with gzip.open(RAW/"phecode-153-both_sexes.tsv.bgz","rt") as f:
        hdr=f.readline().rstrip().split("\t")
        targets={(ch,str(pos)) for ch,pos,_ in keys}
        for line in f:
            ch,pos,rest=line.split("\t",2)
            if (ch,pos) not in targets: continue
            v=rest.rstrip("\r\n").split("\t")
            r=keys.get((ch,int(pos),frozenset(v[:2])))
            if r:
                row=dict(zip(hdr,[ch,pos]+v))
                row.update(rsid=r.rsid, verdict=r.verdict,reason=r.reason)
                for k in ("CSA","EUR"):
                    row["pval_"+k]=10**(-float(row["neglog10_pval_"+k]))
                found.append(row)
    frame=pd.DataFrame(found)
    if len(frame)!=22 or not frame.rsid.is_unique:
        raise ValueError(f"Expected 22 distinct Pan-UKB matches; got {len(frame)}")
    frame.to_csv(ROOT/"crc_pankb_csa.csv",index=False)

def colon():
    for tissue in ("Sigmoid","Transverse"):
        name=f"Colon_{tissue}.v8.signif_variant_gene_pairs.txt.gz"
        if (RAW/name).is_file():
            shutil.copyfile(RAW/name,ROOT/name)
        else:
            with tarfile.open(RAW/"GTEx_Analysis_v8_eQTL.tar") as t:
                info=t.getmember("GTEx_Analysis_v8_eQTL/"+name)
                if not info.isfile(): raise ValueError(name)
                with t.extractfile(info) as f, (ROOT/name).open("wb") as out:
                    shutil.copyfileobj(f,out)

if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument("step",choices=["leads","pan","colon"])
    globals()[parser.parse_args().step]()
