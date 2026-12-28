"""Forest plot for rs10808556 (Figure 4)."""
import csv
from pathlib import Path
from PIL import Image,ImageDraw,ImageFont
from matplotlib.font_manager import FontProperties,findfont
ROOT=Path(__file__).resolve().parent
def font(size,bold=False,italic=False):
    path=findfont(FontProperties(family=['Segoe UI','DejaVu Sans'], weight='bold' if bold else 'normal', style='italic' if italic else 'normal'))
    return ImageFont.truetype(path,size)

def forest_estimates():
    def locus(filename):
        with (ROOT / filename).open(encoding="utf-8-sig", newline="") as f:
            row, = (r for r in csv.DictReader(f) if r["rsid"] == "rs10808556")
            return row

    bbj = locus("learning_set.csv")
    pan = locus("crc_four_node_gate.csv")
    if (bbj["ref"], bbj["alt"]) != (pan["ref"], pan["alt"]) or bbj["recv_aligned"] != "True":
        raise ValueError("Check rs10808556 allele alignment before plotting")
    return [
        (float(bbj["beta_src"]), float(bbj["se_src"]), "EUR anchor"),
        (float(bbj["beta_recv"]), float(bbj["se_recv"]), pan["verdict"]),
        (float(pan["beta_CSA"]), float(pan["se_CSA"]), pan["csa_verdict"]),
        (float(pan["beta_AFR"]), float(pan["se_AFR"]), pan["afr_verdict"]),
    ]


def forest():
    im = Image.new("RGB", (2400, 1400), "white")
    d = ImageDraw.Draw(im)
    d.text((1200,45),"rs10808556 — receiver-local evidence and shared withholding",
           font=font(60,bold=True),fill="#102a43",anchor="ma")
    d.text((1200,124),"EAS admits; matching CSA and AFR rejections reach the shared threshold m = 2",
           font=font(43),fill="#52606d",anchor="ma")
    left,right=520,1900
    xmin,xmax=-0.4,1.0
    def xp(v): return int(left+(v-xmin)/(xmax-xmin)*(right-left))
    yrows=[330,570,810,1050]
    labels=[("EUR source","FinnGen"),("EAS receiver","Biobank Japan"),
            ("CSA receiver","Pan-UK Biobank"),("AFR receiver","Pan-UK Biobank")]
    vals=forest_estimates()
    rowfills=["#eaf4ff","#eaf4ff","#fff0f0","#fff0f0"]
    cols=["#1565c0","#2196f3","#d32f2f","#d32f2f"]
    for y,bg in zip(yrows,rowfills):
        d.rectangle((80,y-100,2290,y+100),fill=bg)
    zero=xp(0)
    d.line((zero,220,zero,1175),fill="#52606d",width=4)
    for tick in [-0.4,-0.2,0,0.2,0.4,0.6,0.8,1.0]:
        x=xp(tick); d.line((x,1175,x,1195),fill="#172033",width=3)
        d.text((x,1200),f"{tick:.1f}",font=font(42),fill="#172033",anchor="ma")
    for y,(label,cohort),(beta,se,status),col in zip(yrows,labels,vals,cols):
        lo,hi=beta-1.96*se,beta+1.96*se
        d.text((110,y-30),label,font=font(46,bold=True),fill=col,anchor="lm")
        d.text((110,y+30),cohort,font=font(42),fill="#334e68",anchor="lm")
        d.line((xp(lo),y,xp(hi),y),fill=col,width=8)
        x=xp(beta)
        d.polygon([(x,y-18),(x+18,y),(x,y+18),(x-18,y)],fill=col)
        d.text((2260,y-59),f"β={beta:+.3f}",font=font(45),fill="#334e68",anchor="rm")
        d.text((2260,y),f"SE={se:.6f}".rstrip("0"),font=font(43),fill="#334e68",anchor="rm")
        d.text((2260,y+59),status,font=font(43,bold=True),fill=col,anchor="rm")
    d.text(((left+right)//2,1270),"Effect estimate (β aligned to EUR effect allele; 95% CI)",
           font=font(46),fill="#172033",anchor="ma")
    d.text((1200,1340),"CSA and AFR are non-overlapping ancestry strata from one biobank; the signal is hypothesis-generating.",
           font=font(40,italic=True),fill="#7c2d12",anchor="ma")
    im.save(ROOT / "fig1_rs10808556_forest.png", dpi=(300,300))


if __name__=="__main__":
    forest()
