"""Render a three-panel SVG from a real Clock run. Python 3.8+; no external packages."""
import argparse
import csv
import html
import math
from pathlib import Path
from statistics import mean

COLORS = {"2d": "#08746A", "3a": "#A64C21", "S4": "#354E96"}
FG = "#192D38"
MUTED = "#465B66"
GRID = "#D9E2E3"


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def finite(x):
    value = float(x)
    if not math.isfinite(value):
        raise ValueError(f"Non-finite input: {x}")
    return value


def scale_bounds(a, b, tick_count=4):
    width = b - a
    if width <= 0:
        a, b = a-1.0, b+1.0
    raw = (b-a) / tick_count
    p = 10 ** math.floor(math.log10(raw))
    step = next(t*p for t in (1, 2, 2.5, 5, 10) if t*p >= raw * (1 - 1e-12))
    low, high = math.floor(a/step)*step, math.ceil(b/step)*step
    return low, high, [low+i*step for i in range(round((high-low)/step)+1)]


class Chart:
    def __init__(self):
        self.lines = ['<svg xmlns="http://www.w3.org/2000/svg" width="1190" height="455" viewBox="0 0 1190 455" role="img" aria-labelledby="title desc">',
                      '<title id="title">Clock reproduction and sample-level discrepancies</title>',
                      '<desc id="desc">Held-out model performance, correspondence to source ages on Supplementary Table 4, and signed discrepancies for three published tables. All points are measurements from a real model run.</desc>',
                      '<rect width="1190" height="455" fill="white"/>',
                      '<g font-family="Arial, Helvetica, sans-serif">']

    def text(self, x, y, content, size=13, color=FG, anchor="start", bold=False, turn=False):
        rotate = f' transform="rotate(-90 {x} {y})"' if turn else ""
        weight = "700" if bold else "400"
        self.lines.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" font-weight="{weight}"'
                          f' fill="{color}" text-anchor="{anchor}"{rotate}>{html.escape(str(content))}</text>')

    def segment(self, x1,y1,x2,y2,stroke=GRID,width=1,dash=False):
        style = ' stroke-dasharray="4 4"' if dash else ""
        self.lines.append(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}"'
                          f' stroke="{stroke}" stroke-width="{width}"{style}/>')

    def point(self,x,y,color,r=2.35,alpha=0.5):
        self.lines.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{color}" opacity="{alpha}"/>')

    def save(self, out):
        self.lines.append("</g></svg>")
        out.write_text("\n".join(self.lines)+"\n", encoding="utf-8")


def scatter(fig, left, pairs, color, xname, yname):
    top, side = 136, 207
    allvals = [v for pair in pairs for v in pair]
    low,high,ticks = scale_bounds(min(min(allvals),0),max(max(allvals),0))
    xx = lambda val: left+(val-low)*side/(high-low)
    yy = lambda val: top+side-(val-low)*side/(high-low)
    for t in ticks:
        fig.segment(xx(t),top,xx(t),top+side)
        fig.segment(left,yy(t),left+side,yy(t))
        fig.text(xx(t),top+side+18,f"{t:g}",12,MUTED,"middle")
        fig.text(left-8,yy(t)+4,f"{t:g}",12,MUTED,"end")
    fig.segment(left,top+side,left+side,top,"#647C86",1,True)
    for x,y in pairs:
        fig.point(xx(x),yy(y),color)
    fig.text(left+side/2,top+side+41,xname,13,FG,"middle")
    fig.text(left-48,top+side/2,yname,13,FG,"middle",turn=True)


def error_panel(fig, groups):
    left, right, top, bottom = 843,1148,136,343
    maximum = max(abs(d) for ds in groups.values() for d in ds)
    if maximum == 0:
        high = 1.0
        caption = "All matched differences are zero."
        ticks = [0]
    else:
        _, high, _ = scale_bounds(0, maximum, 2)
        caption = "Points jittered vertically within each source."
        ticks = [-high,-high/2,0,high/2,high]
    factor = 10 ** math.floor(math.log10(high)) if high < 0.01 or high >= 1000 else 1
    xx = lambda v: (left+right)/2+(right-left)*v/(2*high)
    for t in ticks:
        fig.segment(xx(t),top,xx(t),bottom,"#748891" if t==0 else GRID,dash=(t==0))
        fig.text(xx(t),bottom+18,f"{t/factor:.3g}",12,MUTED,"middle")
    for i,(name, ds) in enumerate(groups.items()):
        y = top+30+67*i
        fig.text(left-8,y+4,("Suppl. 4" if name=="S4" else "Fig. "+name),12,anchor="end")
        for j,d in enumerate(ds):
            jitter = ((j*13)%23-11)*0.73
            fig.point(xx(d),y+jitter,COLORS[name],2.2,0.48)
    unit = "years" if factor==1 else f"{factor:.0e} years"
    fig.text((left+right)/2,bottom+41,f"Rerun minus published ({unit})",13,anchor="middle")
    return caption


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path,help="Clock output containing sample_comparison.tsv and validation_predictions.tsv")
    parser.add_argument("--reference",type=Path,default=Path(__file__).resolve().parent/"reference")
    parser.add_argument("--out",type=Path,help="defaults to WORK/clock_reproduction.svg")
    args=parser.parse_args()
    samples = read(args.work/"sample_comparison.tsv")
    validation = read(args.work/"validation_predictions.tsv")
    source = read(args.reference/"model.tsv")
    pairs = [(finite(r["Line_age"]),finite(r["Preds"])) for r in validation if r["Set"]=="Test"]
    paper = [(finite(r["Line_age"]),finite(r["Preds"])) for r in source if r["Set"]=="Test"]
    if not pairs or not paper:
        raise ValueError("Empty test set")
    bypanel = {p:[r for r in samples if r["panel"]==p] for p in ("S4","2d","3a")}
    matched = {p:[r for r in rows if r["status"]=="matched"] for p,rows in bypanel.items()}
    if any(not rows for rows in matched.values()):
        raise ValueError("One or more source tables have no matched samples")
    groups = {p:[finite(r["recalculated"])-finite(r["published"]) for r in rows] for p,rows in matched.items()}
    sup = [(finite(r["published"]),finite(r["recalculated"])) for r in matched["S4"]]
    mae = lambda ps: mean(abs(x-y) for x,y in ps)
    f=Chart()
    f.text(36,42,"Clock reproduction in human fibroblasts",28,bold=True)
    f.text(36,68,"Age prediction on held-out samples and agreement with the published perturbation screen",15,MUTED)
    f.text(36,107,"A   Held-out age prediction",16,bold=True)
    f.text(399,107,"B   Published vs rerun predictions",16,bold=True)
    f.text(761,107,"C   Signed discrepancy by source",16,bold=True)
    scatter(f,110,pairs,"#08746A","Donor age (years)","Predicted age (years)")
    scatter(f,475,sup,COLORS["S4"],"Published clock age (years)","Rerun clock age (years)")
    caption=error_panel(f, groups)
    f.text(36,410,f"Test n = {len(pairs)}; rerun MAE = {mae(pairs):.3f} years.",13)
    f.text(36,429,f"Published n = {len(paper)}; MAE = {mae(paper):.3f} years.",13,MUTED)
    f.text(399,410,f"Supplementary Table 4: {len(sup)}/{len(bypanel['S4'])} rows matched.",13)
    f.text(399,429,"Dashed diagonal indicates identical ages.",13,MUTED)
    f.text(761,410,caption,13)
    f.text(761,429,"Source tables overlap; rows are not pooled across tables.",13,MUTED)
    out=args.out or args.work/"clock_reproduction.svg"
    f.save(out)
    print(out)


if __name__ == "__main__":
    main()

