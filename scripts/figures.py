"""Reproduce the simulation figures from the released results."""
from study import grid as study_grid, scored, BENCH
from statistics import mean
import argparse
import math
from collections import Counter,defaultdict
from fractions import Fraction
from pathlib import Path
from statistics import quantiles

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.ticker import PercentFormatter,NullLocator

LEVELS = {"0.25":"High","0.5":"Medium","1.0":"Low","2.0":"Very low"}
SIZES = [50,100,200]
STYLE = {
 "guide": ("Guide tree","#242424",None,0),
 "ectoblob_bon": ("ECToBlob Bon","#D18B12","v",10),
 "ectoblob_bbc": ("ECToBlob BBC","#D45D29","P",8),
 "ectoblob_bon_no_star": ("ECToBlob Bon / no-star","#56A7CC","x",6),
 "ectoblob_bbc_no_star": ("ECToBlob BBC / no-star","#C66C9C","+",6),
 "tob_3f1a": ("TOB-QMC-3F1A","#0072B2","*",8),
 "tob_default": ("TOB-QMC-default","#525B66","o",6.3),
 "dse_b1": ("TOB-QMC-2-DSE","#007F73","D",8.1),
 "t1_b1": ("TOB-QMC-2-T1","#7656AD","s",4.5)}
METHODS = list(STYLE)
EC = METHODS[1:5]
NEW = METHODS[-2:]
SHORT = dict(tob_3f1a="3F1A",tob_default="default",dse_b1="DSE",t1_b1="T1")
METRICS = ["F1","FNR","FPR"]
MB = 2**20 / 1_000_000
STATUS=dict(facecolor="white",edgecolor="#BCBDB7",hatch="///",linewidth=.95)
MEAN=dict(marker="^", markerfacecolor="#101820",markeredgecolor="white",markeredgewidth=.65,markersize=6.3,linestyle="none",zorder=6)
mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"axes.labelsize":12,
 "xtick.labelsize":11,"ytick.labelsize":11,"text.color":"#203344","axes.labelcolor":"#425466",
 "xtick.color":"#526475","ytick.color":"#526475","axes.edgecolor":"#BEC8D1",
 "pdf.fonttype":42,"ps.fonttype":42,"hatch.linewidth":.65,"pdf.compression":9})

def box_stats(xs):
    q1,med,q3=quantiles(xs,n=4,method="inclusive")
    delta=(q3-q1)*Fraction(3,2)
    inside=[v for v in xs if q1-delta<=v<=q3+delta]
    return dict(mean=float(sum(xs)/len(xs)),med=float(med),q1=float(q1),q3=float(q3),
                whislo=float(min(inside)),whishi=float(max(inside)),
                fliers=[float(v) for v in xs if v<q1-delta or v>q3+delta])

def box_style(m):
    color=STYLE[m][1]
    return dict(edgecolor=color,facecolor="#D8DCE0" if m=="guide" else mpl.colors.to_rgba(color,.72),
                linewidth=1.6 if m in NEW else 1.)

def line_style(m):
    _,color,marker,size=STYLE[m]
    dash={"t1_b1":(0,(3,2)),"ectoblob_bbc":(0,(3,2)),"ectoblob_bbc_no_star":(0,(2,2))}
    return dict(color=color,marker=marker,markersize=size,markeredgewidth=1.3,
        markerfacecolor=color if m in NEW else "none",linestyle=dash.get(m,"-"),
        linewidth=2.45 if m=="dse_b1" else 1.65,zorder=5 if m=="t1_b1" else 4 if m in NEW else 3)

def bottom_legend(fig,performance):
    methods=[]
    for m in METHODS:
        name=STYLE[m][0]
        if performance and m!="guide":h=Line2D([],[],label=name,**line_style(m))
        else:h=Patch(label=name,**box_style(m))
        methods.append(h)
    handles=[h for col in range(3) for h in methods[col::3]]
    key=[Line2D([],[],label="Mean",**MEAN),Line2D([],[],label="Median",color="#172B3A",lw=1.35),
         Line2D([],[],label="Outlier",marker="o",markersize=3.6,linestyle="none",markerfacecolor="white",
                markeredgecolor="#395366",markeredgewidth=1.),Patch(label="Not run",**STATUS)]
    height=fig.get_figheight()*72
    legend=fig.legend(handles=handles,loc="lower center",bbox_to_anchor=(.5,34/height),
                      ncol=3,frameon=False,fontsize=11,handlelength=1.75,columnspacing=3,
                      handletextpad=.65,labelspacing=.52,borderaxespad=0)
    fig.legend(handles=key,loc="lower center",bbox_to_anchor=(.5,4/height),
               ncol=4,frameon=False,fontsize=10.6,handlelength=1.65,columnspacing=2.8,
               handletextpad=.58,borderaxespad=0)
    fig.add_artist(Line2D([.095,.905],[30/height]*2,transform=fig.transFigure,
                          color="#D8E0E6",lw=.68))
    for t in legend.get_texts():
        if t.get_text() in [STYLE[m][0] for m in NEW]:t.set_weight("bold")
    return legend

def format_measure(v,index):
    if index:return f"{v:.0f} MB" if v<1000 else f"{v/1000:.2f} GB"
    return (f"{v:.2f}" if v<1 else f"{v:.1f}")+" s"
def grid(ax):
    ax.spines[["top","right"]].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="y",color="#E6EBEF",linewidth=.74)
    ax.tick_params(axis="y",pad=4)

def plot_boxes(fig,rect,level,metric,stats,sizes):
    # Keep genuinely empty ranges out of the central plotting area without losing extreme cases.
    # Zero F1 and FNR=1 refer to trees without inferred nontrivial splits.
    f1=metric=="F1"
    low,high,step={"F1":(.50,1,.1),"FNR":(0,.45,.05),"FPR":(0,.60,.10)}[metric]
    ext=0. if f1 else 1.
    data={(n,m):s for (l,n,m,k),s in stats.items() if l==level and k==metric}
    if level=="":
        limits=[v for s in data.values() for v in [s["whislo"],s["whishi"]]+s["fliers"]]
        low=max(0,math.floor(min(limits)*20)/20)
        high=min(1,math.ceil(max(limits)*20)/20)
        step=.05 if high-low<=.45 else .1
    broken=any(ext in s["fliers"] for s in data.values()) and metric!="FPR"
    left,bottom,w,h=rect
    band=None
    if broken:
        bh=.215/fig.get_figheight();sep=.131/fig.get_figheight()
        band=fig.add_axes([left,bottom if f1 else bottom+h-bh,w,bh])
        grid(band)
        band.set_ylim(ext-.027,ext+.027)
        band.set_yticks([ext]);band.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
        rect=[left,bottom+bh+sep if f1 else bottom,w,h-bh-sep]
    ax=fig.add_axes(rect)
    grid(ax)
    ax.set_ylim(low-.012,high+.012)
    ax.set_yticks(np.arange(low,high+step/2,step))
    ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    ticks=band if f1 and broken else ax
    if broken:
        upper,lower=(ax,band) if f1 else (band,ax)
        upper.spines["bottom"].set_visible(False)
        upper.set_xticks([])
        for a,y in ((upper,0),(lower,1)):
            a.plot([0],[y],transform=a.transAxes,clip_on=False,linestyle="none",marker=[(-1,-.48),(1,.48)],
                   markersize=8,markeredgewidth=1.15,color="#617589",zorder=7)
    for a in ([ax,band] if broken else [ax]):
        a.set_xlim(-.52,len(sizes)-.48)
    ticks.set_xticks(range(len(sizes)),sizes)
    ax.set_ylabel("F1 score (%)" if f1 else metric+" (%)",labelpad=8)
    for i,n in enumerate(sizes):
        for j,m in enumerate(METHODS):
            x=i+(j-4)*.088
            width=.071
            if (n,m) not in data:
                assert n>100 and m in EC
                for a in ([ax,band] if broken else [ax]):
                    a.add_patch(Rectangle((x-width/2,0),width,1,transform=a.get_xaxis_transform(),
                                          zorder=1,**STATUS))
                continue
            s=data[n,m]
            assert low<=s["whislo"]<=s["whishi"]<=high and low<=s["mean"]<=high
            color=STYLE[m][1]
            line=dict(color=color,linewidth=1.)
            parts=ax.bxp([s],positions=[x],widths=width,manage_ticks=False,patch_artist=True,
                         showfliers=False,showmeans=True,meanprops=MEAN,boxprops=box_style(m),
                         medianprops=dict(color="#172B3A",linewidth=1.23),capprops=line,whiskerprops=line)
            assert parts["means"][0].get_ydata()[0]==s["mean"]
            for y,k in Counter(s["fliers"]).items():
                target=ax if low-1e-8<=y<=high+1e-8 else band
                assert target is ax or (broken and y==ext)
                xx=x+np.linspace(-.016,.016,k) if k>1 else [x]
                target.plot(xx,[y]*k,"o",ms=3.15 if target is band else 2.8,mfc="none",
                            mec=color,mew=.85,alpha=.92,zorder=4)
    return ax,ticks

def label_endpoints(ax,series,index):
    ends=sorted((series[200,m][index],m) for m in SHORT)
    y0,y1=np.log(ax.get_ylim())
    height=ax.get_position().height*ax.figure.get_figheight()*72
    gap=16/height
    # Isotonic placement moves the labels only. Leaders point to measured values.
    blocks=[]
    for i,(v,m) in enumerate(ends):
        blocks.append([(math.log(v)-y0)/(y1-y0)-i*gap])
        while len(blocks)>1 and np.mean(blocks[-2])>np.mean(blocks[-1]):
            blocks[-2:]=[blocks[-2]+blocks[-1]]
    levels=np.clip([np.mean(b) for b in blocks for _ in b],.04,.96-gap*(len(ends)-1))+gap*np.arange(len(ends))
    for (v,m),y in zip(ends,levels):
        c=STYLE[m][1]
        ax.annotate("",xy=(200,v),xytext=(1.058,y),textcoords="axes fraction",
                    arrowprops=dict(arrowstyle="-",color=c,lw=.88,alpha=.86,shrinkA=0,shrinkB=5))
        ax.text(1.069,y,SHORT[m],transform=ax.transAxes,ha="left",va="center",color=c,fontsize=10.7,weight="bold")
        ax.text(1.341,y,format_measure(v,index),transform=ax.transAxes,va="center",ha="right",fontsize=10.7,color="#182B3D")
    vals=[series[100,m][index] for m in EC]
    denom,unit=(1000,"GB") if index else (3600,"h")
    txt=f"ECToBlob  {min(vals)/denom:.2f}–{max(vals)/denom:.2f} {unit}"
    ax.annotate(txt,xy=(100,math.sqrt(min(vals)*max(vals))),xytext=(13,0),textcoords="offset points",
                ha="left",va="center",fontsize=10.5,color="#394E60",
                bbox=dict(facecolor="white",edgecolor="none",pad=1.2))

def panel(fig,y,h,ds,sizes,data,metric):
    ax=fig.add_axes([.124,y,.636,h])
    grid(ax)
    ax.set_xlim(40,203)
    ax.set_xticks(sizes)
    ax.set_yscale('log')
    if metric:
        pos=[50,100,200,500,1000,2000,5000,10000,20000]
        labels=['50 MB','100 MB','200 MB','500 MB','1 GB','2 GB','5 GB','10 GB','20 GB']
        refs=['1 GB']
        limits=(42,27000)
        title='Mean peak RSS'
    else:
        pos=[.1,.3,1,3,10,60,600,3600,21600]
        labels=['0.1 s','0.3 s','1 s','3 s','10 s','1 min','10 min','1 h','6 h']
        refs=['1 min','1 h']
        limits=(.078,34000)
        title='Mean runtime'
    ax.set_ylim(*limits)
    ax.set_yticks(pos,labels)
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_ylabel(title+' (log scale)',fontsize=12)
    ax.yaxis.set_label_coords(.048504 if ds=='CAMUS' else .030,y+h/2,transform=fig.transFigure)
    for tick,label in zip(ax.yaxis.get_major_ticks(),labels):
        if label in refs:
            tick.gridline.set(color="#A2B2C1",linestyle=(0,(3,3)),linewidth=.8)
            tick.label1.set_color("#203344")
    points=set()
    for m in METHODS[1:]:
        xs=sizes[:2] if m in EC else sizes
        ys=[data[x,m][metric] for x in xs]
        assert all(limits[0]<v<limits[1] for v in ys)
        style=line_style(m)
        if m=='tob_3f1a':style['zorder']=4.5
        if m=='tob_default':style['zorder']=4.2
        line,=ax.plot(xs,ys,**style)
        for x,value in zip(line.get_xdata(),line.get_ydata()):
            points.add((x,m))
    assert points==set(data)
    label_endpoints(ax,data,metric)
    return ax


def render(out,ds,level,metric,stats,perf):
    is_perf=metric=="F1"
    iscam=ds=="camus"
    sizes=[50,100,150,200] if iscam else SIZES
    name=("camus-" if iscam else "level2-")+("performance" if is_perf else metric.lower())
    if not iscam:name+="-ils-"+level.replace(".","p")
    fig=plt.figure(figsize=(10.4,10.4 if is_perf else 5.95))
    rect=[.124,.735,.856,.247] if is_perf else [.101,.314,.881,.656]
    top,ticks=plot_boxes(fig,rect,level,metric,stats,sizes)
    if is_perf:
        height=.226 if iscam else .211
        for idx,y in enumerate([.476 if iscam else .461,.192]):
            ticks=panel(fig,y,height,"CAMUS" if iscam else "Level2",sizes,perf,idx)
        top.yaxis.set_label_coords(.0485 if iscam else .030,.8585,transform=fig.transFigure)
    ticks.set_xlabel("Number of taxa" if iscam else "Nominal number of taxa",labelpad=8)
    bottom_legend(fig,is_perf)
    fig.canvas.draw()
    box=ticks.xaxis.label.get_window_extent(fig.canvas.get_renderer())
    if not iscam:
        fig.text(.976,(box.y1+box.y0)/(2*fig.bbox.height),f"{LEVELS[level]} ILS  ({level}×)",
                 color="#405468",ha="right",va="center",fontsize=11,weight="medium")
    fig.savefig(out/(name+".pdf"),metadata={"Title":name,"CreationDate":None})
    plt.close(fig)

def simulations(out):
    for ds in BENCH:
        measures=defaultdict(list)
        scores=defaultdict(list)
        for r in study_grid(ds)[2]:
            measures[r["ils"],int(r["size"]),r["method"]].append(r)
        for r in scored(ds):
            if r["rule"]=="early" or r["method"]=="dse_a":continue
            for metric in METRICS:
                if r[metric] is not None:
                    scores[r["ils"],int(r["size"]),r["method"],metric].append(r[metric])
        stats={k:box_stats(z) for k,z in scores.items()}
        for level in ([""] if ds=="camus" else LEVELS):
            perf={(n,m):(mean(float(i["seconds"]) for i in rows),mean(float(i["peak_rss_MiB"]) for i in rows)*MB)
                  for (l,n,m),rows in measures.items() if l==level}
            for metric in METRICS:render(out,ds,level,metric,stats,perf)

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=Path("derived/figures"))
    out=cli.parse_args().out.resolve()
    out.mkdir(parents=True,exist_ok=True)
    simulations(out)
    print("Wrote figures to",out)
