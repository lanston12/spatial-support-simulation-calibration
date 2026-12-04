"""Draw the revised numerical panels directly from frozen tables.

The point values, grid categories, bounds and witness traces all come from the
released tables. No solver or plant integrator is used. Run with --data-root
pointing to the extracted numerical reproduction package.
"""
import argparse
import csv
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

ROOT=Path(__file__).resolve().parent.parent
BLUE,TEAL,ORANGE,GREY="#214f79","#178479","#b15d22","#596670"
COLORS=(TEAL,BLUE,ORANGE)
R4="Frozen_R4_2"
IV="R5_Information_Value"
TABLE="Final_Tables"
mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.titlesize":9,"axes.labelsize":8,
    "legend.fontsize":7,"axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#67757e",
    "axes.titlelocation":"left","svg.fonttype":"none","svg.hashsalt":"finite-support-R5",
    "pdf.fonttype":42,"figure.dpi":115,"savefig.facecolor":"white","lines.linewidth":1.5})

def table(data,folder,name):
    with (data/"Final_Results"/folder/(name+".csv")).open(encoding="utf-8-sig",newline="") as stream:
        return list(csv.DictReader(stream))

def col(rows,k):
    return np.array([float(r[k]) for r in rows])

def panel(a,title,x,y=""):
    a.set_title(title,weight="semibold",pad=7)
    a.set(xlabel=x,ylabel=y)
    a.grid(axis="y",alpha=.17);a.set_axisbelow(True)

def phases(data):
    rows=table(data,R4,"phase_four_regions")
    hs=np.unique(col(rows,"H_m"));ds=np.unique(col(rows,"D_s"))
    def grid(k):
        return col(rows,k).reshape(len(hs),len(ds)).T
    fig,a=plt.subplots(figsize=(7.02,3.15),layout="constrained")
    cmap=ListedColormap(["#c7cbd0","#dce7f0","#e9c993","#a8cbbf"])
    a.pcolormesh(hs,ds,grid("category"),cmap=cmap,shading="nearest",vmin=-.5,vmax=3.5,rasterized=False)
    a.contour(hs,ds,grid("P_offline"),levels=[.9],colors=[BLUE],linewidths=1.45)
    a.contour(hs,ds,grid("P_late"),levels=[.9],colors=[GREY],linestyles=["--"],linewidths=1.45)
    a.axvline(26.4,color="white",lw=1.2)
    panel(a,"90% progress target","Support (m)","Outage duration (s)")
    legend=[Patch(color=c,label=l) for c,l in zip(cmap.colors,["Initial infeasibility","Target unreachable",
             "Known release attains target;\nlate braking misses","Late braking attains target"])]
    legend.extend([Line2D([],[],color=BLUE,label="Known-release boundary"),Line2D([],[],color=GREY,ls="--",label="Late-braking boundary")])
    a.legend(handles=legend,ncol=3,bbox_to_anchor=(.5,-.24),loc="upper center",frameon=False)
    return fig

def similarity(data):
    f,(a,b,c)=plt.subplots(1,3,figsize=(7.25,2.72),layout="constrained")
    rows=[r for r in table(data,R4,"dimensionless_similarity") if float(r["D_hat"])==.75 and r["viable"]=="1" and float(r["b_mps2"])==3]
    def speed(v):
        return sorted((r for r in rows if float(r["V_mps"])==v),key=lambda r:float(r["H_hat"]))
    ref=speed(12);a.plot(col(ref,"H_hat"),100*col(ref,"P_reference"),color=GREY,lw=1,label="Reference")
    for j,(v,marker) in enumerate([(8,"o"),(12,"s"),(16,"^")]):
        z=speed(v)[j::3];a.plot(col(z,"H_hat"),100*col(z,"P_scaled"),marker,color=COLORS[j],ms=4,fillstyle="none",label=f"{v} m/s")
    panel(a,"a   Similarity","Scaled support, bH/V²","Progress (%)");a.legend(fontsize=6)
    rows=table(data,R4,"dimensionless_inverse")
    for target,colour in zip([.8,.9,.95],COLORS):
        z=[r for r in rows if float(r["V_mps"])==12 and float(r["target"])==target]
        b.plot(col(z,"D_base_s")/4,col(z,"H_hat_scaled"),".-",color=colour,label=f"{100*target:g}%")
    panel(b,"b   Inverse support","Scaled duration, bD/V","Required bH/V²");b.legend()
    z=table(data,R4,"matched_twins_r4")
    for key,txt,colour in [("P_H30_7","30.7 m",BLUE),("P_H45","45 m",ORANGE)]:
        c.plot(col(z,"D_s"),100*col(z,key),"-o",ms=3,color=colour,label=txt)
    c.axhline(90,color=GREY,ls=":")
    panel(c,"c   Equal initial information\n     age (3 s)","Outage duration (s)","Progress (%)");c.legend()
    return f

def information(data):
    rows=table(data,IV,"R5_information_value_full")
    peaks=table(data,IV,"R5_information_value_peaks")
    f=plt.figure(figsize=(7.05,4.5),layout="constrained")
    gs=f.add_gridspec(2,2,height_ratios=[1.3,1]);a=f.add_subplot(gs[0,:])
    b=f.add_subplot(gs[1,0]);c=f.add_subplot(gs[1,1])
    for prior,colour,ls in zip(["early","equal","late"],COLORS,["--","-","-."]):
        z=[r for r in rows if r["prior_id"]==prior];x=col(z,"H");lo=100*col(z,"information_value_lower");hi=100*col(z,"information_value_upper")
        a.fill_between(x,lo,hi,color=colour,alpha=.35);a.plot(x,lo,color=colour,ls=ls,label=prior.capitalize(),lw=1.35)
        a.plot(x,hi,".",color=colour,ms=1.3);pk=next(r for r in peaks if r["prior_id"]==prior and r["largest_sample"]=="1")
        h=float(pk["H"]);p=100*float(pk["information_value_lower"]);a.plot(h,p,"o",ms=4,color=colour)
        sel=(x>=36)&(x<=44);b.plot(x[sel],lo[sel],".-",color=colour,lw=1,ms=2);b.text(h,p+.09,f"{h:.2f} m",ha="center",color=colour,size=7)
    for x,txt,align in [(26.4,"Minimum 26.4 m","left"),(120,"Sufficient 120 m","right")]:
        a.axvline(x,color=GREY,ls=":",lw=.8);a.text(x,.96,txt,ha=align,va="top",transform=a.get_xaxis_transform(),size=7)
    a.axvline(910/9,color=TEAL,ls=":",lw=.8)
    a.annotate("Compatible from\n101.11 m",xy=(910/9,.02),xytext=(94,1.30),ha="center",size=7,color=TEAL,arrowprops={"arrowstyle":"-","color":TEAL,"lw":.7})
    panel(a,"a   Value of advance knowledge of recovery time","Available support (m)","Information value (pp)")
    a.legend(ncol=3,loc="upper center",bbox_to_anchor=(.59,1.03));a.set(xlim=(24,131),ylim=(-.12,5.55))
    panel(b,"b   Sampled peak neighbourhood","Support (m)","Information value (pp)");b.set_ylim(2.65,5.15)
    ex=table(data,"Figure_Data","fig06_PI_examples")
    for d,ls,colour in zip([2,4,6,8],["-","--","-.",":"],[BLUE,TEAL,ORANGE,GREY]):
        z=[v for v in ex if float(v["D_s"])==d]
        c.plot(col(z,"time_s"),col(z,"example_PI_speed_mps"),ls=ls,color=colour,label=f"{d} s")
    panel(c,"c   Known-release witnesses","Unrecovered prefix (s)","Speed (m/s)");c.legend(ncol=2)
    return f

def matched(data):
    z=table(data,TABLE,"matched_brackets");f,(a,b)=plt.subplots(1,2,figsize=(7.06,3.0),layout="constrained")
    settings=list(dict.fromkeys(r["scenario"] for r in z));labels=["Straight","Curve","Two vehicles","Async. A","Async. B","Sustained leader"]
    for j,(plant,marker,colour) in enumerate([("kinematic","o",TEAL),("nonlinear","s",BLUE)]):
        rows=[next(r for r in z if r["scenario"]==s and r["plant"]==plant) for s in settings]
        yy=np.arange(len(settings))+[-.12,.12][j]
        for y,r in zip(yy,rows):
            v,u=100*float(r["lower"]),100*float(r["upper"])
            a.plot([v,u],[y,y],color=colour,lw=2);a.plot(v,y,"o",color=colour,ms=3);a.plot(u,y,"|",color=colour,ms=6)
        b.scatter(col(rows,"gap_pp"),yy,marker=marker,s=18,color=colour)
    for ax in (a,b):
        ax.set_yticks(range(len(settings)),labels);ax.invert_yaxis()
    panel(a,"a   Matched progress intervals","Body progress (%)")
    a.legend(handles=[Line2D([],[],color=TEAL,label="Kinematic"),Line2D([],[],color=BLUE,label="Nonlinear")],loc="lower right")
    b.set_xscale("log");panel(b,"b   Residual width","Gap (pp, log scale)")
    return f

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root",type=Path,default=ROOT);p.add_argument("--output",type=Path,default=ROOT/"figures")
    args=p.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    for stem,draw in [("fig06_target_regions",phases),("fig07_similarity",similarity),("fig09_information_value",information),("fig10_matched_witnesses",matched)]:
        f=draw(args.data_root)
        for ext,meta in [("pdf",{"CreationDate":None,"ModDate":None}),("svg",{"Date":None}),("png",{"Software":"Matplotlib"})]:
            f.savefig(args.output/(stem+"."+ext),bbox_inches="tight",pad_inches=.08,dpi=600,metadata=meta)
        plt.close(f)
