"""Reproduce the four explanatory diagrams from labelled geometry, without simulation inputs."""
import argparse
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch, FancyArrowPatch, Rectangle
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
NAVY, TEAL, ORANGE, INK, GREY = "#214f79", "#157b74", "#ad5e30", "#263746", "#637480"
BLUE_PALE, TEAL_PALE, ORANGE_PALE, RULE = "#e7eef4", "#e6f2ee", "#f6eadf", "#b5c2ca"
mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":8.2,"text.color":INK,
                     "mathtext.fontset":"dejavusans","pdf.fonttype":42,"svg.fonttype":"none",
                     "svg.hashsalt":"smpt-illustrated-v1","savefig.facecolor":"white"})

def panel(fig, rect, extent=(0,10,0,4)):
    a=fig.add_axes(rect)
    a.set(xlim=extent[:2],ylim=extent[2:])
    a.axis("off")
    return a

def line(a,x,y,xx,yy,colour=GREY,lw=1,**kw):
    a.plot([x,xx],[y,yy],color=colour,lw=lw,solid_capstyle="butt",**kw)

def arrow(a,p,q,colour=GREY,style="-|>",size=7):
    a.add_patch(FancyArrowPatch(p,q,arrowstyle=style,mutation_scale=size,color=colour,
                                shrinkA=0,shrinkB=0,lw=1))

def label(a,x,y,s,**kw):
    opts={"ha":"center","va":"center","fontsize":8.1}
    opts.update(kw)
    a.text(x,y,s,**opts)

def heading(a,text):
    a.text(0,1.015,text,transform=a.transAxes,ha="left",va="bottom",fontsize=9.3,weight="semibold")

def rect(a,x,y,w,h,fill,edge=RULE):
    a.add_patch(Rectangle((x,y),w,h,fc=fill,ec=edge,lw=.8))

def dim(a,x1,x2,y,text):
    for x in (x1,x2):line(a,x,y-.08,x,y+.08,lw=.8)
    arrow(a,(x1+.02,y),(x2-.02,y),style="<->",size=6)
    label(a,(x1+x2)/2,y+.19,text)

def box(a,x,y,w,h,text,fill):
    a.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.025,rounding_size=.07",
                               fc=fill,ec=RULE,lw=1))
    label(a,x+w/2,y+h/2,text,fontsize=8.1,linespacing=1.17)

def framework():
    f=plt.figure(figsize=(7.15,2.65));a=panel(f,(.015,.025,.97,.95),(0,12,0,5.2))
    box(a,.08,3.22,1.78,1,"Spatial outage\nFixed support "+r"$H$",BLUE_PALE)
    box(a,2.26,3.22,2.12,1,"Reachable endpoints\nStopping reserve",BLUE_PALE)
    arrow(a,(1.88,3.72),(2.23,3.72))
    ys=[4.25,2.99,1.73]
    for y,t,fill in zip(ys,[r"Known release: $J_{\rm PI}^{*}$",r"Observed release: $J_{\rm NA}^{*}$",
                             r"Evaluated policy: $J_\pi$"],[TEAL_PALE,TEAL_PALE,ORANGE_PALE]):
        box(a,5.02,y-.4,2.74,.8,t,fill)
    arrow(a,(4.4,3.8),(4.99,4.25));arrow(a,(4.4,3.64),(4.99,2.99))
    box(a,8.53,1.32,3.30,3.38,"",BLUE_PALE)
    label(a,10.18,4.32,"Service-loss decomposition",fontsize=8.0,weight="semibold")
    for ix,txt in enumerate([r"Constraint    $1-J_{\rm PI}^{*}$",r"Information    $J_{\rm PI}^{*}-J_{\rm NA}^{*}$",r"Policy    $J_{\rm NA}^{*}-J_\pi$"]):
        label(a,10.18,3.57-.80*ix,txt,fontsize=8.2)
    for y in ys:arrow(a,(7.80,y),(8.50,y))
    box(a,.30,.19,3.16,.78,"Matched vehicle simulations",TEAL_PALE)
    box(a,4.13,.19,3.68,.78,"Witness and coupled upper bound",BLUE_PALE)
    arrow(a,(3.50,.58),(4.10,.58));arrow(a,(2.60,3.19),(1.95,1))
    return f

def support_timing():
    f=plt.figure(figsize=(7.15,3.34))
    a=panel(f,(.045,.58,.915,.33),(0,10,0,3.05));heading(a,"(a)  Fixed support in the progress coordinate")
    edges=[.18,4.22,7.24,9.82]
    for x,w,fc in zip(edges,np.diff(edges),[BLUE_PALE,ORANGE_PALE,TEAL_PALE]):rect(a,x,1.10,w,.75,fc)
    for l,r,txt in zip(edges,edges[1:],[r"Travelled  $q(t)$",r"Stopping distance  $v(t)^2/(2b)$",r"Reserve  $r(t)$"]):
        label(a,(l+r)/2,1.47,txt)
    dim(a,edges[0],edges[-1],2.37,r"Fixed support  $H$")
    for x,t,ha in zip(edges,["Outage origin","Current position","Position after braking","Support endpoint"],["left","center","center","right"]):
        line(a,x,1.09,x,.82,lw=.8);label(a,x,.51,t,ha=ha,fontsize=7.6)
    b=panel(f,(.045,.07,.915,.33),(0,10,0,3.05));heading(b,"(b)  Task clock")
    edges=[.18,2.72,4.22,7.25,9.82]
    for x1,x2,fc,txt in zip(edges,edges[1:],[BLUE_PALE,ORANGE_PALE,TEAL_PALE,BLUE_PALE],
                             ["Fixed prefix","Response\ndelay","Controllable outage","Recovery"]):
        rect(b,x1,1.17,x2-x1,.83,fc);label(b,(x1+x2)/2,1.585,txt,fontsize=8)
    for x,t in zip(edges,[r"$0$",r"$t_0$",r"$t_0+\tau$",r"$t_0+D$",r"$T$"]):
        line(b,x,1.17,x,.89,lw=.8);label(b,x,.62,t,fontsize=9)
    return f

def history_tree():
    f=plt.figure(figsize=(7.15,2.75))
    a=panel(f,(.045,.16,.424,.70),(-.35,9.65,-.75,4.45))
    b=panel(f,(.55,.16,.425,.70),(-.45,9.65,-.85,4.45))
    heading(a,"(a)  Recovery time known at onset");heading(b,"(b)  Recovery observed as it occurs")
    times=[2,4,6,8];lanes=[3.60,2.56,1.52,.48]
    for d,y in zip(times,lanes):
        line(a,0,y,d,y,NAVY,2.1);arrow(a,(d,y),(9.35,y),TEAL,size=7)
        a.plot(d,y,"o",ms=4.1,color=TEAL)
        label(a,.13,y+.27,rf"$D={d}$ s",ha="left",fontsize=7.4)
    for x in [0]+times:label(a,x,-.22,str(x),fontsize=7.4)
    label(a,4.45,-.69,"Time since outage onset (s)",fontsize=7.7)
    trunk=.22
    line(b,0,trunk,8,trunk,NAVY,2.4)
    for j,(d,y) in enumerate(zip(times,lanes)):
        line(b,d,trunk,d,y,TEAL,1.15);arrow(b,(d,y),(9.5,y),TEAL,size=6.5)
        b.plot(d,trunk,"o",ms=4.7,color=NAVY)
        label(b,d-.10,trunk-.40,rf"$(x_{j+1},w_{j+1})$",fontsize=6.6)
        label(b,d+.13,y+.22,f"{d} s",ha="left",fontsize=7.0)
    label(b,.02,trunk+.38,"Shared",ha="left",color=NAVY,fontsize=7.3)
    f.text(.50,.050,"Blue: before observed release       Teal: continuation after observed release",
           ha="center",va="center",fontsize=7.5,color=GREY)
    return f

def progress_physics():
    f=plt.figure(figsize=(7.15,4.0))
    a=panel(f,(.04,.634,.923,.27),(0,10,0,2.9));heading(a,"(a)  Terminal separation on a straight road")
    line(a,.45,.32,9.63,.32,RULE,.7)
    for cx,w,fc,name,length in [(2.8,2.36,TEAL_PALE,"Follower",r"$\ell_f$"),(7.25,2.64,BLUE_PALE,"Leader",r"$\ell_l$")]:
        rect(a,cx-w/2,.98,w,.68,fc);label(a,cx,1.33,name);dim(a,cx-w/2,cx+w/2,1.99,length)
        line(a,cx,.95,cx,.30,GREY,.7,ls=":")
    arrow(a,(2.8,.50),(7.25,.50),style="<->",size=8)
    label(a,5.0,.79,r"$g(T)=X_l(T)-X_f(T)\ \geq\ (\ell_l+\ell_f)/2$",fontsize=8.2)
    arrow(a,(8.76,1.3),(9.48,1.3),GREY);label(a,9.1,1.63,r"$X$")
    b=panel(f,(.04,.095,.435,.425),(0,10,0,5.0));heading(b,"(b)  Path and vehicle coordinates")
    t=np.linspace(0,1,100);x=1.0+7.75*t
    center=1.14+2.62*(3*t**2-2*t**3)
    b.fill_between(x,center-.37,center+.37,color="#eef2f4")
    b.plot(x,center,color=NAVY,lw=1.9)
    xf=1.0+7.05*t;actual=1.14+2.48*(3*t**2-2*t**3)+.57*np.sin(np.pi*t)**2
    b.plot(xf,actual,color=TEAL,ls="--",lw=1.6)
    b.plot([xf[0],xf[-1]],[actual[0],actual[-1]],"o",ms=3.5,color=TEAL)
    for xx,yy in [(xf[0],actual[0]),(xf[-1],actual[-1])]:line(b,xx,.58,xx,yy,GREY,.7,ls=":")
    arrow(b,(xf[0],.57),(xf[-1],.57),style="<->",size=6)
    label(b,(xf[0]+xf[-1])/2,.22,r"World longitudinal displacement  $\Delta X$",fontsize=7)
    label(b,3.65,4.65,"Free-tracking trajectory",ha="left",color=TEAL,fontsize=7.3)
    arrow(b,(4.72,4.41),(4.86,3.02),TEAL,size=6)
    label(b,8.8,2.43,r"Reference arc $s$",color=NAVY,ha="right",fontsize=7.1)
    arrow(b,(7.88,2.62),(7.63,3.58),NAVY,size=6)
    c=panel(f,(.54,.077,.418,.45),(-1.6,1.52,-1.17,1.46))
    heading(c,"(c)  Exact-path friction limit");c.set_aspect("equal",adjustable="box")
    c.add_patch(Circle((0,0),1,facecolor=BLUE_PALE,edgecolor=NAVY,linewidth=1.05))
    arrow(c,(-1.32,0),(1.34,0),GREY);arrow(c,(0,-1.1),(0,1.28),GREY)
    label(c,1.42,.01,r"$u$",fontsize=9);label(c,.16,1.32,r"$\kappa v^2$",ha="left",fontsize=8.4)
    yy=.56;xx=-np.sqrt(1-yy**2)
    line(c,xx,yy,0,yy,ORANGE,1,ls="--");line(c,xx,0,xx,yy,ORANGE,.8,ls=":")
    arrow(c,(0,0),(xx,yy),TEAL,size=7);c.plot(xx,yy,"o",ms=3.6,color=TEAL)
    label(c,-.29,.32,r"$\mu g$",color=TEAL,fontsize=7.8)
    label(c,-1.06,-.20,"Braking",ha="center",fontsize=7.1)
    f.text(.253,.045,r"Body-forward travel  $Q_i(t)=\int_0^t v_{x,i}(s)\,ds$",ha="center",fontsize=7.7,color=TEAL)
    f.text(.75,.045,r"$u^2+(\kappa v^2)^2\leq(\mu g)^2$",ha="center",fontsize=8.3,color=NAVY)
    return f

FIGURES={"fig01_framework":framework,"fig02_support_timing":support_timing,
         "fig04_information_histories":history_tree,"fig05_progress_constraints":progress_physics}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,default=ROOT/"figures")
    output=p.parse_args().output;output.mkdir(parents=True,exist_ok=True)
    for name,draw in FIGURES.items():
        f=draw()
        for ext,meta in [("pdf",{"CreationDate":None,"ModDate":None}),("svg",{"Date":None}),("png",{"Software":"Matplotlib"})]:
            f.savefig(output/(name+"."+ext),dpi=600,metadata=meta)
        plt.close(f)

if __name__=="__main__":
    main()
