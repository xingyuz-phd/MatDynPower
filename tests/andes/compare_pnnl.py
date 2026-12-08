"""Read only visible PSS/E ink from the pinned PNNL plots. Times and MW map to axis ticks."""
from pathlib import Path
from urllib.request import urlopen
import base64
import csv
import hashlib
import io
import itertools

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

root = Path("results")
root.mkdir(exist_ok=True)
upstream = "https://raw.githubusercontent.com/pnnltestsystem/Enhanced-IEEE-39-Bus-System-with-Inverter-based-Resources-on-Multi-Time-Scale-Platforms/f187cc4980bff013f2582a2c1caaa4ab1bec6abc/Enhanced%20IEEE%2039-Bus%20System/"
# Pixel coordinates of labeled grid/tick centers. Each panel is the top-left P30 panel.
specs = {
 "fault": ("BusFault/ActivePower_Busfault.png","77a4b8e19ddc97a6e3fd48cb4d8f446691a91056",
           [115,205,295,385],[5,10,15,20],[22,66,108],[500,0,-500],(4,107),[(5.25,7),(5.25,10),(5.25,19.8)]),
 "trip": ("GenTrip/ActivePower_gentrip.png","1bfb1f45132a9461fad6ccfb424f3a0e51a61048",
          [88,147,207,266,325,385],[5,10,15,20,25,30],[9,34,58,82],[350,300,250,200],(8,81),[(5.25,10),(5.25,15),(5.25,29.8),(15,29.8)])
}
names = {"00":"Original","04":"Water only","32":"Fleet torque only","36":"Water + fleet torque",
         "59":"ANDES except water","63":"ANDES-aligned","andes":"Native ANDES"}
def read_curves(event):
    curves = {}
    for k in names:
        p = root / ("andes/"+event+".csv" if k=="andes" else "variants/"+event+"-"+k+".csv")
        z = np.genfromtxt(p,names=True,delimiter=",")
        assert z["time"][-1] >= 29.99 and abs(z["P30"][0]-250)<.01
        curves[k] = (z["time"],z["P30"])
    return curves
def digitize(img, xtick, xtime, ytick, ymw, clip, threshold):
    sx,bx = np.polyfit(xtick,xtime,1)
    sy,by = np.polyfit(ytick,ymw,1)
    r,g,b = img.astype(float).transpose(2,0,1)[:3]
    mask=(b-r>threshold)&(g-r>threshold/2)&(b-g>threshold*.30)
    records=[]
    xstart = int(round((3.-bx)/sx))
    for x in range(xstart,xtick[-1]):
        yy = np.flatnonzero(mask[clip[0]:clip[1]+1,x])+clip[0]
        if len(yy):
            records.append((x,sx*x+bx,sy*np.median(yy)+by,sy*yy.max()+by,sy*yy.min()+by))
    return np.array(records),sx,sy

def rmse(y): return np.sqrt(np.mean(y**2))

def run():
    fields=["event","ink_threshold","start","end","n_columns","model","rmse_mw","mae_mw"]
    report=[]
    fig,axes=plt.subplots(2,2,figsize=(11,6.6),constrained_layout=True)
    for i,(event,(filename,sha,xtick,xtime,ytick,ymw,clip,windows)) in enumerate(specs.items()):
        data=urlopen(upstream+filename).read()
        assert hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()==sha
        img=np.asarray(Image.open(io.BytesIO(data)).convert("RGB"))
        curves=read_curves(event)
        for threshold in (10,20,40,60):
            p,sx,sy=digitize(img,xtick,xtime,ytick,ymw,clip,threshold)
            if threshold==20:
                np.savetxt(root/(event+"-pnnl-visible.csv"),p,delimiter=",",fmt="%.8g",
                    header="image_column,time_s,center_MW,low_visible_MW,high_visible_MW",comments="")
                pre=p[(p[:,1]>3)&(p[:,1]<4.85)]
                if len(pre):
                    assert abs(np.median(pre[:,2])-250)<2*abs(sy)
                print("AXIS",event,"s/column",sx,"MW/row",abs(sy),"prefault_visible",len(pre))
            for left,right in windows:
                z=p[(p[:,1]>=left)&(p[:,1]<=right)]
                if len(z)<3:
                    print("SPARSE",event,threshold,left,right,len(z))
                    continue
                y=z[:,2]; t=z[:,1]
                err={k:np.interp(t,*curve)-y for k,curve in curves.items()}
                for k,e in err.items():
                    report.append(dict(zip(fields,(event,threshold,left,right,len(t),k,rmse(e),np.mean(abs(e))))))
                if threshold!=20: continue
                print(f"SCORE {event} {left}-{right} n={len(t)} RMSE_MW "+" ".join(f"{k}:{rmse(e):.3f}" for k,e in err.items()))
                # Shared registration error of up to one pixel in either axis.
                diffs=[]; water=[]; counts=[]; exact=[]
                for dx,dy in itertools.product(np.linspace(-1,1,9),repeat=2):
                    vals={k:rmse(np.interp(t+dx*sx,*c)-(y+dy*sy)) for k,c in curves.items()}
                    diffs.append(vals["63"]-vals["00"])
                    water.append(vals["04"]-vals["00"])
                    counts.append(vals["63"]-vals["59"])
                    exact.append(vals["andes"]-vals["00"])
                print(f"CAL {event} {left}-{right} range_RMSE_advantage_for_original_over_aligned={min(diffs):.3f},{max(diffs):.3f}"
                      f" water_only_minus_original={min(water):.3f},{max(water):.3f} full_minus_except_water={min(counts):.3f},{max(counts):.3f}"
                      f" native_minus_original={min(exact):.3f},{max(exact):.3f}")
            if threshold==20:
                for ax, (left,right) in zip(axes[i],[(4.8,8 if event=="fault" else 12),(5.25,19.8 if event=="fault" else 29.8)]):
                    for k,color,ls in [("00","#005a8f","-"),("63","#ba5827","--")]:
                        t,y=curves[k]; ok=(t>=left-.01)&(t<=right+.01)
                        ax.plot(t[ok],y[ok],ls,color=color,lw=1.35,label=names[k])
                    z=p[(p[:,1]>=left)&(p[:,1]<=right)]
                    ax.scatter(z[:,1],z[:,2],s=11,facecolors="none",edgecolors="k",linewidths=.75,label="PNNL PSS/E, visible pixels")
                    ax.set(xlim=(left,right),xlabel="Time (s)",ylabel="Bus 30 active power (MW)",
                           title="Bus 16 fault" if event=="fault" else "Bus 32 generator trip")
                    ax.grid(alpha=.2)
    axes[0,0].legend(fontsize=8,frameon=False)
    fig.savefig(root/"pnnl-comparison.png",dpi=150)
    plt.close(fig)
    with (root/"pnnl-scores.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(report)
    for event in specs:
        target=10 if event=="fault" else 15
        for thr in (10,20,40,60):
            a={r["model"]:r for r in report if r["event"]==event and r["ink_threshold"]==thr and r["start"]==5.25 and r["end"]==target}
            if a: print("INK",event,thr,a["00"]["n_columns"],round(a["00"]["rmse_mw"],3),round(a["63"]["rmse_mw"],3))
if __name__=="__main__": run()
