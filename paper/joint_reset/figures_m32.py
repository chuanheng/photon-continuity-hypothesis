"""Rebuild manuscript figures in English, from live model outputs."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.backends.backend_pdf import PdfPages
import angles_m24 as angles
import proof_m31 as phase

INK, TEAL, BLUE, RUST, GRAY = '#152e45','#00786a','#335dad','#b6421b','#496174'
plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','text.color':INK,
    'axes.labelcolor':INK,'xtick.color':GRAY,'ytick.color':GRAY,'axes.edgecolor':'#a5bac8',
    'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,
    'svg.fonttype':'none','svg.hashsalt':'pch32','pdf.fonttype':42,'lines.linewidth':2.3})


def page(i, title, note):
    fig=plt.figure(figsize=(9.3,5.25))
    fig.text(.055,.923,f'FIG. {i}    /    OPTICAL RESET',color=TEAL,weight='bold',size=10)
    fig.text(.947,.923,'PROPOSED DESIGN' if i==1 else 'MODEL CALCULATION',
             ha='right',color=GRAY,size=9)
    fig.text(.055,.828,title,size=17.8,weight='bold')
    fig.text(.055,.047,note,color=GRAY,size=9.4)
    return fig


def axes(fig,rect=(.125,.225,.815,.50)):
    ax=fig.add_axes(rect)
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#dae4e8',lw=.8)
    return ax


def design():
    fig=page(1,'Random routing after the reset',
        'A fresh routing bit must remain hidden during preparation. Record every start, including losses and failed resets.')
    ax=fig.add_axes([.04,.13,.92,.62])
    ax.set(xlim=(0,10),ylim=(0,4))
    ax.axis('off')
    def box(x,y,w,title,sub,color=INK):
        ax.add_patch(FancyBboxPatch((x,y),w,.88,boxstyle='round,pad=0.025,rounding_size=.08',
                     ec=color,fc='#f5f9fb' if color==INK else '#f0f8f6',lw=1.2))
        ax.text(x+w/2,y+.56,title,ha='center',weight='bold',color=color,size=10)
        ax.text(x+w/2,y+.23,sub,ha='center',size=9)
    def arrow(a,b):
        ax.annotate('',xy=b,xytext=a,arrowprops={'arrowstyle':'-|>','color':GRAY,'lw':1.4})
    for x,t,s in [(.18,'Write','History 0 or 1'),(2.68,'Absorb & reset','Material + device'),
                  (5.18,'Fresh probe','Log angle and sign'),(7.68,'Random switch','Isolated, fair bit')]:
        box(x,2.92,2.1,t,s)
        if x>.2: arrow((x-.36,3.36),(x-.04,3.36))
    ax.plot([8.73,8.73,7.1,7.1],[2.89,2.55,2.55,2.13],color=GRAY,lw=1.4)
    ax.plot([7.1,7.1],[2.13,.57],color=GRAY,lw=1.4)
    for y,t,s,p in [(1.69,'Audit route','Preassigned bases','Bound ordinary contrast'),
                    (.13,'Main route','Frozen binary event','Estimate observed contrast')]:
        arrow((7.13,y+.44),(6.38,y+.44))
        box(3.66,y,2.67,t,s,TEAL)
        arrow((3.62,y+.44),(3.02,y+.44))
        box(.18,y,2.8,'Calibration' if y>1 else 'Validation',p)
        ax.text(7.32,y+.38,'50%',color=GRAY)
    return fig


def parity():
    # P(A,B|x), read by even parity. Both marginals are independent of x.
    joint=np.array([np.eye(2),np.fliplr(np.eye(2))])/2
    return joint


def figure2(joint):
    fig=page(2,'A joint record can preserve the entire input',
             'A hidden bit and an ordinary parity memory give the same binary readout here. The carrier is unidentified.')
    for j in (0,1):
        ax=fig.add_axes([.108+.33*j,.242,.237,.42])
        ax.imshow(joint[j],cmap=matplotlib.colors.ListedColormap(['#eaf0f3',TEAL]),vmin=0,vmax=.5)
        ax.set(xticks=[0,1],yticks=[0,1],xlabel='Device bit B',ylabel='Material bit A')
        ax.set_title(f'History {j}',size=11,weight='bold',pad=10)
        for y,x in np.ndindex((2,2)):
            p=joint[j,y,x]
            ax.text(x,y,f'{p:.1f}',color='white' if p else INK,ha='center',va='center',size=14)
    for y,s,v in [(.65,'A alone','0'),(.47,'B alone','0'),(.29,'Joint A, B','1')]:
        fig.text(.73,y,s,size=10,color=GRAY)
        fig.text(.73,y-.078,'TV = '+v,size=14,weight='bold',color=TEAL if v=='1' else INK)
    return fig


def curves():
    q=np.logspace(-6,-1,101)
    return np.c_[q,2*np.sqrt(q*(1-q))]


def figure3(data):
    fig=page(3,'A weak second mode can produce a large contrast',
             'Two coherent paths, opposite relative phases and a balanced output port. Both axes are logarithmic.')
    ax=axes(fig, (.125,.224,.811,.52))
    ax.loglog(*data.T,color=TEAL)
    ax.scatter([.0001],[2*np.sqrt(.0001*.9999)],color=RUST,s=45,zorder=5)
    ax.annotate('q = 0.0001\nContrast ≈ 0.0200',xy=(.0001,.019999),xytext=(.00052,.006),
                arrowprops=dict(arrowstyle='->',color=RUST),color=RUST)
    ax.set(xlabel='Probability weight in the second mode, q',ylabel='Maximum probability difference',
           xlim=(1e-6,.1),ylim=(.001,1))
    ax.text(.04,.82,'Exact bound   2√(q(1 − q))',transform=ax.transAxes,weight='bold',color=TEAL)
    return fig


def envelopes():
    degrees=np.linspace(0,5,101)
    return np.array([(b,angles.formula(b=np.deg2rad(b),w=phase.W),
                      phase.arc(np.deg2rad(b))['bound']) for b in degrees])


def figure4(data):
    fig=page(4,'Phase fluctuations consume most of the margin',
             'Shared polar angle up to 6°. Both models retain the phase sign and use the same calibration limits.')
    ax=axes(fig)
    ax.set(xlim=(0,5.08),ylim=(.39,.513),xlabel='Upper limit on phase magnitude (degrees)',
           ylabel='Worst contrast (percentage points)')
    ax.axhline(.5,ls=':',lw=1.6,color=RUST)
    ax.text(.1,.502,'Illustrative limit   0.500',color=RUST,size=9)
    for j,c,s,ls,x in [(1,BLUE,'Shared magnitude','--',2.75),(2,TEAL,'Trial-dependent magnitude','-',.32)]:
        y=data[:,j]*100
        ax.plot(data[:,0],y,color=c,ls=ls)
        ax.plot(5,y[-1],'o',color=c)
        ax.text(x,.395 if j==1 else .459,s,color=c,weight='bold')
        ax.text(4.89,y[-1]-(.016 if j==2 else -.005),f'{y[-1]:.4f}',ha='right',color=c)
    return fig


def comparisons(res):
    return [res[k] for k in ('independent_phase_gap','attained','polar_attack')]


def figure5(res):
    fig=page(5,'Matched calibration records, different contrasts',
             'The first two models match within each sign. The third uses history-dependent polar angles of 6° and 5.84°.')
    ax=axes(fig,(.268,.214,.647,.54))
    ax.grid(False)
    ax.grid(axis='x',color='#dbe6ed')
    for i,(x,c) in enumerate(zip(comparisons(res),[BLUE,TEAL,RUST])):
        ax.hlines(2-i,.39,x*100,color=c,lw=3)
        ax.scatter(x*100,2-i,s=72,color=c,zorder=3)
        ax.text(x*100 if i!=2 else .511,2-i+.16,f'{100*x:.5f}',color=c,weight='bold',ha='center')
    ax.set(yticks=[2,1,0],yticklabels=['Independent phase','Correlated phase','Plus polar shift'],
           xlim=(.39,.522),ylim=(-.4,2.64),xlabel='Probability difference (percentage points)')
    ax.axvline(.50,color=RUST,ls=':',lw=1.2)
    ax.text(.502,2.43,'Limit',color=RUST,size=9)
    return fig


def figure6(res):
    fig=page(6,'Cone programs recover the analytic bound',
        'Every grid contains both endpoints. Solver discrepancies are numerical errors, not uncertainty in an experiment.')
    ax=axes(fig,(.127,.223,.799,.48))
    for j,(name,c,marker) in enumerate([('CLARABEL',BLUE,'o'),('SCS',TEAL,'s')]):
        vals=[1e10*(v[name]['value']-res['formula']['bound']) for v in res['socp'].values()]
        ax.scatter(np.arange(3)+(.065 if j else -.065),vals,c=c,s=65,marker=marker,
                   label='Clarabel' if j==0 else name,zorder=3)
    ax.axhline(0,color=GRAY,lw=1,ls='--')
    ax.set(xticks=range(3),xticklabels=list(res['socp']),ylim=(-2.5,.62),xlim=(-.45,2.45),
           ylabel='Solver minus analytic (× 10⁻¹⁰)',xlabel='Phase grid size')
    ax.legend(loc='lower left',ncol=2,bbox_to_anchor=(-.02,1.012))
    ax.text(.99,1.07,'Analytic value   %.10f'%res['formula']['bound'],ha='right',
            transform=ax.transAxes,fontsize=9.5)
    return fig


def export(res, folder='figures'):
    root=Path(folder)
    root.mkdir(exist_ok=True)
    joint,curve,env = parity(),curves(),envelopes()
    with (root/'data.csv').open('w',newline='') as file:
        w=csv.writer(file,lineterminator='\n')
        w.writerow(['figure','series','input','probability_units'])
        for j,y,x in np.ndindex(joint.shape):
            w.writerow([2,'history_'+str(j),f'{y}{x}',joint[j,y,x]])
        for q,p in curve:
            w.writerow([3,'coherent',q,p])
        for b,f,v in env:
            w.writerow([4,'shared_deg',b,f])
            w.writerow([4,'variable_deg',b,v])
        for key,x in zip(['independent','correlated','polar_shift'],comparisons(res)):
            w.writerow([5,key,'gap',x])
        for k,tbl in res['socp'].items():
            for name,d in tbl.items():
                w.writerow([6,name,k,d['value']-res['formula']['bound']])
    figs=[design(),figure2(joint),figure3(curve),figure4(env),figure5(res),figure6(res)]
    with PdfPages(root/'figures.pdf',metadata={'CreationDate':None}) as pdf:
        for i,fig in enumerate(figs,1):
            fig.savefig(root/f'fig{i}.svg',metadata={'Date':None})
            pdf.savefig(fig)
            plt.close(fig)
    return figs
