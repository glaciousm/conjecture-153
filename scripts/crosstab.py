import sys, numpy as np
sys.argv=[sys.argv[0],sys.argv[1]]
src=open("ana.py").read().split("for acc in")[0]
exec(src)
for acc in ["GCA_008632985.1","GCA_014885115.2"]:
    r,gc=oe(d[acc]); ta=r[:,DI.index("TA")]; cg=r[:,DI.index("CG")]; ca=r[:,DI.index("CA")]
    ok=np.isfinite(ta)&np.isfinite(cg); ta,cg,ca=ta[ok],cg[ok],ca[ok]
    print(acc,"corr(TA,CG)=%.3f"%np.corrcoef(ta,cg)[0,1])
    print(" P(CG<0.5 | TA<0.3)=%.3f  P(CG<0.5 | TA>=0.4)=%.3f  P(TA<0.3 | CG<0.5)=%.3f  P(CG<0.5)=%.3f"%((cg[ta<0.3]<0.5).mean(),(cg[ta>=0.4]<0.5).mean(),(ta[cg<0.5]<0.3).mean(),(cg<0.5).mean()))
    for lo,hi in [(0,.1),(.1,.2),(.2,.3),(.3,.4),(.4,.5),(.5,.6),(.6,.8)]:
        m=(ta>=lo)&(ta<hi)
        if m.sum()>50: print("  TA %.1f-%.1f n=%6d  mean CG %.3f  median CG %.3f  CA/TG %.2f"%(lo,hi,m.sum(),cg[m].mean(),np.median(cg[m]),ca[m].mean()))
    print("  CG-low (<0.5) windows: mean TA %.3f ; CG-normal (>=0.8): mean TA %.3f"%(ta[cg<0.5].mean(),ta[cg>=0.8].mean()))
