"""Which adenine is hit? Rate of T-A-b -> T-G-b on one strand, by the base 5' of the T (a) and 3' of the A (b).
usage: python motif.py pj.pairs.npz"""
import sys, numpy as np
sys.argv, path = [sys.argv[0]], sys.argv[1]
exec(open("pairana.py").read().split("profs = {}")[0])
t = sym(np.load(path)["table"].sum(0))
TG, CA, CG, TA = DI.index("TG"), DI.index("CA"), DI.index("CG"), DI.index("TA")
print("A->G at the A of aTAb (top strand), percent; rows a = base 5' of T, columns b = base 3' of A")
print("        " + "      ".join(B) + "     any")
for a in B:
    row = [t[idx4(a+"TA"+b)] for b in B]
    print(f"   {a}  " + "  ".join(f"{100*(r[TG]+r[CG])/r.sum():5.1f}" for r in row) + f"   {100*sum(r[TG]+r[CG] for r in row)/sum(r.sum() for r in row):5.1f}")
tot = [sum(t[idx4(a+"TA"+b)] for a in B) for b in B]
print(" any  " + "  ".join(f"{100*(r[TG]+r[CG])/r.sum():5.1f}" for r in tot))
print(" n    " + "  ".join(f"{int(r.sum()/2):5d}" for r in tot))
allr = sum(tot)
pt, pb, both = (allr[TG]+allr[CG])/allr.sum(), (allr[CA]+allr[CG])/allr.sum(), allr[CG]/allr.sum()
print(f"per TA site: top A changed {100*pt:.1f}%, bottom A changed {100*pb:.1f}%, both {100*both:.2f}% (independent expectation {100*pt*pb:.2f}%), unchanged {100*allr[TA]/allr.sum():.1f}%")
print("\nsame table for C->T at the C of aCGb (CG -> TG), percent")
for a in B:
    row = [t[idx4(a+"CG"+b)] for b in B]
    print(f"   {a}  " + "  ".join(f"{100*(r[TG]+r[TA])/r.sum():5.1f}" for r in row))
print("\ncontrol: A->G at the second A of aAAb")
AG = DI.index("AG"); GG = DI.index("GG")
for a in B:
    row = [t[idx4(a+"AA"+b)] for b in B]
    print(f"   {a}  " + "  ".join(f"{100*(r[AG]+r[GG])/r.sum():5.1f}" for r in row))
