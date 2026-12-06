import numpy as np,sys
inst,out,k=sys.argv[1],sys.argv[2],int(sys.argv[3])
A=np.array([[float(v) for v in l.split()] for l in open(inst) if l.strip() and l[0] not in 'cp'])
N=len(A);inc=np.degrees(A[:,2]); hi=A[:,0]>1e7
grp=lambda m: [i for i in range(N) if m[i]]
Lp=grp(~hi&(inc<45)); Lpol=grp(~hi&(inc>45)&(inc<135)); Lr=grp(~hi&(inc>135))
Hp=grp(hi&(inc<3)); Hpol=grp(hi&(inc>87)&(inc<93)); Hr=grp(hi&(inc>177))
B1=sorted(grp(hi&(inc>=3)&(inc<=87)),key=lambda i:inc[i]); B2=sorted(grp(hi&(inc>=93)&(inc<=177)),key=lambda i:inc[i])
F1=Hp+Lp+B1[:k]; C1=B1[k:len(B1)-k]; F2=B1[len(B1)-k:]+Hpol+Lpol+B2[:k]; C2=B2[k:len(B2)-k]; F3=B2[len(B2)-k:]+Hr+Lr
open(out,'w').write(''.join(f"{c} {' '.join(map(str,v))}\n" for c,v in [('F',F1),('C',C1),('F',F2),('C',C2),('F',F3)] if v))
