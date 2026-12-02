import json,os
from statistics import median as md
def q(a,p):
 s=sorted(a);return s[min(len(s)-1,max(0,int(p*len(s))))]
def C(t,v):
 n=len(t);s=sorted(v);m=s[n//2] if n%2 else .5*(s[n//2-1]+s[n//2])
 b,bi=1.,-1
 for i in range(n-1):
  if s[i]<=m and s[i]>0:
   r=s[i+1]/s[i]
   if r>b:b,bi=r,i
 A=[(t[j],v[j]) for j in range(n) if v[j]>s[bi]] if b>1.35 else list(zip(t,v))
 if len(A)<15 or A[-1][0]-A[0][0]<14:return 'insufficient_data',None
 a=[x[0] for x in A];u=[x[1] for x in A];M=len(A)
 r=[md(u[max(0,j-3):min(M,j+4)]) for j in range(M)]
 g=[0]*M
 for j in range(M):
  if u[j]>2.5*r[j] or u[j]<.4*r[j]:
   o=1
   for k in (j-1,j+1):
    if 0<=k<M and not .5*r[j]<=u[k]<=2*r[j]:o=0
   if o:g[j]=1
 T=[a[j] for j in range(M) if not g[j]];V=[u[j] for j in range(M) if not g[j]];c=len(T)
 if c<15:return 'insufficient_data',None
 S=[md(V[max(0,j-3):min(c,j+4)]) for j in range(c)]
 B=q(V[:max(5,int(c*.3))],.3);E=md(S[-8:]);P=max(S);h=B*1.15
 I=S.index(P);dep=0;j=I-1;ru=0
 while j>=0:
  ru=ru+1 if S[j]<=h else 0
  # 8 in a row, not 3: a brief cycle trough on the stepped-up level must not stop the walk back to the true onset.
  if ru>=8:dep=j+8;break
  j-=1
 else:
  L=-1
  for j in range(I):
   if S[j]<=h:L=j
  dep=L+1 if L>=0 else 0
 D=T[dep] if dep<c else T[-1]
 Y=q(V[:max(5,int(c*.4))],.9);f=1.05*Y;k=None
 for j in range(c):
  if S[j]>f:k=j;break
 if k is None:O=D
 else:
  R=T[k]
  if D<=R:O=R
  else:O=R if min(S[k:dep+1])>f*.98 else D
 l=0;j=c-1
 while j>=0 and S[j]>h:l+=1;j-=1
 def rc():
  if 2<=l<=5:
   F=T[c-l];L2=T[c-l-1] if c-l-1>=0 else T[0]
   return a[-1]-.5*(L2+F)<7
  return 0
 if P>1.3*E and P>1.45*B:
  pr=[j for j in range(c) if T[j]<O];po=[j for j in range(c) if T[j]>=O]
  if len(pr)>=6 and len(pr)>=2 and T[pr[-1]]-T[pr[0]]>=10 and len(po)>=7 and len(po)>=2 and T[po[-1]]-T[po[0]]>=14:return 'spike_recovery',O
 if E>1.15*B:
  pr=[j for j in range(c) if T[j]<O];po=[j for j in range(c) if T[j]>=O]
  ok1=len(pr)>=6 and len(pr)>=2 and T[pr[-1]]-T[pr[0]]>=10
  ok2=len(po)>=7 and len(po)>=2 and T[po[-1]]-T[po[0]]>=14
  if not ok2:
   if rc():return 'insufficient_data',None
   if l>=2:return 'insufficient_data',None
   return 'no_change',None
  if not ok1:return 'no_change',None
  G=B+.9*(E-B);W=T[-1]
  for x in range(dep,c):
   if S[x]>=G:W=T[x];break
  return ('step_stable',O) if (W-O)/max(1e-9,T[-1]-O)<.3 else ('sustained_rise',O)
 if rc():return 'insufficient_data',None
 return 'no_change',None
I=os.environ.get('MAKEFUN_INPUT_DIR','/input');O=os.environ.get('MAKEFUN_OUTPUT_DIR','/output')
os.makedirs(O,exist_ok=True)
for F in os.listdir(I):
 if F.endswith('.in'):
  d=json.load(open(os.path.join(I,F)))
  l,o=C(d['timestamps'],d['values'])
  open(os.path.join(O,F[:-3]+'.out'),'w').write(json.dumps({'label':l,'onset_time':o})+'\n')
