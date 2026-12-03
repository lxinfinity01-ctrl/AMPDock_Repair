"""Basic sequence properties; estimates do not establish identity or AMP activity."""
from collections import Counter

def properties(sequence):
 seq=''.join(sequence.split()).upper();allowed=set('ACDEFGHIKLMNPQRSTVWY')
 if not seq or set(seq)-allowed:return {'status':'REQUIRES_REVIEW','length':len(seq),'estimated_pI':None,'reason':'非标准或空序列'}
 counts=Counter(seq)
 def charge(ph):
  positive=1/(1+10**(ph-8.0))+sum(counts[a]/(1+10**(ph-pk)) for a,pk in [('K',10.5),('R',12.5),('H',6.0)])
  negative=1/(1+10**(3.1-ph))+sum(counts[a]/(1+10**(pk-ph)) for a,pk in [('D',3.9),('E',4.1),('C',8.3),('Y',10.1)])
  return positive-negative
 lo,hi=0.,14.
 for _ in range(70):
  mid=(lo+hi)/2
  if charge(mid)>0:lo=mid
  else:hi=mid
 return {'status':'ESTIMATED','length':len(seq),'composition':dict(counts),'estimated_pI':round((lo+hi)/2,3),'estimated_charge_pH7':round(charge(7),3),'hydrophobic_fraction':round(sum(counts[a] for a in 'AVILMFWY')/len(seq),4),'scope':'简单Henderson–Hasselbalch自由端基估计；不适用于未知端基/修饰的精确定量，不是活性或身份鉴定'}
