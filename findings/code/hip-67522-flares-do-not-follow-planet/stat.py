import numpy as np
from scipy.stats import binom,fisher_exact,poisson
rng=np.random.default_rng(1)
print('claim fraction 11/15; exposure in window 0.216')
q=11/15
for l,k,n in(('sure',1,6),('sure+likely',1,10),('separate events',1,8)):
    u=.216;print(l,k,n,'P(<=k|claim) %.2g  P(<=k|uniform) %.2f  LR claim/uniform %.2g'%(binom.cdf(k,n,q),binom.cdf(k,n,u),binom.pmf(k,n,q)/binom.pmf(k,n,u)))
    print('   old 8/12 TESS vs new, fisher',fisher_exact([[8,4],[k,n-k]])[1],' old 11/15',fisher_exact([[11,4],[k,n-k]])[1])
    # beta-binomial: claim fraction uncertain
    p=rng.beta(12,5,200000);print('   with uncertainty of the claimed share: P<=k %.3g'%binom.cdf(k,n,p).mean())
print('window rate test: old TESS 8 in 13.08 d, new 1 in 9.43 d: P',binom.cdf(1,9,9.43/(9.43+13.08)));print('total rate old 12/65.6=%.2f new 6..10/43.7=%.2f..%.2f'%(12/65.6,6/43.7,10/43.7))
# chance of original clustering: best window of any start and width<=0.5, log-lik ratio scan; flares on their own and with same-night flares merged
def scan(ph):
    ph=np.sort(ph);n=len(ph);b=0
    e=np.r_[ph,ph+1]
    for i in range(n):
        for m in range(2,n+1):
            w=e[i+m-1]-e[i]+1e-3
            if w>.5:break
            f=m/n
            if f>w:b=max(b,n*(f*np.log(f/w)+((1-f)*np.log((1-f)/(1-w)) if f<1 else 0)))
    return b
old=np.array([.0259,.0624,.0565,.6129,.8122,.0174,.0305,.0580,.0410,.7302,.9492,.1134,.2006,.1515,.0453])
new=np.array([.872,.130,.349,.839,.852,.274,.594,.681,.838,.853])
mg=lambda a,d:np.delete(a,d)
S={'old 15':old,'old, 3 flares of one night as 1':mg(old,[6,7]),'new 10':new,'new separate 8':mg(new,[4,9]),'all 25':np.r_[old,new],'all separate':np.r_[mg(old,[6,7]),mg(new,[4,9])]}
for l,a in S.items():
    s=scan(a);z=np.array([scan(rng.random(len(a))) for _ in range(4000)]);print('%-34s n %d scan %.2f chance %.4f'%(l,len(a),s,(z>=s).mean()))
