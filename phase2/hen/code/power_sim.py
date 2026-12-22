import numpy as np
from scipy import stats
rng=np.random.default_rng(2)
def post_dosage(a,n,af=0.5,err=0.01):
    p=np.array([err,0.5,1-err]); prior=np.array([(1-af)**2,2*af*(1-af),af**2])
    ll=np.array([stats.binom.logpmf(a,n,pp) for pp in p]).T+np.log(prior)
    e=np.exp(ll-ll.max(1,keepdims=True)); post=e/e.sum(1,keepdims=True)
    return post@np.array([0,1,2.])
def trial(lams,scar_mean,rr_hom=0.22,reps=1500,cond_r=0.0):
    lams=np.array(lams,float); nb=len(lams); ests=[];zs=[];zs_c=[]
    for _ in range(reps):
        dos=rng.choice([0,1,2],size=nb,p=[.25,.5,.25])
        cov=rng.poisson(lams); alt=rng.binomial(cov,np.where(dos==0,.01,np.where(dos==1,.5,.99)))
        pd=post_dosage(alt,cov)
        # MRPL30 SNP dosage correlated cond_r with true dos (approx via latent)
        if cond_r>0:
            lat=cond_r*(dos-1)/np.sqrt(.5)+np.sqrt(1-cond_r**2)*rng.normal(size=nb)
            mdos=np.digitize(lat,[-0.674,0.674]).astype(float)  # 0,1,2 approx AF.5
        else:
            mdos=rng.choice([0,1,2],size=nb,p=[.25,.5,.25]).astype(float)
        mu=scar_mean*(rr_hom**(dos/2)); y=rng.poisson(mu)
        for X,store in [(np.column_stack([np.ones(nb),pd]),zs),
                        (np.column_stack([np.ones(nb),pd,mdos]),zs_c)]:
            beta=np.zeros(X.shape[1]);beta[0]=np.log(y.mean()+.5)
            for _ in range(50):
                m=np.exp(X@beta);z=X@beta+(y-m)/m
                bn=np.linalg.solve(X.T@(X*m[:,None]),X.T@(m*z))
                if abs(bn-beta).max()<1e-9:beta=bn;break
                beta=bn
            m=np.exp(X@beta);phi=max(((y-m)**2/m).sum()/(nb-X.shape[1]),1.)
            se=np.sqrt(np.linalg.inv(X.T@(X*m[:,None]))[1,1]*phi)
            store.append(beta[1]/se)
            if X.shape[1]==2:ests.append(beta[1])
    return dict(n=nb,lam_mean=round(float(lams.mean()),2),scar=scar_mean,cond_r=cond_r,
      sd=round(float(np.std(ests)),3),power=round(float((np.abs(zs)>1.96).mean()),3),
      power_cond=round(float((np.abs(zs_c)>1.96).mean()),3))
print('A orig 35x1.25M scar150k',trial([0.6]*35,20))
print('A2 orig scar300k',trial([0.6]*35,40))
print('E 9@.6+16@1.2 scar150k',trial([0.6]*9+[1.2]*16,20))
print('E2 scar300k',trial([0.6]*9+[1.2]*16,40))
print('F 9@.6+13@1.5 scar300k',trial([0.6]*9+[1.5]*13,40))
print('G 9@.6+10@2.0 scar300k',trial([0.6]*9+[2.0]*10,40))
print('E2 cond r.5',trial([0.6]*9+[1.2]*16,40,cond_r=0.5))
print('E2 cond r.8',trial([0.6]*9+[1.2]*16,40,cond_r=0.8))
print('A2 cond r.5',trial([0.6]*35,40,cond_r=0.5))
