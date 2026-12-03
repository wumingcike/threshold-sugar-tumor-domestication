import numpy as np
R_H,R_L,R_N=0.9,0.45,0.40
DT=0.2; NSTEP=int(180/DT)
def hill(C,K,n): return np.power(np.maximum(C,0),n)/(np.power(K,n)+np.power(np.maximum(C,0),n))
def run_one(K=0.15, eff_ici=0.0, beta_T=0.6, sched=2, regimen='sugar', k_kill=0.25, r_scale=0.5, H0=0.08, sugar_on=True):
    n=4.0; uL=0.3; uN=0.2; uT=0.7; alt=0.2; mu=1e-3
    rH=R_H*r_scale; rL=R_L*r_scale; rN=R_N*r_scale
    H,L,N,T=H0,0.002,0.60,0.10; Hc,Lc,Nc=H0,0.002,0.60; Tc=0.10; Hci,Lci=H0,0.002
    CH=CL=CN=CT=0.0; S_cur=1.0 if sugar_on else 0.0
    E2a=E2f=0.0; pdl1=2.5; rT=0.30; dT=0.10; rho=0.015
    act_sum=0.0; act_n=0
    for step in range(1,NSTEP+1):
        t=step*DT
        on=True if sched==2 else (np.floor(t)%7)<5
        if sugar_on: S_cur=1.0 if on else S_cur*np.exp(-np.log(2)/0.5*DT)
        else: S_cur=0.0
        eff_a,eff_f=(0.6,0.6) if regimen=='triple' else (0.0,0.0)
        E2a+=(DT/(0.5/np.log(2)))*((eff_a if on and sugar_on else 0)-E2a)
        E2f+=(DT/(0.5/np.log(2)))*((eff_f if on and sugar_on else 0)-E2f)
        CH+=DT*(1.0*S_cur-CH); CL+=DT*(uL*S_cur-CL); CN+=DT*(uN*S_cur-CN); CT+=DT*(uT*S_cur-CT)
        IH,IL,IN=hill(CH,K,n),hill(CL,K,n),hill(CN,K,n)
        IT=beta_T*hill(CT,K,n)
        pdl1_eff=pdl1*(1-eff_ici)
        aT=(1-IT)/(1+pdl1_eff*(H+L))
        alt_eff=alt*(1-0.7*E2f)
        dH_extra=0.03*E2f+0.30*E2a*IH; dL_extra=0.10*E2f+0.30*E2a*IL
        tox=np.maximum(1-0.15*E2a-0.10*E2f-0.05*eff_ici,0)
        dH=rH*(1-IH)*H*(1-(H+L))-(0.05+dH_extra)*H-mu*H - k_kill*aT*T*H
        dL=rL*(alt_eff+(1-alt_eff)*(1-IL))*L*(1-(L+H))-(0.05+dL_extra)*L+mu*H - k_kill*aT*T*L*0.8
        dN=rN*tox*(1-IN)*N*(1-N)-0.05*N
        dT_=rT*aT*T*(1-T)+rho*(H+L)-dT*T
        H,L,N,T=max(H+DT*dH,0),max(L+DT*dL,0),max(N+DT*dN,0),max(T+DT*dT_,0)
        # v4 control (no immune, no drug)
        dHc=rH*Hc*(1-(Hc+Lc))-0.05*Hc-mu*Hc; dLc=rL*Lc*(1-(Lc+Hc))-0.05*Lc+mu*Hc; dNc=rN*Nc*(1-Nc)-0.05*Nc
        Hc,Lc,Nc=max(Hc+DT*dHc,0),max(Lc+DT*dLc,0),max(Nc+DT*dNc,0)
        # immune-only control (T present, no drug, no ici): for Tc90
        aTc=1.0/(1+pdl1*(Hci+Lci))
        dHci=rH*Hci*(1-(Hci+Lci))-0.05*Hci-mu*Hci - k_kill*aTc*Tc*Hci
        dLci=rL*Lci*(1-(Lci+Hci))-0.05*Lci+mu*Hci - k_kill*aTc*Tc*Lci*0.8
        dTc=rT*aTc*Tc*(1-Tc)+rho*(Hci+Lci)-dT*Tc
        Hci,Lci,Tc=max(Hci+DT*dHci,0),max(Lci+DT*dLci,0),max(Tc+DT*dTc,0)
        if t>150: act_sum+=aT; act_n+=1
    closure=(H<0.15 and H<0.3*max(Hc,1e-9) and not (L>=0.15 and L>H))
    return dict(H=H,L=L,T=T,Hc=Hc,Hci=Hci,Tc=Tc,act=act_sum/max(act_n,1),closure=closure)
for kk in [0.15,0.25,0.4]:
    print(f"k_kill={kk}")
    for label,kw in [
        ("ICI-only no sugar ici0.9",dict(sugar_on=False,eff_ici=0.9)),
        ("no drug immune-only",dict(sugar_on=False,eff_ici=0.0)),
        ("sugar mono ici0 bT0.6",dict(eff_ici=0.0,beta_T=0.6)),
        ("sugar+ICI0.9 bT0.3",dict(eff_ici=0.9,beta_T=0.3)),
        ("sugar+ICI0.9 bT0.6",dict(eff_ici=0.9,beta_T=0.6)),
        ("sugar+ICI0.9 bT1.0",dict(eff_ici=0.9,beta_T=1.0)),
        ("sugar+ICI0.3 bT0.6",dict(eff_ici=0.3,beta_T=0.6)),
        ("triple+ICI0.9 bT0.6",dict(eff_ici=0.9,regimen='triple',beta_T=0.6)),
        ("triple mono ici0",dict(eff_ici=0.0,regimen='triple',beta_T=0.6)),
    ]:
        r=run_one(k_kill=kk, **kw)
        print(f"  {label}: H={r['H']:.3f} L={r['L']:.3f} T={r['T']:.3f} Tc={r['Tc']:.3f} Hc(v4)={r['Hc']:.3f} Hci={r['Hci']:.3f} act={r['act']:.2f} closure={r['closure']}")
