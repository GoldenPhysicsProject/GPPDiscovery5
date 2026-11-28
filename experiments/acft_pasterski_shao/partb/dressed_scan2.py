import dressed_weil as d, json
res=[]
for lam in (0.5,1.5,4.0):
    for k in range(13):
        a=13+0.25*k
        res.append(dict(b=0.1,lam=lam,a=a,Wzeta=d.W(0.1,a,lam,False),Wtheta=d.W(0.1,a,lam,True)))
json.dump(res,open('dressed_weil_results_lam.json','w'),indent=1)
for lam in (0.5,1.5,4.0):
    rr=[x for x in res if x['lam']==lam]
    print(lam,"min Wzeta",min(x['Wzeta'] for x in rr),"min Wtheta",min(x['Wtheta'] for x in rr),"#neg theta",sum(x['Wtheta']<0 for x in rr),"#neg zeta",sum(x['Wzeta']<0 for x in rr))
