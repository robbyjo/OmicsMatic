"""Independent scalar check of the 3.6.1 spectral-count likelihood and empirical BFDR."""
import csv
import math


def read(path):
    with path.open() as stream:
        yield from csv.reader(stream, delimiter="\t")


def fit(inter, prey, bait, R=100, L=100, fixed_prior=None):
    genes = {}
    for fields in read(prey):
        symbol = fields[2] if len(fields)>2 else ""
        if len(fields)==2:
            try:
                float(fields[1]); symbol = fields[0]
            except ValueError:
                symbol = fields[1]
        genes[fields[0]] = symbol
    tests, ctrl, experiments = {}, [], {}
    for run, name, flag in read(bait):
        experiments[run] = (name, flag)
        (ctrl if flag=="C" else tests.setdefault(name,[])).append(run)
    counts, observed = {}, {}
    for run, name, protein, count in read(inter):
        assert experiments[run][0] == name
        counts[run,protein] = int(float(count))
        if experiments[run][1]=="T": observed[name,protein] = None
    def lp(k, mean, d):
        k = int(k)
        lam = mean*(1-d)
        if not k: return -lam
        x = lam+k*d
        return math.log(lam)+(k-1)*math.log(x)-x-math.lgamma(k+1)
    term, score_term, y, gated, eta = {}, {}, {}, {}, {}
    for name, p in observed:
        neg = [counts.get((run,p),0) for run in ctrl]
        high = sorted(neg,reverse=True)[:L]
        mu = sum(high)/len(high)
        bg = max(0.1,mu)
        squared = 0.
        for v in reversed(high):
            residual = v - mu
            squared += residual * residual
        variance = squared/(len(high)-1) if len(high)>1 else 0
        d = 1-math.sqrt(bg/variance) if variance>bg else 0.1
        signal = bg+(5*bg-bg)
        vals = [counts.get((r,p),0) if genes[p]!=name else 0 for r in tests[name]]
        key=(name,p)
        eta[key] = bg
        y[key]=vals
        term[key] = [(lp(min(v,signal),signal,.1),lp(max(v,bg),bg,d)) for v in vals]
        score_term[key] = [(lp(min(v, min(signal,5*bg)), min(signal,5*bg), .1) if v>=5 else a, b)
                           for v,(a,b) in zip(vals,term[key])]
        gated[key] = [v<=1 or v<=sum(neg)//len(neg) for v in vals]
    z={key:[c>2*eta[key] for c in vals] for key,vals in y.items() if any(vals)}
    def complete(beta):
        return sum(sum((beta+a if yes else b) - math.log1p(math.exp(beta))
                   for (a,b),yes in zip(term[key],ind))/len(ind) for key,ind in z.items())
    prior=0.; former=complete(prior)
    for _ in range(15):
        if not z: break
        for key,ind in z.items():
            z[key]=[(not old if a+prior==b else a+prior>b) for (a,b),old in zip(term[key],ind)]
        frac=[sum(labels)/len(labels) for labels in z.values()]
        n=sum(frac); m=sum(1-x for x in frac)
        prior= -15 if not n else 15 if not m else max(-15,min(15,math.log(n/m)))
        current=complete(prior)
        if former<=current and current-former<math.log1p(.001):break
        former=current
    if fixed_prior is not None: prior = fixed_prior
    result = {}
    for key in y:
        weight = math.exp(prior)
        post = []
        odds = []
        for drop,(a,b) in zip(gated[key],score_term[key]):
            try: false_weight = math.exp(b-a)
            except OverflowError: false_weight = math.inf
            post.append(0. if drop else weight/(weight+false_weight))
            odds.append(math.log(weight)-math.log(false_weight) if false_weight else math.inf)
        post.sort(reverse=True)
        total=0.
        for value in post[:R]: total+=value
        result[key]=dict(AvgP=total/len(post[:R]),MaxP=post[0],logOddsScore=min(odds),
                         FoldChange=sum(y[key])/len(y[key])/eta[key])
    # Independent scalar evaluation of the higher-score set. Ties are excluded together.
    values = [r["AvgP"] for r in result.values()]
    for p in set(values):
        above = [x for x in values if x>p]
        fdr=sum(1-x for x in above)/len(above) if above else 0.
        for r in result.values():
            if r["AvgP"]==p:r["BFDR"]=fdr
    return prior,result
