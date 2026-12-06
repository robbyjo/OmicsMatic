"""Independently recover rooted clade support, height statistics and maximum-credibility topology from the primate posterior."""
from collections import Counter, defaultdict
import math
import re
import statistics


def trees(path):
    text=path.read_text()
    trans=re.search(r"(?is)\btranslate\s+(.*?);",text)
    names={a:b.strip().strip("'") for a,b in re.findall(r"(\d+)\s+([^,]+)",trans.group(1))}
    rows=re.findall(r"(?im)^\s*tree\s+[^=]+?=\s*(.+?);\s*$",text)
    return names,rows


def clades(text,names):
    # The checked primate posterior and direct original outputs have numeric
    # translation keys, ordinary bifurcations, and no commas in quoted tip labels.
    tokens=re.findall(r"\[.*?\]|[(),:]|[^(),:\[\]\s]+",text)
    i=0
    nodes={}
    def parse():
        nonlocal i
        token=tokens[i];i+=1
        if token=="(":
            l,lh,ll=parse()
            if tokens[i]!=",":raise ValueError("Expected sibling")
            i+=1
            r,rh,rl=parse()
            if tokens[i]!=")":raise ValueError("Expected end of fork")
            i+=1
            key=l|r;height=max(lh+ll,rh+rl)
        else:
            key=frozenset([names[token]]);height=0.0
        metadata=""
        if i<len(tokens) and tokens[i].startswith("["):
            metadata=tokens[i];i+=1
        branch=0.0
        if i<len(tokens) and tokens[i]==":":
            branch=float(tokens[i+1]);i+=2
        nodes[key]=(height,metadata,branch)
        return key,height,branch
    if tokens[0].startswith("["):i+=1
    parse()
    if i!=len(tokens):raise ValueError("Unexpected trailing tree tokens")
    return nodes


def source_panel(path,pct):
    names,raw=trees(path)
    burn=len(raw)*pct//100
    sample_topologies=[]
    count=Counter()
    heights=defaultdict(list)
    for line in raw[burn:]:
        nodes=clades(line,names)
        topology=frozenset(k for k in nodes if len(k)>1)
        sample_topologies.append(topology)
        count.update(topology)
        for k in topology:heights[k].append(nodes[k][0])
    n=len(sample_topologies)
    def score(t):return sum(math.log(count[k]/n) for k in t)
    best=max(map(score,set(sample_topologies)))
    return {"tips":len(names),"raw":len(raw),"burn":burn,"retained":n,"count":count,"heights":heights,"best":best}


def compare(summary,panel,expect_mcc,limit):
    names,records=trees(summary)
    if len(records)!=1:raise ValueError("Expected one annotated target")
    nodes=clades(records[0],names)
    support_error=mean_error=median_error=0.0
    k_checked=0;topo=[]
    for k,(_,meta,_) in nodes.items():
        if len(k)==1:continue
        p=panel["count"][k]/panel["retained"]
        topo.append(k)
        m=re.search(r"(?:\[&|,)posterior=([-+0-9.Ee]+)",meta)
        if not m:raise ValueError("Missing original posterior annotation")
        support_error=max(support_error,abs(p-float(m[1])))
        if p<limit:continue
        v=panel["heights"][k]
        m=re.search(r"(?:\[&|,)height=([-+0-9.Ee]+)",meta)
        if m:mean_error=max(mean_error,abs(statistics.mean(v)-float(m[1])))
        m=re.search(r"(?:\[&|,)height_median=([-+0-9.Ee]+)",meta)
        if m:median_error=max(median_error,abs(statistics.median(v)-float(m[1])))
        k_checked+=1
    score=sum(math.log(panel["count"][k]/panel["retained"]) for k in topo)
    if support_error>1e-10 or max(mean_error,median_error)>1e-8 or (expect_mcc and abs(score-panel["best"])>1e-9):
        raise ValueError("Original summary differs from input posterior counts or node height statistics")
    return {"tips":panel["tips"],"posterior_input_trees":panel["raw"],"burnin_trees":panel["burn"],"retained_trees":panel["retained"],
            "internal_clades_checked":len(topo),"clades_above_limit":k_checked,"maximum_absolute_support_difference":support_error,
            "maximum_absolute_mean_height_difference":mean_error,"maximum_absolute_median_height_difference":median_error,
            "target_log_clade_credibility":score,"max_sampled_log_clade_credibility":panel["best"]}


def ca_root(summary, panel, release):
    """Check source branch height and each reported common-ancestor root statistic."""
    names, rows = trees(summary)
    key = frozenset(names.values())
    branch_height, metadata, _ = clades(rows[0], names)[key]
    retained = panel["heights"][key]
    padding = panel["burn"] if release == "2.6.0" else 0
    values = sorted(retained + [0.0] * padding)
    width = math.floor(0.95 * len(values) + 0.5)
    start = min(range(len(values) - width + 1), key=lambda i: values[i + width - 1] - values[i])
    expected = {
        "CAheight_mean": [statistics.mean(values)],
        "CAheight_median": [statistics.median(values)],
        "CAheight_95%_HPD": [values[start], values[start + width - 1]],
        "CAheight_range": [values[0], values[-1]],
    }
    actual = {}
    for field, target in expected.items():
        match = re.search(r"(?:\[&|,)" + re.escape(field) + r"=(\{[^}]*\}|[-+0-9.Ee]+)", metadata)
        if not match:
            raise ValueError("Missing root annotation " + field)
        observed = [float(s) for s in match[1].strip("{}").split(",")]
        if len(observed) != len(target) or any(abs(x-y) > 1e-8 for x,y in zip(observed,target)):
            raise ValueError("Unexpected source " + field + " " + str(observed) + " versus " + str(target))
        actual[field] = observed[0] if len(observed) == 1 else observed
    retained_mean = statistics.mean(retained)
    if abs(retained_mean - branch_height) > 1e-8:
        raise ValueError("Original branch height differs from retained posterior")
    return {"root_height_from_output_branches": branch_height,
            "mean_root_height_in_retained_draws": retained_mean,
            "zero_placeholders_in_original_metadata": padding,
            "all_four_reported_CAheight_fields_match_original_version": True, **actual}
