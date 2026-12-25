# SPDX-License-Identifier: GPL-3.0-or-later
"""Aggregate proportions only. P011 figures 5g and Extended Data 10e.
P036-style controls have simulated counts and a specified illustrative median.
"""
import csv
import subprocess

# The denominators count junctions. See docs/literature/ampliconarchitect/PAPERS.md.
JUNCTIONS = [('ecDNA', 134, 28682), ('BFB', 23, 5134), ('complex', 84, 28422), ('linear', 56, 18040)]
POOLED = [JUNCTIONS[0], ('other', sum(r[1] for r in JUNCTIONS[1:]), sum(r[2] for r in JUNCTIONS[1:]))]
assert POOLED[1][1:] == (163, 51596)

R = r"""
args <- commandArgs(TRUE)
setwd(args[1])
options(digits=17)
d <- read.delim("input.tsv", na.strings=c("", "NA"), stringsAsFactors=FALSE)
a <- args[2]
cc <- as.logical(args[3])
level <- as.numeric(args[4])
method <- args[5]
results <- estimates <- pairs <- NULL
for (key in unique(d$test)) {
    g <- subset(d, test == key)
    x <- setNames(g$successes, g$group)
    n <- g$trials
    p <- if (all(is.na(g$p))) NULL else g$p
    fit <- prop.test(x,n,p,alternative=a,correct=cc,conf.level=level)
    ci <- fit$conf.int
    results <- rbind(results, data.frame(test=key,groups=length(x),alternative=fit$alternative,
        corrected=tolower(grepl("with continuity",fit$method)),statistic=fit$statistic,
        df=fit$parameter,p=fit$p.value,conf_low=if (is.null(ci)) NA else ci[1],
        conf_high=if (is.null(ci)) NA else ci[2],conf_level=if (is.null(ci)) NA else attr(ci,"conf.level")))
    estimates <- rbind(estimates,data.frame(test=key,group=g$group,successes=x,trials=n,
        estimate=fit$estimate,null_p=if (is.null(fit$null.value)) sum(x)/sum(n) else fit$null.value))
    if (method != "-") {
        q <- pairwise.prop.test(x,n,p.adjust.method=method,alternative=a,correct=cc)$p.value
        for (j in seq_len(length(x)-1)) for (i in (j+1):length(x)) {
            ix <- c(i,j)
            part <- prop.test(x[ix],n[ix],alternative=a,correct=cc)
            pairs <- rbind(pairs,data.frame(test=key,group1=g$group[i],group2=g$group[j],
                statistic=part$statistic,p=part$p.value,p_adjusted=q[i-1,j],adjust=method))
        }
    }
}
for (name in c("results","estimates","pairs")) {
    dest <- if (name=="pairs") "pairwise" else name
    if (!is.null(get(name))) write.table(get(name), paste0(dest,".tsv"), sep="\t", quote=FALSE, row.names=FALSE)
}
"""

def cases(root, rscript):
    studies = {
        'P011': POOLED,
        'half': [('variant', 41, 100)],
        'median': [('variant', 41, 100, .55)],
        'specified': [('a', 8, 24, .2), ('b', 10, 18, .6)],
        'many': [('a', 80, 120), ('b', 30, 45), ('c', 18, 50)],
        'equal': [('a', 8, 20), ('b', 12, 30)],
        'limit': [('a', 0, 20), ('b', 0, 20)],
        'edge': [('a', 12, 12)],
        'tiny': [('a', 14, 36), ('b', 19, 48)]
    }
    multi = {'classes': JUNCTIONS, 'singular': [('a',0,12),('b',0,11),('c',5,12),('d',8,13)]}
    args = [('default', studies, 'two.sided', True, .95, '-'),
            ('raw', studies, 'two.sided', False, .95, '-'),
            ('upper', studies, 'greater', True, .9, '-'),
            ('lower', studies, 'less', False, .99, '-')]
    for i, method in enumerate(['holm','hochberg','hommel','bonferroni','BH','BY','fdr','none']):
        args.append(('pairs-'+method, multi, ['less','two.sided','greater'][i%3], i%2 == 0, .95, method))
    for case, tests, alt, cc, level, method in args:
        dest = root/case
        dest.mkdir()
        with (dest/'input.tsv').open('w', newline='', encoding='utf8') as f:
            t = csv.writer(f, delimiter='\t', lineterminator='\n')
            t.writerow(('test','group','successes','trials','p'))
            for name, rows in tests.items():
                for row in rows:
                    t.writerow([name, *row, *([''] if len(row)==3 else [])])
        subprocess.run([rscript,'--vanilla','-',dest,alt,str(cc).upper(),str(level),method],
                       text=True, input=R, check=True)
        opts = ['--alternative',alt,'--correct',str(cc).lower(),'--conf-level',str(level)]
        if method != '-':
            opts.extend(['--pairwise','true','--adjust',method])
        yield case, opts
