/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Independently check probabilities, sample size, fit indices and class thresholds before release. */
final class GrowthModelsMixture {
    private GrowthModelsMixture() {}

    private record Fit(double loglik, double bic, double sabic, double entropy, int smallest) {}

    static boolean eligible(int n, int smallest) {
        return 20L*smallest>=n;
    }

    private static void close(double a, double b, String term) throws IOException {
        if (Math.abs(a-b)>1e-8*Math.max(1,Math.abs(b))) throw new IOException("Inconsistent "+term+" from lcmm");
    }

    static void validate(Path tmp, Path dir, List<String> ids, int max, int reps,
                         List<String> warnings) throws IOException {
        int n=ids.size();
        Map<Integer,Double> best=new TreeMap<>();
        try (var starts=open(tmp.resolve("starts.tsv"),"groups","start","convergence","loglik")) {
            var it=starts.iterator();
            for (int k=1;k<=max;k++) {
                int total=k==1?1:reps, failed=0;
                for (int s=1;s<=total;s++) {
                    if (!it.hasNext()) throw new IOException("Incomplete starts");
                    var row=it.next();
                    if (positive(field(row,"groups"),"groups")!=k || positive(field(row,"start"),"start")!=s)
                        throw new IOException("Invalid start order");
                    if (field(row,"loglik").equals("NA")) {
                        failed++;
                    } else {
                        if (!field(row,"convergence").equals("1")) throw new IOException("Unexpected non-converged fit");
                        best.merge(k,number(field(row,"loglik"),"loglik"),Math::max);
                    }
                }
                if (failed>0) warnings.add("Excluded "+failed+" of "+total+" starts for "+k+" classes. Inspect starts.tsv and rerun with more starts or a different seed.");
            }
            if (it.hasNext() || !best.containsKey(1) || best.size()<2)
                throw new IOException("No valid complete mixture comparison. Inspect model identification and increase starts");
        }
        Map<Integer,Fit> fits=new TreeMap<>();
        try (var criteria=open(tmp.resolve("criteria.tsv"),"groups","parameters","loglik","bic","sabic","entropy","smallest")) {
            for (var row:criteria) {
                int k=positive(field(row,"groups"),"groups");
                int p=positive(field(row,"parameters"),"parameters");
                if (!best.containsKey(k) || fits.containsKey(k) || p!=4*k) throw new IOException("Unknown mixture model");
                Fit f=new Fit(number(field(row,"loglik"),"loglik"),number(field(row,"bic"),"BIC"),
                        number(field(row,"sabic"),"SABIC"),number(field(row,"entropy"),"entropy"),
                        Integer.parseInt(field(row,"smallest")));
                close(f.loglik,best.get(k),"best likelihood");
                close(f.bic,-2*f.loglik+p*Math.log(n),"BIC");
                close(f.sabic,-2*f.loglik+p*Math.log((n+2.)/24),"SABIC");
                fits.put(k,f);
            }
            if (!fits.keySet().equals(best.keySet())) throw new IOException("Incomplete model results");
        }
        try (var curves=open(tmp.resolve("curves.tsv"),"groups","label","intercept","slope")) {
            Set<String> seen=new HashSet<>();
            for (var row:curves) {
                int k=positive(field(row,"groups"),"groups"), j=positive(field(row,"label"),"label");
                if (!fits.containsKey(k) || j>k || !seen.add(k+"."+j)) throw new IOException("Unexpected class curve");
                number(field(row,"intercept"),"intercept");
                number(field(row,"slope"),"slope");
            }
            if (seen.size()!=fits.keySet().stream().mapToInt(Integer::intValue).sum()) throw new IOException("Missing class curve");
        }
        try (var table=open(tmp.resolve("posterior.tsv"),"groups","row","assigned","label","probability");
             var output=VariantScoreAnalysis.output(dir,"posterior.tsv","groups","id","assigned","label","probability")) {
            var it=table.iterator();
            for (int k:fits.keySet()) {
                int[] counts=new int[k];
                double entropy=0;
                for (int i=0;i<n;i++) {
                    int assigned=0;
                    double sum=0,largest=0,selected=-1;
                    for (int j=1;j<=k;j++) {
                        if (!it.hasNext()) throw new IOException("Incomplete posteriors");
                        var row=it.next();
                        int label=positive(field(row,"assigned"),"assigned");
                        double probability=number(field(row,"probability"),"probability");
                        if (positive(field(row,"groups"),"groups")!=k || positive(field(row,"row"),"row")!=i+1
                                || positive(field(row,"label"),"label")!=j || label>k || (j>1 && assigned!=label)
                                || probability<0 || probability>1) throw new IOException("Invalid posterior row");
                        assigned=label;
                        if (label==j) selected=probability;
                        sum+=probability;
                        largest=Math.max(largest,probability);
                        if (probability>0) entropy+=probability*Math.log(probability);
                        output.printRecord(k,ids.get(i),assigned,j,probability);
                    }
                    close(sum,1,"probability sum");
                    close(selected,largest,"maximum assignment");
                    counts[assigned-1]++;
                }
                close(fits.get(k).entropy,k==1?1:1+entropy/(n*Math.log(k)),"entropy");
                if (fits.get(k).smallest!=Arrays.stream(counts).min().orElseThrow()) throw new IOException("Incorrect class sizes");
            }
            if (it.hasNext()) throw new IOException("Unexpected posterior rows");
        }
        double min=fits.values().stream().filter(f -> eligible(n,f.smallest)).mapToDouble(Fit::bic).min().orElseThrow();
        try (var results=VariantScoreAnalysis.output(dir,"results.tsv","groups","subjects","loglik","bic","sabic",
                "entropy","smallest","eligible","lowest_eligible_bic")) {
            for (int k:fits.keySet()) {
                Fit f=fits.get(k);
                boolean ok=eligible(n,f.smallest);
                if (!ok) warnings.add("Excluded "+k+" classes from BIC ranking. A class contained less than 5% of subjects.");
                results.printRecord(k,n,f.loglik,f.bic,f.sabic,f.entropy,f.smallest,ok,ok && f.bic==min);
            }
        }
        for (String file:List.of("curves.tsv","starts.tsv")) Files.move(tmp.resolve(file),dir.resolve(file));
    }
}
