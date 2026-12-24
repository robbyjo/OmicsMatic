/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.jlinalg.stats.MixedComparisons;
import org.jlinalg.stats.MixedComparisons.Difference;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Repeated measurements or crossed blocks. No imputation or inferred pairing. */
final class MixedFactorial {
    private MixedFactorial() {}
    private record Entry(int subject, int a, int b) {}
    private record Row(Entry key, double value) {}
    private record Pair(String family, String first, String second, Difference d) {}
    private static final class Cell {
        int n;
        double mean, ss;
        void add(double x) {
            double delta=x-mean;
            mean+=delta/++n;
            ss+=delta*(x-mean);
        }
        double variance() { return ss/(n-1); }
    }

    private static String choice(Map<String,String> opts,String key,String... choices) throws IOException {
        String v=opts.getOrDefault(key,choices[0]);
        if (!Arrays.asList(choices).contains(v))
            throw new IOException("Use --"+key+" "+String.join(" or ",choices));
        return v;
    }
    private static int index(Map<String,Integer> levels,String key) throws IOException {
        if (key.equals("NA") || !key.equals(key.strip()) || key.chars().anyMatch(Character::isISOControl))
            throw new IOException("Use exact unpadded subject and factor labels. Reserve NA for missing responses");
        return levels.computeIfAbsent(key,k->levels.size());
    }

    static void run(Path file,Path dir,Map<String,String> opts,Map<String,Object> meta,
                    List<String> warnings,double alpha) throws IOException {
        boolean block=choice(opts,"design","matched","block").equals("block");
        boolean boundary=choice(opts,"boundary","fail","legacy").equals("legacy");
        String df=choice(opts,"df","satterthwaite","kenward-roger","legacy");
        String compare=choice(opts,"compare","none","A","B","cells","A-within-B","B-within-A");
        String adjust=choice(opts,"adjust","tukey","none","sidak","bonferroni","holm","holm-sidak");
        boolean joint=choice(opts,"family","separate","joint").equals("joint");
        boolean welch=choice(opts,"posthoc","model","observed-welch").equals("observed-welch");
        if (compare.equals("none") && (opts.containsKey("adjust") || opts.containsKey("family") || opts.containsKey("posthoc")))
            throw new IOException("Specify --compare before selecting a comparison method");
        if (welch && (block || !compare.equals("A-within-B")))
            throw new IOException("Observed Welch comparisons require independent groups and --compare A-within-B");
        if (joint && !compare.contains("-within-"))
            throw new IOException("Use --family joint with A-within-B or B-within-A");
        if (joint && adjust.equals("tukey"))
            throw new IOException("Choose a step-down, Sidak or Bonferroni adjustment for a joint set of simple comparisons");

        var subjects=new LinkedHashMap<String,Integer>();
        var aLevels=new LinkedHashMap<String,Integer>();
        var bLevels=new LinkedHashMap<String,Integer>();
        var membership=new HashMap<Integer,Integer>();
        var rows=new ArrayList<Row>();
        var keys=new HashSet<Entry>();
        int explicit=0;
        var tsv=CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();
        try (var table=open(file,tsv,"subject","A","B","value")) {
            if (!table.getHeaderNames().equals(List.of("subject","A","B","value")))
                throw new IOException("Supply exactly subject, A, B, value in that order");
            for (var line:table) {
                int s=index(subjects,field(line,"subject"));
                int a=index(aLevels,field(line,"A")), b=index(bLevels,field(line,"B"));
                var k=new Entry(s,a,b);
                if (!keys.add(k)) throw new IOException("Duplicate subject and cell at row "+line.getRecordNumber());
                if (!block && membership.computeIfAbsent(s,id->a)!=a)
                    throw new IOException("Subject belongs to multiple groups. Check matching or use --design block for crossed experiments");
                String text=field(line,"value");
                if (text.equals("NA")) explicit++;
                else rows.add(new Row(k,number(text,"value")));
            }
        }
        int na=aLevels.size(),nb=bLevels.size(),n=rows.size();
        if (na==0 || nb==0 || (long)na*nb>256 || (long)n*na*nb>10000000L)
            throw new IOException("Use a nonempty design with up to 256 cells and 10 million fixed-design entries");
        if (!block && nb<2) throw new IOException("Matched subjects need at least two levels of B");
        int p=na*nb;
        int[] count=new int[subjects.size()], expected=new int[na];
        for (int s=0;s<count.length;s++) if (!block) expected[membership.get(s)]++;
        if (block) Arrays.fill(expected,count.length);
        double[] y=new double[n];
        int[] cell=new int[n],group=new int[n];
        Cell[] sample=new Cell[p];
        Arrays.setAll(sample,i->new Cell());
        for (int i=0;i<n;i++) {
            Row r=rows.get(i);
            int id=r.key.a*nb+r.key.b;
            y[i]=r.value;
            cell[i]=id;
            group[i]=r.key.subject;
            count[group[i]]++;
            sample[id].add(r.value);
        }
        for (Cell c:sample) if (c.n==0) throw new IOException("At least one A by B cell has no observations");
        int missing=0, singleton=0;
        for (int m:count) {
            if (m==0) throw new IOException("An entire subject has missing values. Verify the intended roster");
            if (m==1) singleton++;
            missing+=(block?p:nb)-m;
        }
        var model=new RandomInterceptFit(y,cell,group,p,count.length,block?1:na,df,boundary,warnings);
        var fit=model.fit;
        warnings.add("Check subject identities, random-intercept covariance and missingness before interpretation. "
                +"The fit uses all observed responses, with no imputation or sphericity correction.");
        if (missing>0) warnings.add("WARNING. "+missing+" missing measurements, including "+explicit+
                " explicit NA entries. "+singleton+" subjects have one observation. Check subjects.tsv and rule out informative dropout.");
        if (model.method.equals("legacy"))
            warnings.add("WARNING. Legacy denominator df use the design and can misstate uncertainty with incomplete observations.");
        meta.put("engine","Java Gaussian REML");
        meta.put("df_used",model.method);
        meta.put("missing",missing);
        meta.put("explicit_na",explicit);
        meta.put("observed",n);
        meta.put("singular",fit.singular());
        var as=List.copyOf(aLevels.keySet());
        var bs=List.copyOf(bLevels.keySet());
        try (var report=output(dir,"model.tsv","observed","subjects","missing","random_variance","residual_variance",
                "log_likelihood","df_method","singular");
             var membershipTable=output(dir,"subjects.tsv","subject","A","observed","missing");
             var summary=output(dir,"cells.tsv","A","B","observed","missing","estimate","se");
             var raw=output(dir,"observed.tsv","A","B","n","mean","sd");
             var omnibus=output(dir,"anova.tsv","term","df","error_df","F","p","scale")) {
            report.printRecord(n,count.length,missing,fit.groupVariance(),fit.residualVariance(),
                    fit.logLikelihood(),model.method,fit.singular());
            for (var item:subjects.entrySet()) {
                int s=item.getValue();
                membershipTable.printRecord(item.getKey(),block?"*":as.get(membership.get(s)),count[s],(block?p:nb)-count[s]);
            }
            for (int k=0;k<p;k++) {
                var c=sample[k];
                summary.printRecord(as.get(k/nb),bs.get(k%nb),c.n,expected[k/nb]-c.n,fit.beta()[k],
                        Math.sqrt(model.covariance.getEntry(k,k)));
                raw.printRecord(as.get(k/nb),bs.get(k%nb),c.n,c.mean,c.n>1 ? Math.sqrt(c.variance()) : "NA");
            }
            for (String term:List.of("A","B","A:B")) {
                double[][] rowsL=hypothesis(term,na,nb);
                if (rowsL.length==0) continue;
                var result=model.test(rowsL);
                omnibus.printRecord(term,rowsL.length,result.denominator(),result.statistic(),result.p(),result.scale());
            }
        }
        if (!compare.equals("none")) {
            compare(dir,model,as,bs,sample,compare,welch,joint,adjust,alpha,warnings);
            meta.put("comparison_estimates",welch?"observed groups with Welch df":"mixed model");
            meta.put("adjustment",adjust);
        }
    }

    /** Reference differences to the last level. Other-factor means receive equal weights. */
    static double[][] hypothesis(String term,int a,int b) {
        int nx=term.equals("B")?1:a-1, ny=term.equals("A")?1:b-1;
        double[][] h=new double[nx*ny][a*b];
        for (int i=0;i<nx;i++) for (int j=0;j<ny;j++) {
            for (int k=0;k<a;k++) for (int l=0;l<b;l++) {
                double x=term.equals("B") ? 1.0/a : k==i ? 1 : k==a-1 ? -1 : 0;
                double y=term.equals("A") ? 1.0/b : l==j ? 1 : l==b-1 ? -1 : 0;
                h[i*ny+j][k*b+l]=x*y;
            }
        }
        return h;
    }

    private static void compare(Path dir,RandomInterceptFit m,List<String> as,List<String> bs,Cell[] sample,
                                String compare,boolean welch,boolean joint,String adjust,double alpha,
                                List<String> warnings) throws IOException {
        int a=as.size(),b=bs.size();
        boolean alongA=compare.startsWith("A"), simple=compare.contains("-within-"), cells=compare.equals("cells");
        int levels=cells ? a*b : alongA ? a : b;
        if (levels<2) throw new IOException("Select a comparison dimension with at least two levels");
        int strata=!simple ? 1 : alongA ? b : a;
        if (welch) warnings.add("Observed Welch comparisons use independent groups at each visit. "
                +"They ignore the fitted means and covariance. Tukey adjustment here gives Games-Howell comparisons.");
        if (!welch && adjust.equals("tukey"))
            warnings.add("Studentized-range inference is approximate for unequal precision or correlated means.");
        if (adjust.startsWith("holm"))
            warnings.add("Step-down adjustment applies to P values. The confidence limits are pointwise.");
        if (adjust.contains("sidak"))
            warnings.add("Sidak uses the independent-tests formula. Review dependence between comparisons.");
        if (!joint && strata>1) warnings.add("Multiplicity adjustment applies separately within each stratum.");
        var all=new ArrayList<Pair>();
        try (var pairs=output(dir,"pairs.tsv","family","first","second","difference","se","df","t",
                    "p","adjusted","lower","upper");
             var means=output(dir,"means.tsv","family","level","estimate","se")) {
            for (int s=0;s<strata;s++) {
                String family=simple ? (alongA?"B="+bs.get(s):"A="+as.get(s)) : compare;
                var labels=new ArrayList<String>();
                double[][] x=new double[levels][a*b];
                for (int i=0;i<levels;i++) {
                    if (cells) {
                        labels.add("cell"+(i+1));
                        x[i][i]=1;
                    } else {
                        labels.add((alongA?as:bs).get(i));
                        int size=alongA?b:a;
                        for (int j=0;j<size;j++) if (!simple || j==s)
                            x[i][alongA?i*b+j:j*b+i]=simple ? 1 : 1.0/size;
                    }
                    if (welch) {
                        Cell c=sample[i*b+s];
                        if (c.n<2) throw new IOException("Observed Welch comparisons need two subjects per group at every visit");
                        means.printRecord(family,labels.get(i),c.mean,Math.sqrt(c.variance()/c.n));
                    } else means.printRecord(family,labels.get(i),m.estimate(x[i]),Math.sqrt(m.variance(x[i])));
                }
                for (int i=0;i<levels;i++) for (int j=i+1;j<levels;j++) {
                    Difference d;
                    if (welch) {
                        Cell left=sample[i*b+s],right=sample[j*b+s];
                        d=MixedComparisons.welch(left.n,left.mean,left.variance(),right.n,right.mean,right.variance());
                    } else {
                        double[] r=x[i].clone();
                        for (int k=0;k<r.length;k++) r[k]-=x[j][k];
                        d=new Difference(m.estimate(r),Math.sqrt(m.variance(r)),m.degrees(r));
                    }
                    all.add(new Pair(family,labels.get(i),labels.get(j),d));
                }
                if (!joint || s==strata-1) {
                    var result=MixedComparisons.adjust(all.stream().map(Pair::d).toList(),levels,adjust,alpha);
                    for (int i=0;i<all.size();i++) {
                        var pair=all.get(i);
                        var d=pair.d;
                        var adjusted=result.get(i);
                        pairs.printRecord(pair.family,pair.first,pair.second,d.estimate(),d.se(),d.df(),d.t(),
                                d.p(),adjusted.adjusted(),adjusted.lower(),adjusted.upper());
                    }
                    all.clear();
                }
            }
        }
    }
}
