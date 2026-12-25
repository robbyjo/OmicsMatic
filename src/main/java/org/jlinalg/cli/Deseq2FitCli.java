/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.*;
import org.jlinalg.sequence.*;
import org.jlinalg.sequence.Deseq2Fit.Estimate;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Count-level Wald and nested LRT results for a complete, ordered family. */
final class Deseq2FitCli {
    private Deseq2FitCli() {}
    private static final String HELP = """
            deseq2-tools fit --counts counts.tsv --design design.tsv (--coefficient NAME | --contrast weights.tsv) --out NEW
              (--size-factors sample.tsv | --normalization-factors offsets.tsv | --size-method ratio|poscounts)
              (--dispersions fixed.tsv | --estimate-dispersions parametric|local|mean)
              [--test wald | --test lrt --reduced reduced.tsv] [--minmu 0.5]
              [--alternative greaterAbs|greaterAbs2014|greaterAbsUPSHOT|greater|less|lessAbs]
              [--lfc-threshold 0] [--filtering true] [--alpha 0.1] [--cooks true]
              [--min-replicates-for-replace off|N] [--rscript PATH --timeout 600]
            Counts and multiplicative offsets use gene followed by sample IDs. Both designs
            use sample followed by numeric terms. Include your own intercept if needed.
            Supply sample,sizeFactor and gene,dispersion in the same order as counts.
            All tables are tab-separated. Only an all-zero gene can have dispersion NA.
            For a Wald contrast supply coefficient,weight in full design order. Include
            zero weights. Inspect contrast-zeros.tsv for effects reset to zero.
            Wald options change the tested hypothesis. LRT compares both models jointly.
            Use --rscript with DESeq2 1.52.0 in R_LIBS for dispersion estimation or
            optimizer retries. If unavailable the entire family is skipped. No automatic installation.
            Replacement is off by default. To enable, use --estimate-dispersions and
            --min-replicates-for-replace 7 (integer >=3 per identical design row).
            --cooks false disables result masking only. Check WARNINGS.md, audit.tsv and refit.tsv.
            """;
    private static final String[] COLUMNS =
            {"gene","baseMean","log2FoldChange","lfcSE","stat","pvalue","padj"};
    private static final double NA = Deseq2SizeFactors.MISSING;
    private static final CSVFormat TSV = CSVFormat.TDF.builder()
            .setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();

    static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            var local = Arrays.stream(args).filter(a -> !a.equals("--no-config") && !a.equals("--no-log"))
                    .toArray(String[]::new);
            if (local.length == 0 || Arrays.equals(local,new String[]{"--help"})) {
                out.print(HELP);
                return 0;
            }
            var options = FollowupSupport.options(local,Set.of("counts","design","coefficient","contrast","dispersions",
                    "estimate-dispersions","size-method","size-factors","normalization-factors","test","reduced",
                    "alternative","lfc-threshold","filtering","alpha","cooks","minmu","min-replicates-for-replace","rscript","timeout","out"));
            return VariantScoreAnalysis.execute("deseq2-tools","fit",options,out,err,
                    (dir,manifest,warnings) -> fit(options,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". Check deseq2-tools fit --help.");
            return 2;
        }
    }

    private record Matrix(List<String> names, List<String> ids, double[][] values) {}
    private static String label(String value) throws IOException {
        if (value.isBlank() || !value.equals(value.strip()) || value.chars().anyMatch(Character::isISOControl))
            throw new IOException("Use nonblank identifiers without padding or control characters");
        return value;
    }

    private static Matrix matrix(Map<String,String> options, Map<String,Object> manifest, String key,
                                 String first, List<String> ids, List<String> columns) throws IOException {
        var pin = input(options,key);
        manifest.put(key+"_sha256",pin.sha256());
        var values = new ArrayList<double[]>();
        var seen = new LinkedHashSet<String>();
        try (var table = open(pin.path(),TSV,first)) {
            var header = table.getHeaderNames();
            if (header.size()<2 || !header.get(0).equals(first))
                throw new IOException("Start --"+key+" with "+first+" followed by numeric columns");
            var names = header.subList(1,header.size());
            for (String name : names) label(name);
            if (columns!=null && !names.equals(columns)) throw new IOException("Check --"+key+" columns and order");
            for (var row : table) {
                String id=label(field(row,first));
                int i=values.size();
                if (!seen.add(id) || (ids!=null && (i>=ids.size() || !ids.get(i).equals(id))))
                    throw new IOException("Check --"+key+" identifiers and order at row "+(i+1));
                double[] v=new double[names.size()];
                for (int j=0;j<v.length;j++) {
                    String s=field(row,names.get(j));
                    if (key.equals("counts")) {
                        if (s.isEmpty() || !s.chars().allMatch(c->c>='0' && c<='9'))
                            throw new IOException("Use nonnegative integer counts for "+id);
                        v[j]=Integer.parseInt(s);
                    } else if (key.equals("dispersions") && s.equals("NA")) v[j]=NA;
                    else {
                        v[j]=number(s,key);
                        if ((key.endsWith("-factors") || key.equals("dispersions")) && v[j]<=0)
                            throw new IOException("Supply positive "+key+" for "+id);
                    }
                }
                values.add(v);
            }
            if (values.isEmpty() || (ids!=null && ids.size()!=values.size()))
                throw new IOException("Check --"+key+" row count");
            pin.check();
            return new Matrix(List.copyOf(names),List.copyOf(seen),values.toArray(double[][]::new));
        }
    }

    private static void either(Map<String,String> o, String a, String b) {
        if (o.containsKey(a)==o.containsKey(b))
            throw new IllegalArgumentException("Supply exactly one of --"+a+" or --"+b);
    }

    private static double[] column(Matrix m) {
        return Arrays.stream(m.values).mapToDouble(v->v[0]).toArray();
    }

    private record Model(Estimate[] estimates, Set<Integer> retries) {
        Model(int genes) { this(new Estimate[genes],new LinkedHashSet<>()); }

        void fit(String name, Matrix x, Deseq2Fit fit, int[][] counts, double[][] nf,
                 double[] dispersions, double[] means, List<Integer> rows, Deseq2FitRuntime r) throws Exception {
            var retry=new ArrayList<Integer>();
            for (int i : rows) {
                if (means[i]==0) continue;
                try {
                    estimates[i]=fit.fit(counts[i],nf[i],dispersions[i]);
                } catch (ArithmeticException ex) {
                    retry.add(i);
                }
            }
            if (!retry.isEmpty()) {
                r.compute(name,"retry",x.values,counts,nf,dispersions,retry,estimates);
                retries.addAll(retry);
            }
        }
    }

    private static double mean(int[] counts, double[] factors, String gene) throws IOException {
        double sum=0, correction=0;
        for (int k=0;k<counts.length;k++) {
            double a=counts[k]/factors[k]-correction;
            double b=sum+a;
            correction=(b-sum)-a;
            sum=b;
        }
        double value=sum/counts.length;
        if (!Double.isFinite(value) || (value==0 && Arrays.stream(counts).anyMatch(v->v>0)))
            throw new IOException("Invalid normalized mean for "+gene);
        return value;
    }

    // DESeq2 1.52.0 core.R refitWithoutOutliers. The original counts and assays are retained.
    private static boolean refit(int minimum, Matrix y, Matrix x, Matrix z, Model full, Model reduced,
                                 int[][] counts, double[][] nf, double[] dispersion, double[] means,
                                 Deseq2Cooks cooks, boolean[] eligible, Deseq2FitRuntime runtime, Path dir,
                                 Map<String,Object> manifest, List<String> warnings) throws Exception {
        int n=eligible.length, samples=0, assignments=0, changed=0, newlyZero=0;
        for (boolean value : eligible) if (value) samples++;
        int[][] working=counts.clone();
        var rows=new ArrayList<Integer>();
        var header=new String[n+1];
        header[0]="gene";
        for (int k=0;k<n;k++) header[k+1]=y.names.get(k);
        try (var cells=output(dir,"replaceable.tsv","sample","replaceable");
             var values=output(dir,"replacement-counts.tsv",header);
             var flags=output(dir,"refit.tsv","gene","assignments","changed","status");
             var edits=output(dir,"replacements.tsv","gene","sample","original","replacement","cooks")) {
            for (int k=0;k<n;k++) cells.printRecord(y.names.get(k),eligible[k]);
            for (int i=0;i<counts.length;i++) {
                String id=y.ids.get(i);
                Estimate f=full.estimates[i];
                if (samples>0 && f!=null) {
                    var d=cooks.evaluate(counts[i],nf[i],f.mu(),f.hat());
                    var update=cooks.replace(counts[i],nf[i],d.distances(),eligible);
                    if (update.flagged()) {
                        working[i]=update.counts();
                        int assigned=0, different=0;
                        for (int k=0;k<n;k++) if (update.replaced()[k]) {
                            assigned++;
                            if (working[i][k]!=counts[i][k]) different++;
                            edits.printRecord(id,y.names.get(k),counts[i][k],working[i][k],show(d.distances()[k]));
                        }
                        assignments+=assigned;
                        changed+=different;
                        means[i]=mean(working[i],nf[i],id);
                        if (means[i]>0) rows.add(i);
                        else newlyZero++;
                        flags.printRecord(id,assigned,different,means[i]>0 ? "refit" : "replaced-zero");
                    }
                }
                var fields=new Object[n+1];
                fields[0]=id;
                for (int k=0;k<n;k++) fields[k+1]=working[i][k];
                values.printRecord(fields);
            }
        }
        if (!rows.isEmpty()) {
            runtime.compute("refit","refit",x.values,working,nf,dispersion,rows,null);
            // The upstream refit uses its own default minimum fitted mean.
            full.fit("refit-full",x,new Deseq2Fit(x.values,0.5),working,nf,dispersion,means,rows,runtime);
            if (reduced!=null)
                reduced.fit("refit-reduced",z,new Deseq2Fit(z.values,0.5),working,nf,dispersion,means,rows,runtime);
            manifest.put("refit_minmu",0.5);
        }
        manifest.put("min_replicates_for_replace",minimum);
        manifest.put("replaceable_samples",samples);
        manifest.put("flagged_genes",rows.size()+newlyZero);
        manifest.put("refitted_genes",rows.size());
        manifest.put("replacement_zero_genes",newlyZero);
        manifest.put("replacement_assignments",assignments);
        manifest.put("changed_counts",changed);
        warnings.add("WARNING. "+samples+" of "+n+" samples qualify for count replacement. "+
                changed+" counts changed, "+rows.size()+" genes refitted and "+newlyZero+
                " genes became all zero. Review replaceable.tsv, replacements.tsv and refit.tsv. "+
                "mu.tsv, hat.tsv and cooks.tsv retain the original fits.");
        if (samples==0) warnings.add("No design cell reaches "+minimum+
                " replicates. Check the design and technical replicate handling before interpreting the unchanged counts.");
        return !rows.isEmpty();
    }

    private static void fit(Map<String,String> o, Path dir, Map<String,Object> manifest,
                            List<String> warnings) throws Exception {
        if (List.of("size-factors","normalization-factors","size-method").stream().filter(o::containsKey).count()!=1)
            throw new IOException("Use exactly one of --size-factors, --normalization-factors or --size-method");
        either(o,"estimate-dispersions","dispersions");
        String test=o.getOrDefault("test","wald");
        boolean lrt=test.equals("lrt");
        if (!(lrt || test.equals("wald")) || lrt!=o.containsKey("reduced"))
            throw new IOException("Use --test wald or --test lrt with --reduced");
        if (lrt && (o.containsKey("alternative") || o.containsKey("lfc-threshold")))
            throw new IOException("Use alternative and threshold options only with Wald tests");
        String trend=o.get("estimate-dispersions");
        if (trend!=null && !Set.of("parametric","local","mean").contains(trend))
            throw new IOException("Use parametric, local or mean for --estimate-dispersions");
        int minimum=o.getOrDefault("min-replicates-for-replace","off").equals("off") ? 0 :
                FollowupSupport.integer(o,"min-replicates-for-replace",7,3,Integer.MAX_VALUE);
        if (minimum>0 && trend==null)
            throw new IOException("Use --estimate-dispersions for replacement. Fixed dispersions lack the family trend and prior");
        either(o,"coefficient","contrast");
        String term=o.get("coefficient");
        if (lrt && term==null)
            throw new IOException("Use --contrast with Wald tests only. Choose --coefficient for LRT");
        double minmu=FollowupSupport.number(o,"minmu",0.5);
        double alpha=FollowupSupport.number(o,"alpha",0.1);
        if (!(alpha>0 && alpha<1)) throw new IOException("Use --alpha strictly between 0 and 1");
        boolean filtering=PhmTables.flag(o,"filtering",true), mask=PhmTables.flag(o,"cooks",true);
        var wald=new Deseq2Wald.Test(Deseq2Wald.Alternative.valueOf(o.getOrDefault("alternative","greaterAbs")),
                FollowupSupport.number(o,"lfc-threshold",0),false);
        FollowupSupport.integer(o,"timeout",600,1,86400);
        Matrix y=matrix(o,manifest,"counts","gene",null,null);
        int g=y.ids.size(), n=y.names.size();
        var x=matrix(o,manifest,"design","sample",y.names,null);
        int j=term==null ? -1 : x.names.indexOf(term);
        if (term!=null && j<0) throw new IOException("Choose --coefficient from the full design column names");
        var full=new Deseq2Fit(x.values,minmu);
        Deseq2Fit.Contrast contrast=null;
        if (term==null) {
            double[] weights=column(matrix(o,manifest,"contrast","coefficient",x.names,List.of("weight")));
            contrast=full.contrast(weights);
            try (var file=output(dir,"contrast.tsv","coefficient","weight")) {
                for (int k=0;k<weights.length;k++) file.printRecord(x.names.get(k),weights[k]);
            }
        }
        var cooks=new Deseq2Cooks(x.values);
        var z=lrt ? matrix(o,manifest,"reduced","sample",y.names,null) : null;
        var small=lrt ? new Deseq2Fit(z.values,minmu) : null;
        int df=lrt ? full.nestedDegreesFreedom(small) : n-x.names.size();
        int[][] counts=new int[g][n];
        for (int i=0;i<g;i++)
            for (int k=0;k<n;k++) counts[i][k]=(int)y.values[i][k];
        double[][] nf;
        if (!o.containsKey("normalization-factors")) {
            double[] size;
            if (o.containsKey("size-method")) {
                var method=switch (o.get("size-method")) {
                    case "ratio" -> Deseq2SizeFactors.Type.RATIO;
                    case "poscounts" -> Deseq2SizeFactors.Type.POSCOUNTS;
                    default -> throw new IOException("Use --size-method ratio or poscounts");
                };
                var normalization=Deseq2SizeFactors.estimate(counts,method);
                warnings.addAll(normalization.warnings());
                if (!normalization.usableForFit())
                    throw new IOException("Undefined size factors. Review zero counts and the normalization method");
                size=normalization.factors();
            } else size=column(matrix(o,manifest,"size-factors","sample",y.names,List.of("sizeFactor")));
            try (var file=output(dir,"size-factors.tsv","sample","sizeFactor")) {
                for (int i=0;i<n;i++) file.printRecord(y.names.get(i),size[i]);
            }
            nf=new double[g][];
            Arrays.fill(nf,size);
        } else nf=matrix(o,manifest,"normalization-factors","gene",y.ids,y.names).values;
        double[] dispersion=trend==null ?
                column(matrix(o,manifest,"dispersions","gene",y.ids,List.of("dispersion"))) : new double[g];
        double[] mean=new double[g];
        for (int i=0;i<g;i++) {
            mean[i]=mean(counts[i],nf[i],y.ids.get(i));
            if (trend==null && mean[i]>0 && Double.isNaN(dispersion[i]))
                throw new IOException("Supply a dispersion for "+y.ids.get(i));
        }
        var fit=new Model(g);
        var reduced=lrt ? new Model(g) : null;
        var rows=java.util.stream.IntStream.range(0,g).boxed().toList();
        boolean[] eligible=minimum>0 ? cooks.replaceable(minimum) : null;
        Estimate[] original;
        boolean refitted;
        try (var runtime=new Deseq2FitRuntime(o,dir,manifest,warnings,minmu)) {
            if (trend!=null) runtime.compute("dispersion",trend,x.values,counts,nf,dispersion,rows,null);
            fit.fit("full",x,full,counts,nf,dispersion,mean,rows,runtime);
            if (lrt) reduced.fit("reduced",z,small,counts,nf,dispersion,mean,rows,runtime);
            original=minimum>0 ? fit.estimates.clone() : fit.estimates;
            refitted=minimum>0 && refit(minimum,y,x,z,fit,reduced,counts,nf,dispersion,mean,
                    cooks,eligible,runtime,dir,manifest,warnings);
        }
        var states=new String[g];
        double[] stat=new double[g], pv=new double[g], effect=new double[g], se=new double[g];
        String[] header=new String[n+1];
        header[0]="gene";
        for (int k=0;k<n;k++) header[k+1]=y.names.get(k);
        int excluded=0, zeros=0, negative=0, zeroed=0;
        try (var mu=output(dir,"mu.tsv",header);
             var hat=output(dir,"hat.tsv",header);
             var distance=output(dir,"cooks.tsv",header);
             var resets=contrast==null ? null : output(dir,"contrast-zeros.tsv","gene");
             var disp=output(dir,"dispersions.tsv","gene","dispersion");
             var diag=output(dir,"diagnostics.tsv","gene","maxCooks","deviance","iterations")) {
            for (int i=0;i<g;i++) {
                String id=y.ids.get(i);
                var f=fit.estimates[i];
                disp.printRecord(id,show(dispersion[i]));
                if (f==null) {
                    zeros++;
                    states[i]="zero";
                    stat[i]=pv[i]=NA;
                    double maximum=NA;
                    if (refitted) {
                        double[] missing=new double[n];
                        Arrays.fill(missing,Double.NaN);
                        maximum=cooks.maskedMaximum(missing,eligible);
                    }
                    diag.printRecord(id,show(maximum),"NA","NA");
                    for (var file : List.of(mu,hat,distance)) file.printRecord(row(id,n,null));
                    continue;
                }
                var first=original[i];
                var d=cooks.evaluate(counts[i],nf[i],first.mu(),first.hat());
                mu.printRecord(row(id,n,first.mu()));
                hat.printRecord(row(id,n,first.hat()));
                distance.printRecord(row(id,n,d.distances()));
                double maximum=refitted ? cooks.maskedMaximum(d.distances(),eligible) : d.maximum();
                boolean newlyZero=mean[i]==0;
                boolean cleared=newlyZero && refitted;
                diag.printRecord(id,show(maximum),cleared ? "NA" : -2*f.logLikelihood(),cleared ? "NA" : f.iterations());
                if (newlyZero) {
                    // results() applies this override after Cook's masking and before filtering.
                    effect[i]=se[i]=stat[i]=0;
                    pv[i]=1;
                    states[i]="replaced-zero";
                    continue;
                }
                if (contrast==null) {
                    effect[i]=f.beta()[j];
                    se[i]=f.se()[j];
                } else {
                    var c=contrast.evaluate(f,counts[i],nf[i],dispersion[i]);
                    effect[i]=c.effect();
                    se[i]=c.se();
                    if (c.zeroed()) {
                        resets.printRecord(id);
                        zeroed++;
                    }
                }
                if (lrt) {
                    var t=Deseq2Fit.likelihoodRatio(f,reduced.estimates[i],df);
                    stat[i]=t.statistic();
                    pv[i]=t.pvalue();
                    if (stat[i]<0) negative++;
                } else {
                    var t=wald.evaluate(effect[i],se[i],df);
                    stat[i]=t.statistic();
                    pv[i]=t.pvalue();
                }
                states[i]="tested";
                if (mask && maximum>cooks.cutoff()) {
                    pv[i]=NA;
                    states[i]="cooks";
                    excluded++;
                }
            }
        }
        double[] adj;
        if (filtering) {
            var result=Deseq2IndependentFiltering.filter152(mean,pv,alpha);
            adj=result.adjusted();
            manifest.put("filter_base_mean",result.selectedCutoff());
            manifest.put("filter_theta",result.selectedTheta());
        } else adj=Deseq2IndependentFiltering.adjustAtCutoff(mean,pv,0);
        int kept=0, filtered=0;
        try (var results=output(dir,"results.tsv",COLUMNS);
             var selected=output(dir,"selected.tsv",COLUMNS);
             var audit=output(dir,"audit.tsv","gene","status","full_retry","reduced_retry","filtered","selected")) {
            for (int i=0;i<g;i++) {
                Estimate f=fit.estimates[i];
                Object[] fields={y.ids.get(i),mean[i],f==null ? "NA" : effect[i],f==null ? "NA" : se[i],
                        show(stat[i]),show(pv[i]),show(adj[i])};
                results.printRecord(fields);
                boolean pass=adj[i]<alpha;
                if (pass) { selected.printRecord(fields); kept++; }
                boolean drop=Double.isFinite(pv[i]) && Double.isNaN(adj[i]);
                if (drop) filtered++;
                audit.printRecord(y.ids.get(i),states[i],fit.retries.contains(i),
                        lrt && reduced.retries.contains(i),drop,pass);
            }
        }
        if (lrt) warnings.add("LRT P values compare the full and reduced models with "+df+
                " degrees of freedom. The displayed coefficient is "+term+". Check both designs.");
        if (negative>0) warnings.add("WARNING. "+negative+" negative likelihood gains retained with P=1. Check both fits.");
        if (zeros+excluded+filtered>0) warnings.add("WARNING. "+zeros+" all-zero rows, "+excluded+
                " Cook's exclusions and "+filtered+" independent filtering exclusions. Review audit.tsv.");
        if (!mask || cooks.eligibleSamples()==0)
            warnings.add("Cook's exclusion "+(!mask ? "disabled" : "has no eligible replicated design cells")+
                    ". Inspect cooks.tsv before interpreting results.");
        if (wald.alternative()==Deseq2Wald.Alternative.greaterAbsUPSHOT)
            warnings.add("Check the UPSHOT assumption of a unimodal effect distribution within the threshold interval.");
        manifest.put("engine",manifest.containsKey("worker_sha256") ? "Java + DESeq2 1.52.0" : "Java");
        manifest.put("test",test);
        if (contrast==null) manifest.put("coefficient",term);
        else {
            manifest.put("contrast_zeroed",zeroed);
            if (zeroed>0) warnings.add("WARNING. "+zeroed+" effects set to zero by the DESeq2 numeric contrast rule. "+
                    "Inspect contrast-zeros.tsv, the design and contrast weights before interpreting these tests.");
        }
        if (!lrt) {
            manifest.put("alternative",wald.alternative().name());
            manifest.put("lfc_threshold",wald.threshold());
        }
        manifest.put("full_retries",fit.retries.size());
        manifest.put("reduced_retries",lrt ? reduced.retries.size() : 0);
        manifest.put("minmu",minmu);
        manifest.put("cooks_cutoff",cooks.cutoff());
        manifest.put("cooks_eligible_samples",cooks.eligibleSamples());
        manifest.put("cooks_exclusions",excluded);
        manifest.put("alpha",alpha);
        manifest.put("adjustment","BH");
        manifest.put("independent_filtering",filtering);
        manifest.put("rows",g);
        manifest.put("selected",kept);
        if (lrt) manifest.put("lrt_df",df);
    }

    private static Object show(double value) {
        if (Double.isNaN(value)) return "NA";
        if (Double.isInfinite(value)) return value>0 ? "Inf" : "-Inf";
        return value;
    }
    private static Object[] row(String id,int n,double[] values) {
        Object[] fields=new Object[n+1];
        fields[0]=id;
        for (int j=0;j<n;j++) fields[j+1]=values==null ? "NA" : show(values[j]);
        return fields;
    }
}
