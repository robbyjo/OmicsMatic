/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;
import org.apache.commons.math3.distribution.TDistribution;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.RealMatrix;
import org.apache.commons.math3.linear.SingularValueDecomposition;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P181, regular PCA and optional residual phenotypes on quantified feature matrices. */
final class LaddrCli {
    private LaddrCli() {}
    private static final String HELP="""
            laddr fit --input bins.tsv[.gz] --out NEW [--variance 0.8 --max-pcs 16]
            laddr transform --input bins.tsv[.gz] --model model.tsv --out NEW
              Both accept --min-expressed 0.5, --depths totals.tsv and --kdp known.tsv [--kdp-pcs 4].
              Use gene_id, bin_id then sample columns in ascending gene order. Supply normalized
              values, or mean bin coverage with --depths (sample_id, total). Known phenotypes use
              gene_id, phenotype_id and sample columns. All inputs are numerical TSV matrices.
              SKIP3 missing input. FAIL2 invalid matrix or options. See docs/literature/laddr.md.
            """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            boolean fit=args[0].equals("fit");
            if (!fit && !args[0].equals("transform")) throw new IllegalArgumentException("Choose fit or transform");
            var allowed=new HashSet<>(Set.of("input","depths","kdp","kdp-pcs","min-expressed","out"));
            allowed.addAll(fit ? List.of("variance","max-pcs") : List.of("model"));
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("laddr",args[0],opt,out,err,
                    (dir,m,w)->execute(fit,opt,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See laddr --help.");
            return 2;
        }
    }

    private static void check(boolean valid,String message) {
        if (!valid) throw new IllegalArgumentException(message);
    }

    /** Streaming merge of gene-sorted input and reusable loading tables. */
    private static final class Groups {
        private final Iterator<CSVRecord> rows;
        private CSVRecord next;
        private String id;

        Groups(CSVParser parser) throws IOException {
            rows=parser.iterator();
            advance();
        }

        private void advance() throws IOException {
            next=rows.hasNext() ? rows.next() : null;
            id=next==null ? null : field(next,"gene_id");
        }

        List<CSVRecord> take() throws IOException {
            String gene=id;
            var batch=new ArrayList<CSVRecord>();
            while (next!=null && id.equals(gene)) {
                batch.add(next);
                advance();
            }
            check(id==null || gene.compareTo(id)<0,"Sort genes lexicographically. Check "+gene);
            return batch;
        }
    }

    private static double[] numeric(CSVRecord row,List<String> samples) throws IOException {
        double[] values=new double[samples.size()];
        for (int i=0;i<values.length;i++) {
            String sample=samples.get(i);
            values[i]=number(field(row,sample),sample);
        }
        return values;
    }

    private static double[] depths(Path file,List<String> samples) throws IOException {
        var totals=new HashMap<String,Double>();
        try (var table=open(file,"sample_id","total")) {
            for (var row:table) {
                double total=number(field(row,"total"),"total");
                String id=field(row,"sample_id");
                check(total>0 && totals.putIfAbsent(id,total)==null,"Positive unique totals required for "+id);
            }
        }
        check(totals.keySet().equals(new HashSet<>(samples)),"Match --depths to the input samples");
        double[] sorted=totals.values().stream().mapToDouble(Double::doubleValue).sorted().toArray();
        int k=sorted.length/2;
        double median=sorted.length%2==1 ? sorted[k] : sorted[k-1]/2+sorted[k]/2;
        double[] factors=new double[samples.size()];
        for (int i=0;i<factors.length;i++) {
            factors[i]=totals.get(samples.get(i))/median;
            check(factors[i]>0 && Double.isFinite(factors[i]),"Invalid relative total for "+samples.get(i));
        }
        return factors;
    }

    private static double mean(double[] row) {
        double sum=0;
        for (double x:row) sum+=x;
        double value=sum/row.length;
        check(Double.isFinite(value),"Non-finite matrix mean. Check input scales");
        return value;
    }

    private static boolean variable(double[] row) {
        for (double x:row) if (x!=row[0]) return true;
        return false;
    }

    private static SingularValueDecomposition svd(double[][] a) {
        for (var row:a) for (double x:row) check(Double.isFinite(x),"Non-finite matrix. Check input scales");
        return new SingularValueDecomposition(new Array2DRowRealMatrix(a,false));
    }

    private static Map<String,List<double[]>> known(Path file,List<String> samples,int pcs)
            throws IOException {
        var labels=new ArrayList<String>();
        var values=new ArrayList<double[]>();
        try (var table=open(file,"gene_id","phenotype_id")) {
            var names=table.getHeaderNames();
            check(names.size()==samples.size()+2 && names.containsAll(samples),"Match --kdp to the input samples");
            for (var row:table) {
                field(row,"phenotype_id");
                labels.add(field(row,"gene_id"));
                values.add(numeric(row,samples));
            }
        }
        check(!values.isEmpty(),"Empty --kdp matrix");
        int n=samples.size();
        if (pcs>0) {
            check(pcs<values.size() && pcs<n,"Choose --kdp-pcs below the sample and phenotype counts");
            // Use centered, unscaled phenotypes. The leading U columns span the PC covariates.
            double[][] x=new double[n][values.size()];
            for (int j=0;j<values.size();j++) {
                double[] row=values.get(j);
                double mu=mean(row);
                for (int i=0;i<n;i++) x[i][j]=row[i]-mu;
            }
            var decomp=svd(x);
            check(pcs<decomp.getRank(),"Reduce --kdp-pcs to preserve residual phenotype rank");
            var u=decomp.getU();
            for (int j=0;j<values.size();j++) {
                double[] row=values.get(j);
                if (!variable(row)) continue;
                for (int i=0;i<n;i++) row[i]=x[i][j];
                for (int k=0;k<pcs;k++) {
                    double score=0;
                    for (int i=0;i<n;i++) score+=x[i][j]*u.getEntry(i,k);
                    for (int i=0;i<n;i++) row[i]-=score*u.getEntry(i,k);
                }
            }
        }
        var byGene=new HashMap<String,List<double[]>>();
        for (int j=0;j<values.size();j++) if (variable(values.get(j)))
            byGene.computeIfAbsent(labels.get(j),g->new ArrayList<>()).add(values.get(j));
        return byGene;
    }

    /** Cache one full OLS design per gene. Each bin gets its own two-sided screen and refit. */
    private record Regression(double[][] x,RealMatrix inverse,double[] norms,int df,TDistribution t) {
        static Regression prepare(List<double[]> kdp,int n) {
            double[][] x=new double[n][kdp.size()+1];
            for (int i=0;i<n;i++) {
                x[i][0]=1;
                for (int j=0;j<kdp.size();j++) x[i][j+1]=kdp.get(j)[i];
            }
            var full=svd(x);
            int df=n-full.getRank();
            check(df>0,"KDP regression has no residual degrees of freedom. Supply more samples or fewer predictors");
            var inverse=full.getSolver().getInverse();
            double[] norms=new double[kdp.size()+1];
            for (int j=1;j<norms.length;j++) for (double v:inverse.getRow(j)) norms[j]+=v*v;
            return new Regression(x,inverse,norms,df,new TDistribution(df));
        }

        int residualize(double[] y) {
            int n=y.length;
            double[] beta=inverse.operate(y);
            double rss=0;
            for (int i=0;i<n;i++) {
                double diff=y[i];
                for (int j=0;j<beta.length;j++) diff-=x[i][j]*beta[j];
                rss+=diff*diff;
            }
            var keep=new ArrayList<Integer>();
            for (int j=1;j<beta.length;j++) {
                double se=Math.sqrt(norms[j]*rss/df);
                if (se==0 ? beta[j]!=0 : 2*t.cumulativeProbability(-Math.abs(beta[j])/se)<0.01) keep.add(j);
            }
            if (!keep.isEmpty()) {
                double[][] reduced=new double[n][keep.size()+1];
                for (int i=0;i<n;i++) {
                    reduced[i][0]=1;
                    for (int j=0;j<keep.size();j++) reduced[i][j+1]=x[i][keep.get(j)];
                }
                double[] coeff=svd(reduced).getSolver().getInverse().operate(y);
                for (int i=0;i<n;i++) {
                    double fitted=coeff[0];
                    for (int j=1;j<coeff.length;j++) fitted+=coeff[j]*reduced[i][j];
                    y[i]-=fitted;
                }
            }
            return keep.size();
        }
    }

    private record Feature(String bin,double mean,double sd,double center) {}
    private record PC(double singular,double ratio,double[] weights) {}
    private record Model(List<Feature> features,List<PC> pcs) {}

    private static Model train(Map<String,double[]> bins,int n,int cap,double cutoff) {
        var features=new ArrayList<Feature>();
        var columns=new ArrayList<double[]>();
        for (var entry:bins.entrySet()) {
            double[] values=entry.getValue();
            if (!variable(values)) continue;
            double mu=mean(values), ss=0;
            for (double v:values) ss+=(v-mu)*(v-mu);
            double sd=Math.sqrt(ss/n);
            check(Double.isFinite(sd) && sd>0,"Unrepresentable bin standard deviation. Check scales");
            double[] z=new double[n];
            for (int i=0;i<n;i++) z[i]=(values[i]-mu)/sd;
            features.add(new Feature(entry.getKey(),mu,sd,mean(z)));
            columns.add(z);
        }
        if (features.isEmpty()) return null;
        double[][] x=new double[n][features.size()];
        for (int j=0;j<features.size();j++) {
            for (int i=0;i<n;i++) x[i][j]=columns.get(j)[i]-features.get(j).center;
        }
        var decomp=svd(x);
        double[] d=decomp.getSingularValues();
        double total=0;
        for (double s:d) total+=s*s;
        check(total>0 && Double.isFinite(total),"Degenerate PCA spectrum");
        var pcs=new ArrayList<PC>();
        double cumulative=0;
        var v=decomp.getV();
        for (int i=0;i<d.length && (cap==0 || i<cap);i++) {
            double[] w=v.getColumn(i);
            int largest=0;
            for (int j=1;j<w.length;j++) if (Math.abs(w[j])>Math.abs(w[largest])) largest=j;
            if (w[largest]<0) for (int j=0;j<w.length;j++) w[j]=-w[j];
            double ratio=d[i]*d[i]/total;
            pcs.add(new PC(d[i],ratio,w));
            cumulative+=ratio;
            // sklearn's fractional n_components uses searchsorted(..., side="right").
            if (cutoff>0 && cutoff<1 && cumulative>cutoff) break;
        }
        return new Model(features,pcs);
    }

    private static final String[] MODEL={"gene_id","PC","bin_id","mean","std","center","loading",
            "singular_value","variance_ratio","kdp_pcs"};

    private static Model restore(List<CSVRecord> rows,int adjustment) throws IOException {
        var unique=new HashSet<String>();
        var features=new ArrayList<Feature>();
        var pcs=new ArrayList<PC>();
        int offset=0;
        double sum=0;
        while (offset<rows.size()) {
            String name="PC"+(pcs.size()+1);
            var first=rows.get(offset);
            double singular=number(field(first,"singular_value"),"singular_value");
            double ratio=number(field(first,"variance_ratio"),"variance_ratio");
            sum+=ratio;
            check(singular>=0 && ratio>=0 && sum<=1.00000001,"Invalid PCA spectrum");
            if (pcs.isEmpty()) check(singular>0 && ratio>0,"Missing leading variance in model");
            else {
                PC firstPC=pcs.get(0), previous=pcs.get(pcs.size()-1);
                double relative=singular/firstPC.singular;
                check(singular<=previous.singular && Math.abs(firstPC.ratio*relative*relative-ratio)<1e-8,
                        "Misordered or inconsistent model spectrum");
            }
            var weights=new ArrayList<Double>();
            double norm=0;
            while (offset<rows.size() && field(rows.get(offset),"PC").equals(name)) {
                var row=rows.get(offset++);
                var feature=new Feature(field(row,"bin_id"),number(field(row,"mean"),"mean"),
                        number(field(row,"std"),"std"),number(field(row,"center"),"center"));
                check(feature.sd>0 && Integer.parseInt(field(row,"kdp_pcs"))==adjustment,
                        "Check model scales and use the same --kdp / --kdp-pcs settings");
                check(number(field(row,"singular_value"),"singular_value")==singular &&
                        number(field(row,"variance_ratio"),"variance_ratio")==ratio,"Inconsistent component statistics");
                if (pcs.isEmpty()) {
                    check(unique.add(feature.bin),"Duplicate model feature "+feature.bin);
                    features.add(feature);
                } else check(weights.size()<features.size() && features.get(weights.size()).equals(feature),
                        "Inconsistent features for "+name);
                double w=number(field(row,"loading"),"loading");
                weights.add(w);
                norm+=w*w;
            }
            check(!weights.isEmpty() && weights.size()==features.size() && Math.abs(norm-1)<1e-7,
                    "Check ordered, complete unit loadings for "+name);
            double[] w=weights.stream().mapToDouble(Double::doubleValue).toArray();
            for (PC pc:pcs) {
                double product=0;
                for (int j=0;j<w.length;j++) product+=w[j]*pc.weights[j];
                check(Math.abs(product)<1e-7,"Model components are not orthogonal");
            }
            pcs.add(new PC(singular,ratio,w));
        }
        return new Model(features,pcs);
    }

    private static int project(String gene,Model model,Map<String,double[]> bins,int n,int adjustment,
            VariantScoreAnalysis.TableWriter modelOut,VariantScoreAnalysis.TableWriter phenotypes,
            VariantScoreAnalysis.TableWriter spectrum) throws IOException {
        int count=0;
        double cumulative=0;
        for (var component:model.pcs) {
            String name="PC"+(++count);
            double[] scores=new double[n];
            for (int j=0;j<model.features.size();j++) {
                var f=model.features.get(j);
                double w=component.weights[j];
                if (modelOut!=null) modelOut.printRecord(gene,name,f.bin,f.mean,f.sd,f.center,w,
                        component.singular,component.ratio,adjustment);
                double[] values=bins.get(f.bin);
                check(values!=null,"Missing training feature "+gene+" "+f.bin);
                for (int i=0;i<n;i++) scores[i]+=((values[i]-f.mean)/f.sd-f.center)*w;
            }
            Object[] record=new Object[n+2];
            record[0]=gene;
            record[1]=name;
            for (int i=0;i<n;i++) {
                check(Double.isFinite(scores[i]),"Invalid projection for "+gene);
                record[i+2]=scores[i];
            }
            phenotypes.printRecord(record);
            cumulative+=component.ratio;
            spectrum.printRecord(gene,name,component.singular,component.ratio,cumulative);
        }
        return count;
    }

    private static void execute(boolean fit,Map<String,String> opt,Path dir,Map<String,Object> manifest,
            List<String> warnings) throws IOException {
        var pins=new LinkedHashMap<String,Pin>();
        for (String key:List.of("input","model","depths","kdp")) {
            if (key.equals("input") || (!fit && key.equals("model")) || opt.containsKey(key)) {
                Pin pin=input(opt,key);
                pins.put(key,pin);
                manifest.put(key+"_sha256",pin.sha256());
            }
        }
        double cutoff=FollowupSupport.number(opt,"variance",0.8);
        double minimum=FollowupSupport.number(opt,"min-expressed",0.5);
        int cap=FollowupSupport.integer(opt,"max-pcs",16,0,Integer.MAX_VALUE);
        check(minimum>=0 && minimum<=1 && cutoff>=0 && cutoff<=1,"Use fractions in [0,1]");
        check(pins.containsKey("kdp") || !opt.containsKey("kdp-pcs"),"--kdp-pcs requires --kdp");
        int adjustment=pins.containsKey("kdp") ? FollowupSupport.integer(opt,"kdp-pcs",4,0,Integer.MAX_VALUE) : -1;
        int retained=0, low=0, constant=0, absent=0, unmatched=0, directions=0, ambiguous=0, corrected=0;
        try (var matrix=open(pins.get("input").path(),"gene_id","bin_id");
             var source=fit ? null : open(pins.get("model").path(),MODEL)) {
            List<String> names=matrix.getHeaderNames();
            check(names.get(0).equals("gene_id") && names.get(1).equals("bin_id"),"Start --input with gene_id and bin_id");
            var samples=names.subList(2,names.size());
            int n=samples.size();
            check(n>=(fit ? 2 : 1),"Supply sample columns and at least two samples to fit");
            check(!samples.contains("PC") && !samples.contains("phenotype_id") && samples.stream().noneMatch(String::isBlank),
                    "Use distinct nonblank sample IDs excluding PC and phenotype_id");
            double[] factors=pins.containsKey("depths") ? depths(pins.get("depths").path(),samples) : null;
            Map<String,List<double[]>> predictors=adjustment<0 ? Map.of() :
                    known(pins.get("kdp").path(),samples,adjustment);
            var groups=new Groups(matrix);
            var models=fit ? null : new Groups(source);
            var header=new ArrayList<>(List.of("gene_id","PC"));
            header.addAll(samples);
            manifest.put("samples",n);
            manifest.put("minimum_expressed_count",(int)(n*minimum));
            manifest.put("scale",factors==null ? "normalized" : "log2(depth-adjusted mean + 8)");
            manifest.put("kdp_pcs",adjustment);
            if (fit) {
                manifest.put("max_pcs",cap);
                manifest.put("variance",cutoff);
            }
            try (var modelOut=fit ? output(dir,"model.tsv",MODEL) : null;
                 var pheno=output(dir,"phenotypes.tsv",header.toArray(String[]::new));
                 var spectrum=output(dir,"components.tsv","gene_id","PC","singular_value","variance_ratio","cumulative_ratio");
                 var audit=output(dir,"genes.tsv","gene_id","input_bins","expressed","kdp_count","bins_regressed",
                         "model_bins","components","status")) {
                while (groups.id!=null) {
                    String gene=groups.id;
                    var bins=new LinkedHashMap<String,double[]>();
                    var kdp=predictors.getOrDefault(gene,List.of());
                    if (adjustment>=0 && kdp.isEmpty()) unmatched++;
                    double[] totals=new double[n];
                    int regressed=0;
                    Regression regression=null;
                    for (var row:groups.take()) {
                        String id=field(row,"bin_id");
                        double[] values=numeric(row,samples);
                        check(bins.putIfAbsent(id,values)==null,"Duplicate bin "+gene+" "+id);
                        if (factors!=null) for (int i=0;i<n;i++) {
                            check(values[i]>=0,"Negative mean coverage for "+gene+" "+id);
                            values[i]=Math.log(values[i]/factors[i]+8)/Math.log(2);
                        }
                        if (!kdp.isEmpty() && variable(values)) {
                            if (regression==null) regression=Regression.prepare(kdp,n);
                            if (regression.residualize(values)>0) regressed++;
                        }
                        for (int i=0;i<n;i++) {
                            totals[i]+=values[i];
                            check(Double.isFinite(totals[i]),"Non-finite feature total for "+gene);
                        }
                    }
                    corrected+=regressed;
                    // CoverageData.by_gene compares to the minimum observed total, including after regression.
                    double floor=Arrays.stream(totals).min().orElseThrow();
                    long expressed=Arrays.stream(totals).filter(v->v>floor).count();
                    Model model=null;
                    String status="ok";
                    if (expressed<(int)(minimum*n)) {
                        low++;
                        status="below_expression";
                    } else if (fit) {
                        model=train(bins,n,cap,cutoff);
                        if (model==null) {
                            constant++;
                            status="no_variable_bins";
                        }
                    } else {
                        while (models.id!=null && models.id.compareTo(gene)<0) restore(models.take(),adjustment);
                        if (gene.equals(models.id)) model=restore(models.take(),adjustment);
                        else {
                            absent++;
                            status="no_model";
                        }
                    }
                    int count=0;
                    if (model!=null) {
                        count=project(gene,model,bins,n,adjustment,modelOut,pheno,spectrum);
                        retained++;
                        directions+=count;
                        double last=Double.POSITIVE_INFINITY;
                        for (PC pc:model.pcs) {
                            if (pc.singular<=1e-12 || last-pc.singular<=1e-12*pc.singular) {
                                ambiguous++;
                                break;
                            }
                            last=pc.singular;
                        }
                    }
                    audit.printRecord(gene,bins.size(),expressed,kdp.size(),regressed,
                            model==null ? 0 : model.features.size(),count,status);
                }
                if (!fit) while (models.id!=null) restore(models.take(),adjustment);
            }
        }
        for (var pin:pins.values()) pin.check();
        if (low+constant+absent>0) warnings.add("Excluded genes with insufficient expression ("+low+"), no variable bins ("+
                constant+") or no fitted model ("+absent+"). Check the feature panel and --min-expressed.");
        if (unmatched>0) warnings.add(unmatched+" genes lacked variable matching KDPs. Their inputs were unchanged. Check gene IDs.");
        if (adjustment>=0 && corrected==0) warnings.add("No bins were residualized. Check KDP identifiers, variation and sample size.");
        if (ambiguous>0) warnings.add(ambiguous+" genes have repeated or near-zero singular values. Compare subspaces and use the same saved model.");
        check(retained>0,"No phenotypes produced. Check the input genes, variability, expression cutoff and model");
        manifest.put("retained_genes",retained);
        manifest.put("phenotypes",directions);
        manifest.put("bins_regressed",corrected);
    }
}
