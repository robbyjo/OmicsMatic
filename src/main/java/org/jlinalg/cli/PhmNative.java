/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.*;
import org.apache.commons.math3.special.Erf;
import org.jlinalg.genetics.ScdrsScores;

/** Stage-one fixed distance offset and optional binary peak annotation in the single-cell fGWAS workflow. */
final class PhmNative {
    static final String HELP = """
            phm fit --associations TSV[.gz] --features TSV[.gz] (--cell-type NAME | --all true) --out NEW
              Associations: feature, log_bf, log_prior; optional variant and a named binary --atac-column.
              Features: feature, one or more cell-type expression columns, baseline. Supply the
              precomputed expression scale and natural logs. Use one fit per cell type. A feature
              without association rows is excluded. One variant can occur in several gene windows.
              --all true adjusts enrichment P values by BH across all supplied cell types.
              --atac-column FIELD fits one binary SNP covariate for the selected cell type.
              Outputs enrichment.tsv, coefficients.tsv, information.tsv, features.tsv and variants.tsv.
            """;
    static final Set<String> OPTIONS = Set.of("associations","features","cell-type","all","atac-column","out");
    private static final double CENTER = Math.log(1.0 / 100);
    private static final double PRECISION = 100.0 * 102 / (101.0 * 101);
    private static final double NEG = Double.NEGATIVE_INFINITY;

    record Site(long row, String id, double bf, double offset, int peak) {}
    static final class Feature {
        final String id;
        final double[] expression;
        final double baseline;
        final List<Site> sites = new ArrayList<>();
        final double[] logOffset = {NEG, NEG};
        final double[] logWeighted = {NEG, NEG};
        Feature(String id, double[] expression, double baseline) {
            this.id=id; this.expression=expression; this.baseline=baseline;
        }
        void add(Site s) {
            sites.add(s);
            logOffset[s.peak]=logAdd(logOffset[s.peak],s.offset);
            logWeighted[s.peak]=logAdd(logWeighted[s.peak],s.offset+s.bf);
        }
    }
    record Panel(List<String> cellTypes,List<Feature> groups,long rows,int excluded) {}
    record Region(double prior,double posterior,double logBF,double logWeight,double logWeightedBF,
                  double priorPeak,double posteriorPeak) {}
    record Summary(double logOR,double se,double p,String status) {}
    record Fit(double[] beta,double peakBeta,double posteriorPeakBeta,int iteration,Region[] regions,
               double[][] information,Summary enrichment,double objective) {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) { out.print(HELP); return 0; }
        try {
            var opts=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("phm","fit",opts,out,err,(dir,m,w)->{
                Path associations=Path.of(FollowupSupport.required(opts,"associations"));
                Path features=Path.of(FollowupSupport.required(opts,"features"));
                boolean all=FollowupSupport.bool(opts,"all",false);
                String selected=opts.get("cell-type"), peak=opts.get("atac-column");
                if (all==(selected!=null) || (all && peak!=null))
                    throw new IOException("Choose --cell-type NAME or --all true; --atac-column requires one selected cell type");
                Panel panel=read(features,associations,peak);
                if (!all && !panel.cellTypes.contains(selected)) throw new IOException("Unknown cell type: "+selected);
                List<String> cells=all?panel.cellTypes:List.of(selected);
                write(dir,panel,cells,all,peak,w);
                m.put("source_profile","cellgeni/nf-fgwas runHM.sh, stage one, ab-feature-level 1 100");
                m.put("associations_sha256",FollowupSupport.hash(associations)); m.put("features_sha256",FollowupSupport.hash(features));
                m.put("cell_types",cells); m.put("association_rows",panel.rows); m.put("features_used",panel.groups.size());
                m.put("features_without_associations",panel.excluded); m.put("atac_column",peak==null?"":peak);
            });
        } catch (IllegalArgumentException e) { err.println("FAIL2. "+e.getMessage()+". See phm fit --help."); return 2; }
    }

    private static List<String> header(BufferedReader r) throws IOException {
        String line=r.readLine();
        if(line==null) throw new IOException("Empty input table");
        List<String> h=Arrays.asList(line.split("\\t",-1));
        if(h.stream().anyMatch(String::isBlank) || new HashSet<>(h).size()!=h.size()) throw new IOException("Blank or repeated header");
        return h;
    }
    private static double number(String value,long row) throws IOException {
        try { double x=Double.parseDouble(value); if(Double.isFinite(x)) return x; }
        catch (NumberFormatException ignored) { }
        throw new IOException("Invalid finite number at input data row "+row+": "+value);
    }
    static Panel read(Path features,Path associations,String peak) throws IOException {
        Map<String,Feature> groups=new LinkedHashMap<>();
        List<String> cells;
        try(var r=FollowupSupport.textReader(features)) {
            var h=header(r);
            if(h.size()<3 || !h.get(0).equals("feature") || !h.get(h.size()-1).equals("baseline"))
                throw new IOException("Expected feature, cell type column(s), baseline");
            cells=List.copyOf(h.subList(1,h.size()-1));
            String line; long n=0;
            while((line=r.readLine())!=null) {
                n++; String[] v=line.split("\\t",-1);
                if(v.length!=h.size() || v[0].isBlank() || groups.containsKey(v[0])) throw new IOException("Invalid or duplicate feature at row "+n);
                double[] x=new double[cells.size()];
                for(int i=0;i<x.length;i++) x[i]=number(v[i+1],n);
                groups.put(v[0],new Feature(v[0],x,number(v[v.length-1],n)));
            }
        }
        long n=0;
        try(var r=FollowupSupport.textReader(associations)) {
            var h=header(r); int id=h.indexOf("feature"), b=h.indexOf("log_bf"), o=h.indexOf("log_prior"), s=h.indexOf("variant");
            int a=peak==null?-1:h.indexOf(peak);
            if(id<0 || b<0 || o<0 || (peak!=null && (a<0 || Set.of("feature","variant","log_bf","log_prior").contains(peak))))
                throw new IOException("Missing association column or invalid ATAC column name");
            Map<String,Set<String>> seen=new HashMap<>();
            String line;
            while((line=r.readLine())!=null) {
                n++; String[] v=line.split("\\t",-1);
                if(v.length!=h.size()) throw new IOException("Wrong association width at row "+n);
                Feature f=groups.get(v[id]);
                if(f==null) throw new IOException("Unknown feature "+v[id]+" at association row "+n);
                String name=s<0?"":v[s];
                if(s>=0 && (name.isBlank() || !seen.computeIfAbsent(f.id,k->new HashSet<>()).add(name)))
                    throw new IOException("Blank or duplicated variant in feature "+f.id+" at row "+n);
                double logBF=number(v[b],n), offset=number(v[o],n), annotation=a<0?0:number(v[a],n);
                if(logBF>Math.log(Double.MAX_VALUE) || !Double.isFinite(offset+logBF))
                    throw new IOException("Unrepresentable original Bayes factor at association row "+n);
                if(annotation!=0 && annotation!=1) throw new IOException("ATAC annotation must be 0 or 1 at row "+n);
                f.add(new Site(n,name,logBF,offset,(int)annotation));
            }
        }
        List<Feature> used=groups.values().stream().filter(g->!g.sites.isEmpty()).toList();
        if(used.isEmpty()) throw new IOException("No feature has association evidence");
        return new Panel(cells,used,n,groups.size()-used.size());
    }
    static double logAdd(double a,double b) {
        if(a==NEG) return b;
        if(b==NEG) return a;
        return Math.max(a,b)+Math.log1p(Math.exp(-Math.abs(a-b)));
    }
    static double logistic(double x) {
        double z=Math.exp(-Math.abs(x)); return x>=0?1/(1+z):z/(1+z);
    }
    static Region region(Feature f,double eta,double peak) {
        double a=logAdd(f.logOffset[0],f.logOffset[1]+peak);
        double b=logAdd(f.logWeighted[0],f.logWeighted[1]+peak);
        return new Region(logistic(eta),logistic(eta+(b-a)),b-a,a,b,
                Math.exp(f.logOffset[1]+peak-a),Math.exp(f.logWeighted[1]+peak-b));
    }

    static Fit fit(Panel panel,int cell,boolean withPeak) throws IOException {
        // The original starts with a zero feature intercept in the offset-only branch.
        double[] b={withPeak?CENTER:0,0,0}, previous=b.clone();
        double peak=0,previousPeak=0,previousObjective=-1e10,flip=1;
        double peakPrecision=5.0*panel.rows/717473244.0;
        int retries=0;
        Region[] regions=new Region[panel.groups.size()];
        for(int iteration=0;iteration<10000;iteration++) {
            double[][] working=new double[3][3], information=new double[3][3];
            double[] gradient=new double[3];
            double peakScore=0,peakWeight=0,objective=0;
            for(int i=0;i<regions.length;i++) {
                Feature f=panel.groups.get(i);
                double[] x={1,f.expression[cell],f.baseline};
                double eta=b[0]+b[1]*x[1]+b[2]*x[2];
                Region r=region(f,eta,peak); regions[i]=r;
                objective+=logAdd(0,eta+r.logBF)-logAdd(0,eta);
                double d=r.posterior-r.prior;
                for(int j=0;j<3;j++){
                    gradient[j]+=d*x[j];
                    for(int k=0;k<3;k++){
                        double product=x[j]*x[k];
                        working[j][k]+=r.prior*(1-r.prior)*product;
                        information[j][k]+=d*d*product;
                    }
                }
                peakScore+=r.posterior*(r.posteriorPeak-r.priorPeak);
                peakWeight+=r.posterior*r.priorPeak*(1-r.priorPeak);
            }
            for(int j=0;j<3;j++) {
                objective-=PRECISION*b[j]*b[j]/2;
                working[j][j]+=PRECISION;
                gradient[j]-=PRECISION*(b[j]-(j==0?CENTER:0));
            }
            objective-=peakPrecision*peak*peak/2;
            if(!Double.isFinite(objective)) throw new IOException("Nonfinite model objective");
            // Match hm's acceptance monitor, which uses an uncentred quadratic. The update
            // itself uses a Gaussian centred at log(1/100) for the intercept.
            if(previousObjective-objective>Math.abs(objective)/20 && retries<6) {
                double step=flip>0?0.1:-1;
                for(int j=0;j<3;j++) b[j]=previous[j]+step*(b[j]-previous[j]);
                peak=previousPeak+step*(peak-previousPeak);
                flip=-flip; retries++; continue;
            }
            previous=b.clone(); previousPeak=peak;
            double squared=0;
            if(iteration>1) {
                var solver=new CholeskyDecomposition(new Array2DRowRealMatrix(working,false),1e-12,0).getSolver();
                double[] increment=solver.solve(new ArrayRealVector(gradient,false)).toArray();
                for(int j=0;j<3;j++) { b[j]+=increment[j]; squared+=increment[j]*increment[j]; }
                if(withPeak) {
                    double change=(peakScore-peakPrecision*peak)/(peakWeight+peakPrecision);
                    peak+=change; squared+=change*change;
                }
            }
            if(iteration>10 && retries==0 && squared<0.0001) {
                return new Fit(b,peak,previousPeak,iteration,regions,information,inference(b[1],information),objective);
            }
            previousObjective=objective; retries=0; flip=1;
        }
        throw new IOException("PHM did not converge within 10000 iterations");
    }

    static Summary inference(double slope,double[][] info) {
        var s=new SingularValueDecomposition(new Array2DRowRealMatrix(info,false));
        if (!(s.getInverseConditionNumber()>Math.ulp(1.0)))
            return new Summary(0,1,1,"SINGULAR_WORKFLOW_FALLBACK");
        double se=Math.sqrt(s.getSolver().getInverse().getEntry(1,1));
        return new Summary(slope,se,Erf.erfc(Math.abs(slope/se)/Math.sqrt(2)),"ESTIMATED");
    }
    private static void write(Path dir,Panel panel,List<String> cells,boolean all,String peak,List<String> warnings) throws IOException {
        var summaries=new ArrayList<Summary>();
        try(var coeff=VariantScoreAnalysis.output(dir,"coefficients.tsv","cell_type","level","term","estimate");
            var info=VariantScoreAnalysis.output(dir,"information.tsv","cell_type","row_term","column_term","information");
            var genes=VariantScoreAnalysis.output(dir,"features.tsv","cell_type","feature","variant_count","log_regional_bf","feature_prior","feature_posterior");
            var snps=VariantScoreAnalysis.output(dir,"variants.tsv","cell_type","feature","input_row","variant","prior_given_feature","posterior_given_feature","posterior");
            var convergence=VariantScoreAnalysis.output(dir,"fit.tsv","cell_type","iteration","reported_penalized_log_likelihood")) {
            for(String cell:cells) {
                Fit fit=fit(panel,panel.cellTypes.indexOf(cell),peak!=null);
                summaries.add(fit.enrichment);
                String[] terms={"(Intercept)",cell,"baseline"};
                for(int j=0;j<3;j++){
                    coeff.printRecord(cell,"feature",terms[j],fit.beta[j]);
                    for(int k=0;k<3;k++) info.printRecord(cell,terms[j],terms[k],fit.information[j][k]);
                }
                if(peak!=null) coeff.printRecord(cell,"variant",peak,fit.peakBeta);
                convergence.printRecord(cell,fit.iteration,fit.objective);
                for(int i=0;i<fit.regions.length;i++) {
                    Feature f=panel.groups.get(i); Region r=fit.regions[i];
                    genes.printRecord(cell,f.id,f.sites.size(),r.logBF,r.prior,r.posterior);
                    for(Site s:f.sites) {
                        double lp=s.offset+s.peak*fit.posteriorPeakBeta;
                        double conditional=Math.exp(lp+s.bf-r.logWeightedBF);
                        snps.printRecord(cell,f.id,s.row,s.id,Math.exp(lp-r.logWeight),conditional,conditional*r.posterior);
                    }
                }
                if(!fit.enrichment.status.equals("ESTIMATED"))
                    warnings.add("Singular feature information for "+cell+". enrichment.tsv reports the makeForest.R fallback (effect 0, SE 1). coefficients.tsv retains the fitted coefficients.");
            }
        }
        double[] adjusted=all?ScdrsScores.benjaminiHochberg(summaries.stream().mapToDouble(Summary::p).toArray()):null;
        try(var e=VariantScoreAnalysis.output(dir,"enrichment.tsv","cell_type","log_or","std_error","lower_95","upper_95","p_value","fdr","status")){
            for(int i=0;i<cells.size();i++){
                Summary s=summaries.get(i);
                e.printRecord(cells.get(i),s.logOR,s.se,s.logOR-1.96*s.se,s.logOR+1.96*s.se,s.p,all?adjusted[i]:"NA",s.status);
            }
        }
    }
}
