/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import jdistlib.Normal;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R015 forward conditional analysis of precomputed tissue-gene summaries. */
final class CocoConditionalCli {
    private CocoConditionalCli() {}

    private static final String HELP = """
            coco-conditional stepwise --input STATS.tsv [--matrices FILES.tsv] --out NEW
              STATS columns: Region ID GVAR N beta SE p. Supply the selected meta-analysis rows.
              FILES columns: Region file. Supply one matrix per multi-row region, paths relative
              to FILES. Each wide matrix starts with ID and has matching row and column IDs.
              R015 script settings: conditional, pairwise |r| > 0.9 excluded, P threshold 1.
              BH correction spans all returned rows. Include every region for genome-wide FDR.
              SKIP3. Restore the missing input. FAIL2. Check identifiers, statistics, ties
              and estimability. Retry in a fresh directory. See docs/literature/coco-conditional.md.
            """;

    private record Gene(String id, String region, double gvar, double n, double b, double se, double p) {
        double z() { return b / se; }
        double varianceY() {
            return (gvar * n * (se * se) * (n - 1) + gvar * n * (b * b)) / (n - 1);
        }
    }
    private record Matrix(List<String> ids, double[][] r) {}
    private record Effect(Gene gene, int step, double oldP, double b, double se, double p) {}
    private record Omission(String region, String id, String reason) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("stepwise")) throw new IllegalArgumentException("Choose stepwise");
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","matrices","out"));
            return VariantScoreAnalysis.execute("coco-conditional","stepwise",options,out,err,
                    (dir,m,w) -> analyze(options,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See coco-conditional --help.");
            return 2;
        }
    }

    private static void analyze(Map<String,String> options, Path dir, Map<String,Object> m,
                                List<String> warnings) throws Exception {
        Pin data = input(options,"input");
        m.put("input_sha256",data.sha256());
        var regions = new LinkedHashMap<String,Map<String,Gene>>();
        Set<String> ids = new HashSet<>();
        try (var rows = open(data.path(),"Region","ID","GVAR","N","beta","SE","p")) {
            for (var row : rows) {
                Gene g = new Gene(field(row,"ID"),field(row,"Region"),value(row,"GVAR"),
                        value(row,"N"),value(row,"beta"),value(row,"SE"),value(row,"p"));
                if (!ids.add(g.id)) throw new IOException("Duplicate tissue-gene ID " + g.id);
                if (g.gvar<=0 || g.n<=1 || g.se<=0 || g.p<0 || g.p>1 || !Double.isFinite(g.z()))
                    throw new IOException("Check GVAR, N, SE, beta and p for " + g.id);
                regions.computeIfAbsent(g.region,k -> new LinkedHashMap<>()).put(g.id,g);
            }
        }
        if (ids.isEmpty()) throw new IOException("Supply tissue-gene rows");
        Map<String,Path> paths = new HashMap<>();
        if (options.containsKey("matrices")) {
            Pin index = input(options,"matrices");
            m.put("matrices_sha256",index.sha256());
            try (var files = open(index.path(),"Region","file")) {
                for (var row : files) {
                    String region = field(row,"Region");
                    if (!regions.containsKey(region) || regions.get(region).size()==1 ||
                            paths.put(region,index.path().resolveSibling(field(row,"file")).normalize())!=null)
                        throw new IOException("Unexpected or repeated matrix for region " + region);
                }
            }
            index.check();
        }
        var effects = new ArrayList<Effect>();
        var omitted = new ArrayList<Omission>();
        try (var report = output(dir,"regions.tsv","Region","input","included","selected","var_y","matrix_sha256")) {
            for (var entry : regions.entrySet()) {
                String region = entry.getKey();
                Map<String,Gene> genes = entry.getValue();
                if (genes.size()==1) {
                    Gene g = genes.values().iterator().next();
                    effects.add(new Effect(g,1,g.p,g.b,g.se,g.p));
                    report.printRecord(region,1,1,1,"NA","singleton");
                    continue;
                }
                if (!paths.containsKey(region)) throw new VariantScoreAnalysis.Unavailable(
                        "Supply a --matrices entry and matrix for region " + region);
                Pin matrix = Pin.read(paths.get(region));
                Matrix a = readMatrix(matrix.path());
                matrix.check();
                int count = effects.size(), excluded = omitted.size();
                double varY = fit(region,genes,a,effects,omitted);
                report.printRecord(region,genes.size(),genes.size()-omitted.size()+excluded,
                        effects.size()-count,varY,matrix.sha256());
            }
        }
        if (!omitted.isEmpty()) warnings.add("Excluded " + omitted.size() +
                " summary rows during matrix alignment or beta deduplication. Review omitted.tsv.");
        if (effects.size()+omitted.size()<ids.size()) warnings.add(
                "Stepwise selection stopped at P = 1. Review regions.tsv and unselected.tsv.");
        try (var omit = output(dir,"omitted.tsv","Region","ID","reason");
             var unselected = output(dir,"unselected.tsv","Region","ID")) {
            for (var x : omitted) {
                omit.printRecord(x.region,x.id,x.reason);
                ids.remove(x.id);
            }
            for (var e : effects) ids.remove(e.gene.id);
            for (var genes : regions.values()) for (Gene g : genes.values())
                if (ids.contains(g.id)) unselected.printRecord(g.region,g.id);
        }
        writeEffects(dir,effects);
        m.put("regions",regions.size());
        m.put("selected",effects.size());
        m.put("correction","BH across returned tissue-gene rows");
        data.check();
    }

    private static double value(CSVRecord row, String name) throws IOException {
        return number(field(row,name),name);
    }

    private static Matrix readMatrix(Path file) throws Exception {
        try (var rows = open(file,"ID")) {
            var header = rows.getHeaderNames();
            int n = header.size()-1;
            if (n==0 || !header.get(0).equals("ID")) throw new IOException("Start the matrix with ID and gene names");
            List<String> axis = header.subList(1,header.size());
            Set<String> seen = new HashSet<>();
            List<String> order = new ArrayList<>();
            List<double[]> matrix = new ArrayList<>();
            Map<String,Integer> index = new HashMap<>();
            for (int j=0;j<n;j++) index.put(axis.get(j),j);
            for (var row : rows) {
                String id = field(row,"ID");
                if (!index.containsKey(id) || !seen.add(id)) throw new IOException("Check matrix ID " + id);
                order.add(id);
                double[] r = new double[n];
                for (int j=0;j<n;j++) {
                    String raw = field(row,axis.get(j));
                    r[j] = raw.equals("NA") ? Double.NaN : number(raw,"correlation");
                }
                matrix.add(r);
            }
            if (order.size()!=n) throw new IOException("Matrix row and column identifiers must agree");
            // The source selects common genes in row order and removes all-NA columns first.
            List<String> kept = new ArrayList<>();
            for (String id : order) {
                int j = index.get(id);
                if (matrix.stream().anyMatch(r -> !Double.isNaN(r[j]))) kept.add(id);
            }
            double[][] r = new double[kept.size()][kept.size()];
            for (int i=0;i<kept.size();i++) {
                double[] x = matrix.get(order.indexOf(kept.get(i)));
                for (int j=0;j<kept.size();j++) r[i][j] = x[index.get(kept.get(j))];
            }
            return new Matrix(kept,r);
        }
    }

    private static double fit(String region, Map<String,Gene> genes, Matrix a,
                              List<Effect> results, List<Omission> omitted) throws IOException {
        Map<String,Integer> row = new HashMap<>();
        List<Gene> sorted = new ArrayList<>();
        Set<Double> seen = new HashSet<>();
        for (int k=0;k<a.ids.size();k++) {
            String id = a.ids.get(k);
            Gene g = genes.get(id);
            if (g==null) continue;
            row.put(id,k);
            if (seen.add(g.b==0 ? 0.0 : g.b)) sorted.add(g);
            else omitted.add(new Omission(region,id,"duplicate_beta"));
        }
        for (Gene g : genes.values()) if (!row.containsKey(g.id))
            omitted.add(new Omission(region,g.id,"absent_or_all_NA"));
        sorted.sort(Comparator.comparingDouble(Gene::p));
        int n = sorted.size();
        if (n==0) throw new IOException("No aligned predictors for multi-row region " + region);
        double[] estimates = sorted.stream().mapToDouble(Gene::varianceY).sorted().toArray();
        double y = (estimates[n/2]+estimates[(n-1)/2])/2;
        if (!Double.isFinite(y) || y<=0) throw new IOException("Invalid phenotype variance in " + region);
        double[] neff = new double[n], weight = new double[n], sd = new double[n];
        int[] axis = new int[n];
        int lead = 0;
        for (int i=0;i<n;i++) {
            Gene g = sorted.get(i);
            axis[i] = row.get(g.id);
            sd[i] = Math.sqrt(g.gvar);
            neff[i] = (y-g.gvar*(g.b*g.b))/(g.gvar*(g.se*g.se))+1;
            weight[i] = neff[i]*g.gvar;
            if (!Double.isFinite(weight[i]) || weight[i]<=0) throw new IOException("Invalid effective N for " + g.id);
            for (int j=0;j<=i;j++) {
                double r = a.r[axis[i]][axis[j]], other = a.r[axis[j]][axis[i]];
                if (!Double.isFinite(r+other) || Math.abs(r-other)>1e-12 || Math.abs(r)>1 || (i==j && r<=0))
                    throw new IOException("Check symmetry, missing entries, diagonal and correlation range at " + g.id);
            }
            if (Math.abs(g.z())>Math.abs(sorted.get(lead).z())) lead=i;
        }
        Gene first = sorted.get(lead);
        for (int j=0;j<n;j++) if (j!=lead && Math.abs(sorted.get(j).z())==Math.abs(first.z()))
            throw new IOException("Ambiguous initial absolute Z tie in " + region + ". Check duplicated predictors");
        double p = tail(first.z());
        results.add(new Effect(first,1,p,first.b,first.se,p));
        // Incrementally factor the selected covariance block. Each remaining row
        // stores its projections on the selected Cholesky columns.
        double[][] proj = new double[n][n];
        double[] adjustment = new double[n];
        boolean[] inactive = new boolean[n];
        for (int k=0;k<n-1 && p<1;k++) {
            inactive[lead]=true;
            double diagonal = sd[lead]*a.r[axis[lead]][axis[lead]]*sd[lead]*neff[lead];
            double pivot = diagonal;
            for (int j=0;j<k;j++) pivot -= proj[lead][j]*proj[lead][j];
            if (!(pivot>0) || !Double.isFinite(pivot))
                throw new IOException("Singular conditioning block in " + region + ". Check predicted-expression covariance");
            double scale = Math.sqrt(pivot);
            double rhs = (weight[lead]*sorted.get(lead).b-adjustment[lead])/scale;
            int best = -1;
            double zBest = -1, beta = 0, se = 0;
            for (int i=0;i<n;i++) {
                if (inactive[i]) continue;
                double corr = a.r[axis[i]][axis[lead]];
                if (Math.abs(corr)>.9) { inactive[i]=true; continue; }
                double cross = sd[i]*corr*sd[lead]*Math.min(neff[i],neff[lead]);
                for (int j=0;j<k;j++) cross -= proj[i][j]*proj[lead][j];
                proj[i][k] = cross/scale;
                adjustment[i] += proj[i][k]*rhs;
                double denom = sd[i]*a.r[axis[i]][axis[i]]*sd[i]*neff[i];
                double b = sorted.get(i).b-adjustment[i]/denom;
                double s = Math.sqrt(y/denom);
                double z = Math.abs(b/s);
                if (!Double.isFinite(z) || !Double.isFinite(s) || s==0)
                    throw new IOException("Nonfinite conditional statistics in " + region);
                if (z>zBest) { best=i; zBest=z; beta=b; se=s; }
            }
            if (best<0) throw new IOException("No estimable candidates remain in " + region +
                    " after the |r| > 0.9 filter. Check collinearity before rerunning");
            lead = best;
            p = tail(zBest);
            Gene g = sorted.get(lead);
            if (p<1) results.add(new Effect(g,k+2,g.p,beta,se,p));
        }
        return y;
    }

    private static double tail(double z) {
        return 2*Normal.cumulative(Math.abs(z),0,1,false,false);
    }

    private static void writeEffects(Path dir, List<Effect> effects) throws IOException {
        List<Effect> ranked = new ArrayList<>(effects);
        ranked.sort(Comparator.comparingDouble(Effect::p));
        Map<String,Double> bh = new HashMap<>();
        double q = 1;
        for (int i=ranked.size()-1;i>=0;i--) {
            Effect e = ranked.get(i);
            q = Math.min(q,e.p*ranked.size()/(i+1));
            bh.put(e.gene.id,q);
        }
        try (var out = output(dir,"results.tsv","Region","step","rsid","GVAR","N","beta","SE","p",
                "beta_old","se_old","z_old","p_old","beta_new","se_new","z_new","p_new",
                "Adjusted_Beta","Adjusted_OR","p_new.adjusted","fdr_01")) {
            for (Effect e : effects) {
                Gene g = e.gene;
                double adjusted = e.b*Math.sqrt(g.gvar);
                double odds = Math.exp(adjusted);
                if (!Double.isFinite(odds) || odds==0) throw new IOException("Adjusted OR outside numeric range for " + g.id);
                out.printRecord(g.region,e.step,g.id,g.gvar,g.n,g.b,g.se,g.p,g.b,g.se,g.z(),e.oldP,
                        e.b,e.se,e.b/e.se,e.p,adjusted,odds,bh.get(g.id),bh.get(g.id)<=.01);
            }
        }
    }
}
