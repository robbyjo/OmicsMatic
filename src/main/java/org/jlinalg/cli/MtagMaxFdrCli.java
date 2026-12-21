/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.PhmTables.*;
import static org.jlinalg.cli.Impute5Original.Pin;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Native MTAG summary statistics on an already harmonized common set. */
final class MtagMaxFdrCli {
    private MtagMaxFdrCli() {}
    static final String HELP = """
            mtag-tools maxfdr --omega OMEGA --sigma SIGMA --input TSV --out NEW
              Native Java. Supply aligned variant, Z1, N1, Z2, N2, ... and two ordered
              whitespace-delimited covariance matrices without headers (2 to 8 traits).
              --intervals 10 --p-sig 5e-8 --n-mode mean|exact --effects false|true
              Review WARNINGS.md before using summary.tsv or the grid. GWAS-equivalent
              maximum N is a trait summary. Never substitute it for individual SNP N.
              Missing files SKIP3. Invalid analysis FAIL2. See docs/literature/mtag-fdr.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==2 && args[1].equals("--help")) { out.print(HELP); return 0; }
        try {
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","omega","sigma","intervals","p-sig","n-mode","effects","out"));
            return execute("mtag-tools","maxfdr",opts,out,err,(dir,m,w) -> run(opts,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See mtag-tools maxfdr --help.");
            return 2;
        }
    }

    private static Pin pin(Map<String,String> options, String field, Map<String,Object> manifest) throws IOException {
        Pin pin = Pin.read(Path.of(FollowupSupport.required(options,field)));
        manifest.put(field+"_sha256",pin.sha256());
        return pin;
    }

    private static double[][] read(Pin source, String name) throws IOException {
        List<double[]> rows = new ArrayList<>();
        try (var reader = FollowupSupport.textReader(source.path())) {
            for (String line; (line=reader.readLine())!=null;) {
                String[] fields = line.strip().split("\\s+");
                if (fields.length<2 || fields.length>8 || rows.size()>=8)
                    throw new IOException("Supply a square "+name+" matrix for 2 to 8 traits");
                double[] values = new double[fields.length];
                for (int j=0;j<values.length;j++) values[j] = number(fields[j],name);
                rows.add(values);
            }
        }
        source.check();
        double[][] matrix = rows.toArray(double[][]::new);
        if (matrix.length<2 || rows.stream().anyMatch(r -> r.length!=matrix.length))
            throw new IOException(name+" must be square");
        // Source covariance validation checks exact PSD. Require strictly
        // positive pivots too, excluding singular constrained models here.
        double[][] l = new double[matrix.length][matrix.length];
        for (int i=0;i<matrix.length;i++) for (int j=0;j<=i;j++) {
            double x = matrix[i][j];
            for (int k=0;k<j;k++) x -= l[i][k]*l[j][k];
            if (!Double.isFinite(x) || i==j && x<=0)
                throw new IOException(name+" must be positive definite. Check the unconstrained model");
            l[i][j] = i==j ? Math.sqrt(x) : x/l[j][j];
        }
        return matrix;
    }

    private static void run(Map<String,String> opts, Path dir, Map<String,Object> m, List<String> w)
            throws IOException {
        int intervals = positive(opts.getOrDefault("intervals","10"),"intervals");
        double p = number(opts.getOrDefault("p-sig","5e-8"),"p-sig");
        if (!(p>0 && p<1)) throw new IOException("Require 0 < p-sig < 1");
        boolean exact = switch (opts.getOrDefault("n-mode","mean")) {
            case "mean" -> false;
            case "exact" -> true;
            default -> throw new IOException("Use --n-mode mean or exact");
        };
        boolean effects = switch (opts.getOrDefault("effects","false")) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IOException("Use --effects true or false");
        };
        var cov = new MtagAlgebra.Covariance(read(pin(opts,"omega",m),"Omega"),
                read(pin(opts,"sigma",m),"Sigma"),"none");
        long candidates = MtagMaxFdr.candidates(cov.traits, intervals);
        var data = new Totals(cov.traits);
        Pin source = pin(opts,"input",m);
        try (var table = effects ? output(dir,"effects.tsv","variant","trait","N","beta","se","z","p") : null) {
            data.accumulate(source,cov,exact,table);
        }
        source.check();
        var profiles = data.profiles(cov,exact);
        MtagMaxFdr fdr;
        try (var grid = Files.newBufferedWriter(dir.resolve("prob_grid.txt"));
             var results = Files.newBufferedWriter(dir.resolve("fdr_mat.txt"))) {
            fdr = new MtagMaxFdr(cov.omega,intervals,p,profiles,grid,results);
            fdr.run();
        }
        w.add("Confirm aligned alleles, variant inclusion and covariance order. No harmonization, LDSC or spike-and-slab fit ran.");
        w.add("max_fdr is a finite grid maximum at the selected threshold. Equivalent N is a trait summary. Keep original per-variant N.");
        if (exact) w.add("Exact mode weights distinct rounded N profiles by row count. MTAG 1.0.8 defaults to mean rounded N.");
        data.summary(dir,cov,fdr,w);
        m.put("variants",data.count);
        m.put("traits",cov.traits);
        m.put("intervals",intervals);
        m.put("p_sig",p);
        m.put("effects",effects);
        m.put("n_mode",exact ? "exact" : "mean");
        m.put("n_profiles",profiles.size());
        m.put("grid_candidates",candidates);
        m.put("zero_joint_mass",fdr.noOverlap);
        m.put("indefinite",fdr.indefinite);
        m.put("accepted",fdr.accepted);
    }

    private static final class Totals {
        final double[] max, sum, rounded, original, adjusted;
        final Map<double[],Long> frequency = new TreeMap<>(Arrays::compare);
        int count;
        Totals(int t) {
            max = new double[t];
            sum = new double[t];
            rounded = new double[t];
            original = new double[t];
            adjusted = new double[t];
        }

        void accumulate(Pin source, MtagAlgebra.Covariance cov, boolean exact, TableWriter effects)
                throws IOException {
            var header = new ArrayList<>(List.of("variant"));
            for (int i=1;i<=cov.traits;i++) {
                header.add("Z"+i);
                header.add("N"+i);
            }
            Set<String> ids = new HashSet<>();
            try (var rows = open(source.path(),"variant")) {
                if (!rows.getHeaderNames().equals(header))
                    throw new IOException("Expected columns in order "+header);
                double[] z = new double[cov.traits], n = new double[cov.traits];
                for (var r : rows) {
                    String id = field(r,"variant");
                    if (!id.equals(id.strip()) || id.chars().anyMatch(Character::isISOControl)
                            || id.indexOf('\uFFFD')>=0 || !ids.add(id))
                        throw new IOException("Invalid or duplicate variant at data row "+r.getRecordNumber());
                    for (int j=0;j<cov.traits;j++) {
                        z[j] = number(r,header.get(1+2*j));
                        n[j] = number(r,header.get(2+2*j));
                        if (!(Math.rint(n[j])>0 && n[j]<=1e9))
                            throw new IOException("Require positive rounded N and N <= 1e9 at data row "+r.getRecordNumber());
                    }
                    var estimate = cov.estimate(z,n);
                    for (int j=0;j<cov.traits;j++) {
                        double score = estimate.z()[j];
                        if (effects!=null) effects.printRecord(id,j+1,n[j],estimate.beta()[j],
                                estimate.se()[j],score,MtagAlgebra.p(score));
                        original[j] += z[j]*z[j];
                        adjusted[j] += score*score;
                        max[j] = Math.max(n[j],max[j]);
                        sum[j] += n[j];
                        n[j] = Math.rint(n[j]);
                        rounded[j] += n[j];
                    }
                    if (exact) frequency.merge(n.clone(),1L,Long::sum);
                    count++;
                }
            }
            if (count==0) throw new IOException("Supply at least one aligned variant");
        }

        List<MtagMaxFdr.Profile> profiles(MtagAlgebra.Covariance cov, boolean exact) {
            var profiles = new ArrayList<MtagMaxFdr.Profile>();
            if (exact) frequency.forEach((row,weight) -> profiles.add(new MtagMaxFdr.Profile(cov,row,weight)));
            else {
                double[] means = Arrays.stream(rounded).map(v -> v/count).toArray();
                profiles.add(new MtagMaxFdr.Profile(cov,means,1));
            }
            return profiles;
        }

        void summary(Path dir, MtagAlgebra.Covariance cov, MtagMaxFdr fdr, List<String> warnings)
                throws IOException {
            try (var out = output(dir,"summary.tsv","trait","variants","n_max","n_mean",
                    "gwas_mean_chi2","mtag_mean_chi2","equivalent_n","max_fdr","grid_index")) {
                for (int j=0;j<cov.traits;j++) {
                    double gwas = original[j]/count/cov.sigma[j][j];
                    double mtag = adjusted[j]/count;
                    double equivalent = max[j]*(mtag-1)/(gwas-1);
                    if (!Double.isFinite(gwas) || !Double.isFinite(equivalent) || Math.abs(equivalent)>=0x1p63)
                        throw new IOException("Undefined equivalent N for trait "+(j+1)+". Check the mean chi-square and Sigma");
                    if (gwas<=1 || mtag<=1 || (long)equivalent<=0)
                        warnings.add("Trait "+(j+1)+" has a mean chi-square at or below one or nonpositive equivalent N. Do not interpret this as a sample size gain.");
                    out.printRecord(j+1,count,(long)max[j],(long)(sum[j]/count),gwas,mtag,
                            (long)equivalent,fdr.maximum[j],fdr.index[j]);
                }
            }
        }
    }
}
