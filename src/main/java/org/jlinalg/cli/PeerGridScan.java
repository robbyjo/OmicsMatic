/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.confounding.Peer;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Scan the requested cis family with fixed covariates and ordered latent-factor prefixes. */
final class PeerGridScan {
    private final PeerGridCli.Job job;
    private final int[] grid;
    private final Map<String,String> opts;
    private List<String> samples;
    private Matrix fixed, factors;
    private record Matrix(List<String> ids, double[][] values) {}

    PeerGridScan(PeerGridCli.Job job, int[] grid) {
        this.job = job;
        this.grid = grid;
        opts = job.options();
    }

    private Matrix data(String key, String id) throws IOException {
        List<String> names = new ArrayList<>();
        List<double[]> records = new ArrayList<>();
        var seen = new HashSet<String>();
        try (var table = open(job.pin(key),id)) {
            var header = table.getHeaderNames();
            if (!header.get(0).equals(id) || header.size()<4)
                throw new IOException("Start --"+key+" with "+id+" and the same sample columns");
            var ids = header.subList(1,header.size());
            if (samples==null) {
                for (String name : ids) PeerGridCli.id(name);
                samples = List.copyOf(ids);
            } else if (!ids.equals(samples)) throw new IOException("Match all sample columns in the same order");
            for (var row : table) {
                String name = PeerGridCli.id(field(row,id));
                if (!seen.add(name)) throw new IOException("Check duplicate identifiers in --"+key);
                names.add(name);
                double[] values = new double[samples.size()];
                for (int j=0;j<values.length;j++) {
                    double x = number(row.get(j+1),key);
                    if (key.equals("genotypes") && (x<0 || x>2))
                        throw new IOException("Genotype dosage must be in [0,2]");
                    values[j] = x;
                }
                records.add(values);
            }
        }
        if (names.isEmpty()) throw new IOException("Supply nonempty matrices");
        return new Matrix(names,records.toArray(double[][]::new));
    }

    private Matrix design(Path source) throws IOException {
        try (var table = open(source,"sample_id")) {
            var header = table.getHeaderNames();
            if (!header.get(0).equals("sample_id") || header.size()<2)
                throw new IOException("Start design matrices with sample_id and at least one column");
            var names = List.copyOf(header.subList(1,header.size()));
            for (String name : names) PeerGridCli.id(name);
            double[][] values = new double[names.size()][samples.size()];
            int i = 0;
            for (var row : table) {
                if (i>=samples.size() || !field(row,"sample_id").equals(samples.get(i)))
                    throw new IOException("Match each design row to the expression columns in order");
                for (int j=0;j<names.size();j++) values[j][i] = number(row.get(j+1),"design value");
                i++;
            }
            if (i != samples.size()) throw new IOException("Missing samples in design matrix");
            return new Matrix(names,values);
        }
    }

    private static Map<String,Integer> indices(List<String> keys) {
        var map = new HashMap<String,Integer>();
        for (int i=0;i<keys.size();i++) map.put(keys.get(i),i);
        return map;
    }

    private int[][] pairs(Matrix expression, Matrix dosage) throws IOException {
        var genes = indices(expression.ids());
        var variants = indices(dosage.ids());
        List<int[]> pairs = new ArrayList<>();
        Set<Long> seen = new HashSet<>();
        try (var table = open(job.pin("pairs"),"gene_id","variant_id")) {
            for (var row : table) {
                Integer g = genes.get(field(row,"gene_id"));
                Integer v = variants.get(field(row,"variant_id"));
                if (g==null || v==null || !seen.add(((long)g<<32) | v))
                    throw new IOException("Check unknown or duplicate cis pairs at row " + row.getRecordNumber());
                pairs.add(new int[]{g,v});
            }
        }
        if (pairs.isEmpty()) throw new IOException("Supply the prespecified cis family");
        return pairs.toArray(int[][]::new);
    }

    private Matrix fit(int n) throws IOException {
        Matrix fit = data("peer-matrix","feature_id");
        int seed = PeerGridRules.integer(opts.getOrDefault("seed","1"));
        int iterations = positive(opts.getOrDefault("iterations","1000"),"iterations");
        var defaults = Peer.Options.defaults(n);
        var config = new Peer.Options(n,iterations,defaults.tolerance(),defaults.varianceTolerance(),
                defaults.addMean(),seed,defaults.alphaA(),defaults.alphaB(),defaults.epsilonA(),
                defaults.epsilonB(),defaults.covariatePrecision());
        var result = Peer.fit(fit.values(),null,config);
        job.manifest().put("iterations",result.iterations());
        job.manifest().put("seed",seed);
        job.manifest().put("converged",result.converged());
        if (!result.converged()) throw new IOException("Native PEER did not converge. Review prepared values and --iterations");
        List<String> ids = new ArrayList<>();
        double[][] values = new double[n][samples.size()];
        for (int j=0;j<n;j++) {
            ids.add("PEER"+(j+1));
            for (int i=0;i<samples.size();i++) {
                values[j][i] = result.factors()[i][j];
                if (!Double.isFinite(values[j][i])) throw new IOException("Nonfinite fitted factor. Check PEER input scale");
            }
        }
        job.warnings().add("Java FP64 PEER fitted once without known covariates. Verify preprocessing, convergence and factor order. " +
                "Use --capture for original PMBio FP32 results.");
        return new Matrix(ids,values);
    }

    private Matrix loadCapture() throws Exception {
        Path root = Path.of(FollowupSupport.required(opts,"capture")).toAbsolutePath().normalize();
        if (!Files.isDirectory(root)) throw new VariantScoreAnalysis.Unavailable("Restore the complete original PEER capture");
        PeerWorkflowCli.verify(root);
        var p = Pin.read(root.resolve("exports/factors.tsv"));
        job.inputs().add(p);
        job.manifest().put("factors_sha256",p.sha256());
        Matrix result = design(p.path());
        PeerWorkflowCli.verify(root);
        return result;
    }

    void run(PeerGridTests tests) throws Exception {
        if (List.of("capture","factors","peer-matrix").stream().filter(opts::containsKey).count()!=1)
            throw new IOException("Choose exactly one of --capture, --factors and --peer-matrix");
        var expression = data("expression","feature_id");
        var dosage = data("genotypes","variant_id");
        int[][] pairs = pairs(expression,dosage);
        fixed = opts.containsKey("covariates") ? design(job.pin("covariates")) : new Matrix(List.of(),new double[0][]);
        int max = grid[grid.length-1];
        if ((long)max+fixed.ids().size()+2 >= samples.size())
            throw new IOException("Insufficient residual degrees of freedom at the largest setting");
        String source = opts.containsKey("capture") ? "verified_capture" :
                        opts.containsKey("factors") ? "supplied" : "native_fp64";
        job.manifest().put("factor_source",source);
        job.manifest().put("samples",samples.size());
        factors = switch (source) {
            case "verified_capture" -> loadCapture();
            case "supplied" -> design(job.pin("factors"));
            default -> fit(max);
        };
        if (factors.ids().size() < max || !Collections.disjoint(fixed.ids(),factors.ids()))
            throw new IOException("Supply enough factors and distinct covariate and factor column names");
        writeDesign("factors.tsv",false,max);
        job.warnings().add("Linear scan with intercept on supplied pairs. Confirm cis eligibility, factor order and population. " +
                "Prefixes share one fit. Discovery-based selection needs independent validation.");
        PeerGridRegression.scan(expression.values(),dosage.values(),fixed.values(),factors.values(),grid,pairs,
                (k,i,df,beta,se,p,status) -> tests.add(k,expression.ids().get(pairs[i][0]),
                        dosage.ids().get(pairs[i][1]),df,beta,se,p,status));
    }

    void export(int count) throws IOException {
        writeDesign("selected-covariates.tsv",true,count);
    }

    private void writeDesign(String file, boolean includeFixed, int n) throws IOException {
        List<String> columns = new ArrayList<>();
        columns.add("sample_id");
        if (includeFixed) columns.addAll(fixed.ids());
        columns.addAll(factors.ids().subList(0,n));
        try (var out = output(job.dir(),file,columns.toArray(String[]::new))) {
            Object[] fields = new Object[columns.size()];
            for (int i=0;i<samples.size();i++) {
                fields[0] = samples.get(i);
                int col = 1;
                if (includeFixed) for (double[] values : fixed.values()) fields[col++] = values[i];
                for (int j=0;j<n;j++) fields[col++] = factors.values()[j][i];
                out.printRecord(fields);
            }
        }
    }
}
