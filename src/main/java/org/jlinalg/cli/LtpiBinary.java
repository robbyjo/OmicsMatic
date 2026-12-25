/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;

/** LTPI binary scoring, with the same prefix pair consumed by the quantitative updater. */
final class LtpiBinary {
    private LtpiBinary() {}
    private static final String HELP = """
        ltpi binary --bin FILE --prevalence FILE --gencov FILE --out NEW
            [--envcov FILE] [--pi TARGET] [--nsample 50000] [--seed 0] [--rint]
        Supply an IID-keyed TSV (0, 1, X or NA) and a TID prev table in target-first order.
        Covariances have a trait header and no row labels. Default E is diagonal with 1 - diag(G).
        GHK uses --nsample per pass and pattern. One trait uses 1,000,000 draws per pattern.
        --seed accepts 0 through 4294967295. --rint uses average tied ranks across individuals.
        Pass --bout NEW/result to ltpi quantitative. Research phenotypes only.
        For upstream joint selection, shrinkage or retry behavior use ltpi binary-original.
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var tail = new ArrayList<String>();
            for (int i = 0; i < args.length; i++) {
                tail.add(args[i]);
                if (args[i].equals("--rint") && (i+1 == args.length || args[i+1].startsWith("--"))) tail.add("true");
            }
            var opt = FollowupSupport.options(tail.toArray(String[]::new),
                    Set.of("bin","prevalence","gencov","envcov","pi","nsample","seed","rint","out"));
            if (!Set.of("true","false").contains(opt.getOrDefault("rint","false")))
                throw new IllegalArgumentException("--rint expects true or false");
            return VariantScoreAnalysis.execute("ltpi","binary",opt,out,err,
                    (dir,manifest,warnings) -> fit(opt,dir,manifest,warnings));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See ltpi binary --help.");
            return 2;
        }
    }

    private static void fit(Map<String,String> opt, Path dir, Map<String,Object> info,
                            List<String> warnings) throws IOException {
        long seed;
        try { seed = Long.parseLong(opt.getOrDefault("seed","0")); }
        catch (NumberFormatException ex) { seed = -1; }
        if (seed < 0 || seed > 0xffffffffL) throw new IOException("--seed must be an integer in [0,4294967295]");
        int draws = FollowupSupport.integer(opt,"nsample",50000,1,Integer.MAX_VALUE);
        boolean rint = Boolean.parseBoolean(opt.getOrDefault("rint","false"));
        var inputs = new LinkedHashMap<String,Path>();
        for (String flag : List.of("bin","prevalence","gencov","envcov")) {
            if (flag.equals("envcov") && !opt.containsKey(flag)) continue;
            Path path = Path.of(FollowupSupport.required(opt,flag));
            if (!Files.exists(path)) throw new NoSuchFileException("Supply the missing --" + flag + " file " + path);
            inputs.put(flag,path);
            info.put(flag + "_sha256", FollowupSupport.hash(path));
        }
        var table = LtpiNativeData.read(inputs.get("prevalence"),true);
        int tid = table.column("TID"), prev = table.column("prev");
        var observed = new LinkedHashMap<String,Double>();
        var seen = new HashSet<String>();
        for (String[] row : table.rows()) {
            String name = LtpiNativeData.id(row[tid],"TID");
            if (name.equals("IID") || !seen.add(name)) throw new IOException("Reserved or duplicate TID " + name);
            double p = LtpiNativeData.numeric(row[prev],true,"prevalence");
            if (Double.isNaN(p)) continue;
            if (p <= 0 || p >= 1) throw new IOException("Prevalence must be strictly between 0 and 1 for " + name);
            observed.put(name,p);
        }
        var traits = List.copyOf(observed.keySet());
        int n = traits.size();
        if (n == 0) throw new IOException("Supply at least one nonmissing prevalence");
        if (opt.containsKey("pi") && !traits.get(0).equals(opt.get("pi")))
            throw new IOException("--pi must match the first retained prevalence trait " + traits.get(0));
        if (n < seen.size()) warnings.add("Dropped " + (seen.size()-n) + " traits with missing prevalence. Check the target order.");
        if (observed.values().stream().anyMatch(p -> p < 0.01))
            warnings.add("Prevalence below 0.01 can destabilize estimates. Examine simulation sensitivity before use.");
        if (n == 1) warnings.add("One trait uses 1,000,000 unconditional draws per configuration. --nsample applies only to GHK.");

        var samples = configurations(inputs.get("bin"),traits);
        var g = LtpiNativeData.covariance(inputs.get("gencov")).subset(traits).matrix();
        double[][] e = new double[n][n];
        if (inputs.containsKey("envcov")) {
            e = LtpiNativeData.covariance(inputs.get("envcov")).subset(traits).matrix();
        } else {
            for (int i = 0; i < n; i++) e[i][i] = 1 - g[i][i];
            warnings.add("Using diagonal environmental covariance 1 - diag(G). Supply --envcov for correlated residuals.");
        }
        g = LtpiNativeData.prepare(g,"genetic",warnings);
        e = LtpiNativeData.prepare(e,"environmental",warnings);
        var model = new LtpiBinaryModel(g,e,observed.values().stream().mapToDouble(Double::doubleValue).toArray(),draws,seed);
        var estimates = new LinkedHashMap<String,LtpiBinaryModel.Estimate>();
        for (String key : new TreeSet<>(samples.values())) estimates.put(key,model.estimate(key));
        write(dir,samples,estimates,rint);
        info.put("source_release","LTPI 1.0");
        info.put("target",traits.get(0));
        info.put("binary_traits",traits);
        info.put("seed",seed);
        info.put("method",n == 1 ? "single-trait Monte Carlo" : "two-pass GHK");
        info.put("draws_per_pass",n == 1 ? LtpiBinaryModel.SINGLE_DRAWS : draws);
        info.put("rint",rint);
        info.put("configurations",estimates.size());
        info.put("samples",samples.size());
    }

    private static Map<String,String> configurations(Path input, List<String> traits) throws IOException {
        var table = LtpiNativeData.read(input,false);
        int iid = table.column("IID");
        int[] columns = new int[traits.size()];
        for (int i = 0; i < columns.length; i++) columns[i] = table.column(traits.get(i));
        var samples = new LinkedHashMap<String,String>();
        for (String[] row : table.rows()) {
            String id = LtpiNativeData.id(row[iid],"IID");
            if (id.chars().anyMatch(Character::isWhitespace))
                throw new IOException("IID contains whitespace. Use single-token identifiers for LTPI compatibility");
            var key = new StringBuilder();
            for (int i = 0; i < columns.length; i++) {
                String x = row[columns[i]];
                key.append(switch (x) {
                    case "0","1" -> x;
                    case "X","","NA","NaN","nan","N/A","<NA>","null" -> "X";
                    default -> throw new IOException("Expected 0, 1, X or missing for trait " + traits.get(i));
                });
            }
            if (samples.put(id,key.toString()) != null) throw new IOException("Duplicate binary IID " + id);
        }
        if (samples.isEmpty()) throw new IOException("No binary samples");
        return samples;
    }

    private static void write(Path dir, Map<String,String> samples,
                              Map<String,LtpiBinaryModel.Estimate> estimates, boolean rint) throws IOException {
        Map<String,Double> ranks = new HashMap<>();
        if (rint) {
            double[] values = samples.values().stream().mapToDouble(k -> estimates.get(k).eg()).toArray();
            double[] z = LtpiNativeQuantitative.rank(values);
            int row = 0;
            for (String key : samples.values()) ranks.put(key,z[row++]);
        }
        try (var w = Files.newBufferedWriter(dir.resolve("result.config_summary"))) {
            w.write(rint ? "CONF\tEG_obs\tG_SE\tEG\n" : "CONF\tEG\tG_SE\n");
            for (var item : estimates.entrySet()) {
                var e = item.getValue();
                w.write(item.getKey() + "\t" + e.eg() + "\t" + e.spread());
                if (rint) w.write("\t" + ranks.get(item.getKey()));
                w.write("\n");
            }
        }
        try (var w = new BufferedWriter(new OutputStreamWriter(new GZIPOutputStream(
                Files.newOutputStream(dir.resolve("result.ltpi_scores.gz"))), StandardCharsets.UTF_8))) {
            w.write(rint ? "IID\tEG\tLTPI\tCONF\n" : "IID\tLTPI\tCONF\n");
            for (var sample : samples.entrySet()) {
                String key = sample.getValue();
                w.write(sample.getKey() + "\t" + estimates.get(key).eg());
                if (rint) w.write("\t" + ranks.get(key));
                w.write("\t" + key + "\n");
            }
        }
    }
}
