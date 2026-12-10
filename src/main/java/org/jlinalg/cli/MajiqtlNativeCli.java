/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Conditional MAJIQTL correlated hypothesis weighting from observed and matched null statistics. */
public final class MajiqtlNativeCli {
    private MajiqtlNativeCli() {}
    public static final String HELP = """
        majiqtl weighted-test --tests FILE --null FILE --out NEW [--fwer 0.05] [--lambda GRID]
        Headered TSV or gzip. Tests: gene variant junction nominal_p statistic gp_prediction.
        Null: gene variant junction, followed by distinct named columns for aligned joint-null replicates.
        Supply each variant × junction combination once per gene in both files. GP values are predictions
        before the source's 1-minus transform. The three key columns align across files by value.
        Default GRID is the 15 published slopes. Supply a comma-separated grid to change it.
        genes.tsv reports strict empirical P, nominal lead, max-T and calibration per gene/lambda.
        bounds.tsv gives per-pair critical values. Null draws determine correlation and resolution.
        """;
    private static final String TEST_HEADER = "gene\tvariant\tjunction\tnominal_p\tstatistic\tgp_prediction";
    private record Key(String variant,String junction) {}
    private record Test(double statistic,double prediction,int index) {}
    private static final class Gene {
        final Map<Key,Test> pairs = new LinkedHashMap<>();
        final Set<String> variants = new HashSet<>();
        final Set<String> junctions = new HashSet<>();
        Key lead;
        double leadP = 1;
        double[][] draws;
        int received;
        boolean missingNull;
    }

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        if (args.length == 0 || !args[0].equals("weighted-test")) {
            err.println("FAIL2. Specify majiqtl weighted-test --help.");
            return 2;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                                                  Set.of("tests","null","out","lambda","fwer"));
            return VariantScoreAnalysis.execute("majiqtl","weighted-test",options,out,err,(work,manifest,warnings) -> {
                var tests = Path.of(FollowupSupport.required(options,"tests"));
                var nullFile = Path.of(FollowupSupport.required(options,"null"));
                double fwer = finite(options.getOrDefault("fwer","0.05"),"FWER");
                if (fwer <= 0 || fwer >= 1) throw new IOException("FWER must lie strictly between 0 and 1");
                var genes = readTests(tests);
                writeResults(genes,nullFile,grid(options.get("lambda")),fwer,work,manifest,warnings);
            });
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage());
            return 2;
        }
    }

    private static double[] grid(String text) throws IOException {
        if (text == null) return MajiqtlNativeModel.DEFAULT_GRID.clone();
        String[] fields = text.split(",",-1);
        double[] values = new double[fields.length];
        var seen = new HashSet<Double>();
        for (int i=0; i<fields.length; i++) {
            double value = finite(fields[i],"lambda");
            values[i] = value == 0 ? 0 : value;
            if (values[i] < 0 || !seen.add(values[i])) throw new IOException("Supply distinct nonnegative lambda values");
        }
        return values;
    }
    private static double finite(String field,String label) throws IOException {
        try {
            double value = Double.parseDouble(field);
            if (Double.isFinite(value)) return value;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected a finite number for "+label+", got '"+field+"'");
    }
    private static boolean missing(String s) { return s.equals("NA") || s.equalsIgnoreCase("NaN"); }
    private static Key key(String[] fields,long row) throws IOException {
        for (int i=0; i<3; i++) {
            if (fields[i].isBlank()) throw new IOException("Blank gene, variant or junction at row "+row);
        }
        return new Key(fields[1],fields[2]);
    }

    private static Map<String,Gene> readTests(Path tests) throws IOException {
        var genes = new LinkedHashMap<String,Gene>();
        try (var reader=FollowupSupport.textReader(tests)) {
            if (!TEST_HEADER.equals(reader.readLine())) throw new IOException("Expected tests header: "+TEST_HEADER);
            long row = 1;
            for (String line; (line=reader.readLine()) != null;) {
                row++;
                String[] fields = line.split("\t",-1);
                if (fields.length != 6) throw new IOException("Expected six test fields at row "+row);
                Key key = key(fields,row);
                Gene gene = genes.computeIfAbsent(fields[0],ignored -> new Gene());
                double p = missing(fields[3]) ? Double.NaN : finite(fields[3],"nominal_p at row "+row);
                if (p < 0 || p > 1) throw new IOException("Nominal P lies outside [0,1] at row "+row);
                double stat = finite(fields[4],"observed statistic at row "+row);
                double prediction = finite(fields[5],"GP prediction at row "+row);
                var test = new Test(stat,prediction,gene.pairs.size());
                if (gene.pairs.putIfAbsent(key,test) != null) throw new IOException("Duplicate test at row "+row);
                gene.variants.add(key.variant());
                gene.junctions.add(key.junction());
                if (p < gene.leadP) {
                    gene.leadP = p;
                    gene.lead = key;
                }
            }
        }
        for (var item : genes.entrySet()) {
            Gene gene = item.getValue();
            long expected = (long)gene.variants.size()*gene.junctions.size();
            if (gene.pairs.size() != expected) {
                throw new IOException("Missing variant × junction tests for "+item.getKey()+"; expected "+expected);
            }
        }
        return genes;
    }

    private static void writeResults(Map<String,Gene> genes,Path nullFile,double[] grid,double fwer,
                                     Path work,Map<String,Object> manifest,List<String> warnings) throws IOException {
        int unmatched = 0;
        int missingGenes = 0;
        try (var reader=FollowupSupport.textReader(nullFile);
             var summary=Files.newBufferedWriter(work.resolve("genes.tsv"));
             var bounds=Files.newBufferedWriter(work.resolve("bounds.tsv"))) {
            String header = reader.readLine();
            if (header == null || !header.startsWith("gene\tvariant\tjunction\t")) {
                throw new IOException("Expected null header: gene, variant, junction and named draws");
            }
            String[] names = header.split("\t",-1);
            var unique = new HashSet<>(List.of(names));
            if (names.length < 4 || unique.size() != names.length || unique.stream().anyMatch(String::isBlank)) {
                throw new IOException("Every null draw requires a distinct nonblank column name");
            }
            int replicates = names.length-3;
            summary.write("gene\tlambda\tvariants\tjunctions\tnull_draws\tlead_variant\tlead_junction\tlead_nominal_p\tmaxT_quantile\tscale\tcalibration_volume\tobserved_max_margin\texceedances\tsgene_p\tstatus\n");
            bounds.write("gene\tlambda\tvariant\tjunction\tweight\tcritical_value\n");
            long row = 1;
            for (String line; (line=reader.readLine()) != null;) {
                row++;
                String[] fields = line.split("\t",-1);
                if (fields.length != names.length) throw new IOException("Wrong null draw count at row "+row);
                Key key = key(fields,row);
                Gene gene = genes.get(fields[0]);
                Test test = gene == null ? null : gene.pairs.get(key);
                if (test == null) throw new IOException("Null row "+row+" has no matching test");
                if (gene.received == gene.pairs.size()) throw new IOException("Duplicate null row for "+fields[0]+" at row "+row);
                if (gene.draws == null) gene.draws = new double[gene.pairs.size()][];
                if (gene.draws[test.index()] != null) throw new IOException("Duplicate null test at row "+row);
                double[] values = new double[replicates];
                for (int i=0; i<replicates; i++) {
                    String value = fields[i+3];
                    if (missing(value)) gene.missingNull = true;
                    else values[i] = finite(value,"null statistic");
                }
                gene.draws[test.index()] = values;
                gene.received++;
                if (gene.received == gene.pairs.size()) {
                    unmatched += emit(fields[0],gene,grid,fwer,replicates,summary,bounds);
                    if (gene.missingNull) missingGenes++;
                    gene.draws = null;
                }
            }
            for (var item : genes.entrySet()) {
                if (item.getValue().received != item.getValue().pairs.size()) throw new IOException("Missing null rows for gene "+item.getKey());
            }
            manifest.put("null_draws",replicates);
        }
        manifest.put("genes",genes.size());
        manifest.put("lambda_grid",Arrays.stream(grid).boxed().toList());
        manifest.put("fwer",fwer);
        manifest.put("unmatched_calibration_volumes",unmatched);
        manifest.put("genes_with_missing_nulls",missingGenes);
        if (genes.isEmpty()) warnings.add("Input has headers and zero tested genes.");
        if (unmatched > 0) warnings.add(unmatched+" gene/lambda combinations did not attain the target null coverage within 1e-5. The tables contain the source bisection result.");
        if (missingGenes > 0) warnings.add(missingGenes+" genes had a missing null statistic. Their weighted P values are NA, matching the source.");
    }

    private static int emit(String id,Gene gene,double[] grid,double fwer,int draws,
                            BufferedWriter summary,BufferedWriter bounds) throws IOException {
        double[] statistics = new double[gene.pairs.size()];
        double[] predictions = new double[statistics.length];
        for (Test test : gene.pairs.values()) {
            statistics[test.index()] = test.statistic();
            predictions[test.index()] = test.prediction();
        }
        String leadVariant = gene.lead == null ? "" : gene.lead.variant();
        String leadJunction = gene.lead == null ? "" : gene.lead.junction();
        double quantile = gene.missingNull ? Double.NaN : MajiqtlNativeModel.maxTQuantile(gene.draws,fwer);
        int unmatched = 0;
        for (double lambda : grid) {
            String prefix = id+"\t"+lambda+"\t";
            summary.write(prefix+gene.variants.size()+"\t"+gene.junctions.size()+"\t"+draws+"\t"+
                          leadVariant+"\t"+leadJunction+"\t"+gene.leadP+"\t");
            if (gene.missingNull) {
                summary.write("NA\tNA\tNA\tNA\tNA\tNA\tMISSING_NULL\n");
                continue;
            }
            var fit = MajiqtlNativeModel.calibrate(gene.draws,statistics,predictions,lambda,fwer,quantile);
            if (!fit.volumeMatched()) unmatched++;
            summary.write(quantile+"\t"+fit.scale()+"\t"+fit.volume()+"\t"+fit.statistic()+"\t"+
                          fit.exceedances()+"\t"+fit.p()+"\t"+(fit.volumeMatched() ? "OK" : "DISCRETE_VOLUME")+"\n");
            for (var pair : gene.pairs.entrySet()) {
                Test test = pair.getValue();
                double weight = Math.exp(lambda*(1-test.prediction()));
                bounds.write(prefix+pair.getKey().variant()+"\t"+pair.getKey().junction()+"\t"+weight+
                             "\t"+fit.bounds()[test.index()]+"\n");
            }
        }
        return unmatched;
    }
}
