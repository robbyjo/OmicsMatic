/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import org.jlinalg.genetics.NumpyGeneLd;

final class NumpyGeneLdCli {
    static final String HELP = """
            numpy gene-ld --input GENOTYPES.tsv[.gz] --out NEW [--ld-samples IDS.tsv[.gz]]
              [--missing propagate|mean|error] [--absent-identity true|false]
              [--reference-version 1.23.5] [--python EXE]
            Supply one gene per file. The first column is id, followed by counted diploid variant dosages.
            frequencies.tsv reports full-cohort counted and minor allele frequencies. ld.tsv is signed Pearson r.
            --ld-samples selects LD rows only. A sample list is a one-column table headed id.
            """;
    private static final String VERSION = "1.23.5";

    private NumpyGeneLdCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("input","out","ld-samples","missing","absent-identity","reference-version","python"));
            return VariantScoreAnalysis.execute("numpy","gene-ld",options,out,err,
                    (dir, manifest, warnings) -> analyze(options, dir, manifest, warnings));
        } catch (RuntimeException e) {
            err.println("FAIL2. " + e.getMessage() + ". See numpy gene-ld --help.");
            return 2;
        }
    }

    private static void analyze(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException, InterruptedException {
        if (!VERSION.equals(options.getOrDefault("reference-version", VERSION))) {
            throw new IOException("For gene-ld the qualified NumPy release is " + VERSION);
        }
        String policy = options.getOrDefault("missing","propagate");
        if (!Set.of("propagate","mean","error").contains(policy)) throw new IOException("Choose --missing propagate, mean or error");
        var missing = NumpyGeneLd.Missing.valueOf(policy.toUpperCase(Locale.ROOT));
        boolean complete = switch (options.getOrDefault("absent-identity","false")) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IOException("--absent-identity requires true or false");
        };
        Path input = Path.of(FollowupSupport.required(options,"input"));
        Path subset = options.containsKey("ld-samples") ? Path.of(options.get("ld-samples")) : null;
        manifest.put("reference_numpy",VERSION);
        manifest.put("input_sha256",FollowupSupport.hash(input));
        if (subset != null) manifest.put("ld_samples_sha256",FollowupSupport.hash(subset));
        manifest.put("missing_policy",policy);
        manifest.put("absent_identity",complete);
        manifest.put("ld_orientation","signed correlation on input counted alleles");
        manifest.put("engine",options.containsKey("python") ? "original-numpy" : "native-java");
        if (options.containsKey("python")) {
            var args = List.of(input.toAbsolutePath().toString(), VERSION, policy, String.valueOf(complete),
                               subset == null ? "" : subset.toAbsolutePath().toString());
            NumpyOriginal.worker(options.get("python"), VERSION, "gene_ld.py", args, dir,
                    List.of("frequencies.tsv","ld.tsv","runtime.json"), manifest, warnings);
            return;
        }

        List<String> header;
        int samples = 0;
        try (var reader = FollowupSupport.textReader(input)) {
            String line = reader.readLine();
            if (line == null) throw new IOException("Empty genotype file");
            header = DelimitedData.parse(line,'\t',1,input);
            if (header.size()<2 || !"id".equals(header.get(0)) || header.stream().anyMatch(String::isBlank)
                    || new HashSet<>(header).size()!=header.size()) {
                throw new IOException("Supply id followed by distinct, nonempty variant names");
            }
            while (reader.readLine()!=null) samples++;
        }
        if (samples==0) throw new IOException("Supply at least one genotype row");
        var requested = subset == null ? null : sampleList(subset);
        int nVariants = header.size()-1;
        var columns = new double[nVariants][samples];
        var ldSamples = subset == null ? null : new boolean[samples];
        var ids = new HashSet<String>();
        int row = 0;
        try (var reader = FollowupSupport.textReader(input)) {
            String first = reader.readLine();
            if (first == null || !header.equals(DelimitedData.parse(first,'\t',1,input))) {
                throw new IOException("Genotype header changed during reading");
            }
            String line;
            while ((line=reader.readLine())!=null) {
                var cells = DelimitedData.parse(line,'\t',row+2L,input);
                if (row>=samples || cells.size()!=header.size() || cells.get(0).isBlank() || !ids.add(cells.get(0))) {
                    throw new IOException("Unexpected width, empty ID or duplicate sample at line "+(row+2));
                }
                if (requested!=null) ldSamples[row] = requested.contains(cells.get(0));
                for (int j=0;j<nVariants;j++) columns[j][row] = dosage(cells.get(j+1),row+2,header.get(j+1));
                row++;
            }
        }
        if (row!=samples) throw new IOException("Genotype row count changed during reading");
        if (requested!=null && !ids.containsAll(requested)) throw new IOException("An LD sample ID is absent from the genotype matrix");
        int ldCount = requested==null ? samples : requested.size();
        var result = NumpyGeneLd.compute(columns,ldSamples,missing,complete);
        int undefined = 0, filled = 0, incomplete = 0;
        try (var frequencies = VariantScoreAnalysis.output(dir,"frequencies.tsv","id","n_called","counted_af","maf","ld_n_called","identity_completed");
             var ld = VariantScoreAnalysis.output(dir,"ld.tsv",header.toArray(String[]::new))) {
            for (int j=0;j<nVariants;j++) {
                String id = header.get(j+1);
                frequencies.printRecord(id,result.called()[j],result.frequency()[j],result.maf()[j],result.ldCalled()[j],result.identityCompleted()[j]);
                var values = new Object[nVariants+1];
                values[0] = id;
                for (int k=0;k<nVariants;k++) values[k+1] = result.ld()[j][k];
                ld.printRecord(values);
                if (!Double.isFinite(result.ld()[j][j])) undefined++;
                if (result.identityCompleted()[j]) filled++;
                if (result.called()[j]<samples) incomplete++;
            }
        }
        if (incomplete>0) warnings.add("Missing diploid dosage in "+incomplete+" variant(s). Check n_called and the recorded "+policy+" policy.");
        if (undefined>0) warnings.add("Undefined signed LD for "+undefined+" variant(s). Inspect missing calls and dosage variance before using this matrix downstream.");
        if (filled>0) warnings.add("Identity completion applied to "+filled+" variant(s) fixed at a dosage boundary in the LD sample. Inspect identity_completed before interpreting LD.");
        manifest.put("samples",samples);
        manifest.put("ld_samples",ldCount);
        manifest.put("variants",nVariants);
        manifest.put("undefined_ld_variants",undefined);
        manifest.put("identity_completed_variants",filled);
    }

    private static Set<String> sampleList(Path path) throws IOException {
        var ids = new HashSet<String>();
        try (var reader = FollowupSupport.textReader(path)) {
            if (!"id".equals(reader.readLine())) throw new IOException("Expected LD sample list with header id");
            String line;
            int row = 1;
            while ((line=reader.readLine())!=null) {
                var cells = DelimitedData.parse(line,'\t',++row,path);
                if (cells.size()!=1 || cells.get(0).isBlank() || !ids.add(cells.get(0))) {
                    throw new IOException("Invalid or duplicate LD sample ID at line "+row);
                }
            }
        }
        if (ids.isEmpty()) throw new IOException("The LD sample list is empty");
        return ids;
    }

    private static double dosage(String text, int line, String variant) throws IOException {
        String s = text.trim();
        if (s.isEmpty() || s.equals(".") || s.equalsIgnoreCase("NA") || s.equalsIgnoreCase("NaN")) return Double.NaN;
        try {
            double value = Double.parseDouble(s);
            if (Double.isFinite(value) && value>=0 && value<=2) return value;
        } catch (NumberFormatException ex) {
            // Provide a source-coordinate diagnostic for malformed and out-of-range values.
        }
        throw new IOException("Expected diploid dosage in [0,2] at line "+line+", variant "+variant);
    }
}
