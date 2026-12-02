/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;
import org.jlinalg.gwas.GctbPosteriorSamples;
import org.jlinalg.gwas.GctbSparseLd;
import static org.jlinalg.cli.GctbWorkflowAudit.require;

/** Validates complete source output, including the four-component chain and SNP effect traces. */
final class GctbSparseAudit {
    private GctbSparseAudit() { }
    record Alleles(String first, String second, float frequency) { }
    record Summary(long rows, Map<String, Alleles> matched) { }
    private static final Pattern SPACE = Pattern.compile("\\s+");
    private static final List<String> PARAMETERS = List.of("NumSnp1","NumSnp2","NumSnp3","NumSnp4","SigmaSq","ResVar","GenVar","hsq");
    private static final String CORE = "NumSnp1 NumSnp2 NumSnp3 NumSnp4 NnzSnp SigmaSq ResVar GenVar hsq";
    private static final String SNPS = "Id Name Chrom Position A1 A2 A1Frq A1Effect SE PIP LastSampleEff";

    private static String[] fields(String line) throws IOException {
        require(line != null, "Unexpected end of GCTB table");
        return SPACE.split(line.strip());
    }
    private static void header(String line, String expected) throws IOException {
        require(Arrays.equals(fields(line), expected.split(" ")), "Expected GCTB header " + expected);
    }
    private static double finite(String token) throws IOException {
        double number = Double.parseDouble(token);
        require(Double.isFinite(number), "Nonfinite original GCTB number " + token);
        return number;
    }
    static Summary readSummary(Path path, Set<String> wanted) throws IOException {
        Map<String, Alleles> found = new HashMap<>();
        long rows = 0;
        try (var in = Files.newBufferedReader(path)) {
            String[] labels = fields(in.readLine());
            String[] upper = Arrays.stream(labels).map(s -> s.toUpperCase(java.util.Locale.ROOT)).toArray(String[]::new);
            if (upper.length == 8 && upper[4].equals("BETA")) upper[4] = "B";
            require(Arrays.equals(upper, "SNP A1 A2 FREQ B SE P N".split(" ")), "Expected GWAS columns SNP A1 A2 freq b se p N");
            for (String line; (line = in.readLine()) != null;) {
                String[] f = fields(line);
                require(f.length == 8, "Wrong GWAS row width");
                rows++;
                if (!wanted.contains(f[0])) continue;
                float[] x = new float[5];
                for (int j = 0; j < x.length; j++) {
                    var value = GctbSourceNumbers.atof(f[j+3]);
                    require(!value.discardedOrUnrecognizedText() && Float.isFinite(value.value()), "Malformed GWAS number for " + f[0]);
                    x[j] = value.value();
                }
                require((x[0] == -1 || (x[0] >= 0 && x[0] <= 1)) && x[1] != -999 && x[2] > 0 &&
                        x[3] >= 0 && x[3] <= 1 && x[4] > 0, "Invalid GWAS statistics for " + f[0]);
                require(found.putIfAbsent(f[0], new Alleles(f[1],f[2],x[0])) == null, "Duplicate GWAS SNP " + f[0]);
            }
        }
        return new Summary(rows, found);
    }

    private static void printed(String token, double value, double tolerance) throws IOException {
        require(Double.isFinite(value) && Math.abs(finite(token) - value) <= tolerance + 2*Math.ulp(value),
                "Original SNP output differs from the posterior samples: " + token + " vs " + value);
    }

    static Map<String,Object> check(Path work, GctbSparseLd.Reference ld, Summary summary, boolean weightsOnly) throws IOException {
        String stdout = Files.readString(work.resolve("stdout.log"));
        require(Files.size(work.resolve("stderr.log")) == 0 && !stdout.contains("Error:") && !stdout.contains("ERROR:") &&
                stdout.contains("MCMC cycles completed.") && stdout.contains("Analysis finished:"),
                "Original GCTB failed or returned an incomplete chain. Inspect both worker logs.");
        var samples = GctbPosteriorSamples.read(work.resolve("weights.mcmcsamples/SnpEffects.mcmcsamples.bin"),
                10000,2000,10,new GctbPosteriorSamples.Limits(32L<<30,5_000_000_000L,2_000_000_000L,5_000_000));
        int count = samples.columns();
        require(stdout.contains(count + " matched SNPs in the GWAS summary data (in total " + summary.rows + " SNPs).") &&
                stdout.contains(count + " SNPs on 1 chromosomes are included."), "GCTB and posterior population counts disagree");
        float[] sd = samples.standardDeviations();
        int position = 0, flips = 0, refInSummary = 0;
        var variants = ld.variants();
        for (var v : variants) if (summary.matched.containsKey(v.id())) refInSummary++;
        try (var in = Files.newBufferedReader(work.resolve("weights.snpRes"))) {
            header(in.readLine(),SNPS);
            for (int i = 0; i < count; i++) {
                String[] f = fields(in.readLine());
                require(f.length == 11 && Integer.parseInt(f[0]) == i+1, "Invalid weights table shape/index");
                while (position < variants.size() && !variants.get(position).id().equals(f[1])) position++;
                require(position < variants.size(), "Unexpected or reordered output SNP " + f[1]);
                var v = variants.get(position++);
                var a = summary.matched.get(v.id());
                require(a != null && a.first.equals(f[4]) && a.second.equals(f[5]) &&
                        v.chromosome() == Integer.parseInt(f[2]) && v.position() == Integer.parseInt(f[3]), "Output SNP identity or alleles differ");
                boolean flip = a.first.equals(v.a2()) && a.second.equals(v.a1());
                require(flip || (a.first.equals(v.a1()) && a.second.equals(v.a2())), "Unexpected retained allele mismatch");
                if (flip) flips++;
                float providedAf = a.frequency == -1 ? v.frequency() : a.frequency;
                float alignedAf = flip ? (float)(1.0 - providedAf) : providedAf;
                float scale = (float)Math.sqrt(2.0*alignedAf*(1.0-alignedAf));
                int sign = flip ? -1 : 1;
                printed(f[6],flip ? 1.0-alignedAf : alignedAf,5.0001e-7);
                printed(f[7],sign*samples.mean()[i]/scale,5.0001e-7);
                printed(f[8],sd[i]/scale,5.0001e-7);
                printed(f[9],samples.nonzeroProbability()[i],5.0001e-9);
                printed(f[10],sign*samples.lastSample()[i]/scale,5.0001e-7);
            }
            require(count > 0 && in.readLine() == null, "Empty or excess SNP results");
        }
        var unassigned = checkParameters(work,count,weightsOnly);
        var result = new java.util.TreeMap<String,Object>(Map.of("chromosome", variants.get(0).chromosome(), "reference_snps", variants.size(),
                "reference_entries",ld.entries(),"summary_rows",summary.rows,"reference_ids_in_summary",refInSummary,
                "retained_snps",count,"flipped_output_alleles",flips,"posterior_samples",samples.actualPosteriorSamples(),
                "source_records",samples.storedRecords(),"reference_ids_with_summary_excluded",refInSummary-count));
        result.put("mixture_count_deficits_by_zero_based_iteration",unassigned);
        return result;
    }

    private static Map<String,Long> checkParameters(Path work, int count, boolean weightsOnly) throws IOException {
        var deficits = new java.util.LinkedHashMap<String,Long>();
        try (var core = Files.newBufferedReader(work.resolve("weights.mcmcsamples/CoreParameters.mcmcsamples.txt"));
             var cov = Files.newBufferedReader(work.resolve("weights.mcmcsamples/CovEffects.mcmcsamples.txt"))) {
            header(core.readLine(),CORE);
            for (int k=0; k<10000; k++) {
                String[] f = fields(core.readLine());
                require(f.length == 9, "Invalid parameter trace width");
                long sum = 0;
                for (int j=0; j<4; j++) {
                    int group = Integer.parseInt(f[j]);
                    require(group >= 0, "Negative SNP mixture count");
                    sum += group;
                }
                require(sum <= count && Integer.parseInt(f[4]) == sum-Integer.parseInt(f[0]), "Contradictory SNP mixture counts at iteration " + k);
                if (sum < count) {
                    require(weightsOnly, "Incomplete SNP mixture assignment at zero-based iteration " + k + ": " + sum + " of " + count);
                    deficits.put(Integer.toString(k),count-sum);
                }
                for (int j=5; j<9; j++) require(finite(f[j]) >= 0, "Negative fitted variance or heritability");
                String[] x = fields(cov.readLine());
                require(x.length == 1, "Invalid intercept trace width");
                finite(x[0]);
            }
            require(core.readLine() == null && cov.readLine() == null, "Excess trace rows");
        }
        try (var in = Files.newBufferedReader(work.resolve("weights.parRes"))) {
            header(in.readLine(),"Mean SD");
            for (String p : PARAMETERS) {
                String[] f = fields(in.readLine());
                require(f.length == 3 && p.equals(f[0]) && finite(f[1]) >= 0 && finite(f[2]) >= 0, "Invalid parameter summary for " + p);
            }
            require(in.readLine() == null, "Excess parameter summaries");
        }
        String[] cov = fields(Files.readString(work.resolve("weights.covRes")));
        require(cov.length == 3 && cov[0].equals("Intercept") && finite(cov[2]) >= 0, "Invalid intercept summary");
        finite(cov[1]);
        return deficits;
    }
}
