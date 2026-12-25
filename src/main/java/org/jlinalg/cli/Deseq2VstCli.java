/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.function.DoubleUnaryOperator;
import org.jlinalg.sequence.Deseq2SizeFactors;
import org.jlinalg.sequence.Deseq2Vst;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Native variance stabilization with an optional original-package dispersion fit. */
final class Deseq2VstCli {
    private Deseq2VstCli() {}
    private static final Set<String> FIT_OPTIONS = Set.of("engine","rscript","libraries","groups","nsub","timeout");
    private static final String HELP = """
            deseq2-normalize vst --counts counts.tsv --out NEW --trend trend.tsv
            deseq2-normalize vst --counts counts.tsv --out NEW --fit parametric|mean --engine native
            deseq2-normalize vst --counts counts.tsv --out NEW --fit parametric|mean|local [--engine original] --rscript PATH
              Optional for either mode: --type ratio|poscounts OR --factors factors.tsv
              Additional fitting options: --groups groups.tsv, --nsub N, --libraries PATH_LIST, --timeout SECONDS
            Supply gene followed by sample IDs as the counts header and nonnegative integer counts.
            Factors use sample, size_factor. Groups use sample, group. Keep the same sample order.
            Native Java uses a supplied trend with columns fit, parameter, value. Use mean with
            parameter mean or parametric with asymptDisp and extraPois. Reuse local grids only
            on the matching data. See docs/literature/deseq2-vst.md for the local grid format.
            With --fit, the default engine uses R 4.6.1 and DESeq2 1.52.0. Use --engine native
            for Java fitting without R. Omit --libraries, --rscript and --timeout in this mode.
            Native fitting skips a failed parametric fit with guidance for local regression.
            See docs/literature/deseq2-trend.md for gene-dispersions.tsv. The default design
            is intercept only. --groups requests a single factor. --nsub selects the fast vst subset.
            Read vst.tsv, WARNINGS.md and analysis-status.json. Use transformed counts for exploration.
            SKIP3 means restore the prerequisite. FAIL2 means correct inputs and retry in a new directory.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var keys = new HashSet<>(FIT_OPTIONS);
            keys.addAll(Set.of("counts","out","fit","type","trend","factors"));
            String[] local = Arrays.stream(args).filter(a -> !a.equals("--no-log") && !a.equals("--no-config"))
                    .toArray(String[]::new);
            var opts = FollowupSupport.options(local, keys);
            return VariantScoreAnalysis.execute("deseq2-normalize", "vst",
                    Map.of("out",FollowupSupport.required(opts,"out")), out, err,
                    (dir,meta,warnings) -> transform(opts,dir,meta,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See deseq2-normalize vst --help");
            return 2;
        }
    }

    private static void transform(Map<String,String> opts, Path dir, Map<String,Object> meta,
                                  List<String> warnings) throws Exception {
        boolean frozen = opts.containsKey("trend");
        if (frozen == opts.containsKey("fit") || (frozen && !Collections.disjoint(FIT_OPTIONS,opts.keySet())))
            throw new IOException("Choose --trend alone or --fit with its fitting options");
        if (opts.containsKey("factors") && opts.containsKey("type"))
            throw new IOException("Specify either --type or --factors");
        if (!opts.containsKey("counts")) throw new VariantScoreAnalysis.Unavailable("Supply --counts counts.tsv");
        var pins = new LinkedHashMap<String,Pin>();
        for (String name : List.of("counts","factors","groups","trend")) {
            if (!opts.containsKey(name)) continue;
            var pin = input(opts,name);
            pins.put(name,pin);
            meta.put(name+"_sha256",pin.sha256());
        }
        var data = Deseq2NormalizationCli.counts(pins.get("counts").path(),Deseq2SizeFactors.Limits.defaults());
        List<String> samples = data.samples();
        int[][] counts = data.values();
        double[] sf = sizeFactors(opts,pins,data,meta);
        int[] groups = groupCodes(pins,samples,meta);
        double[] means = new double[counts.length];
        double maximum = 0;
        for (int i = 0; i < counts.length; i++) {
            double sum = 0, correction = 0;
            for (int j = 0; j < sf.length; j++) {
                double q = counts[i][j] / sf[j];
                if (!Double.isFinite(q)) throw new IOException("Nonfinite normalized count. Check size factors");
                maximum = Math.max(maximum,q);
                double add = q - correction, next = sum + add;
                correction = (next - sum) - add;
                sum = next;
            }
            means[i] = sum / sf.length;
        }
        Path trend = dir.resolve("trend.tsv");
        if (frozen) {
            Files.copy(pins.get("trend").path(),trend);
            warnings.add("Confirm that the supplied dispersion trend and size factors are appropriate for these samples. No model was fitted.");
        } else {
            String engine = opts.getOrDefault("engine","original");
            meta.put("fit_engine",engine);
            switch (engine) {
                case "native" -> Deseq2NativeTrend.run(opts,dir,data,sf,groups,meta,warnings);
                case "original" -> Deseq2TrendFit.run(opts,dir,data,sf,means,maximum,groups,meta,warnings);
                default -> throw new IOException("Use --engine native or original with --fit");
            }
        }
        var transform = readTrend(trend,means,sf,maximum,meta);
        if (!frozen && !opts.get("fit").equals(meta.get("actual_fit")))
            warnings.add("DESeq2 changed the requested "+opts.get("fit")+" fit to "+meta.get("actual_fit")+". Check fit-messages.txt.");
        if (meta.get("actual_fit").equals("local"))
            warnings.add("Local calibration uses the whole matrix and its size factors. Do not transfer this sampled grid to another matrix.");
        write(dir,data,sf,transform);
        for (var pin : pins.values()) {
            pin.check();
            if (!FollowupSupport.hash(pin.path()).equals(pin.sha256())) throw new IOException("Input changed during transformation");
            pin.check();
        }
        meta.put("genes",counts.length);
        meta.put("samples",sf.length);
        meta.put("engine","Java VST, DESeq2 1.52.0");
        warnings.add("Use vst.tsv for exploratory comparisons. Retain raw counts and design information for differential testing. Negative transformed values can be valid.");
    }

    static double[] sizeFactors(Map<String,String> opts, Map<String,Pin> pins,
                                Deseq2NormalizationCli.Counts data, Map<String,Object> meta) throws IOException {
        var samples = data.samples();
        var counts = data.values();
        double[] sf;
        if (pins.containsKey("factors")) {
            String[] values = aligned(pins.get("factors").path(),samples,"size_factor");
            sf = new double[values.length];
            for (int i = 0; i < sf.length; i++) {
                sf[i] = number(values[i],"size factor");
                if (sf[i] <= 0) throw new IOException("Supply positive size factors");
            }
            meta.put("normalization","supplied size factors");
        } else {
            String method = opts.getOrDefault("type","ratio");
            var type = switch (method) {
                case "ratio" -> Deseq2SizeFactors.Type.RATIO;
                case "poscounts" -> Deseq2SizeFactors.Type.POSCOUNTS;
                default -> throw new IOException("Use ratio or poscounts");
            };
            var result = Deseq2SizeFactors.estimate(counts,type);
            if (type == Deseq2SizeFactors.Type.POSCOUNTS) {
                // estimateSizeFactors(dds) passes the computed positive-count geometric
                // means back as geoMeans, which triggers centering in the matrix helper.
                double[] geometric = result.logGeometricMeans();
                for (int i = 0; i < geometric.length; i++) geometric[i] = Math.exp(geometric[i]);
                result = Deseq2SizeFactors.estimate(counts,type,geometric,null,
                        Deseq2SizeFactors.Limits.defaults(),() -> false);
            }
            if (!result.usableForFit()) throw new IOException("Invalid size factors. Check library sizes and rows with zeros");
            sf = result.factors();
            meta.put("normalization",method);
        }
        return sf;
    }

    static int[] groupCodes(Map<String,Pin> pins, List<String> samples, Map<String,Object> meta) throws IOException {
        int[] groups = null;
        if (pins.containsKey("groups")) {
            String[] values = aligned(pins.get("groups").path(),samples,"group");
            var codes = new LinkedHashMap<String,Integer>();
            groups = new int[values.length];
            for (int j = 0; j < values.length; j++) groups[j] = codes.computeIfAbsent(values[j], k -> codes.size()+1);
            if (codes.size() < 2 || codes.size() >= groups.length)
                throw new IOException("Use at least two groups with replication, or omit --groups for an intercept-only fit");
            meta.put("groups",codes.size());
        }
        return groups;
    }

    static void writeFactors(Path dir, Deseq2NormalizationCli.Counts data, double[] factors) throws IOException {
        try (var out = Files.newBufferedWriter(dir.resolve("size-factors.tsv"))) {
            out.write("sample\tsize_factor\n");
            for (int j = 0; j < factors.length; j++) out.write(data.samples().get(j)+"\t"+factors[j]+"\n");
        }
    }

    private static String[] aligned(Path file, List<String> samples, String value) throws IOException {
        String[] result = new String[samples.size()];
        try (var in = Files.newBufferedReader(file)) {
            String header = in.readLine();
            boolean extended = value.equals("size_factor") && "sample\tsize_factor\tselected_gene_entries".equals(header);
            if (!extended && !("sample\t"+value).equals(header)) throw new IOException("Expected tab-separated sample and "+value);
            for (int i = 0; i < result.length; i++) {
                String line = in.readLine();
                if (line == null) throw new IOException("Missing sample in "+value+" table");
                String[] f = line.split("\t",-1);
                if (f.length != (extended ? 3 : 2) || !samples.get(i).equals(f[0]) || f[1].isBlank())
                    throw new IOException("Check sample order and "+value+" at line "+(i+2));
                result[i] = f[1];
            }
            if (in.readLine() != null) throw new IOException("Extra sample in "+value+" table");
        }
        return result;
    }

    private static DoubleUnaryOperator readTrend(Path file, double[] means, double[] sf,
                                                  double maximum, Map<String,Object> meta) throws IOException {
        String fit = null;
        var parameters = new LinkedHashMap<String,Double>();
        try (var reader = Files.newBufferedReader(file)) {
            if (!"fit\tparameter\tvalue".equals(reader.readLine())) throw new IOException("Expected trend header fit, parameter, value");
            for (String line; (line=reader.readLine()) != null;) {
                String[] f = line.split("\t",-1);
                if (f.length != 3 || f[1].isBlank() || (fit != null && !fit.equals(f[0])) || parameters.size() > Deseq2Vst.GRID)
                    throw new IOException("Expected a single fitted trend");
                fit = f[0];
                if (parameters.put(f[1],number(f[2],"trend parameter")) != null)
                    throw new IOException("Duplicate trend parameter");
            }
        }
        if (fit == null) throw new IOException("Missing fitted trend");
        meta.put("actual_fit",fit);
        if (fit.equals("mean") && parameters.keySet().equals(Set.of("mean")))
            return Deseq2Vst.mean(parameters.get("mean"));
        if (fit.equals("parametric") && parameters.keySet().equals(Set.of("asymptDisp","extraPois")))
            return Deseq2Vst.parametric(parameters.get("asymptDisp"),parameters.get("extraPois"));
        if (fit.equals("local") && parameters.size() == Deseq2Vst.GRID + 1 && parameters.containsKey("max_normalized")) {
            if (maximum <= 0 || Math.abs(maximum - parameters.get("max_normalized")) > 1e-12 * maximum)
                throw new IOException("Local trend grid does not match the normalized maximum. Refit for this matrix");
            double[] d = new double[Deseq2Vst.GRID];
            for (int i = 0; i < d.length; i++) {
                Double value = parameters.get("d"+(i+1));
                if (value == null) throw new IOException("Missing local dispersion at grid position "+(i+1));
                d[i] = value;
            }
            return Deseq2Vst.local(maximum,Arrays.stream(sf).map(x -> 1/x).average().orElseThrow(),means,d);
        }
        throw new IOException("Check the fitted trend type and named parameters against deseq2-normalize vst --help");
    }

    private static void write(Path dir, Deseq2NormalizationCli.Counts data, double[] factors,
                              DoubleUnaryOperator transform) throws IOException {
        writeFactors(dir,data,factors);
        try (var out = Files.newBufferedWriter(dir.resolve("vst.tsv"))) {
            out.write("gene\t"+String.join("\t",data.samples())+"\n");
            for (int i = 0; i < data.values().length; i++) {
                out.write(data.genes().get(i));
                for (int j = 0; j < factors.length; j++) {
                    double value = transform.applyAsDouble(data.values()[i][j]/factors[j]);
                    if (!Double.isFinite(value)) throw new IOException("Nonfinite VST result. Check the trend and factors");
                    out.write("\t"+value);
                }
                out.write('\n');
            }
        }
    }
}
