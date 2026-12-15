/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import org.apache.commons.csv.CSVFormat;
import java.io.IOException;
import java.io.RandomAccessFile;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Validates and launches the installed lme4 worker using ordinary process arguments. */
final class Lme4Original {
    private Lme4Original() {}
    static void run(Map<String,String> opts, Path input, Path out, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        if (!Files.isRegularFile(input)) throw new VariantScoreAnalysis.Unavailable("Restore the local model input TSV");
        var request = new LinkedHashMap<String,Object>();
        String family = FollowupSupport.required(opts,"family");
        if (!Set.of("binomial","gaussian","poisson","negative-binomial").contains(family)) throw new IOException("Choose --family gaussian, binomial, poisson or negative-binomial");
        String formula = FollowupSupport.required(opts,"formula");
        if (formula.isBlank() || formula.length() > 16384) throw new IOException("Supply one nonempty model formula up to 16 KiB");
        for (String key : List.of("expected-version","weights","optimizer","df-method"))
            if (opts.containsKey(key)) request.put(key.replace('-','_'), opts.get(key));
        if (opts.containsKey("df-method") && !Set.of("none","satterthwaite").contains(opts.get("df-method")))
            throw new IOException("Choose --df-method none or satterthwaite");
        for (String key : List.of("reml","calc-derivs","anova")) if (opts.containsKey(key)) {
            if (!Set.of("true","false").contains(opts.get(key))) throw new IOException("--"+key+" requires true or false");
            request.put(key.replace('-','_'), Boolean.valueOf(opts.get(key)));
        }
        if (opts.containsKey("maxfun")) request.put("maxfun", FollowupSupport.integer(opts,"maxfun",100000,1,Integer.MAX_VALUE));
        if (opts.containsKey("n-agq")) request.put("n_agq", FollowupSupport.integer(opts,"n-agq",1,0,Integer.MAX_VALUE));
        int timeout = FollowupSupport.integer(opts,"timeout",3600,1,Integer.MAX_VALUE);
        String inputHash = FollowupSupport.hash(input);
        request.put("input", input.toAbsolutePath().toString());
        request.put("input_sha256", inputHash);
        request.put("formula", formula);
        request.put("family", family);
        String runner = opts.getOrDefault("rscript","Rscript");
        Path worker = out.resolve("fit.R"), arguments = out.resolve("request.json"), log = out.resolve("runtime.log");
        try (var stream = Lme4Original.class.getResourceAsStream("/org/jlinalg/lme4/fit.R")) {
            if (stream == null) throw new IOException("Missing bundled lme4 worker. Restore the complete OmicsMatic JAR");
            Files.copy(stream, worker);
        }
        try {
            Files.writeString(arguments,new Gson().toJson(request),StandardCharsets.UTF_8);
            var builder = new ProcessBuilder(runner,"--vanilla",worker.toAbsolutePath().toString(),
                    arguments.toAbsolutePath().toString(),out.toAbsolutePath().toString());
            builder.redirectErrorStream(true).redirectOutput(log.toFile());
            Process child;
            try { child = builder.start(); }
            catch (IOException e) { throw new VariantScoreAnalysis.Unavailable("Cannot start "+runner+". Select an Rscript with lme4 and jsonlite installed"); }
            try {
                if (!child.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("lme4 exceeded "+timeout+" seconds. Review model size and raise --timeout if needed");
            } finally {
                if (child.isAlive()) {
                    OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                    child.destroyForcibly();
                    child.waitFor();
                }
            }
            if (child.exitValue()!=0) {
                String detail;
                try (var f = new RandomAccessFile(log.toFile(),"r")) {
                    byte[] tail = new byte[(int)Math.min(8192,f.length())];
                    f.seek(f.length()-tail.length); f.readFully(tail);
                    detail = new String(tail,StandardCharsets.UTF_8).strip();
                }
                if (child.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(detail);
                throw new IOException("Original lme4 exited "+child.exitValue()+". "+detail);
            }
            JsonObject runtime;
            try (var reader = Files.newBufferedReader(out.resolve("runtime.json"))) {
                runtime=JsonParser.parseReader(reader).getAsJsonObject();
            }
            if (!inputHash.equals(runtime.get("input_sha256").getAsString()) || !inputHash.equals(FollowupSupport.hash(input)) ||
                    !family.equals(runtime.get("family").getAsString()) || !formula.equals(runtime.get("formula").getAsString()))
                throw new IOException("Source input or supplied formula changed during the lme4 fit");
            int n = runtime.get("nobs").getAsInt(), total=runtime.get("n_input").getAsInt();
            if (n < 1 || total < n) throw new IOException("Inconsistent fitted observation count from lme4");
            checkTable(out.resolve("fixed-effects.tsv"),List.of("term","estimate","std_error","statistic"),runtime.get("fixed_terms").getAsInt());
            checkTable(out.resolve("random-effects.tsv"),List.of("group","level","term","estimate"),runtime.get("random_terms").getAsInt());
            checkTable(out.resolve("variance-components.tsv"),List.of("group","term1","term2","variance_covariance","sd_correlation"),runtime.get("variance_components").getAsInt());
            checkTable(out.resolve("fitted.tsv"),List.of("row","fitted","residual"),n);
            if ("satterthwaite".equals(opts.get("df-method")))
                checkTable(out.resolve("inference.tsv"),List.of("term","df","p_value"),runtime.get("fixed_terms").getAsInt());
            if ("true".equals(opts.get("anova")))
                checkTable(out.resolve("anova.tsv"),List.of("term","numerator_df","sum_squares","mean_square","f_value"),runtime.get("anova_terms").getAsInt());
            if (family.equals("poisson") || family.equals("negative-binomial")) {
                checkTable(out.resolve("count-inference.tsv"),List.of("term","z","p_value"),runtime.get("fixed_terms").getAsInt());
                if (!runtime.get("link").getAsString().equals("log")) throw new IOException("Unexpected count model link from lme4");
                if (family.equals("negative-binomial")) {
                    double theta=runtime.get("negative_binomial_theta").getAsDouble();
                    if (!(theta>0) || !Double.isFinite(theta)) throw new IOException("Invalid negative-binomial dispersion from lme4");
                    manifest.put("negative_binomial_theta",theta);
                }
            }
            manifest.put("input_sha256",inputHash);
            manifest.put("lme4_version",runtime.get("lme4_version").getAsString());
            manifest.put("nobs",n);
            manifest.put("singular",runtime.get("singular").getAsBoolean());
            for (var warning : runtime.getAsJsonArray("warnings")) warnings.add(warning.getAsString());
        } finally {
            Files.deleteIfExists(arguments);
            Files.deleteIfExists(worker);
        }
    }

    private static void checkTable(Path path,List<String> header,int expected) throws IOException {
        int count=0;
        try (var reader=Files.newBufferedReader(path);var records=CSVFormat.TDF.builder()
                .setIgnoreSurroundingSpaces(false).get().parse(reader)) {
            var iterator=records.iterator();
            if (!iterator.hasNext() || !iterator.next().toList().equals(header)) throw new IOException("Unexpected lme4 table header in "+path.getFileName());
            while (iterator.hasNext()) {
                var row=iterator.next();
                if (row.size()!=header.size()) throw new IOException("Malformed lme4 table row in "+path.getFileName());
                count++;
            }
        }
        if (count!=expected || expected<1) throw new IOException("Unexpected number of lme4 rows in "+path.getFileName());
    }
}
