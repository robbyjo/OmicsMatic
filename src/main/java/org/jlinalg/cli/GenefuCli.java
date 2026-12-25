/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.net.URI;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.apache.commons.compress.archivers.tar.TarArchiveInputStream;
import org.apache.commons.csv.CSVFormat;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

final class GenefuCli {
    private GenefuCli() {}
    private static final String HELP = """
            genefu --expression DATA.tsv --model genefu_2.46.0.tar.gz [--mapping IDS.tsv] --out NEW
              Native Java PAM50, for research only. Supply a prepared cohort of at least two samples.
              Use feature then sample IDs as the TSV header. Use NA for missing expression.
              Use exact model probe names or map probe to EntrezGene.ID in a second TSV.
              Use the original Bioconductor 2.42.0 or 2.46.0 genefu source archive.
              --model download:2.46.0 or download:2.42.0 fetches it once in memory.
              Review predictions.tsv, profiles.tsv, mapping.tsv and WARNINGS.md.
              Use subtype only for OK rows. raw_subtype can be arbitrary for NO_RESULT rows.
              SKIP3 missing input or unavailable download. FAIL2 invalid data or archive.
              See docs/literature/genefu.md for model checksums, controls and study limits.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = options(args, Set.of("expression", "model", "mapping", "out"));
            return VariantScoreAnalysis.execute("genefu", "pam50", opts, out, err,
                    (dir, meta, warnings) -> classify(opts, dir, meta, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See genefu --help.");
            return 2;
        }
    }

    private record Release(String version, String bioc, String sha256) {
        String url() {
            return "https://ftp.gwdg.de/pub/misc/bioconductor/packages/" + bioc
                    + "/bioc/src/contrib/genefu_" + version + ".tar.gz";
        }
    }
    private static final List<Release> RELEASES = List.of(
            new Release("2.42.0", "3.22", "3f0826aa618e20eaa1364b8ac430c25541013bb2241e2fb05d9387eb38244684"),
            new Release("2.46.0", "3.24", "888aac7afe8f2fadab068409e86f2b47424ad4783ba378d36b68c1e4cde9677a"));

    private static List<Pam50.Gene> model(Map<String,String> opts, Map<String,Object> meta) throws Exception {
        String source = required(opts, "model");
        byte[] bytes;
        int limit = 6 * 1024 * 1024;
        if (source.startsWith("download:")) {
            var release = RELEASES.stream().filter(r -> source.equals("download:" + r.version())).findFirst()
                    .orElseThrow(() -> new IOException("Use download:2.42.0 or download:2.46.0"));
            try {
                var connection = URI.create(release.url()).toURL().openConnection();
                connection.setConnectTimeout(15000);
                connection.setReadTimeout(60000);
                try (var stream = connection.getInputStream()) {
                    bytes = stream.readNBytes(limit);
                }
            } catch (IOException | SecurityException e) {
                throw new VariantScoreAnalysis.Unavailable("Cannot download genefu (" + e.getMessage()
                        + "). Supply --model with the local source archive from " + release.url());
            }
            meta.put("download_url", release.url());
        } else {
            var archive = input(opts, "model");
            try (var stream = Files.newInputStream(archive.path())) {
                bytes = stream.readNBytes(limit);
            }
            archive.check();
        }
        String digest = HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(bytes));
        meta.put("model_sha256", digest);
        var release = RELEASES.stream().filter(r -> digest.equals(r.sha256())).findFirst()
                .orElseThrow(() -> new IOException("genefu SHA-256 mismatch. Obtain the original source archive listed in docs/literature/genefu.md"));
        if (source.startsWith("download:") && !source.equals("download:" + release.version()))
            throw new IOException("Downloaded an unexpected release. Supply the verified local archive");
        meta.put("genefu_version", release.version());
        try (var tar = new TarArchiveInputStream(new GZIPInputStream(new ByteArrayInputStream(bytes)))) {
            for (var entry = tar.getNextEntry(); entry != null; entry = tar.getNextEntry()) {
                if (entry.getName().equals("genefu/inst/extdata/pam50_model.csv"))
                    return genes(new String(tar.readAllBytes(), StandardCharsets.UTF_8));
            }
        }
        throw new IOException("Missing pam50_model.csv in genefu");
    }

    // Both pinned archives have the same centroid ranks and probe IDs as pam50.robust.
    // The standalone CSV's "std" field is not used by molecular.subtyping.
    private static List<Pam50.Gene> genes(String text) throws IOException {
        var centroids = new HashMap<String,double[]>();
        for (String line : text.lines().toList()) {
            if (!line.startsWith("# centroid.")) continue;
            int split = line.indexOf(':');
            double[] values = Arrays.stream(line.substring(split + 1).strip().split("\\s+"))
                    .mapToDouble(Double::parseDouble).toArray();
            centroids.put(line.substring("# centroid.".length(), split), values);
        }
        var genes = new ArrayList<Pam50.Gene>();
        try (var csv = CSVFormat.DEFAULT.builder().setCommentMarker('#').setHeader()
                .setSkipHeaderRecord(true).get().parse(new StringReader(text))) {
            for (var row : csv) {
                double[] values = new double[Pam50.LABELS.size()];
                for (int i = 0; i < values.length; i++)
                    values[i] = centroids.get(Pam50.LABELS.get(i))[genes.size()];
                genes.add(new Pam50.Gene(row.get("probe"), row.get("EntrezGene.ID"), values));
            }
        }
        if (genes.size() != 50) throw new IOException("Expected the 50 PAM50 model genes");
        return genes;
    }

    private static void classify(Map<String,String> opts, Path dir, Map<String,Object> meta,
                                 List<String> warnings) throws Exception {
        meta.put("engine", "native-java-genefu-pam50.robust");
        Pin expression = input(opts, "expression");
        meta.put("expression_sha256", expression.sha256());
        var rows = new LinkedHashMap<String,double[]>();
        List<String> samples;
        try (var csv = open(expression.path(), "feature")) {
            var header = csv.getHeaderNames();
            if (!header.get(0).equals("feature") || header.size() < 3 || header.stream().anyMatch(String::isBlank))
                throw new IOException("Start the header with feature and supply at least two unique sample IDs");
            samples = List.copyOf(header.subList(1, header.size()));
            for (var row : csv) {
                String id = field(row, "feature");
                double[] values = new double[samples.size()];
                if (rows.putIfAbsent(id, values) != null)
                    throw new IOException("Duplicate feature " + id + ". Resolve duplicates before running genefu");
                for (int i = 0; i < samples.size(); i++) {
                    String raw = field(row, samples.get(i));
                    values[i] = raw.equals("NA") ? Double.NaN : number(raw, "expression or NA");
                }
            }
        }
        expression.check();
        Map<String,String> map = null;
        if (opts.containsKey("mapping")) {
            Pin mapping = input(opts, "mapping");
            meta.put("mapping_sha256", mapping.sha256());
            map = new HashMap<>();
            try (var csv = open(mapping.path(), "probe", "EntrezGene.ID")) {
                for (var row : csv) {
                    String id = field(row, "probe");
                    String gene = field(row, "EntrezGene.ID");
                    if (!gene.matches("NA|[1-9][0-9]*")) throw new IOException("Use integer EntrezGene.ID or NA for " + id);
                    if (map.putIfAbsent(id, gene) != null) throw new IOException("Duplicate mapping probe " + id);
                }
            }
            mapping.check();
            if (!map.keySet().equals(rows.keySet()))
                throw new IOException("Supply exactly one mapping row per feature. Use NA for unknown EntrezGene.ID");
        }
        var genes = model(opts, meta);
        var result = Pam50.predict(genes, rows, map);
        int size = result.probes().size();
        meta.put("input_features", rows.size());
        meta.put("selection", map == null ? "exact" : "geneid.map");
        meta.put("samples", samples.size());
        meta.put("selected_probes", size);
        meta.put("missing_selected_measurements", result.missing());
        if (size < 50) warnings.add("PARTIAL PANEL. Matched " + size
                + " of 50 genes. Check identifiers and mapping.tsv before interpreting results.");
        if (result.missing() > 0) warnings.add("MISSING DATA. Found " + result.missing()
                + " missing measurements in selected probes. Review usable counts. No imputation was performed.");
        if (result.tooSparse()) warnings.add("NO RESULT. Over 90% of selected measurements are missing. Restore input coverage.");
        writeProfiles(dir, samples, result, warnings);
        writePredictions(dir, samples, result, meta, warnings);
    }

    private static String value(double v) {
        if (Double.isNaN(v)) return "NA";
        if (Double.isInfinite(v)) return v > 0 ? "Inf" : "-Inf";
        return Double.toString(v);
    }

    private static void writeProfiles(Path dir, List<String> samples, Pam50.Result result,
                                      List<String> warnings) throws IOException {
        var header = new ArrayList<>(List.of("feature"));
        header.addAll(samples);
        boolean infinite = false;
        try (var profiles = output(dir, "profiles.tsv", header.toArray(String[]::new));
             var mapping = output(dir, "mapping.tsv", "probe", "probe.centroids", "EntrezGene.ID")) {
            for (int i = 0; i < result.probes().size(); i++) {
                var gene = result.genes().get(i);
                String name = result.probes().get(i);
                mapping.printRecord(name, gene.probe(), gene.entrez());
                var row = new ArrayList<String>();
                row.add(name);
                for (double v : result.profiles()[i]) {
                    infinite |= Double.isInfinite(v);
                    row.add(value(v));
                }
                profiles.printRecord(row.toArray());
            }
        }
        if (infinite) warnings.add("INFINITE PROFILES. Inspect zero quantile ranges and outliers. Signed infinities enter ranks.");
    }

    private static void writePredictions(Path dir, List<String> samples, Pam50.Result result,
                                         Map<String,Object> meta, List<String> warnings) throws IOException {
        var header = new ArrayList<>(List.of("sample", "status", "usable", "subtype", "raw_subtype"));
        for (String group : List.of("cor_", "prob_", "crisp_"))
            for (String label : Pam50.LABELS) header.add(group + label);
        int withheld = 0, ties = 0, reduced = 0;
        try (var output = output(dir, "predictions.tsv", header.toArray(String[]::new))) {
            for (int i = 0; i < samples.size(); i++) {
                var p = result.predictions().get(i);
                boolean missing = p.subtype().equals("NA");
                if (missing) withheld++;
                else if (Arrays.stream(p.prob()).filter(v -> v == p.prob()[Pam50.LABELS.indexOf(p.subtype())]).count() > 1)
                    ties++;
                if (p.usable() < result.probes().size()) reduced++;
                var row = new ArrayList<>(List.of(samples.get(i), missing ? "NO_RESULT" : "OK",
                        Integer.toString(p.usable()), p.subtype(), p.rawSubtype()));
                for (double v : p.cor()) row.add(value(v));
                for (double v : p.prob()) row.add(value(v));
                for (int v : p.crisp()) row.add(Integer.toString(v));
                output.printRecord(row.toArray());
            }
        }
        meta.put("withheld", withheld);
        meta.put("tied_winners", ties);
        if (reduced > 0) warnings.add("REDUCED COVERAGE. Inspect missing values and constant probes for "
                + reduced + " samples with fewer usable profiles than selected genes.");
        if (ties > 0) warnings.add("TIED WINNERS. Review the " + ties + " tied rows. The first maximum wins in model order.");
        if (withheld > 0) warnings.add("NO_RESULT for " + withheld
                + " samples. Ignore raw_subtype on these rows. Check for fewer than four usable genes, constant ranks"
                + " or no positive correlation. Use a prepared cohort and review profiles.tsv before retrying.");
    }
}
