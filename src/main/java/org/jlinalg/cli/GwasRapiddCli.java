/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.net.URI;
import java.net.http.*;
import java.nio.file.*;
import java.time.Duration;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;
import static org.jlinalg.cli.VariantScoreAnalysis.output;
import static org.jlinalg.cli.GwasRapiddPage.*;

/** R034. Direct lead variant lookup of GWAS Catalog associations. */
final class GwasRapiddCli {
    private GwasRapiddCli() {}

    private static final String HELP = """
            gwasrapidd lookup --input LEADS.tsv --source live-v2|replay-v2|replay-v1 --out NEW
              [--archive DIR] [--cutoff 5e-8] [--inclusive false]
            Input must contain unique rsIDs under variant_id. Only live-v2 sends them to EBI.
            Replays require --archive. Use pages/ from an earlier run or, for gwasrapidd
            0.99.14, a directory with rsID/associations.json for each unpaginated v1 result.
            Current results differ from the study's 30 March 2023 snapshot.
            See docs/gwasrapidd.md. Review WARNINGS.md, leads.tsv and pages.tsv.
            SKIP3. Restore missing inputs or use offline replay if EBI is unavailable.
            FAIL2. Check query IDs, page integrity, P values and input format before retrying.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("lookup")) throw new IllegalArgumentException("Use lookup");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("input", "source", "archive", "cutoff", "inclusive", "out"));
            return VariantScoreAnalysis.execute("gwasrapidd", "lookup", opts, out, err,
                    (dir, manifest, warnings) -> analyze(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See gwasrapidd --help.");
            return 2;
        }
    }

    private static byte[] request(HttpClient client, String url) throws Exception {
        // A single sequential caller stays within EBI's 100 requests/min limit.
        Thread.sleep(700);
        var request = HttpRequest.newBuilder(URI.create(url))
                .header("User-Agent", "OmicsMatic/0.4 (GWAS Catalog lead variant lookup)")
                .header("Accept", "application/json")
                .timeout(Duration.ofSeconds(120)).build();
        HttpResponse<byte[]> response;
        try {
            response = client.send(request, HttpResponse.BodyHandlers.ofByteArray());
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Cannot reach GWAS Catalog at " + url
                    + " (" + ex.getMessage() + "). Retry later or supply --source replay-v2 --archive DIR");
        }
        int status = response.statusCode();
        if (status == 429 || status >= 500 || status == 408) {
            throw new VariantScoreAnalysis.Unavailable("EBI HTTP " + status
                    + ". Wait before retrying or supply --source replay-v2 --archive DIR");
        }
        if (status != 200) throw new IOException("EBI HTTP " + status + " for " + url);
        return response.body();
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        String source = required(opts, "source");
        if (!Set.of("live-v2", "replay-v2", "replay-v1").contains(source))
            throw new IOException("Choose live-v2, replay-v2 or replay-v1");
        boolean legacy = source.equals("replay-v1"), online = source.equals("live-v2");
        if (online && opts.containsKey("archive")) throw new IOException("Use --archive only for offline replay");
        Path archive = online ? null : Path.of(required(opts, "archive"));
        BigDecimal cut = new BigDecimal(opts.getOrDefault("cutoff", "5e-8"));
        if (cut.signum() <= 0 || cut.compareTo(BigDecimal.ONE) > 0)
            throw new IOException("Supply a positive --cutoff no greater than 1");
        boolean inclusive = FollowupSupport.bool(opts, "inclusive", false);
        var input = input(opts, "input");
        Set<String> ids = new LinkedHashSet<>();
        try (var reader = open(input.path(), "variant_id")) {
            for (var row : reader) {
                String id = field(row, "variant_id");
                if (!id.matches("rs[1-9][0-9]*") || !ids.add(id))
                    throw new IOException("Require distinct rsIDs. Check input row " + row.getRecordNumber());
            }
        }
        if (ids.isEmpty()) throw new IOException("Provide at least one variant_id");
        input.check();
        manifest.put("release_context", legacy ? "GWAS Catalog v1 replay, gwasrapidd 0.99.14 fields"
                : "GWAS Catalog REST v2");
        manifest.put("threshold", (inclusive ? "<= " : "< ") + cut);
        warnings.add("R034 used the 30 March 2023 GWAS Catalog. Check the provenance of these pages "
                + "before interpreting historical results. Inspect leads.tsv for empty queries.");
        HttpClient client = online ? HttpClient.newBuilder().connectTimeout(Duration.ofSeconds(30))
                .version(HttpClient.Version.HTTP_1_1).build() : null;
        Path copies = Files.createDirectory(dir.resolve("pages"));
        int missing = 0, zero = 0, reconstructed = 0;
        try (var all = output(dir, "associations.tsv", HEADER);
             var hits = output(dir, "hits.tsv", HEADER);
             var leads = output(dir, "leads.tsv", "variant_id", "associations", "hits", "unassessable", "pages");
             var pages = output(dir, "pages.tsv", "variant_id", "page", "rows", "file", "sha256", "url")) {
            for (String id : ids) {
                Set<String> seen = new HashSet<>();
                int selected = 0, unknown = 0, index = 0, total = -1;
                do {
                    String name = legacy ? id + "/associations.json" : id + "." + index + ".json";
                    Path copy = copies.resolve(name);
                    Files.createDirectories(copy.getParent());
                    String url = endpoint(id, index, legacy);
                    if (online) {
                        Files.write(copy, request(client, url));
                    } else {
                        var file = Pin.read(archive.resolve(name));
                        Files.copy(file.path(), copy);
                        if (!file.sha256().equals(FollowupSupport.hash(copy)))
                            throw new IOException("Archive changed during replay: " + name);
                        file.check();
                    }
                    var page = read(copy, id, index, legacy);
                    if (index > 0 && page.total() != total)
                        throw new IOException("Catalog changed between pages for " + id);
                    total = page.total();
                    pages.printRecord(id, index, page.records().size(), name, FollowupSupport.hash(copy), url);
                    for (var record : page.records()) {
                        if (!seen.add(record.associationId())) throw new IOException("Duplicate association " +
                                record.associationId() + " for " + id + ". Check page order");
                        BigDecimal p = record.p();
                        if (p == null) unknown++;
                        else if (record.recovered()) reconstructed++;
                        boolean pass = p != null && (inclusive ? p.compareTo(cut) <= 0 : p.compareTo(cut) < 0);
                        record.write(all, pass);
                        if (pass) {
                            record.write(hits, true);
                            selected++;
                        }
                    }
                    index++;
                } while (seen.size() < total);
                if (seen.size() != total) throw new IOException("Incomplete association set for " + id);
                leads.printRecord(id, seen.size(), selected, unknown, index);
                if (seen.isEmpty()) zero++;
                missing += unknown;
            }
        }
        input.check();
        if (zero > 0) warnings.add(zero + " leads returned no catalog associations. Verify rsIDs and release.");
        if (missing > 0) warnings.add(missing + " associations have no usable P value. Review the NA entries.");
        if (reconstructed > 0) warnings.add(reconstructed + " P values were absent or zero in the API. " +
                "The screen uses the published mantissa and exponent. Compare pvalue and screen_pvalue.");
    }
}
