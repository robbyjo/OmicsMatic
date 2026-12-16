/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.time.LocalDate;
import java.time.format.DateTimeFormatter;
import java.time.format.ResolverStyle;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class OncoScoreQueryCli {
    static final String HELP = """
        oncoscore query --genes SYMBOLS.txt --out NEW [--dates DATES.txt] [--custom-search SUFFIX]
            [--gene-limit 100] [--time-limit 10] [--reuse PRIOR_OUTPUT] [--offline true|false]
        Supply one literal gene symbol per line. Dates are inclusive publication-date limits
        in yyyy/MM/dd format. The default uses the OncoScore 1.30.0 cancer search. A custom
        suffix is appended verbatim to the gene. For dated custom searches include a trailing
        ' AND ' before the date range. counts.tsv feeds oncoscore score. queries.tsv records
        terms, timestamps and NCBI translations. Reuse copies verified saved responses.
        Offline mode queries only the archive. SKIP3 leaves missing counts as NA. To retry,
        select this output with --reuse and a fresh --out.
        """;
    private static final Set<String> OPTIONS = Set.of("genes","dates","custom-search","gene-limit",
            "time-limit","reuse","offline","out");
    private static final DateTimeFormatter DATE = DateTimeFormatter.ofPattern("uuuu/MM/dd")
            .withResolverStyle(ResolverStyle.STRICT);
    private OncoScoreQueryCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        return run(args, out, err, new OncoScorePubmed.Network());
    }

    static int run(String[] args, PrintStream out, PrintStream err, OncoScorePubmed.Source source) {
        if (args.length <= 1 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), OPTIONS);
            int[] code = {0};
            var warnings = new ArrayList<String>();
            FollowupSupport.externalTransaction(options,"oncoscore query",(dir, manifest) -> {
                Path work = Files.createDirectory(dir.resolve("work"));
                try {
                    code[0] = collect(options, work, manifest, warnings, source);
                    try (var files = Files.list(work)) {
                        for (Path f : files.toList()) Files.move(f, dir.resolve(f.getFileName()));
                    }
                } catch (NoSuchFileException ex) {
                    code[0] = 3;
                    warnings.add("SKIP3. Missing input " + ex.getFile() + ". Restore the indicated file and retry.");
                } catch (InterruptedException ex) {
                    Thread.currentThread().interrupt();
                    throw ex;
                } catch (Exception ex) {
                    code[0] = 2;
                    warnings.add("FAIL2. " + ex.getMessage() + ". Check input columns, dates and response checksums.");
                } finally {
                    FollowupSupport.removeTree(work);
                }
                String status = switch (code[0]) {
                    case 2 -> "failed";
                    case 3 -> "skipped";
                    default -> warnings.isEmpty() ? "completed" : "completed-with-warnings";
                };
                manifest.put("analysis_status", status);
                manifest.put("warnings", warnings);
                Files.writeString(dir.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+code[0]+"}\n");
                if (!warnings.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),
                        "# OncoScore query "+status+"\n\n"+String.join("\n\n", warnings)+"\n");
            });
            warnings.forEach(err::println);
            if (code[0] == 0) out.println("Wrote OncoScore PubMed counts to " + options.get("out"));
            return code[0];
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See oncoscore query --help.");
            return 2;
        }
    }

    private static List<String> entries(Path file, boolean dates, int limit) throws IOException {
        var values = new LinkedHashSet<String>();
        for (String row : Files.readAllLines(file)) {
            String value = row.strip();
            if (value.isEmpty()) continue;
            if (value.indexOf('\t') >= 0) throw new IOException("Expected one value per line in "+file);
            if (dates) LocalDate.parse(value, DATE);
            values.add(value);
        }
        if (values.isEmpty()) throw new IOException("No entries in "+file);
        if (values.size() > limit) throw new IOException("Found "+values.size()+" unique entries in "+file
                + ". Subset the input or raise --"+(dates ? "time-limit" : "gene-limit"));
        return List.copyOf(values);
    }

    private static int collect(Map<String,String> options, Path work, Map<String,Object> manifest,
                               List<String> warnings, OncoScorePubmed.Source source) throws Exception {
        List<String> genes = entries(Path.of(FollowupSupport.required(options,"genes")), false,
                Integer.parseInt(options.getOrDefault("gene-limit","100")));
        boolean dated = options.containsKey("dates");
        List<String> dates = dated ? entries(Path.of(options.get("dates")), true,
                Integer.parseInt(options.getOrDefault("time-limit","10"))) : List.of("");
        String template = OncoScorePubmed.template(dated);
        String custom = options.get("custom-search");
        if (custom != null && (custom.isBlank() || custom.indexOf('\n') >= 0 || custom.indexOf('\t') >= 0 || custom.indexOf('\r') >= 0))
            throw new IOException("Use a nonempty, single-line custom PubMed search suffix");
        boolean offline = switch (options.getOrDefault("offline","false")) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IOException("--offline expects true or false");
        };
        Path reuse = options.containsKey("reuse") ? Path.of(options.get("reuse")) : null;
        int missing = 0, noPhrase = 0, notices = 0;
        String[] header = dated ? new String[]{"timepoint","gene","CitationsGene","CitationsGeneInCancer"}
                : new String[]{"gene","CitationsGene","CitationsGeneInCancer"};
        try (var cache = new OncoScoreQueryCache(work,reuse,offline,source);
             var counts = VariantScoreAnalysis.output(work,"counts.tsv",header);
             var queries = VariantScoreAnalysis.output(work,"queries.tsv","gene","timepoint","kind","term","key",
                     "retrieved_utc","reported_count","score_count","translation","notices")) {
            for (String date : dates) {
                for (String gene : genes) {
                    var values = new ArrayList<String>();
                    if (dated) values.add(date);
                    values.add(gene);
                    for (String kind : List.of("total","cancer")) {
                        String term = OncoScorePubmed.term(gene,date,kind.equals("cancer"),custom,template);
                        var observation = cache.obtain(term);
                        String key = OncoScorePubmed.key(term);
                        if (observation == null) {
                            missing++;
                            values.add("NA");
                            queries.printRecord(gene,date,kind,term,key,"NA","NA","NA","","Missing response");
                            continue;
                        }
                        var result = observation.result();
                        if (result.scoreCount() == -1) noPhrase++;
                        if (!result.notices().isEmpty()) notices++;
                        values.add(Long.toString(result.scoreCount()));
                        queries.printRecord(gene,date,kind,term,key,observation.metadata().retrieved(),
                                result.reportedCount(),result.scoreCount(),result.translation(),result.notices());
                    }
                    counts.printRecord(values.toArray());
                }
            }
            manifest.put("retained_responses", cache.size());
            if (missing > 0) {
                String reason = offline ? "Offline snapshot lacks requested responses" : cache.serviceError();
                warnings.add("SKIP3. "+missing+" PubMed searches are unavailable. "+reason
                        +". Missing counts are NA. Restore the snapshot or retry with --reuse pointing to this run and a new --out.");
            }
        }
        if (noPhrase > 0) warnings.add(noPhrase+" searches returned OncoScore's -1 phrase-not-found value. Inspect gene symbols and queries.tsv.");
        if (notices > 0) warnings.add("NCBI returned notices for "+notices+" searches. See queries.tsv for the translations and messages.");
        manifest.put("missing_searches",missing);
        manifest.put("gene_count",genes.size());
        manifest.put("timepoint_count",dates.size());
        manifest.put("oncoscore_reference","1.30.0");
        return missing == 0 ? 0 : 3;
    }
}
