/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

final class DestructReview {
    private DestructReview() {}
    private static final Set<String> KEYS = Set.of("breakpoints","libraries","read-cells","populations","out","profile","support-column","min-reads");
    private static final String HELP = """
            destruct review --breakpoints TABLE (--libraries LIBRARY_TABLE | --read-cells CELL_READS.csv.gz) --out NEW
                [--populations ROSTER.tsv] [--profile joint|p011] [--support-column num_reads|num_unique_reads|evidence_reads]
                [--min-reads N]

            Use a joint DeStruct call table for all declared populations. Supply the complete per-library table or P011's
            cell-read export; the latter is deduplicated globally by comment before counting per library and prediction.
            The roster header is library, population (tab-separated). Several libraries may represent the same population.
            For P011 the four original COLO320DM library names are built in. The joint profile requires an explicit roster.
            The default threshold metric is DeStruct num_reads (discordant fragment evidence). num_unique_reads is PCR-
            deduplicated upstream. evidence_reads uses supplied per-library counts or the study's deduplicated comments.
            Split-read counts are separate and are never substituted. All profiles test exclusivity before applying support.
            P011 selects single-population predictions with both breakends outside chromosomes 6, 8, 13 and at least three
            supporting reads. Calls involving implicated chromosomes remain in the audit for separate interval analyses.
            Joint defaults to one supporting read; set --min-reads for a different joint threshold. Reads TSV/CSV by header,
            optionally gzipped. See results/predictions.tsv, results/library_support.tsv, results/selected.tsv, and WARNINGS.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.equals(args, new String[]{"--help"}) || Arrays.equals(args,new String[]{"-h"})) { out.print(HELP); return 0; }
        try {
            var opt = FollowupSupport.options(args, KEYS);
            FollowupSupport.required(opt,"breakpoints");
            if (opt.containsKey("libraries") == opt.containsKey("read-cells")) throw new IOException("Supply either --libraries or --read-cells.");
            String profile = opt.getOrDefault("profile","joint");
            if (!Set.of("joint","p011").contains(profile)) throw new IOException("Choose --profile joint or p011.");
            boolean p011 = profile.equals("p011"), cells = opt.containsKey("read-cells");
            if (!p011) FollowupSupport.required(opt,"populations");
            String metric = opt.getOrDefault("support-column","num_reads");
            if (!Set.of("num_reads","num_unique_reads","evidence_reads").contains(metric)) throw new IOException("Unsupported --support-column.");
            int minimum = FollowupSupport.integer(opt,"min-reads",p011 ? 3 : 1,1,Integer.MAX_VALUE);
            if (p011 && minimum != 3) throw new IOException("The P011 threshold is three. For other thresholds use --profile joint.");
            int[] rc = {0};
            FollowupSupport.transaction(opt,"destruct-review",(stage, manifest) -> {
                var warnings = new ArrayList<String>();
                var res = stage.resolve("results");
                try {
                    var files = new LinkedHashMap<String,Path>();
                    var hashes = new LinkedHashMap<String,String>();
                    for (String key : List.of("breakpoints","libraries","read-cells","populations")) {
                        if (opt.containsKey(key)) {
                            Path file=Path.of(opt.get(key)).toRealPath();
                            files.put(key,file); hashes.put(key, FollowupSupport.hash(file));
                        }
                    }
                    var roster = DestructReviewInputs.populations(files.get("populations"),p011);
                    var data = DestructReviewInputs.calls(files.get("breakpoints"));
                    if (cells) manifest.put("cell_read_join", DestructReviewInputs.readCells(files.get("read-cells"),data,roster));
                    else DestructReviewInputs.librarySupport(files.get("libraries"),data,roster);
                    var report=write(res, data, roster, cells, p011, metric, minimum);
                    if (report.get("selected") == 0) warnings.add("No prediction met the requested selection. Inspect predictions.tsv and the population roster.");
                    if (p011) warnings.add("P011's methods do not identify a DeStruct support column. This run used " + metric
                            + ". The published figure code has a separate exact-amplicon interval analysis and no explicit three-read comparison.");
                    if (cells && report.get("predictions_with_read_count_difference") > 0)
                        warnings.add(report.get("predictions_with_read_count_difference") + " breakpoint totals differ from deduplicated cell-read counts. Both counts remain in predictions.tsv.");
                    for (var f : files.entrySet()) if (!hashes.get(f.getKey()).equals(FollowupSupport.hash(f.getValue())))
                        throw new IOException("Source changed during the review: " + f.getKey());
                    manifest.put("input_sha256",hashes); manifest.put("population_roster",roster); manifest.put("review",report);
                } catch (NoSuchFileException missing) {
                    rc[0]=3; warnings.add("SKIP3. Supply the missing input " + missing.getMessage() + " and rerun with a new output directory.");
                } catch (IOException | RuntimeException failure) {
                    rc[0]=2; warnings.add("FAIL2. " + failure.getMessage() + " Check the joint callset, input schema, counts and library mapping. Retry in a new directory.");
                }
                if (rc[0] != 0 && Files.exists(res)) FollowupSupport.removeTree(res);
                if (!warnings.isEmpty()) { Files.write(stage.resolve("WARNINGS.md"),warnings); warnings.forEach(err::println); }
                manifest.put("analysis_status",rc[0]==0?"completed":rc[0]==3?"skipped":"failed");
            });
            if (rc[0]==0) out.println("Wrote " + Path.of(opt.get("out"),"results"));
            return rc[0];
        } catch (Exception failure) { err.println("FAIL2. " + failure.getMessage() + " See destruct review --help."); return 2; }
    }

    private static String chrom(String value) { return value.startsWith("chr") ? value.substring(3) : value; }
    private static boolean canonical(String chr) {
        if (chr.equals("X") || chr.equals("Y")) return true;
        if (chr.isEmpty() || chr.length()>2 || chr.charAt(0)=='0' || !chr.chars().allMatch(x->x>='0' && x<='9')) return false;
        return Integer.parseInt(chr)<=22;
    }
    private static String partition(String a, String b) {
        if (!canonical(a) || !canonical(b)) return "noncanonical";
        Set<String> implicated = Set.of("6","8","13");
        int count=(implicated.contains(a)?1:0)+(implicated.contains(b)?1:0);
        return count==0?"outside":count==2?"both_implicated":"mixed";
    }
    private static String decision(boolean p011, int populations, String partition, long support, int minimum) {
        if (p011 && partition.equals("noncanonical")) return "NONCANONICAL";
        if (populations==0) return "NO_EVIDENCE";
        if (populations!=1) return "SHARED";
        if (p011 && !partition.equals("outside")) return partition.equals("mixed")?"MIXED_BREAKENDS":"IMPLICATED_CHROMOSOMES";
        if (support<minimum) return "BELOW_MINIMUM";
        return "SELECTED";
    }

    private static Map<String,Long> write(Path res, DestructReviewInputs.Calls calls, Map<String,String> roster,
                                          boolean cells, boolean p011, String metric, int minimum) throws IOException {
        Files.createDirectory(res);
        var counts = new TreeMap<String,Long>();
        long selected=0, different=0, supportRows=0;
        int type=calls.header().indexOf("type");
        try (var pred=Files.newBufferedWriter(res.resolve("predictions.tsv"));
             var selectedOut=Files.newBufferedWriter(res.resolve("selected.tsv"));
             var libOut=Files.newBufferedWriter(res.resolve("library_support.tsv"))) {
            String head=String.join("\t",calls.header())+"\t"+String.join("\t",DestructReviewInputs.EXTRA)+"\n";
            pred.write(head); selectedOut.write(head);
            libOut.write("prediction_id\tlibrary\tpopulation\tnum_reads\tnum_unique_reads\tn_cells\n");
            for (var e : calls.byId().entrySet()) {
                long id=e.getKey(); var call=e.getValue();
                Set<String> supported = new HashSet<>();
                long reads=0, unique=0, distinctCells=0;
                for (var entry:call.perLibrary.entrySet()) {
                    var c=entry.getValue(); String lib=entry.getKey(), pop=roster.get(lib);
                    if (c.reads>0) supported.add(pop);
                    reads=Math.addExact(reads,c.reads); unique=Math.addExact(unique,c.unique);
                    int nc=c.cells==null?0:c.cells.size(); distinctCells+=nc;
                    libOut.write(id+"\t"+lib+"\t"+pop+"\t"+c.reads+"\t"+(cells?"NA":Long.toString(c.unique))
                            +"\t"+(cells?Integer.toString(nc):"NA")+"\n"); supportRows++;
                }
                if (!cells && (reads!=call.reads || unique!=call.unique))
                    throw new IOException("Prediction " + id + " aggregate counts disagree with the full per-library table. Join only complete tables from the same run.");
                if (reads!=call.reads) different++;
                String a=chrom(call.a), b=chrom(call.b), zone=partition(a,b);
                long support=switch(metric) {case "num_reads" -> call.reads; case "num_unique_reads" -> call.unique; default -> reads;};
                String state=decision(p011,supported.size(),zone,support,minimum);
                var row=new ArrayList<>(call.row);
                row.addAll(List.of(Integer.toString(supported.size()),supported.size()==1?supported.iterator().next():"NA",Long.toString(reads),
                        cells?"NA":Long.toString(unique),cells?Long.toString(distinctCells):"NA",zone,
                        a.equals(b)?Long.toString(Math.abs(call.posA-call.posB)):"NA",metric,Long.toString(support),state));
                String[] fields=row.toArray(String[]::new);
                FollowupSupport.row(pred,fields);
                if (state.equals("SELECTED")) { FollowupSupport.row(selectedOut,fields); selected++; }
                counts.merge(call.row.get(type)+"\t"+zone+"\t"+state,1L,Long::sum);
            }
        }
        try (var summary=Files.newBufferedWriter(res.resolve("summary.tsv"))) {
            summary.write("type\tchromosome_partition\treview_status\tpredictions\n");
            for (var e:counts.entrySet()) summary.write(e.getKey()+"\t"+e.getValue()+"\n");
        }
        return Map.of("predictions",(long)calls.byId().size(),"library_support_rows",supportRows,"selected",selected,
                "predictions_with_read_count_difference",different);
    }
}
