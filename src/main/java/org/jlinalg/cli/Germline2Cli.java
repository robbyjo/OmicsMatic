/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;

final class Germline2Cli {
    private Germline2Cli() {}
    static final String HELP = """
            germline2 call --haps FILE --sample FILE --map FILE --out NEW
              [--min-cm 1] [--gaps 1] [--maf 0] [--dynamic 0] [--skip 0] [--haploid false]
            germline2 original --help
            Supply a single sorted chromosome of phased Oxford HAPS calls, its sample file and a sorted bp/rate/cM map.
            segments.match and segments.tsv report the IDs, physical endpoints, cM, 64-marker words and source gap count.
            Review WARNINGS.md for trailing markers, empty calls or unsigned terminal gap counts.
            """;
    private static final Set<String> OPTIONS = Set.of("haps","sample","map","out","min-cm","gaps","maf","dynamic","skip","haploid");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || help(args[0])) { out.print(HELP); return 0; }
        String[] tail = Arrays.copyOfRange(args,1,args.length);
        if (args[0].equals("original")) return Germline2Original.run(tail,out,err);
        if (!args[0].equals("call")) { err.println("FAIL2. Choose germline2 call or original."); return 2; }
        if (tail.length == 1 && help(tail[0])) { out.print(HELP); return 0; }
        try {
            Map<String,String> opts = FollowupSupport.options(tail,OPTIONS);
            return VariantScoreAnalysis.execute("germline2","call",opts,out,err,
                    (dir,manifest,warnings)->analyse(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See germline2 --help.");
            return 2;
        }
    }

    private static boolean help(String arg) { return Set.of("--help","-h","help").contains(arg); }

    private static float number(Map<String,String> opts, String key, float fallback, float max) throws IOException {
        double value = FollowupSupport.number(opts,key,fallback);
        if (!(value >= 0 && value <= max)) throw new IOException("--" + key + " must be finite and in [0," + max + "].");
        return (float)value;
    }

    private static void analyse(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Map<String,Path> inputs = new LinkedHashMap<>();
        for (String name : List.of("haps","sample","map")) {
            Path file = Path.of(FollowupSupport.required(opts,name));
            if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Missing --" + name + " input: " + file + ". Restore the file and rerun.");
            manifest.put(name + "_sha256",FollowupSupport.hash(file));
            inputs.put(name,file);
        }
        var settings = new Germline2Caller.Options(number(opts,"min-cm",1,Float.MAX_VALUE),
                FollowupSupport.integer(opts,"gaps",1,0,Integer.MAX_VALUE),number(opts,"maf",0,.5f),
                FollowupSupport.integer(opts,"dynamic",0,0,Integer.MAX_VALUE),number(opts,"skip",0,1),
                FollowupSupport.bool(opts,"haploid",false));
        try (var input = new Germline2Input(inputs.get("haps"),inputs.get("sample"),inputs.get("map"));
             var table = Files.newBufferedWriter(dir.resolve("segments.tsv"));
             var match = Files.newBufferedWriter(dir.resolve("segments.match"))) {
            var caller = new Germline2Caller(input,settings,table,match);
            caller.run();
            manifest.put("source_commit","502d2bde29a0f747ecee86d667cfa24c423043a1");
            manifest.put("samples",input.sampleIds.size());
            manifest.put("min_cm",settings.minCm()); manifest.put("gaps",settings.gaps()); manifest.put("maf",settings.maf());
            manifest.put("dynamic",settings.dynamic()); manifest.put("skip",settings.skip()); manifest.put("haploid",settings.haploid());
            manifest.put("input_markers",input.rows); manifest.put("retained_markers",input.retained);
            manifest.put("words",caller.words); manifest.put("trailing_markers",input.trailing);
            manifest.put("skipped_low_complexity_words",caller.skippedWords); manifest.put("seed_pairs",caller.seedPairs);
            manifest.put("segments",caller.segments); manifest.put("self_segments",caller.selfSegments);
            manifest.put("unsigned_gap_underflows",caller.wrappedGaps);
            if (new HashSet<>(input.sampleIds).size() != input.sampleIds.size())
                warnings.add("Sample second-column IDs are repeated. Restore unique sample IDs before assigning segments to people.");
            if ((long)input.sampleIds.size() * (settings.haploid() ? 2 : 1) > 65536)
                warnings.add("This cohort exceeds the original 32-bit pair-key capacity. Native Java uses 64-bit keys. Qualify smaller panels before comparing caller outputs.");
            if (input.trailing > 0)
                warnings.add(input.trailing + " retained terminal markers form an incomplete word. g2 v1.0 uses complete 64-marker words only.");
            if (caller.wrappedGaps > 0)
                warnings.add(caller.wrappedGaps + " terminal segments have wrapped unsigned gap counts. Use their endpoints and word counts and exclude these gap values from summaries.");
            if (caller.segments == 0)
                warnings.add("No segments passed. Check retained complete words, shared haplotypes, the genetic map and the minimum cM threshold.");
        }
        for (var input : inputs.entrySet()) {
            if (!FollowupSupport.hash(input.getValue()).equals(manifest.get(input.getKey()+"_sha256")))
                throw new IOException("Input changed during analysis: " + input.getValue());
        }
    }
}
