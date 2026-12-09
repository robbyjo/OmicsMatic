/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.*;

/** Annotate exact human gene symbols against the original DoRothEA regulon table. */
final class DorotheaCli {
    private static final Map<String,String> CANONICAL = Map.of(
            "fdfc5928e0b46d8e0b28f77ce71796117234f912cd94eeb8d852ae674fca9d4f", "human-global",
            "f5b2151fcad41e9dbc9cf058c999d1c60a6a2b75ce2a33f0101964c58948cb52", "human-pancancer");
    private static final String HELP = """
            dorothea annotate --regulons TABLE --collection human-global|human-pancancer --out NEW
              [--genes QUERY] [--min-confidence A|B|C|D|E]
            Supply a human DoRothEA TSV or TSV.gz with tf, confidence, target, mor columns.
            human-global is dorothea_hs (includes GTEx); human-pancancer is
            dorothea_hs_pancancer (includes TCGA). Both original tables carry signed modes +1/-1.
            --min-confidence D retains cumulative A through D. Choose E to include every grade.
            An optional TSV with a gene header selects rows touching an exact query symbol at either
            endpoint. Without a query, export the entire confidence-selected source table.
            annotations.tsv retains directed source rows, input order, numeric modes and repeated
            records; confidence-counts.tsv and query-summary.tsv provide coverage counts.
            See docs/literature/dorothea/NATIVE.md and omnipath tf-target --help for the separate
            oncoEnrichR historical report and graph tables used in P169.
            """;
    private DorotheaCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || (args.length==1 && Set.of("help","--help","-h").contains(args[0]))) { out.print(HELP); return 0; }
        if (!args[0].equals("annotate")) {err.println("FAIL2. Choose dorothea annotate. See dorothea --help."); return 2;}
        if (args.length==2 && Set.of("help","--help","-h").contains(args[1])) {out.print(HELP); return 0;}
        try {
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("regulons","collection","genes","min-confidence","out"));
            return VariantScoreAnalysis.execute("dorothea","annotate",opts,out,err,
                    (dir,manifest,warnings)->annotate(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See dorothea --help.");
            return 2;
        }
    }

    private record Pair(String tf, String target) {}
    private static final class QueryGene {
        int sourceTf, sourceTarget, retainedTf, retainedTarget, distinctTargets, distinctRegulators;
        String status() {
            if (retainedTf>0 || retainedTarget>0) return "MATCHED";
            return sourceTf>0 || sourceTarget>0 ? "BELOW_CONFIDENCE" : "ABSENT";
        }
    }

    private static int level(String text) throws IOException {
        if (text.length()==1 && text.charAt(0)>='A' && text.charAt(0)<='E') return text.charAt(0)-'A';
        throw new IOException("Expected a single DoRothEA confidence grade A, B, C, D or E. Check the original R-table export; compound or missing grades are unsupported.");
    }

    private static int sign(String raw) throws IOException {
        try {
            double mode=Double.parseDouble(raw);
            if (mode==1) return 1;
            if (mode==-1) return -1;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected a signed DoRothEA mor of +1 or -1. Use the source table with reported direction.");
    }

    private static String symbol(String raw) throws IOException {
        if (raw.isBlank() || raw.equals("NA") || raw.indexOf('\t')>=0 || raw.indexOf('\n')>=0 || raw.indexOf('\r')>=0) {
            throw new IOException("Expected a nonempty exact gene symbol; check missing values or embedded delimiters.");
        }
        return raw;
    }

    private static void annotate(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws Exception {
        String context=FollowupSupport.required(opts,"collection");
        if (!CANONICAL.containsValue(context)) throw new IOException("Choose human-global or human-pancancer for --collection.");
        int cutoff=level(opts.getOrDefault("min-confidence","D"));
        Path source=Path.of(FollowupSupport.required(opts,"regulons"));
        String inputHash=FollowupSupport.hash(source);
        var genes=new LinkedHashMap<String,QueryGene>();
        boolean useQuery=opts.containsKey("genes");
        String queryHash=null;
        int queryRows=0;
        if (useQuery) {
            Path path=Path.of(opts.get("genes"));
            queryHash=FollowupSupport.hash(path);
            try (var table=new OmniPathTable(path)) {
                int column=table.column("gene");
                for (String[] row; (row=table.next())!=null;) {
                    genes.computeIfAbsent(symbol(row[column]),unused->new QueryGene());
                    queryRows++;
                }
            }
            if (genes.isEmpty()) throw new IOException("Supply a nonempty gene query, or omit --genes to select the full regulon table.");
        }
        // Keep the records for output intact. The ten grade/sign bits are only for
        // independent counts of directed pairs, repeated annotations and conflicting modes.
        var seen=new HashMap<Pair,Integer>();
        int[][] sourceCounts=new int[5][2], selectedCounts=new int[5][2], outputCounts=new int[5][2];
        long sourceRows=0, selectedRows=0, emitted=0, duplicates=0;
        var canonical=MessageDigest.getInstance("SHA-256");
        canonical.update("tf\tconfidence\ttarget\tmor\n".getBytes(StandardCharsets.UTF_8));
        try (var table=new OmniPathTable(source);
             var output=VariantScoreAnalysis.output(dir,"annotations.tsv","tf","confidence","target","mor","query_overlap")) {
            int tfCol=table.column("tf"), gradeCol=table.column("confidence"), targetCol=table.column("target"), modeCol=table.column("mor");
            for (String[] row; (row=table.next())!=null;) {
                sourceRows++;
                String tf=symbol(row[tfCol]), target=symbol(row[targetCol]), grade=row[gradeCol], mode=row[modeCol];
                int rank=level(grade), direction=sign(mode)>0 ? 0 : 1;
                canonical.update((tf+"\t"+grade+"\t"+target+"\t"+mode+"\n").getBytes(StandardCharsets.UTF_8));
                sourceCounts[rank][direction]++;
                QueryGene left=genes.get(tf), right=genes.get(target);
                if (left!=null) left.sourceTf++;
                if (right!=null) right.sourceTarget++;
                if (rank>cutoff) continue;
                selectedCounts[rank][direction]++;
                selectedRows++;
                if (useQuery && left==null && right==null) continue;
                int bit=1<<(2*rank+direction);
                var pair=new Pair(tf,target);
                Integer previous=seen.putIfAbsent(pair,bit);
                if (previous!=null) {
                    if ((previous & bit)!=0) duplicates++;
                    else seen.put(pair,previous|bit);
                }
                if (left!=null) { left.retainedTf++; if (previous==null) left.distinctTargets++; }
                if (right!=null) { right.retainedTarget++; if (previous==null) right.distinctRegulators++; }
                String overlap=!useQuery ? "ALL" : left!=null && right!=null ? "BOTH" : left!=null ? "TF" : "TARGET";
                output.printRecord(tf,grade,target,mode,overlap);
                outputCounts[rank][direction]++;
                emitted++;
            }
        }
        if (sourceRows==0) throw new IOException("Supply a regulon table containing at least one signed source record.");
        String projectionHash=HexFormat.of().formatHex(canonical.digest()), matchedContext=CANONICAL.get(projectionHash);
        if (matchedContext!=null && !matchedContext.equals(context)) {
            throw new IOException("The four source columns match the verified "+matchedContext+" reference. Correct --collection or supply the matching reference.");
        }
        if (!inputHash.equals(FollowupSupport.hash(source)) || (useQuery && !queryHash.equals(FollowupSupport.hash(Path.of(opts.get("genes")))))) {
            throw new IOException("An input changed during annotation.");
        }
        try (var out=VariantScoreAnalysis.output(dir,"confidence-counts.tsv","confidence","source_positive","source_negative",
                "selected_positive","selected_negative","reported_positive","reported_negative")) {
            for (int r=0;r<5;r++) out.printRecord(String.valueOf((char)('A'+r)),sourceCounts[r][0],sourceCounts[r][1],
                    selectedCounts[r][0],selectedCounts[r][1],outputCounts[r][0],outputCounts[r][1]);
        }
        int absent=0, below=0;
        if (useQuery) {
            try (var out=VariantScoreAnalysis.output(dir,"query-summary.tsv","gene","source_tf_rows","source_target_rows",
                    "retained_tf_rows","retained_target_rows","distinct_targets","distinct_regulators","status")) {
                for (var entry:genes.entrySet()) {
                    QueryGene g=entry.getValue();
                    String status=g.status();
                    if (status.equals("ABSENT")) absent++;
                    if (status.equals("BELOW_CONFIDENCE")) below++;
                    out.printRecord(entry.getKey(),g.sourceTf,g.sourceTarget,g.retainedTf,g.retainedTarget,
                            g.distinctTargets,g.distinctRegulators,status);
                }
            }
        }
        long mixed=seen.values().stream().filter(bits->(bits&0x155)!=0 && (bits&0x2aa)!=0).count();
        manifest.put("collection",context); manifest.put("source_projection_sha256",projectionHash);
        manifest.put("source_identity",matchedContext==null ? "user-declared collection" : "canonical DoRothEA 1.16.0 / 1.26.0 export");
        manifest.put("regulons_sha256",inputHash); manifest.put("minimum_confidence",String.valueOf((char)('A'+cutoff)));
        manifest.put("source_rows",sourceRows); manifest.put("confidence_selected_rows",selectedRows); manifest.put("reported_rows",emitted);
        manifest.put("reported_distinct_directed_pairs",seen.size()); manifest.put("reported_repeated_annotation_records",duplicates);
        manifest.put("reported_pairs_with_both_modes",mixed);
        if (useQuery) {manifest.put("query_sha256",queryHash); manifest.put("query_rows",queryRows); manifest.put("distinct_query_symbols",genes.size());}
        if (absent>0 || below>0) warnings.add(absent+" query symbols were absent and "+below+" appeared only below the selected confidence cutoff. Check exact identifiers and query-summary.tsv.");
        if (emitted==0) warnings.add("No eligible source rows matched. Review the collection, minimum confidence and exact query symbols.");
        if (duplicates>0 || mixed>0) warnings.add("The output retains "+duplicates+" repeated annotation records and "+mixed+" directed pairs with both regulatory signs. Inspect them before making a unique-edge or directional summary.");
    }
}
