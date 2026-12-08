/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.*;
import htsjdk.samtools.*;

final class ReViewerGraph {
    private ReViewerGraph() {}
    private static final Pattern NODE = Pattern.compile("(\\d+)\\[([^\\]]+)\\]");
    private static final Pattern OP = Pattern.compile("(\\d+)([MXIDS])");

    private static final class Counts {
        long reads, visits, matched, mismatched, inserted, deleted, clipped;
    }

    static void run(Map<String,String> opt, Path work, Map<String,Object> meta, List<String> warnings) throws Exception {
        Path bam = ExpansionHunterCli.input(opt,"reads",meta);
        String locus = FollowupSupport.required(opt,"locus");
        var totals = new TreeMap<Integer,Counts>();
        long records = 0, selected = 0;
        // EH positions and unmapped flags describe the BAMlet container. The alignment used here is XG.
        var factory = SamReaderFactory.makeDefault().enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS)
                .validationStringency(ValidationStringency.SILENT);
        try (var reader = factory.open(bam);
             var events = VariantScoreAnalysis.output(work,"events.tsv","record","read","mate","node","visit",
                     "node_offset0","query_offset0","operation","length","query_bases");
             var nodes = VariantScoreAnalysis.output(work,"nodes.tsv","node","reads","visits","matched_bases",
                     "mismatched_bases","inserted_bases","deleted_bases","softclipped_bases")) {
            for (SAMRecord row : reader) {
                records++;
                String tag = row.getStringAttribute("XG");
                if (tag == null) throw new IOException("Record " + records + " lacks the ExpansionHunter XG tag. Supply a graph-realigned BAMlet");
                String[] fields = tag.split(",",3);
                if (fields.length != 3 || fields[0].isEmpty()) throw new IOException("Malformed XG tag at record " + records);
                if (!fields[0].equals(locus)) continue;
                selected++;
                int offset = integer(fields[1],"initial node offset");
                String bases = row.getReadString();
                if (bases.equals("*")) throw new IOException("Missing BAM sequence at record " + records);
                int mate = row.getReadPairedFlag() ? (row.getFirstOfPairFlag() ? 1 : (row.getSecondOfPairFlag() ? 2 : 0)) : 0;
                inspect(fields[2],offset,bases,records,row.getReadName(),mate,totals,events);
            }
            for (var entry : totals.entrySet()) {
                var c = entry.getValue();
                nodes.printRecord(entry.getKey(),c.reads,c.visits,c.matched,c.mismatched,c.inserted,c.deleted,c.clipped);
            }
        }
        if (records == 0) throw new IOException("Empty alignment input");
        if (selected == 0) warnings.add("No graph alignments matched locus " + locus + ". Check the case-sensitive LocusId and BAMlet.");
        meta.put("records_examined",records); meta.put("locus_records",selected); meta.put("locus",locus);
    }

    private static int integer(String text,String field) throws IOException {
        try {
            int n = Integer.parseInt(text);
            if (n >= 0) return n;
        } catch (NumberFormatException ignored) { /* report context below */ }
        throw new IOException("Invalid graph " + field + ": " + text);
    }

    private static void inspect(String cigar, int initialOffset, String bases, long row, String name, int mate,
            Map<Integer,Counts> totals, VariantScoreAnalysis.TableWriter events) throws IOException {
        var nodes = NODE.matcher(cigar);
        var seen = new HashMap<Integer,Integer>();
        int nextNode = 0, query = 0;
        while (nodes.find()) {
            if (nodes.start() != nextNode) throw new IOException("Malformed graph node at record " + row);
            int node = integer(nodes.group(1),"node ID");
            int ref = nextNode == 0 ? initialOffset : 0;
            nextNode = nodes.end();
            int visit = seen.merge(node,1,Integer::sum);
            var count = totals.computeIfAbsent(node,k -> new Counts());
            if (visit == 1) count.reads++;
            count.visits++;
            String encoding = nodes.group(2);
            var ops = OP.matcher(encoding);
            int nextOp = 0;
            while (ops.find()) {
                if (ops.start() != nextOp) throw new IOException("Malformed graph operation at record " + row);
                nextOp = ops.end();
                char op = ops.group(2).charAt(0);
                int n = integer(ops.group(1),"operation length");
                if (n == 0) throw new IOException("Zero-length graph operation at record " + row);
                int end = op == 'D' ? query : Math.addExact(query,n);
                if (end > bases.length()) throw new IOException("Graph alignment exceeds sequence length at record " + row);
                if (op != 'M') events.printRecord(row,name,mate,node,visit,ref,query,op,n,
                        op=='D' ? "." : bases.substring(query,end));
                switch (op) {
                    case 'M' -> count.matched += n;
                    case 'X' -> count.mismatched += n;
                    case 'I' -> count.inserted += n;
                    case 'D' -> count.deleted += n;
                    case 'S' -> count.clipped += n;
                    default -> throw new AssertionError(op);
                }
                query = end;
                if (op=='M' || op=='X' || op=='D') ref = Math.addExact(ref,n);
            }
            if (nextOp != encoding.length()) throw new IOException("Unsupported graph operation at record " + row);
        }
        if (nextNode == 0 || nextNode != cigar.length() || query != bases.length())
            throw new IOException("Graph path or consumed sequence length differs at record " + row);
    }
}
