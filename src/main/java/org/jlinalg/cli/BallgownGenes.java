/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.BallgownTables.*;

final class BallgownGenes {
    private BallgownGenes() {}
    record Exon(int id, Span span) {}
    record Geometry(Map<Integer,List<Exon>> links) {}

    static Geometry geometry(Path directory, Map<String,String> hashes, Map<Integer,Feature> transcripts)
            throws Exception {
        Map<Integer,Span> exons = new HashMap<>();
        read(directory.resolve("e_data.ctab"), EXON, hashes, row -> {
            int id = positive(row[0],"e_id");
            if (exons.putIfAbsent(id,span(row)) != null) throw new IOException("Duplicate exon ID " + id);
        });
        Map<Integer,List<Exon>> links = new HashMap<>();
        read(directory.resolve("e2t.ctab"),List.of("e_id","t_id"),hashes,row -> {
            int eid=positive(row[0],"e_id"), tid=positive(row[1],"t_id");
            Span exon=exons.get(eid);
            if (exon == null || !transcripts.containsKey(tid))
                throw new IOException("Unknown exon or transcript in e2t link " + eid + " -> " + tid);
            links.computeIfAbsent(tid,ignored -> new ArrayList<>()).add(new Exon(eid,exon));
        });
        for (Feature tx : transcripts.values()) {
            List<Exon> group = links.get(tx.id());
            if (group == null || group.size() != tx.exonCount())
                throw new IOException("Transcript " + tx.id() + " num_exons does not match e2t.ctab in " + directory);
            group.sort(Comparator.comparingInt(Exon::id));
        }
        return new Geometry(links);
    }

    private static long unionLength(List<Span> exons) {
        exons.sort(Comparator.naturalOrder());
        Span previous = null;
        int end = 0;
        long total = 0;
        for (Span span : exons) {
            if (previous == null || !span.chr().equals(previous.chr()) || !span.strand().equals(previous.strand())
                    || span.start() > end) {
                total += span.width();
                end = span.end();
            } else if (span.end() > end) {
                total += span.end() - end;
                end = span.end();
            }
            previous = span;
        }
        return total;
    }

    private static int compareC(String a,String b) {
        // UTF-8 byte ordering (R's C collation) is Unicode scalar ordering.
        int left=0, right=0;
        while (left<a.length() && right<b.length()) {
            int x=a.codePointAt(left), y=b.codePointAt(right);
            if (x!=y) return Integer.compare(x,y);
            left+=Character.charCount(x);
            right+=Character.charCount(y);
        }
        return Integer.compare(a.length()-left,b.length()-right);
    }

    static int write(Path dir, List<String> matrixHeader, NavigableMap<Integer,Feature> rows,
                     Map<Integer,double[]> values, Geometry geometry,
                     Map<String,Object> manifest,List<String> warnings) throws Exception {
        Map<String,List<Feature>> groups = new TreeMap<>(BallgownGenes::compareC);
        for (Feature tx : rows.values()) {
            if (tx.gene().isBlank() || tx.gene().equals("NA"))
                throw new IOException("Transcript " + tx.id() + " has no gene_id; supply an assigned shared annotation");
            groups.computeIfAbsent(tx.gene(),ignored->new ArrayList<>()).add(tx);
        }
        int differentLengths=0;
        long linkedExons=0;
        try (var matrix=VariantScoreAnalysis.output(dir,"expression.tsv",matrixHeader.toArray(String[]::new));
             var genes=VariantScoreAnalysis.output(dir,"features.tsv","feature_id","transcripts","exon_union_bases");
             var weights=VariantScoreAnalysis.output(dir,"transcript-lengths.tsv","t_id","t_name","gene_id",
                     "reported_length","linked_exon_bases")) {
            for (var entry:groups.entrySet()) {
                String id=entry.getKey();
                List<Span> exons=new ArrayList<>();
                double[] totals=new double[matrixHeader.size()-1];
                for (Feature tx:entry.getValue()) {
                    long bases=0;
                    for (Exon exon:geometry.links().get(tx.id())) {
                        exons.add(exon.span());
                        bases+=exon.span().width();
                        linkedExons++;
                    }
                    if (bases != tx.length()) differentLengths++;
                    weights.printRecord(tx.id(),tx.name(),id,tx.length(),bases);
                    double[] signal=values.get(tx.id());
                    for (int j=0;j<totals.length;j++) totals[j]+=signal[j]*bases;
                }
                long denominator=unionLength(exons);
                genes.printRecord(id,entry.getValue().size(),denominator);
                Object[] output=new Object[matrixHeader.size()];
                output[0]=id;
                for (int j=0;j<totals.length;j++) output[j+1]=render(totals[j]/denominator);
                matrix.printRecord(output);
            }
        }
        manifest.put("linked_exon_records",linkedExons);
        manifest.put("transcript_table_length_discrepancies",differentLengths);
        if (differentLengths>0) warnings.add(differentLengths+" transcript length fields differ from linked exon widths."
                +" Gene FPKM uses linked exon widths, as in gexpr. See transcript-lengths.tsv.");
        return groups.size();
    }
}
