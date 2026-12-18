/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

/** The final junction filter in FusionCatcher 0.99.7c, before the summary is built. */
final class FusionCatcherFilter {
    private FusionCatcherFilter() {}

    static final List<String> HEADER=List.of(
            "Gene_1_symbol(5end_fusion_partner)","Gene_2_symbol(3end_fusion_partner)",
            "Fusion_description","Counts_of_common_mapping_reads","Spanning_pairs","Spanning_unique_reads",
            "Longest_anchor_found","Fusion_finding_method","Fusion_point_for_gene_1(5end_fusion_partner)",
            "Fusion_point_for_gene_2(3end_fusion_partner)","Gene_1_id(5end_fusion_partner)",
            "Gene_2_id(3end_fusion_partner)","Exon_1_id(5end_fusion_partner)",
            "Exon_2_id(3end_fusion_partner)","Fusion_sequence","Predicted_effect");

    record Result(List<String[]> rows,String audit) {}
    private record Point(String chromosome,long position,String strand) {
        static Point read(String text,int row) throws IOException {
            String[] f=text.split(":",-1);
            if (f.length!=3 || f[0].isBlank() || !Set.of("+","-").contains(f[2]))
                throw new IOException("Expected chromosome:position:strand at data row "+row);
            return new Point(f[0],count(f[1],row),f[2]);
        }
        boolean near(Point p) {
            return chromosome.equals(p.chromosome) && strand.equals(p.strand)
                    && Math.abs(position-p.position)<=20;
        }
    }
    private static long count(String value,int row) throws IOException {
        try {
            if (value.isEmpty() || !value.chars().allMatch(c->c>='0' && c<='9'))
                throw new NumberFormatException();
            return Long.parseLong(value);
        } catch (NumberFormatException e) {
            throw new IOException("Invalid nonnegative count or coordinate at data row "+row);
        }
    }

    record Report(List<String> header,List<String[]> rows) {}
    static Report read(Path path,boolean merged) throws IOException {
        try (var reader=FollowupSupport.textReader(path)) {
            String line;
            List<String> header=null;
            List<String[]> rows=new ArrayList<>();
            while ((line=reader.readLine())!=null) {
                if (line.isEmpty()) continue;
                if (line.indexOf('\ufffd')>=0 || line.chars().anyMatch(c->c!='\t' && Character.isISOControl(c)))
                    throw new IOException("Check text encoding and control characters");
                String[] f=line.split("\t",-1);
                if (header==null) {
                    header=List.of(f);
                    if (merged) {
                        if (f.length!=15 || !f[2].equals("Fusion_description") ||
                                !f[3].equals("Counts_of_common_mapping_reads") ||
                                new HashSet<>(header).size()!=15 || header.stream().anyMatch(String::isBlank))
                            throw new IOException("Expected a 15-column merged FusionCatcher header");
                    } else if (!header.equals(HEADER)) throw new IOException("Expected the 16-column FusionCatcher 0.99.7c final header");
                    continue;
                }
                int n=rows.size()+1;
                if (f.length!=header.size()) throw new IOException("Wrong column count at data row "+n);
                for (int i:new int[]{0,1,7,10,11})
                    if (f[i].isBlank() || !f[i].strip().equals(f[i]) || (i<2 && f[i].contains("--")))
                        throw new IOException("Invalid symbol, method or identifier at data row "+n);
                for (int i=3;i<=6;i++) count(f[i],n);
                Point.read(f[8],n);
                Point.read(f[9],n);
                rows.add(f);
            }
            if (header==null) throw new IOException("Missing report header");
            return new Report(header,rows);
        }
    }
    private record Retained(int row,long pairs,long reads,Point left,Point right) {
        boolean dominates(Retained later) {
            return pairs>=later.pairs && reads>=later.reads && left.near(later.left) && right.near(later.right);
        }
    }

    static Result filter(List<String[]> input,List<String> warnings) throws IOException {
        var retained=new ArrayList<String[]>();
        var previous=new HashMap<String,List<Retained>>();
        var firstId=new HashMap<String,String>();
        boolean collision=false;
        var log=new StringBuilder("row\tdecision\tsuppressed_by\toutput_row\n");
        for (int i=0;i<input.size();i++) {
            int n=i+1;
            String[] f=input.get(i);
            // The released program concatenates IDs without a delimiter.
            String key=f[10]+f[11];
            String existing=firstId.putIfAbsent(key,f[10]);
            if (existing!=null && !existing.equals(f[10])) collision=true;
            List<Retained> bucket=previous.computeIfAbsent(key,k->new ArrayList<>());
            var event=new Retained(n,count(f[4],n),count(f[5],n),Point.read(f[8],n),Point.read(f[9],n));
            int parent=0;
            if (!f[2].contains("exon-exon")) {
                for (Retained earlier:bucket) {
                    if (earlier.dominates(event)) { parent=earlier.row; break; }
                }
            }
            if (parent==0) {
                retained.add(f);
                bucket.add(event);
                log.append(n).append("\tKEEP\t\t").append(retained.size()).append('\n');
            } else log.append(n).append("\tSUPPRESS\t").append(parent).append("\t\n");
        }
        if (collision) warnings.add("WARNING. Different gene ID pairs have identical concatenated keys. "
                +"0.99.7c compares them together. Inspect decisions.tsv and the source identifiers.");
        return new Result(retained,log.toString());
    }
}