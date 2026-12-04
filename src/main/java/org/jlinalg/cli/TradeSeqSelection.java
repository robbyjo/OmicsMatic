/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Apply the published developmental atlas notebook filters to a named association table. */
final class TradeSeqSelection {
    enum Profile {
        EMERGENCE(8,3), MULLERIAN_AXIS(10,1), WOLFFIAN_AXIS(6,1),
        FALLOPIAN_AXIS(5,1), EPIDIDYMAL_AXIS(5,1), COMMOT_RECEIVER(6,1), TRAJECTORY(6,0);
        final int knots, lineages;
        Profile(int knots,int lineages) { this.knots=knots; this.lineages=lineages; }
        String label() { return name().toLowerCase(Locale.ROOT).replace('_','-'); }
        static Profile parse(String label) throws IOException {
            for (var p:values()) if (p.label().equals(label)) return p;
            throw new IOException("Unknown study profile "+label);
        }
    }

    private record Hit(String gene,String group,double score) {}

    static int select(Path input,Path output,Profile profile) throws IOException {
        var seen=new HashSet<String>();
        var hits=new ArrayList<Hit>();
        try (var reader=Files.newBufferedReader(input)) {
            String header=reader.readLine();
            if (header==null) throw new IOException("Empty association table");
            var names=Arrays.asList(header.split("\\t",-1));
            if (new HashSet<>(names).size()!=names.size()) throw new IOException("Duplicate association columns");
            List<String> needed=new ArrayList<>(List.of("gene"));
            if (profile==Profile.COMMOT_RECEIVER) needed.addAll(List.of("waldStat_1","pvalue_1","df_1"));
            else needed.addAll(List.of("waldStat","pvalue"));
            if (profile==Profile.EMERGENCE) {
                for (int k=1;k<=3;k++) needed.addAll(List.of("waldStat_"+k,"pvalue_"+k));
            } else if (Set.of(Profile.WOLFFIAN_AXIS,Profile.FALLOPIAN_AXIS,Profile.EPIDIDYMAL_AXIS).contains(profile))
                needed.add("meanLogFC");
            if (!names.containsAll(needed)) throw new IOException("Required columns for "+profile.label()+" are "+needed);
            String line;
            while ((line=reader.readLine())!=null) {
                String[] row=line.split("\\t",-1);
                if (row.length!=names.size()) throw new IOException("Association row width differs from its header");
                String gene=row[names.indexOf("gene")];
                if (gene.isBlank() || !seen.add(gene)) throw new IOException("Empty or duplicate gene "+gene);
                boolean receiver=profile==Profile.COMMOT_RECEIVER;
                double w=value(row,names,receiver?"waldStat_1":"waldStat");
                double p=value(row,names,receiver?"pvalue_1":"pvalue");
                if (receiver) {
                    if (p<=0.05 && Double.isFinite(value(row,names,"df_1")) && Double.isFinite(w))
                        hits.add(new Hit(gene,"receiver",w));
                } else if (profile==Profile.TRAJECTORY) {
                    if (Double.isFinite(p) && Double.isFinite(w)) hits.add(new Hit(gene,"assessed",w));
                } else if (p<0.001) {
                    if (profile==Profile.EMERGENCE && w>100) {
                        double[] lineage=new double[3];
                        for (int k=0;k<3;k++) lineage[k]=value(row,names,"waldStat_"+(k+1));
                        for (int k=0;k<3;k++) {
                            double otherLimit=k==1?150:300;
                            if (lineage[k]>=150 && value(row,names,"pvalue_"+(k+1))<0.0001 &&
                                    lineage[(k+1)%3]<otherLimit && lineage[(k+2)%3]<otherLimit)
                                hits.add(new Hit(gene,"lineage"+(k+1),w));
                        }
                    } else if (profile!=Profile.EMERGENCE) {
                        boolean pass=switch(profile) {
                            case MULLERIAN_AXIS -> w>500;
                            case WOLFFIAN_AXIS -> value(row,names,"meanLogFC")>0.5;
                            case FALLOPIAN_AXIS, EPIDIDYMAL_AXIS -> w>80 && value(row,names,"meanLogFC")>0.5;
                            default -> false;
                        };
                        if (pass) hits.add(new Hit(gene,"axis",w));
                    }
                }
            }
        }
        if (seen.isEmpty()) throw new IOException("Association table has no genes");
        if (profile!=Profile.EMERGENCE && profile!=Profile.EPIDIDYMAL_AXIS && profile!=Profile.TRAJECTORY)
            hits.sort(Comparator.comparingDouble(Hit::score).reversed());
        try (var writer=Files.newBufferedWriter(output)) {
            writer.write("gene\tselection\twald_statistic\n");
            for (var hit:hits) writer.write(hit.gene+"\t"+hit.group+"\t"+hit.score+"\n");
        }
        return hits.size();
    }

    private static double value(String[] row,List<String> names,String field) throws IOException {
        String s=row[names.indexOf(field)];
        if (s.equals("NA") || s.equals("NaN") || s.isEmpty()) return Double.NaN;
        double v;
        try { v=Double.parseDouble(s); } catch (NumberFormatException ex) { throw new IOException("Invalid "+field+" value "+s,ex); }
        if (!Double.isFinite(v) || field.startsWith("pvalue") && (v<0 || v>1)) throw new IOException("Invalid "+field+" value "+s);
        return v;
    }

    private TradeSeqSelection() {}
}
