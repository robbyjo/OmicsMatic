/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class MantaFrequency {
    private MantaFrequency() {}

    static void run(Map<String,String> opt, Path work, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path input = MantaCli.input(opt, "input", manifest);
        try (var reader = FollowupSupport.textReader(input);
             var writer = Files.newBufferedWriter(work.resolve("results.tsv"))) {
            String first = reader.readLine();
            if (first == null) throw new IOException("Missing read-count header");
            // The published table has four trailing header tabs and seven data columns.
            List<String> names = new ArrayList<>(Arrays.asList(first.split("\t",-1)));
            while (!names.isEmpty() && names.get(names.size()-1).isEmpty()) names.remove(names.size()-1);
            if (names.isEmpty() || names.stream().anyMatch(String::isBlank) || new HashSet<>(names).size()!=names.size())
                throw new IOException("Read-count column names must be nonempty and unique");
            List<String> added = List.of("computed_af","computed_minus_reported","frequency_status");
            if (!Collections.disjoint(names,added)) throw new IOException("Input already uses an output column name");
            int support = column(names,opt,"support-column");
            int refA = column(names,opt,"ref-a-column");
            int refB = column(names,opt,"ref-b-column");
            int reported = opt.containsKey("reported-column") ? column(names,opt,"reported-column") : -1;
            if (new HashSet<>(List.of(support,refA,refB,reported)).size()!=4)
                throw new IOException("Choose distinct columns for junction support, each reference depth and reported frequency");
            writer.write(String.join("\t",names)+"\t"+String.join("\t",added)+"\n");
            long total=0, estimated=0, compared=0;
            double maxDifference=0;
            for (String line; (line=reader.readLine())!=null;) {
                total++;
                String[] row=line.split("\t",-1);
                int width=row.length;
                while (width>names.size() && row[width-1].isEmpty()) width--;
                if (width!=names.size()) throw new IOException("Row "+total+" has "+width+" columns; expected "+names.size());
                Long s=count(row[support],total), a=count(row[refA],total), b=count(row[refB],total);
                Double published=reported<0 || missing(row[reported]) ? null : Double.valueOf(row[reported]);
                if (published!=null && !(published>=0 && published<=1)) throw new IOException("Reported AF outside [0,1] in row "+total);
                String status="ESTIMATED", af=".", delta=".";
                if (s==null || a==null || b==null) status="MISSING_COUNTS";
                else if (s==0 && a==0 && b==0) status="ZERO_DENOMINATOR";
                else {
                    double value=s/(s+(a.doubleValue()+b.doubleValue())/2);
                    af=Double.toString(value);
                    estimated++;
                    if (published!=null) {
                        double difference=value-published;
                        delta=Double.toString(difference);
                        maxDifference=Math.max(maxDifference,Math.abs(difference));
                        compared++;
                    }
                }
                writer.write(String.join("\t", Arrays.copyOf(row,width))+"\t"+af+"\t"+delta+"\t"+status+"\n");
            }
            if (estimated<total || total==0) warnings.add("WARNING. "+(total-estimated)+" rows lack an estimable frequency among "+total+" input rows. Check both reference depths and junction support in results.tsv.");
            Files.writeString(work.resolve("summary.tsv"),"rows\testimated\tuntestable\tcompared\tmax_abs_difference\n"+
                    total+"\t"+estimated+"\t"+(total-estimated)+"\t"+compared+"\t"+(compared==0?".":Double.toString(maxDifference))+"\n");
            manifest.put("formula","2*S/(2*S+refA+refB)");
            manifest.put("rows",total);
            manifest.put("estimated",estimated);
        }
    }
    private static int column(List<String> names, Map<String,String> opt, String key) {
        String name = FollowupSupport.required(opt,key);
        int index = names.indexOf(name);
        if (index<0) throw new IllegalArgumentException("Input does not contain column "+name);
        return index;
    }
    private static boolean missing(String value) {
        return value.isBlank() || value.equals(".") || value.equalsIgnoreCase("NA");
    }
    private static Long count(String text,long row) throws IOException {
        if (missing(text)) return null;
        try {
            long value = Long.parseLong(text);
            if (value>=0) return value;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Invalid read count in row "+row+": "+text);
    }
}
