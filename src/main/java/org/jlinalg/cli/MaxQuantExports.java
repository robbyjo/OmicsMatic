/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;

/** Cross-check MaxQuant exports against the design without copying paths or workstation metadata. */
final class MaxQuantExports {
    private MaxQuantExports() {}

    private static final List<String> COUNTS=List.of("MS","MS/MS","MS/MS identified","MS/MS submitted");
    private static final Map<String,String> PARAMS=Map.ofEntries(
            Map.entry("Version","maxQuantVersion"), Map.entry("Match between runs","matchBetweenRuns"),
            Map.entry("iBAQ","ibaq"), Map.entry("Min. peptide Length","minPepLen"),
            Map.entry("PSM FDR","peptideFdr"), Map.entry("Protein FDR","proteinFdr"),
            Map.entry("Site FDR","siteFdr"), Map.entry("Peptides used for protein quantification","quantMode"),
            Map.entry("iBAQ charge normalization","ibaqChargeNormalization"));

    static void compare(MaxQuantDesign design, Path parameters, Path summary, Path out,
                        Map<String,Object> manifest, List<String> warnings) throws IOException {
        int checked=parameters==null ? 0 : parameters(design,parameters);
        Map<String,long[]> data=summary==null ? Map.of() : summary(design,summary,warnings);
        manifest.put("parameters_checked",checked);
        manifest.put("summary_rows",data.size());
        if (summary==null) return;
        try (var file=Files.newBufferedWriter(out.resolve("qc.tsv"),StandardOpenOption.CREATE_NEW)) {
            file.write("raw_file\tms\tmsms\tmsms_id\n");
            for (var run:design.runs()) {
                var counts=data.get(run.stem());
                file.write(run.stem());
                for (int i=0;i<3;i++) file.write(counts[i]<0 ? "\tNA" : "\t"+counts[i]);
                file.write("\n");
            }
        }
    }

    private static String norm(String name) {
        return name.toLowerCase(Locale.ROOT);
    }

    private static String[] header(BufferedReader input,String title) throws IOException {
        String text=input.readLine();
        if (text==null || text.contains("\ufffd")) throw new IOException("Check "+title+" header and UTF-8 encoding");
        return text.replaceFirst("^\ufeff","").split("\t",-1);
    }

    private static String[] fields(String text,int width,String context) throws IOException {
        String[] tokens=text.split("\t",-1);
        if (tokens.length!=width || text.contains("\ufffd") || text.indexOf('\0')>=0)
            throw new IOException(context+". Check column count and UTF-8 encoding");
        return tokens;
    }

    private static int parameters(MaxQuantDesign design,Path file) throws IOException {
        var values=new HashMap<String,String>();
        try (var in=FollowupSupport.textReader(file)) {
            if (!Arrays.equals(header(in,"parameters.txt"),new String[]{"Parameter","Value"}))
                throw new IOException("Expected Parameter and Value columns in parameters.txt");
            int number=1;
            for (String text;(text=in.readLine())!=null;) {
                String context="parameters.txt line "+(++number);
                String[] pair=fields(text,2,context);
                if (pair[0].isBlank()) throw new IOException(context+". Missing parameter name");
                String name=norm(pair[0]);
                String previous=values.putIfAbsent(name,pair[1]);
                // Versions 1.6 and 2.x repeat this field in the same export.
                if (previous!=null && !(name.equals("include contaminants") && previous.equals(pair[1])))
                    throw new IOException(context+". Duplicate or conflicting parameter. Restore the original export");
            }
        }
        int checked=0;
        for (var field:PARAMS.entrySet()) {
            String name=field.getKey(),key=field.getValue();
            String actual=values.get(norm(name));
            String expected=key.equals("maxQuantVersion") ? design.version() : design.settings().get(key);
            if (key.equals("ibaqChargeNormalization") && actual==null) continue;
            if (actual==null || actual.isBlank()) throw new IOException("Missing "+name+" in parameters.txt");
            if (expected==null) throw new IOException("Missing "+key+" in mqpar.xml. Check MaxQuant versions");
            boolean same=switch (key) {
                case "maxQuantVersion" -> actual.equals(expected);
                case "matchBetweenRuns","ibaq","ibaqChargeNormalization" -> actual.equalsIgnoreCase(expected);
                case "quantMode" -> actual.equals(switch (expected) {
                    case "0" -> "All";
                    case "1" -> "Razor";
                    case "2" -> "Unique";
                    default -> throw new IOException("Unsupported quantMode. Check the MaxQuant version");
                });
                case "minPepLen" -> actual.matches("[0-9]+") && equalNumber(actual,expected);
                default -> equalNumber(actual,expected);
            };
            if (!same) throw new IOException("parameters.txt disagrees with mqpar.xml for "+name+
                    ". Supply files from the same analysis");
            checked++;
        }
        return checked;
    }

    private static boolean equalNumber(String actual,String expected) {
        try {return new BigDecimal(actual).compareTo(new BigDecimal(expected))==0;}
        catch (NumberFormatException ex) {return false;}
    }

    private static Map<String,long[]> summary(MaxQuantDesign design,Path file,List<String> warnings) throws IOException {
        var runs=new HashMap<String,MaxQuantDesign.Run>();
        for (var run:design.runs()) runs.put(run.stem(),run);
        var result=new HashMap<String,long[]>();
        var index=new HashMap<String,Integer>();
        try (var in=FollowupSupport.textReader(file)) {
            String[] keys=header(in,"summary.txt");
            for (int i=0;i<keys.length;i++)
                if (keys[i].isBlank() || index.putIfAbsent(norm(keys[i]),i)!=null)
                    throw new IOException("Blank or duplicate summary.txt header. Supply an unmodified table");
            if (!index.containsKey("raw file")) throw new IOException("Missing Raw file column in summary.txt");
            for (String name:COUNTS.subList(0,3))
                if (!index.containsKey(norm(name))) warnings.add("summary.txt omits "+name+". Treat these counts as unavailable.");
            if (!index.containsKey("experiment") && runs.values().stream().anyMatch(r->!r.experiment().isEmpty()))
                warnings.add("summary.txt omits Experiment. Cross-check the sample assignments separately.");
            if (!index.containsKey("fraction") && runs.values().stream().anyMatch(r->r.fraction()!=Short.MAX_VALUE))
                warnings.add("summary.txt omits Fraction. Cross-check fraction assignments separately.");
            long[] sums=new long[COUNTS.size()];
            boolean total=false;
            int number=1;
            for (String text;(text=in.readLine())!=null;) {
                String context="summary.txt line "+(++number);
                if (total) throw new IOException(context+". Unexpected record after Total");
                String[] v=fields(text,keys.length,context);
                String stem=v[index.get("raw file")];
                long[] row=counts(v,index,context);
                if (stem.equals("Total")) {
                    for (int i=0;i<row.length;i++) if (row[i]>=0 && row[i]!=sums[i])
                        throw new IOException(context+". Total disagrees with per-run "+COUNTS.get(i)+" counts");
                    total=true;
                    continue;
                }
                var run=runs.get(stem);
                if (run==null || result.putIfAbsent(stem,row)!=null)
                    throw new IOException(context+". Unknown or duplicate Raw file. Match the mqpar.xml runs exactly");
                var group=design.groups().get(run.group());
                check(v,index,"Experiment",run.experiment(),context);
                check(v,index,"Fraction",run.fraction()==Short.MAX_VALUE ? "" : Integer.toString(run.fraction()),context);
                check(v,index,"LC-MS run type",group.type(),context);
                check(v,index,"Enzyme",group.enzymes(),context);
                check(v,index,"Fixed modifications",group.fixedMods(),context);
                check(v,index,"Variable modifications",group.variableMods(),context);
                check(v,index,"Multiplicity",Integer.toString(group.multiplicity()),context);
                for (int i=0;i<row.length;i++) if (row[i]>=0) {
                    if (row[i]>Long.MAX_VALUE-sums[i]) throw new IOException(context+". Count total overflow");
                    sums[i]+=row[i];
                }
            }
            if (result.size()!=runs.size()) throw new IOException("Missing runs in summary.txt. Restore the complete export");
            if (!total) warnings.add("summary.txt has no Total line. Only individual runs were checked.");
        }
        return result;
    }

    private static void check(String[] values,Map<String,Integer> index,String name,String expected,String context)
            throws IOException {
        Integer pos=index.get(norm(name));
        if (pos!=null && !values[pos].equals(expected))
            throw new IOException(context+". "+name+" disagrees with mqpar.xml. Check run assignments and parameter groups");
    }

    private static long[] counts(String[] values,Map<String,Integer> index,String context) throws IOException {
        var counts=new long[COUNTS.size()];
        Arrays.fill(counts,-1);
        for (int i=0;i<counts.length;i++) {
            String name=COUNTS.get(i);
            Integer pos=index.get(norm(name));
            if (pos==null) continue;
            try {
                if (!values[pos].matches("[0-9]+")) throw new NumberFormatException();
                counts[i]=Long.parseLong(values[pos]);
            } catch (NumberFormatException ex) {
                throw new IOException(context+". Expected a nonnegative integer for "+name);
            }
        }
        // Repeated searches can produce more submissions than acquired MS/MS spectra.
        if (counts[3]>=0 && counts[2]>counts[3])
            throw new IOException(context+". MS/MS identified exceeds MS/MS submitted");
        return counts;
    }
}
