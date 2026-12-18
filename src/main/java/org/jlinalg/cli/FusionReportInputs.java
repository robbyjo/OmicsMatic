/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;

/** Report fields from EnFusion utils_import.R and utils_equalize.R before alias lookup. */
final class FusionReportInputs {
    private FusionReportInputs() {}

    record Entry(int row, String first, String second, long support) {}
    private record Columns(int first, int second, int... counts) {}

    static List<Entry> read(String caller, Path file) throws IOException {
        require(caller!=null && Set.of("Arriba","CICERO","FusionMap","FusionCatcher","JAFFA",
                "MapSplice","STAR-Fusion").contains(caller), "Choose a documented EnFusion caller");
        boolean positional = caller.equals("MapSplice");
        var format = (caller.equals("JAFFA") ? CSVFormat.DEFAULT : CSVFormat.TDF).builder()
                .setIgnoreEmptyLines(true).setIgnoreSurroundingSpaces(true).setTrim(true).get();
        var result = new ArrayList<Entry>();
        try (var reader = FollowupSupport.textReader(file)) {
            reader.mark(1);
            if (reader.read()!='\ufeff') reader.reset();
            try (var parser = format.parse(reader)) {
                var rows = parser.iterator();
                require(positional || rows.hasNext(), "Missing report header");
                List<String> names = positional ? List.of() : rows.next().toList();
                Columns cols = columns(caller,names);
                while (rows.hasNext()) {
                    CSVRecord row = rows.next();
                    require(positional ? row.size()==62 || row.size()==63 : row.size()==names.size(),
                            "Expected " + (positional ? "62 or 63" : names.size()) + " fields");
                    result.add(entry(caller,row,cols,result.size()+1));
                }
            }
        } catch (UncheckedIOException ex) {
            throw new IOException(caller+" report near data row "+(result.size()+1)
                    +". Check delimiters and quoting.",ex);
        } catch (IOException ex) {
            throw new IOException(caller+" report near data row "+(result.size()+1)+". "+ex.getMessage(),ex);
        }
        return List.copyOf(result);
    }

    private static void require(boolean ok, String message) throws IOException {
        if (!ok) throw new IOException(message);
    }

    private static int find(List<String> names, String label) throws IOException {
        int i = names.indexOf(label);
        require(i>=0,"Missing column "+label);
        return i;
    }

    private static Columns columns(String caller, List<String> names) throws IOException {
        require(names.stream().noneMatch(String::isBlank) && new HashSet<>(names).size()==names.size(),
                "Use unique nonempty column names");
        // Check the positional evidence fields where upstream renames whole tables.
        return switch (caller) {
            case "Arriba" -> {
                require(names.size()==24 && Set.of("#gene1","gene1","Gene1").contains(names.get(0))
                        && Set.of("gene2","Gene2").contains(names.get(1))
                        && names.subList(11,14).equals(List.of("split_reads1","split_reads2","discordant_mates")),
                        "Expected Arriba 1.2.0 with 24 columns and counts at 12 through 14");
                yield new Columns(0,1,11,12,13);
            }
            case "CICERO" -> {
                require((names.size()==28 || names.equals(CiceroTables.FINAL)) && names.get(1).equals("geneA") && names.get(6).equals("geneB")
                        && names.get(12).equals("readsA") && names.get(13).equals("readsB"),
                        "Expected a 28-column CICERO report or the 55-column CICERO 0.3.0 final report");
                yield new Columns(1,6,12,13);
            }
            case "FusionMap" -> {
                int a = find(names,"KnownGene1"), b = find(names,"KnownGene2");
                require(names.size()>=3 && a!=2 && b!=2, "Supply the original third column for FusionMap support");
                yield new Columns(a,b,2);
            }
            case "FusionCatcher" -> new Columns(find(names,"Gene_1_symbol(5end_fusion_partner)"),
                    find(names,"Gene_2_symbol(3end_fusion_partner)"), find(names,"Spanning_pairs"));
            case "JAFFA" -> {
                int pair = find(names,"fusion genes");
                yield new Columns(pair,pair,find(names,"spanning pairs"),find(names,"spanning reads"));
            }
            // The original importer supplies 62 column names and a final skipped field.
            case "MapSplice" -> new Columns(60,61,4);
            case "STAR-Fusion" -> {
                require(!names.isEmpty() && Set.of("#FusionName","FusionName").contains(names.get(0)),
                        "Expected the STAR-Fusion name in column 1");
                yield new Columns(0,0,find(names,"JunctionReadCount"));
            }
            default -> throw new IOException("Unknown report layout");
        };
    }

    static String symbol(String label) throws IOException {
        require(!label.isBlank() && !Set.of("NA","N/A",".","-").contains(label)
                        && label.chars().noneMatch(Character::isISOControl) && label.indexOf('\ufffd')<0,
                "Supply both partner labels before alias lookup");
        return label;
    }

    private static Entry entry(String caller, CSVRecord row, Columns cols, int number) throws IOException {
        String first = row.get(cols.first), second = row.get(cols.second);
        switch (caller) {
            case "JAFFA", "STAR-Fusion" -> {
                String delimiter = caller.equals("JAFFA") ? ":" : "--";
                int split = first.indexOf(delimiter);
                require(split>0 && first.indexOf(delimiter,split+delimiter.length())<0,
                        "Expected exactly two labels separated by "+delimiter);
                second = first.substring(split+delimiter.length());
                first = first.substring(0,split);
            }
            case "CICERO" -> {
                first = first.split(",",2)[0];
                second = second.split(",",2)[0];
            }
            case "MapSplice" -> {
                first = first.replaceFirst(",$","");
                second = second.replaceFirst(",$","");
            }
            default -> { /* separate labels */ }
        }
        long support = 0;
        for (int i : cols.counts) {
            String value = row.get(i);
            try {
                if (!value.matches("[0-9]+")) throw new NumberFormatException();
                support += Integer.parseInt(value);
            } catch (NumberFormatException ex) {
                throw new IOException("Expected a nonnegative 32-bit integer count in column "+(i+1));
            }
        }
        require(support<=Integer.MAX_VALUE,"Support exceeds the R integer range");
        // Native final reports can include unresolved symbols. Keep the support and rank,
        // but never merge two such rows by a placeholder or accept an alias for NA.
        if (caller.equals("CICERO") && row.size()==55) {
            if (!first.equals("NA")) symbol(first);
            if (!second.equals("NA")) symbol(second);
            return new Entry(number,first,second,support);
        }
        return new Entry(number,symbol(first),symbol(second),support);
    }
}
