/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;

record TableFrame(List<String> names,List<List<String>> rows) {
    static boolean missing(String s) { return s.equals("NA"); }

    static List<String> columns(String csv) throws IOException {
        if (csv==null) throw new IOException("Supply a comma-separated column list");
        var names=Arrays.stream(csv.split(",",-1)).map(String::strip).toList();
        validate(names);
        return names;
    }

    private static void validate(List<String> names) throws IOException {
        var seen=new HashSet<String>();
        if (names.isEmpty()) throw new IOException("Supply at least one column");
        for (String name:names) {
            if (name.isBlank() || name.codePoints().anyMatch(Character::isISOControl) || !seen.add(name))
                throw new IOException("Expected distinct nonblank column names without control characters. Check "+name);
        }
    }

    int index(String name) throws IOException {
        int i=names.indexOf(name);
        if (i<0) throw new IOException("Missing column "+name+". Check the input header and options");
        return i;
    }

    static TableFrame read(Path file) throws IOException {
        // Keep surrounding whitespace. Keys are text.
        var format=CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false)
                .setHeader().setSkipHeaderRecord(true).get();
        try (var in=FollowupSupport.textReader(file); var parser=format.parse(in)) {
            var names=parser.getHeaderNames();
            validate(names);
            var rows=new ArrayList<List<String>>();
            for (var r:parser) {
                if (!r.isConsistent()) throw new IOException("Inconsistent field count at data row "+r.getRecordNumber());
                rows.add(r.toList());
            }
            return new TableFrame(names,rows);
        }
    }

    static void write(Path dir,List<String> names,List<List<String>> rows) throws IOException {
        validate(names);
        try (var out=VariantScoreAnalysis.output(dir,"table.tsv",names.toArray(String[]::new))) {
            for (List<String> row:rows) {
                if (row.size()!=names.size()) throw new IOException("Output width differs from header");
                out.printRecord(row.toArray());
            }
        }
    }
}
