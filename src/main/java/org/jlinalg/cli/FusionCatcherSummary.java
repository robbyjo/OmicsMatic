/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;

/** Candidate-only summary for FusionCatcher 0.99.7c, before or after effect annotation. */
final class FusionCatcherSummary {
    private FusionCatcherSummary() {}

    record Result(String text,String audit,int pairs,int transcripts,int reciprocal,int known,
                  int questionable,int readthrough) {}

    // These are substring tests, including the historical spelling and UNKNOWN matching KNOWN.
    private static final List<String> KNOWN=List.of("KNOWN","TCGA","COSMIC","CELL_LINES",
            "PROSTATES","PANCREASES","CHIMERDB");
    private static final List<String> QUESTIONABLE=List.of("HEALTHY","CONJOING","HPA","BANNED",
            "PARALOGS","1000GENOMES");

    // The Python 2 program uppercases byte strings. Leave non-ASCII characters unchanged.
    private static String upper(String s) {
        char[] value=s.toCharArray();
        for (int i=0;i<value.length;i++)
            if (value[i]>='a' && value[i]<='z') value[i]-='a'-'A';
        return new String(value);
    }

    private record Partners(String first,String second) {
        Partners unordered() {
            return first.compareTo(second)<=0 ? this : new Partners(second,first);
        }
    }

    private static final class Group {
        final int firstRow;
        final Partners displayed;
        int rows;
        final Set<String> transcripts=new HashSet<>();
        boolean reciprocal,known,questionable,readthrough;

        Group(int firstRow,Partners displayed) {
            this.firstRow=firstRow;
            this.displayed=displayed;
        }

        void add(Partners pair,String description,String pointA,String pointB) {
            rows++;
            // A self-pair is its own reverse, even when observed just once.
            reciprocal|=pair.first.equals(displayed.second) && pair.second.equals(displayed.first);
            known|=KNOWN.stream().anyMatch(description::contains);
            questionable|=QUESTIONABLE.stream().anyMatch(description::contains);
            readthrough|=description.contains("READTHROUGH");
            transcripts.add(String.join("---",pair.first,pair.second,pointA,pointB));
        }

        void append(StringBuilder text,StringBuilder audit) {
            var tags=new StringJoiner("; ","  (",")").setEmptyValue("");
            if (reciprocal) tags.add("reciprocal fusion");
            if (known) tags.add("already known fusion");
            if (questionable) tags.add("probably false positive");
            if (readthrough) tags.add("readthrough");
            text.append("  * ").append(displayed.first).append("--").append(displayed.second)
                    .append(tags).append('\n');
            audit.append(firstRow).append('\t').append(displayed.first).append('\t')
                    .append(displayed.second).append('\t').append(rows).append('\t')
                    .append(transcripts.size()).append('\t').append(reciprocal).append('\t')
                    .append(known).append('\t').append(questionable).append('\t')
                    .append(readthrough).append('\n');
        }
    }

    static Result summarize(List<String[]> rows) throws IOException {
        // Group without direction, but display the first observed direction in input order.
        Map<Partners,Group> groups=new LinkedHashMap<>();
        int number=0;
        for (String[] row:rows) {
            int index=++number;
            if (row.length!=15 && row.length!=16)
                throw new IOException("Expected 15 or 16 fields at FusionCatcher data row "+index);
            var pair=new Partners(upper(row[0]),upper(row[1]));
            Group group=groups.computeIfAbsent(pair.unordered(),key->new Group(index,pair));
            group.add(pair,upper(row[2]),upper(row[8]),upper(row[9]));
        }

        var text=new StringBuilder("Very short summary of found candidate fusion genes\n")
                .append("=".repeat(50)).append("\n\n");
        var audit=new StringBuilder("first_row\tfirst\tsecond\trows\ttranscripts\treciprocal\tknown\tquestionable\treadthrough\n");
        if (groups.isEmpty()) {
            text.append("No fusion genes found.\n\nNo fusion transcripts found.\n");
            return new Result(text.toString(),audit.toString(),0,0,0,0,0,0);
        }

        text.append("Found ").append(groups.size()).append(" fusion gene(s), which are as follows:\n");
        int reciprocal=0,known=0,questionable=0,readthrough=0;
        Set<String> transcripts=new HashSet<>();
        for (Group group:groups.values()) {
            group.append(text,audit);
            transcripts.addAll(group.transcripts);
            if (group.reciprocal) reciprocal++;
            if (group.known) known++;
            if (group.questionable) questionable++;
            if (group.readthrough) readthrough++;
        }
        text.append("\nFound ").append(transcripts.size()).append(" fusion transcript(s).\n\n")
                .append("For more detailed information regarding these candidate fusions, ")
                .append("see text file 'final-list_candidate-fusion-genes.txt'.\n");
        return new Result(text.toString(),audit.toString(),groups.size(),transcripts.size(),
                reciprocal,known,questionable,readthrough);
    }
}
