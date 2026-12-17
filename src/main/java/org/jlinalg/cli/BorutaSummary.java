/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Summarize reported decisions within analyses, keeping repeated labels across platforms distinct. */
final class BorutaSummary {
    private BorutaSummary() {}
    private record Key(String group,String feature,String platform) {}
    private record Entry(Key key,BigDecimal median,String decision) {}

    static void accept(Path input,Path dir,List<String> warnings) throws IOException {
        var groups=new LinkedHashMap<String,List<Entry>>();
        var keys=new HashSet<Key>();
        try (var table=open(input,"group","feature","platform","median","decision")) {
            if (!table.getHeaderNames().equals(List.of("group","feature","platform","median","decision")))
                throw new IOException("Use group, feature, platform, median and decision in that order");
            for (var row:table) {
                if (!row.isConsistent()) throw new IOException("Check field count in decision table");
                Key key=new Key(field(row,"group"),field(row,"feature"),field(row,"platform"));
                if (!keys.add(key)) throw new IOException("Duplicate feature and platform within group");
                String decision=field(row,"decision");
                if (!List.of("Confirmed","Rejected","Tentative").contains(decision))
                    throw new IOException("Expected Confirmed, Rejected or Tentative");
                String token=field(row,"median");
                number(token,"median importance");
                BigDecimal median;
                try { median=new BigDecimal(token); }
                catch (NumberFormatException e) { throw new IOException("Use decimal median importance"); }
                groups.computeIfAbsent(key.group(),g->new ArrayList<>()).add(new Entry(key,median,decision));
            }
        }
        if (groups.isEmpty()) throw new IOException("No reported decisions");
        try (var summary=VariantScoreAnalysis.output(dir,"summary.tsv","group","total","confirmed","tentative","rejected");
             var ranked=VariantScoreAnalysis.output(dir,"ranked.tsv","group","rank","feature","platform","median","decision")) {
            for (var group:groups.entrySet()) {
                var entries=group.getValue();
                entries.sort(Comparator.comparing(Entry::median).reversed());
                BigDecimal previous=null;
                int c=0,t=0,rank=0;
                for (int i=0;i<entries.size();i++) {
                    Entry x=entries.get(i);
                    if (previous==null || x.median().compareTo(previous)!=0) rank=i+1;
                    previous=x.median();
                    ranked.printRecord(group.getKey(),rank,x.key().feature(),x.key().platform(),previous,x.decision());
                    if (x.decision().equals("Confirmed")) c++;
                    if (x.decision().equals("Tentative")) t++;
                }
                summary.printRecord(group.getKey(),entries.size(),c,t,entries.size()-c-t);
            }
        }
        warnings.add("Published decisions retained as supplied. Verifying selection requires the original inputs and importance history.");
    }
}
