/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.splicing.RmatsResultScanner;
import org.jlinalg.splicing.RmatsResults;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

final class RmatsEventTables {
    private RmatsEventTables() {}
    record Key(RmatsResults.Event event, String mode) {
        Key {
            if (!Set.of("JC","JCEC").contains(mode)) throw new IllegalArgumentException("Count mode must be JC or JCEC");
        }
        String name() { return event+".MATS."+mode+".txt"; }
    }
    static Map<Key,Path> original(Path results) {
        Map<Key,Path> tables = new LinkedHashMap<>();
        for (var event : RmatsResults.Event.values()) {
            for (String mode : List.of("JC","JCEC")) {
                var key = new Key(event,mode);
                tables.put(key,results.resolve(key.name()));
            }
        }
        return tables;
    }
    static Map<Key,Path> manifest(Path file) throws IOException {
        Map<Key,Path> tables = new LinkedHashMap<>();
        Set<Path> paths = new HashSet<>();
        try (var r=Files.newBufferedReader(file)) {
            if (!"event\tmode\tpath".equals(r.readLine())) throw new IOException("Expected event, mode and path TSV columns");
            for (String line; (line=r.readLine())!=null;) {
                String[] v=line.split("\t",-1);
                if (v.length!=3 || v[2].isBlank()) throw new IOException("Invalid event manifest row");
                var key=new Key(RmatsResults.Event.valueOf(v[0]),v[1]);
                Path source=file.getParent().resolve(v[2]).toRealPath();
                if (tables.putIfAbsent(key,source)!=null || !paths.add(source)) throw new IOException("Duplicate event, mode or input path");
            }
        }
        if (tables.size()!=10) throw new IOException("Supply both JC and JCEC tables for all five event types");
        return tables;
    }
    static List<String> select(Path dir, Map<Key,Path> tables, RmatsResults.Limits limits,
                               RmatsResults.Threshold threshold) throws IOException {
        Path selected=Files.createDirectory(dir.resolve("selected"));
        List<String> warnings=new ArrayList<>();
        try (var summary=Files.newBufferedWriter(dir.resolve("event-summary.tsv"))) {
            summary.write("event\tmode\trows\tselected\texcluded\tunassessable\n");
            for (var entry:tables.entrySet()) {
                var key=entry.getKey();
                Path path=entry.getValue();
                try (var raw=Files.newInputStream(path);
                     var decoded=path.toString().endsWith(".gz")?new GZIPInputStream(raw):raw;
                     var reader=new BufferedReader(new InputStreamReader(decoded,StandardCharsets.UTF_8.newDecoder()));
                     var writer=Files.newBufferedWriter(selected.resolve(key.name()))) {
                    // Keep the exact source header, including the duplicated positional ID.
                    reader.mark(limits.lineCharacters()+2);
                    String header=reader.readLine();
                    if (header==null || header.length()>limits.lineCharacters()) throw new IOException("Missing or oversized header in "+path);
                    reader.reset();
                    writer.write(header); writer.newLine();
                    var result=RmatsResultScanner.scan(reader,key.event(),limits,threshold,row->{
                        if (row.decision()==RmatsResults.Decision.SELECTED) { writer.write(row.rawLine()); writer.newLine(); }
                    });
                    long pass=result.decisions().getOrDefault("SELECTED",0L);
                    long skip=result.decisions().getOrDefault("UNASSESSABLE",0L);
                    long fail=result.decisions().getOrDefault("EXCLUDED",0L);
                    if (pass+skip+fail!=result.rows()) throw new IOException("Incomplete event accounting for "+key.name());
                    summary.write(key.event()+"\t"+key.mode()+"\t"+result.rows()+"\t"+pass+"\t"+fail+"\t"+skip+"\n");
                    if (skip>0) warnings.add(key.name()+" contains "+skip+" unassessable rows. Inspect missing raw P or delta PSI in the source table.");
                    if (result.rows()==0) warnings.add(key.name()+" has no reportable event rows. Inspect read support and annotation.");
                }
            }
        }
        return warnings;
    }
}
