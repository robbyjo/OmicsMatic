/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;

/** Merge selected samples from upstream gene hit tables using exact annotation and gene identities. */
final class FeatureCountsMerge {
    private FeatureCountsMerge() {}
    static final List<String> PREFIX=List.of("Geneid","Chr","Start","End","Strand","Length");
    private record Column(String sample,String source,int target) {}
    private record Gene(String length,byte[] annotation,String[] values) {}

    static void run(Path input,Path dir,Map<String,Object> manifest) throws Exception {
        Path map=input.toRealPath();
        var hashes=new LinkedHashMap<Path,String>();
        hashes.put(map,hash(map));
        var files=new LinkedHashMap<Path,List<Column>>();
        var names=new LinkedHashSet<String>();
        try (var in=VisiumInputs.reader(map)) {
            if (!"sample\ttable\tcolumn".equals(in.readLine())) throw new IOException("Require header sample, table, column separated by tabs");
            for (String line;(line=in.readLine())!=null;) {
                String[] row=line.split("\t",-1);
                if (row.length!=3 || !row[0].matches("[A-Za-z0-9_.-]+") || row[1].isBlank() || row[2].isBlank() || !names.add(row[0]))
                    throw new IOException("Invalid or duplicate sample in table manifest");
                Path table=map.getParent().resolve(row[1]).toRealPath();
                var group=files.computeIfAbsent(table,k->new ArrayList<>());
                if (group.stream().anyMatch(c->c.source().equals(row[2]))) throw new IOException("Input column reused: "+table+" "+row[2]);
                group.add(new Column(row[0],row[2],names.size()-1));
            }
        }
        if (names.isEmpty()) throw new IOException("Empty table manifest");
        var counts=new LinkedHashMap<String,Gene>();
        MessageDigest sha=MessageDigest.getInstance("SHA-256");
        for (var entry:files.entrySet()) {
            boolean first=counts.isEmpty();
            Path path=entry.getKey();
            hashes.put(path,hash(path));
            try (var in=VisiumInputs.reader(path)) {
                String line;
                do {line=in.readLine();} while (line!=null && line.startsWith("#"));
                if (line==null) throw new IOException("Missing featureCounts header in "+path);
                List<String> header=Arrays.asList(line.split("\t",-1));
                if (header.size()<=6 || !header.subList(0,6).equals(PREFIX) || new HashSet<>(header).size()!=header.size())
                    throw new IOException("Invalid or ambiguous gene hit table header in "+path);
                int[] selected=new int[entry.getValue().size()];
                for (int i=0;i<selected.length;i++) {
                    String column=entry.getValue().get(i).source();
                    selected[i]=header.indexOf(column);
                    if (selected[i]<6) throw new IOException("Missing count column "+column+" in "+path);
                }
                var seen=new HashSet<String>();
                while ((line=in.readLine())!=null) {
                    String[] f=line.split("\t",-1);
                    if (f.length!=header.size() || f[0].isBlank() || !seen.add(f[0])) throw new IOException("Invalid or duplicate gene row in "+path);
                    if (Long.parseLong(f[5])<=0) throw new IOException("Invalid feature length for "+f[0]);
                    for (int i=1;i<=5;i++) {
                        if (f[i].isEmpty()) throw new IOException("Missing annotation for "+f[0]);
                        sha.update(f[i].getBytes(StandardCharsets.UTF_8)); sha.update((byte)'\t');
                    }
                    byte[] annotation=sha.digest();
                    if (first) counts.put(f[0],new Gene(f[5],annotation,new String[names.size()]));
                    Gene gene=counts.get(f[0]);
                    if (gene==null || !Arrays.equals(annotation,gene.annotation())) throw new IOException("Different gene identity or annotation for "+f[0]+" in "+path);
                    for (int i=0;i<selected.length;i++) {
                        String raw=f[selected[i]];
                        if (new BigDecimal(raw).signum()<0) throw new IOException("Negative count for "+f[0]);
                        gene.values()[entry.getValue().get(i).target()]=raw;
                    }
                }
                if (seen.isEmpty() || seen.size()!=counts.size()) throw new IOException("Missing gene rows in "+path);
            }
        }
        RegenieRuntime.verify(hashes);
        var digest=new LinkedHashMap<String,String>();
        hashes.forEach((p,h)->digest.put(p.toString(),h));
        manifest.put("source_sha256",digest);
        manifest.put("samples",List.copyOf(names)); manifest.put("features",counts.size());
        try (var writer=Files.newBufferedWriter(dir.resolve("counts.tsv"))) {
            var header=new ArrayList<>(List.of("feature_id","length")); header.addAll(names);
            row(writer,header.toArray(String[]::new));
            for (var entry:counts.entrySet()) {
                var values=new ArrayList<>(List.of(entry.getKey(),entry.getValue().length()));
                values.addAll(Arrays.asList(entry.getValue().values())); row(writer,values.toArray(String[]::new));
            }
        }
        table(dir.resolve("results.tsv"),List.of("metric","value"),List.of(new String[]{"samples",""+names.size()},new String[]{"features",""+counts.size()}));
    }
}
