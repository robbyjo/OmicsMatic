/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Observational P183 discovery-table conversion, including its one-based start. */
final class CiriCortexCandidates {
    private CiriCortexCandidates() {}
    static final String HELP="""
        ciri cortex-candidates --ciri2 CALLS[.gz] --out NEW
          Select CIRI2 rows with #junction_reads >= 2 and junction_reads_ratio >= 0.05.
          candidates.bed is the authors' headerless six-column table, in original order,
          including repeated records. Its start is copied from one-based CIRI2 coordinates.
        """;
    static int run(String[] rest,PrintStream out,PrintStream err) {
        if(rest.length==1 && rest[0].equals("--help")) { out.print(HELP); return 0; }
        try {
            var options=FollowupSupport.options(rest,Set.of("ciri2","out"));
            return VariantScoreAnalysis.execute("CIRI","cortex-candidates",options,out,err,(dir,manifest,warnings)->{
                Path calls=ExpansionHunterCli.input(options,"ciri2",manifest);
                try (var in=FollowupSupport.textReader(calls);var table=Files.newBufferedWriter(dir.resolve("candidates.bed"))) {
                    String h=in.readLine();
                    if(h==null) throw new IOException("CIRI2 input is missing its header.");
                    List<String> cols=List.of(h.split("\t",-1));
                    var needed=List.of("circRNA_ID","chr","circRNA_start","circRNA_end","#junction_reads","junction_reads_ratio","strand");
                    if(!cols.containsAll(needed) || new HashSet<>(cols).size()!=cols.size())
                        throw new IOException("Missing or duplicate CIRI2 columns; required: "+String.join(", ",needed));
                    int id=cols.indexOf("circRNA_ID"),chr=cols.indexOf("chr"),start=cols.indexOf("circRNA_start"),end=cols.indexOf("circRNA_end");
                    int reads=cols.indexOf("#junction_reads"),ratio=cols.indexOf("junction_reads_ratio"),strand=cols.indexOf("strand");
                    long rows=0,selected=0;
                    String line;
                    while ((line=in.readLine())!=null) {
                        if(line.isBlank()) continue;
                        rows++;
                        String[] f=line.split("\t",-1);
                        if(f.length!=cols.size()) throw new IOException("Unexpected CIRI2 field count at record "+rows);
                        long n=Long.parseLong(f[reads]);
                        double fraction=Double.parseDouble(f[ratio]);
                        if(n<0 || !Double.isFinite(fraction) || fraction<0 || fraction>1)
                            throw new IOException("Invalid CIRI2 support or circular ratio at record "+rows);
                        if(n>=2 && fraction>=0.05) {
                            if(f[id].isBlank() || f[chr].isBlank() || Long.parseLong(f[start])<1 ||
                                Long.parseLong(f[end])<Long.parseLong(f[start]) || f[strand].isBlank())
                                throw new IOException("Invalid retained CIRI2 interval at record "+rows);
                            table.write(String.join("\t",f[chr],f[start],f[end],f[id],"1",f[strand])+"\n");
                            selected++;
                        }
                    }
                    manifest.put("input_rows",rows);
                    manifest.put("selected_rows",selected);
                    if(selected==0) warnings.add("No input row passed both P183 discovery thresholds.");
                }
                warnings.add("The published converter copies the one-based CIRI2 start into candidates.bed. Adjust coordinates explicitly before using software requiring zero-based BED.");
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage());return 2;
        }
    }
}
