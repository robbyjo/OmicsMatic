/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class MantaBedpe {
    private MantaBedpe() {}
    static void run(Map<String,String> opt,Path work,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path file=MantaCli.input(opt,"input",manifest);
        MantaTargets targets=new MantaTargets(MantaCli.input(opt,"targets",manifest));
        long rows=0,selected=0;
        Set<String> observed=new HashSet<>();
        try (var in=FollowupSupport.textReader(file);
             var kept=Files.newBufferedWriter(work.resolve("candidates.bedpe"));
             var audit=Files.newBufferedWriter(work.resolve("evidence.tsv"));
             var matches=Files.newBufferedWriter(work.resolve("matches.tsv"))) {
            String header=in.readLine();
            if (header==null) throw new IOException("Missing named BEDPE header");
            List<String> names=Arrays.asList(header.split("\t",-1));
            if (new HashSet<>(names).size()!=names.size()) throw new IOException("Duplicate BEDPE header");
            List<String> required=List.of("CHROM_A","START_A","END_A","CHROM_B","START_B","END_B","ID");
            if (!names.containsAll(required)) throw new IOException("Expected the named BEDPE columns "+required);
            int[] ix=required.stream().mapToInt(names::indexOf).toArray();
            kept.write(header);kept.write('\n');
            MantaReview.write(audit,"row","id","chrom_a","start_a","end_a","chrom_b","start_b","end_b","decision","target_count");
            MantaReview.write(matches,"row","id","target","chrom","start0","end0","hit");
            for (String line; (line=in.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                rows++;
                if (f.length!=names.size()) throw new IOException("BEDPE width mismatch at row "+rows);
                var a=interval(f[ix[0]],f[ix[1]],f[ix[2]]);
                var b=interval(f[ix[3]],f[ix[4]],f[ix[5]]);
                observed.add(a.chrom()); observed.add(b.chrom());
                String id=f[ix[6]];
                Map<MantaTargets.Target,String> hits=targets.matches(a,b,"BEDPE",false,true);
                MantaReview.write(audit,rows,id,a.chrom(),a.low()-1,a.high(),b.chrom(),b.low()-1,b.high(),
                                  hits.isEmpty()?"OUTSIDE":"SELECTED",hits.size());
                if (!hits.isEmpty()) {
                    kept.write(line); kept.write('\n');selected++;
                    for (var hit:hits.entrySet()) {
                        var t=hit.getKey();MantaReview.write(matches,rows,id,t.name(),t.chrom(),t.start(),t.end(),hit.getValue());
                    }
                }
            }
        }
        if (selected==0) warnings.add("WARNING. No BEDPE endpoints overlap the supplied targets. Verify the assembly, contig names and bounds.");
        if (rows>0 && Collections.disjoint(observed,targets.contigs)) warnings.add("WARNING. No input contig matches a BED target contig.");
        manifest.put("input_rows",rows);manifest.put("selected",selected);
        Files.writeString(work.resolve("summary.tsv"),"input_rows\tselected\toutside\ttarget_intervals\n"+rows+"\t"+selected+"\t"+(rows-selected)+"\t"+targets.count+"\n");
    }
    private static MantaVariant.End interval(String chrom,String start,String stop) throws IOException {
        int left=Integer.parseInt(start),right=Integer.parseInt(stop);
        if (chrom.isBlank() || left<0 || right<=left) throw new IOException("Invalid 0-based half-open interval "+chrom+" "+start+" "+stop);
        return new MantaVariant.End(chrom,left+1,".",left+1,right);
    }
}
