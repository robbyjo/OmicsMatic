/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.splicing.SuppaEventGenerator;
import java.io.*;
import java.nio.file.*;
import java.util.*;

final class SuppaEvents {
    static final String HELP = """
            suppa2 generate-events --gtf GENES.gtf[.gz] --format ioe|ioi --out NEW_DIRECTORY
                [--events SE,SS,MX,RI,FL] [--boundary strict|variable] [--threshold 10]
                [--pool-genes true|false] [--exon-length 100]
                Writes events_TYPE_strict.ioe and .gtf, events_TYPE_variable_N.ioe and .gtf,
                or events.ioi. Choose SS for A3/A5, FL for AF/AL. GTF exon coordinates are one-based inclusive.
            """;
    private SuppaEvents() {}
    static int run(String[] args,PrintStream out,PrintStream err) {
        try {
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("gtf","out","format","events","boundary","threshold","exon-length","pool-genes"));
            int[] code={0};
            FollowupSupport.transaction(options,"suppa2-generate-events",(dir,manifest)->{
                var warnings=new ArrayList<String>();
                var published=new ArrayList<Path>();
                Path staging=Files.createDirectory(dir.resolve("work"));
                try {
                    Path input=Path.of(FollowupSupport.required(options,"gtf"));
                    if(!Files.isRegularFile(input)) throw new NoSuchFileException(input.toString());
                    String format=FollowupSupport.required(options,"format");
                    String boundary=options.getOrDefault("boundary","strict");
                    if(!Set.of("strict","variable").contains(boundary)) throw new IOException("Choose strict or variable boundaries.");
                    var types=new LinkedHashSet<String>();
                    for(String type:options.getOrDefault("events","SE,SS,MX,RI,FL").split(",",-1)) {
                        if(!Set.of("SE","SS","MX","RI","FL").contains(type) || !types.add(type))
                            throw new IOException("Select distinct event classes SE,SS,MX,RI,FL.");
                    }
                    int threshold=FollowupSupport.integer(options,"threshold",10,0,Integer.MAX_VALUE);
                    int edge=FollowupSupport.integer(options,"exon-length",100,0,Integer.MAX_VALUE);
                    boolean pool=FollowupSupport.bool(options,"pool-genes",false);
                    manifest.put("gtf_sha256",FollowupSupport.hash(input));
                    String source=input.getFileName().toString();
                    if(source.endsWith(".gz")) source=source.substring(0,source.length()-3);
                    try(var reader=FollowupSupport.textReader(input)) {
                        var counts=SuppaEventGenerator.generate(reader,source,staging,format,types,
                                boundary.equals("variable"),threshold,pool,edge);
                        manifest.putAll(counts);
                        int skipped=(int)counts.get("skipped_gtf_rows");
                        if(skipped>0) warnings.add(skipped+" GTF rows lacked nine fields or the required gene_id/transcript_id. Review the annotation.");
                        if(counts.containsKey("event_rows") && ((Map<?,?>)counts.get("event_rows")).values().stream()
                                .allMatch(v->((Number)v).intValue()==0))
                            warnings.add("No transcript pairs support a requested event. Check the selected event classes and annotation.");
                    }
                    manifest.put("format",format); manifest.put("boundary",boundary);
                    manifest.put("threshold",threshold); manifest.put("pool_genes",pool);
                    try(var files=Files.list(staging)) {
                        for(Path file:files.toList()) published.add(Files.move(file,dir.resolve(file.getFileName())));
                    }
                } catch(NoSuchFileException missing) {
                    code[0]=3; warnings.add("SKIP3. Required file unavailable: "+missing.getMessage()+". Restore the annotation and retry with a new --out.");
                } catch(Exception failure) {
                    code[0]=2; warnings.add("FAIL2. "+failure.getMessage()+" Check the GTF fields and options, then use a new --out.");
                } finally {
                    if(code[0]!=0) for(Path path:published) Files.deleteIfExists(path);
                    FollowupSupport.removeTree(staging);
                }
                manifest.put("analysis_status",code[0]==3?"skipped":code[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings");
                manifest.put("warnings",warnings);
                Files.write(dir.resolve("WARNINGS.txt"),warnings);
                for(String warning:warnings) err.println("WARNING: "+warning);
            });
            if(code[0]==0) out.println("SUPPA2 event annotation complete.");
            return code[0];
        } catch(Exception failure) {
            err.println("FAIL2. "+failure.getMessage()+" Supply readable inputs and a new --out directory."); return 2;
        }
    }
}
