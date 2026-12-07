/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.splicing.SuppaQuantification;
import org.jlinalg.splicing.SuppaEventGenerator;
import static org.jlinalg.cli.FollowupSupport.*;

final class SuppaCli {
    private SuppaCli() {}
    static final String HELP="""
            suppa2 psi --ioe EVENTS.ioe --expression TRANSCRIPT_TPM.tsv --out NEW [--total-filter 0 --save-tpm true|false]
            suppa2 isoform-psi (--gtf GENES.gtf | --ioi ISOFORMS.ioi) --expression TRANSCRIPT_TPM.tsv --out NEW
            suppa2 salmon-matrix --samples LIBRARIES.tsv --out NEW [--transcript-ids exact|ensembl-stable]
                A Salmon manifest has sample and quant columns. Relative paths start at the manifest directory.
                SUPPA expression tables have sample names only in the header. Preserve exact transcript IDs.
            """+SuppaEvents.HELP+SuppaOriginal.HELP;
    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length==0 || Set.of("--help","-h","help").contains(args[0])) {out.print(HELP);return 0;}
        String op=args[0];
        if(op.equals("generate-events")) return SuppaEvents.run(args,out,err);
        if(Set.of("original-events","original-psi","original-isoform","original-diff","original-cluster").contains(op))
            return SuppaOriginal.run(op,Arrays.copyOfRange(args,1,args.length),out,err);
        try {
            Set<String> keys=switch(op) {
                case "psi" -> Set.of("ioe","expression","out","total-filter","save-tpm");
                case "isoform-psi" -> Set.of("gtf","ioi","expression","out");
                case "salmon-matrix" -> Set.of("samples","out","transcript-ids");
                default -> throw new IllegalArgumentException("Unknown SUPPA2 operation: "+op);
            };
            var opts=options(Arrays.copyOfRange(args,1,args.length),keys);
            var warnings=new ArrayList<String>();int[] code={0};
            externalTransaction(opts,"suppa2 "+op,(dir,manifest)->{
                Path scratch=Files.createDirectory(dir.resolve("work")), prod=Files.createDirectory(dir.resolve("products"));
                try {
                    var hashes=new LinkedHashMap<String,String>();
                    for(String key:List.of("samples","ioe","gtf","ioi","expression"))
                        if(opts.containsKey(key)) hashes.put(key,hash(input(opts,key)));
                    manifest.put("input_sha256",hashes);
                    if(op.equals("salmon-matrix")) SuppaSalmonMatrix.write(opts,prod,manifest,warnings);
                    else quantify(op,opts,scratch,prod,manifest,warnings);
                } catch(NoSuchFileException missing) {
                    code[0]=3;warnings.add("SKIP3. "+missing.getMessage()+". Restore the missing input and rerun with a new --out directory.");
                } catch(IOException | IllegalArgumentException invalid) {
                    code[0]=2;warnings.add("FAIL2. "+invalid.getMessage()+". Correct the inputs or options and rerun with a new --out directory.");
                }
                if(code[0]==0) try(var files=Files.list(prod)) {
                    for(Path f:files.toList()) Files.move(f,dir.resolve(f.getFileName()));
                }
                removeTree(scratch);removeTree(prod);
                String state=code[0]==3?"skipped":code[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",state);manifest.put("warnings",warnings);
                Files.writeString(dir.resolve("analysis-status.json"),"{\"status\":\""+state+"\",\"exit_code\":"+code[0]+"}\n");
                if(!warnings.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),"# SUPPA2 "+state+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);if(code[0]==0) out.println("Wrote SUPPA2 "+op+" results to "+opts.get("out"));
            return code[0];
        } catch(Exception e) {err.println("FAIL2. "+e.getMessage()+". See suppa2 --help.");return 2;}
    }
    static Path input(Map<String,String> opts,String key) throws IOException {
        Path f=Path.of(required(opts,key));
        if(!Files.exists(f)) throw new NoSuchFileException("Missing --"+key+" input "+f);
        if(!Files.isRegularFile(f)) throw new IOException("Expected a regular file for --"+key);
        return f;
    }
    private static void quantify(String op,Map<String,String> opts,Path scratch,Path prod,Map<String,Object> manifest,List<String> warnings) throws IOException {
        boolean iso=op.equals("isoform-psi");
        if(iso && opts.containsKey("gtf")==opts.containsKey("ioi")) throw new IOException("Choose exactly one --gtf or --ioi.");
        Path defs;
        if(iso && opts.containsKey("gtf")) {
            Path gtf=input(opts,"gtf");
            try(var in=textReader(gtf)) {
                manifest.put("annotation",SuppaEventGenerator.isoformDefinitions(in,gtf.getFileName().toString(),scratch));
            }
            defs=scratch.resolve("events.ioi");
        } else defs=input(opts,iso?"ioi":"ioe");
        boolean save=bool(opts,"save-tpm",false);
        try(var expr=textReader(input(opts,"expression"));var equivalence=textReader(defs);
            var psi=Files.newBufferedWriter(prod.resolve(iso?"isoforms.psi":"events.psi"));
            var tpm=save?Files.newBufferedWriter(prod.resolve("events.tpm")):null) {
            var stats=SuppaQuantification.quantify(expr,equivalence,psi,tpm,iso,number(opts,"total-filter",0),warnings::add);
            manifest.put("samples",stats.samples());manifest.put("transcripts",stats.transcripts());manifest.put("definitions",stats.definitions());
            manifest.put("rows_written",stats.rowsWritten());manifest.put("missing_events",stats.missingEvents());
            manifest.put("missing_isoforms",stats.missingIsoforms());manifest.put("below_filter",stats.belowFilter());
            manifest.put("zero_total",stats.zeroTotal());manifest.put("nonfinite_psi",stats.nonfinitePsi());
        }
    }
}
