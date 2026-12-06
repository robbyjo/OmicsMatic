/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class WashuCli {
    private WashuCli() {}
    static final String HELP="""
        WashU Epigenome Browser
        washu states --genome BUILD (--region POSITION | --loci BED) (--bed FILE | --tracks HUB.json)
            [--name LABEL --categories JSON] [--track NAME --track-root DIR] [--markers BED] --out NEW
        washu prepare-hub --genome BUILD (--bed FILE | --tracks HUB.json) --out NEW
            [--name LABEL --type categorical|bed|longrange --categories JSON] [--track NAME --track-root DIR]
        washu align-region --genome PRIMARY --query-genome SECONDARY --alignment GENOMEALIGN_BED --region POSITION
            [--mode auto|rough|fine --width DRAWABLE_PIXELS] --out NEW
        washu render-original (--hub HUB.json --genome BUILD --region POSITION | --session SESSION.json)
            --runtime-dir DIR [--url-map TSV --select-tracks TSV]
            [--track-root DIR --width 1400 --height 850 --python EXE --timeout-seconds N] --out NEW
        Browser positions such as chr7:100-150 are one-based inclusive. BED query and output coordinates
        are zero-based and half-open. Supply tracks lifted to the indicated assembly.
        """+WashuContacts.HELP;

    static Path file(Map<String,String> opts,String key) throws IOException {
        Path f=Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(f)) throw new NoSuchFileException("--"+key+" "+f);
        return f;
    }

    private static Set<String> files(String op) {
        return switch(op) {
            case "prepare-hub" -> Set.of("tracks","bed","categories");
            case "states" -> Set.of("tracks","bed","loci","categories","markers");
            case "render-original" -> Set.of("hub","session","url-map","select-tracks");
            case "align-region" -> Set.of("alignment");
            default -> WashuContacts.files(op);
        };
    }

    private static Set<String> options(String op) {
        Set<String> base=switch(op) {
            case "prepare-hub" -> Set.of("genome","bed","tracks","name","type","categories","track","track-root");
            case "states" -> Set.of("genome","region","loci","bed","name","categories","tracks","track","track-root","markers");
            case "align-region" -> Set.of("genome","query-genome","alignment","region","mode","width");
            case "render-original" -> Set.of("genome","region","hub","session","url-map","select-tracks","runtime-dir","track-root","width","height","python","timeout-seconds");
            default -> WashuContacts.options(op);
        };
        if (base.isEmpty()) throw new IllegalArgumentException("Unknown WashU operation "+op);
        var keys=new HashSet<>(base); keys.add("out"); return keys;
    }

    private static Map<String,String> hashes(String op,Map<String,String> opts) throws IOException {
        var map=new TreeMap<String,String>();
        for (String key:files(op)) if (opts.containsKey(key)) map.put(key,FollowupSupport.hash(file(opts,key)));
        return map;
    }

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args.length==1 && Set.of("-h","--help","help").contains(args[0])) { out.print(HELP); return 0; }
        try {
            String op=args[0];
            Map<String,String> opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),options(op));
            int[] code={0};
            FollowupSupport.externalTransaction(opts,"washu-"+op,(stage,manifest)->{
                Path products=Files.createDirectory(stage.resolve("products"));
                var warnings=new LinkedHashSet<String>();
                try {
                    var before=hashes(op,opts); manifest.put("scientific_input_sha256",before);
                    Map<String,Object> analysis=switch(op) {
                        case "prepare-hub" -> WashuPrepareHub.run(opts,products);
                        case "align-region" -> WashuAlignment.run(opts,products);
                        case "states" -> WashuStates.run(opts,products);
                        case "render-original" -> WashuOriginal.run(opts,stage,products);
                        default -> WashuContacts.run(op,opts,products);
                    };
                    if (!before.equals(hashes(op,opts))) throw new IOException("A scientific input changed during the query");
                    if (analysis.get("warnings") instanceof Collection<?> notes) notes.forEach(n->warnings.add(n.toString()));
                    manifest.put("analysis",analysis);
                } catch (NoSuchFileException e) {
                    code[0]=3;
                    warnings.add("SKIP3. "+e.getMessage()+". Restore the indicated track, index or browser runtime and retry with a new output directory.");
                } catch (Exception e) {
                    code[0]=2;
                    warnings.add("FAIL2. "+e.getMessage()+". Check the assembly, locus, track format and runtime diagnostics before retrying.");
                }
                if (code[0]==0) {
                    try(var paths=Files.list(products)) { for(Path p:paths.toList()) Files.move(p,stage.resolve(p.getFileName())); }
                }
                FollowupSupport.removeTree(products);
                String status=code[0]==3 ? "skipped" : code[0]==2 ? "failed" : warnings.isEmpty() ? "completed" : "completed-with-warnings";
                manifest.put("analysis_status",status);
                Files.writeString(stage.resolve("analysis-status.json"),"{\"status\":\""+status+"\",\"exit_code\":"+code[0]+"}\n");
                if (!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),"# WashU Epigenome Browser "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            Path folder=Path.of(opts.get("out")), notes=folder.resolve("WARNINGS.md");
            if(Files.isRegularFile(notes)) err.print(Files.readString(notes));
            if(code[0]==0) out.println("Wrote WashU "+op+" to "+folder);
            return code[0];
        } catch(Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See washu --help and select a new output directory."); return 2;
        }
    }
}