/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;

final class MixerNative {
    private MixerNative() { }
    static final String HELP = """
            mixer architecture --input ORIGINAL_FIT_OR_TEST.json --out FRESH_DIR
            mixer power --input ORIGINAL_TEST_OR_COMBINED.json [--threshold 0.9] --out FRESH_DIR
            mixer combine --inputs REPLICATES.txt --out FRESH_DIR
            mixer eligibility --input TRAITS.tsv [--threshold 12000] --out FRESH_DIR
            mixer overlap --input PUBLISHED_COMPONENTS.tsv --out FRESH_DIR
            The replicate manifest has one JSON path per line relative to the manifest.
            eligibility columns: trait, n_eff, h2, optional reported_product, override_reason.
            overlap columns: trait1, trait2, unique1, unique2, shared, rho_beta (tab-separated).
            """;
    private static final Gson JSON = new GsonBuilder().serializeNulls().serializeSpecialFloatingPointValues()
            .setPrettyPrinting().disableHtmlEscaping().create();

    static int run(String[] args, PrintStream out, PrintStream err) {
        Map<String,String> opts=null;
        String op=args[0];
        try {
            Set<String> allowed=switch (op) {
                case "architecture","overlap" -> Set.of("input","out");
                case "eligibility","power" -> Set.of("input","threshold","out");
                case "combine" -> Set.of("inputs","out");
                default -> throw new IllegalArgumentException("Unknown native MiXeR command "+op);
            };
            opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            var parsed=opts;
            FollowupSupport.transaction(opts,"mixer-"+op,(dir,manifest)-> {
                String key=op.equals("combine")?"inputs":"input";
                Path input=Path.of(FollowupSupport.required(parsed,key));
                Map<String,String> hashes=new LinkedHashMap<>();
                hashes.put(key,FollowupSupport.hash(input));
                List<String> warnings=new ArrayList<>();
                switch (op) {
                    case "combine" -> {
                        var combined=MixerCombine.combine(input,hashes,warnings);
                        try (var writer=Files.newBufferedWriter(dir.resolve("combined.json"))) { JSON.toJson(combined,writer); }
                        manifest.put("analysis",combined.get("analysis").getAsString());
                    }
                    case "architecture" -> {
                        var data=MixerCombine.read(input);
                        var values=MixerArchitecture.derive(data);
                        try (var writer=Files.newBufferedWriter(dir.resolve("architecture.tsv"))) {
                            writer.write("parameter\tpoint_estimate\n");
                            for (var entry:values.entrySet())
                                writer.write(entry.getKey()+"\t"+Double.toString(entry.getValue())+"\n");
                        }
                        if (values.values().stream().anyMatch(x->!Double.isFinite(x)))
                            warnings.add("A zero component or marginal count left derived ratios undefined. Inspect architecture.tsv and the original fit.");
                        manifest.put("analysis",data.get("analysis").getAsString());
                        manifest.put("parameters",values.size());
                    }
                    case "power" -> MixerPower.write(input,dir,FollowupSupport.number(parsed,"threshold",0.9),manifest);
                    case "overlap" -> manifest.put("trait_pairs",MixerStudy.overlap(input,dir,warnings));
                    case "eligibility" -> manifest.put("traits",MixerStudy.eligibility(input,dir,FollowupSupport.number(parsed,"threshold",12000),warnings));
                    default -> throw new AssertionError(op);
                }
                manifest.put("profile","MiXeR 1.3.0 distribution, precimed/mixer ae2bd1c43d3c4b1e006fe2025c38b1dfacb1e87b");
                manifest.put("input_sha256",hashes);
                manifest.put("warnings",warnings);
                String status=warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",status);
                status(dir,status,0);
                if (!warnings.isEmpty()) {
                    Files.writeString(dir.resolve("WARNINGS.md"),"# MiXeR analysis warnings\n\n- "+String.join("\n- ",warnings)+"\n");
                    for (String warning:warnings) err.println("MiXeR WARNING — "+warning);
                }
            });
            out.println("MiXeR "+op+" completed in "+opts.get("out"));
            return 0;
        } catch (Exception failure) {
            boolean missing=failure instanceof NoSuchFileException || failure instanceof MixerPower.Unavailable;
            String status=missing?"skipped":"failed";
            int code=missing?3:2;
            String action=failure instanceof MixerPower.Unavailable?"Supply the required test1 power curve, then use a new output directory."
                    :missing?"Restore the named input or replicate files, then use a new output directory."
                    :"Review the indicated input fields, file formats and command options, then use a new output directory.";
            String message="MiXeR "+status.toUpperCase(Locale.ROOT)+" — "+failure+"\n"+action;
            err.println(message);
            if (opts!=null && opts.containsKey("out")) {
                try {
                    if (!Files.exists(Path.of(opts.get("out"))))
                        FollowupSupport.transaction(Map.of("out",opts.get("out")),"mixer-"+op,(dir,manifest)-> {
                            manifest.put("analysis_status",status); manifest.put("required_action",action);
                            Files.writeString(dir.resolve("WARNINGS.md"),"# "+message+"\n");
                            status(dir,status,code);
                        });
                } catch (Exception report) { err.println("Could not save diagnostics: "+report.getMessage()); }
            }
            return code;
        }
    }

    private static void status(Path dir,String status,int code) throws IOException {
        Files.writeString(dir.resolve("analysis-status.json"),JSON.toJson(Map.of("status",status,"exit_code",code))+"\n");
    }
}
