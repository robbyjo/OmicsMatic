/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.*;
import java.nio.file.*;
import java.util.*;

final class AshrNative {
    private AshrNative() { }
    static final String HELP = """
            ashr fit --input EFFECTS.tsv --out NEW
              --family uniform|normal|halfuniform|+uniform|-uniform --method fdr|shrink
              --mode NUMBER --mixsd POSITIVE_CSV --gridmult NUMBER --nullweight NUMBER
              --max-iterations NUMBER --pi-thresh NUMBER --ci-level PROBABILITY
              --responsibilities true|false
            ashr posterior --input EFFECTS.tsv --prior-file PRIOR.tsv --out NEW
              --pi-thresh NUMBER --ci-level PROBABILITY --responsibilities true|false
              Columns for effects are id, betahat, sebetahat. A prior has component, weight,
              and either mean, sd (normal) or a, b (uniform). A zero width denotes a point mass.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        String operation=args[0];
        Map<String,String> options=null;
        try {
            var allowed=new HashSet<>(Set.of("input","out","pi-thresh","ci-level","responsibilities"));
            if (operation.equals("fit")) allowed.addAll(Set.of("family","method","mode","mixsd","gridmult","nullweight","max-iterations"));
            else if (operation.equals("posterior")) allowed.add("prior-file");
            else throw new IllegalArgumentException("Unknown ashr operation "+operation);
            var parsed=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            options=parsed;
            FollowupSupport.transaction(parsed,"ashr-"+operation,(dir,manifest)->{
                Path input=Path.of(FollowupSupport.required(parsed,"input"));
                var hashes=new LinkedHashMap<String,String>();
                hashes.put("input",FollowupSupport.hash(input));
                var effects=AshrModel.effects(input);
                var warnings=new ArrayList<String>();
                AshrModel.Prior prior;
                if (operation.equals("posterior")) {
                    Path path=Path.of(FollowupSupport.required(parsed,"prior-file"));
                    hashes.put("prior-file",FollowupSupport.hash(path));
                    prior=AshrModel.readPrior(path);
                } else prior=AshrModel.fit(effects,parsed,manifest);
                AshrModel.writePrior(dir.resolve("fitted-prior.tsv"),prior);
                AshrPosterior.write(dir,effects,prior,parsed,manifest,warnings);
                manifest.put("input_sha256",hashes);
                manifest.put("upstream_version","2.2-63");
                manifest.put("warnings",warnings);
                String state=warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",state);
                status(dir,state,0);
                if (!warnings.isEmpty()) {
                    Files.writeString(dir.resolve("WARNINGS.md"),"# ashr warnings\n\n- "+String.join("\n- ",warnings)+"\n");
                    for (String warning:warnings) err.println("ashr WARNING — "+warning);
                }
            });
            out.println("Wrote ashr "+operation+" results to "+parsed.get("out"));
            return 0;
        } catch (Exception error) {
            int code=error instanceof NoSuchFileException?3:2;
            String state=code==3?"skipped":"failed";
            String action=code==3?"Restore the missing input and rerun in a new output directory."
                    :"Check the effects, standard errors, prior and fit options. See ashr --help and use a new output directory.";
            String message=state.toUpperCase(Locale.ROOT)+" ("+code+"). "+error.getMessage();
            err.println(message+"\n"+action);
            if (options!=null && options.containsKey("out") && !Files.exists(Path.of(options.get("out")))) {
                try {
                    FollowupSupport.transaction(options,"ashr-"+operation,(dir,manifest)->{
                        manifest.put("analysis_status",state); manifest.put("required_action",action);
                        status(dir,state,code);
                        Files.writeString(dir.resolve("WARNINGS.md"),"# "+message+"\n\n"+action+"\n");
                    });
                } catch (Exception diagnostic) { err.println("Could not write diagnostics. "+diagnostic.getMessage()); }
            }
            return code;
        }
    }

    private static void status(Path dir,String state,int code) throws IOException {
        Files.writeString(dir.resolve("analysis-status.json"),new Gson().toJson(Map.of("status",state,"exit_code",code))+"\n");
    }
}
